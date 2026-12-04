! File   : design_impl.f90
! Author : Sandeep Koranne (C) 2026.
! Purpose: Use submodule to move large blocks of code out of "interfaces"

!=====================================================================
!  design_impl.f90   –  submodule containing the heavy code
!=====================================================================
submodule (DesignModule) DesignImplModule
   use iso_fortran_env, only: int64, real64
   use CommonModule
   use GeometryModule
   use MortonSortOMT
   use RTreeBuilderGPU
   use RTreeBuilder
   use GPUMergeModule
   use PNumMergeModule
   use KLDataModule
   use BoostPolygonAPIModule
   use ProfilerModule, only: get_cpu_time, RecordTime, PhaseBegin, PhaseEnd
   use omp_lib
   implicit none


contains

  module subroutine PerformMergeLayer( input_layer )
    type(Layer), intent( inout )    :: input_layer
    real(kind=real64)               :: overlap_area, overlap_perimeter
    if( input_layer%n_used == 0 ) return
    if( NeedsRTree( input_layer ) ) call BuildTree( input_layer )
    if( NeedsHealing( input_layer ) ) call MergeHealLayer( input_layer )
    if( NeedsRTree( input_layer ) ) call BuildTree( input_layer )
    call PerformMerge( input_layer%pnumtable, input_layer%layer_boxes(1:input_layer%n_used), K_LEAF_CAPACITY, &
                      input_layer%tree%tree_nodes, input_layer%tree%root_index, overlap_area, overlap_perimeter)
    call LayerMark( input_layer, LAYER_STATE_PNUM )    
  end subroutine PerformMergeLayer
  
  module function CertifyHealing( input_layer ) result(retval)
    type(Layer), intent( inout ), target :: input_layer
    logical                   :: retval
    integer(kind=int64)       :: interaction_count_gpu
    if( input_layer%n_used < 2 ) then
       retval = .true.
       return
    end if
    if( iand( input_layer%layerState, LAYER_STATE_HEAL ) /= 0 ) then
       retval = .true.
       return
    end if
    if( NeedsRTree( input_layer ) ) then
       retval = .false.
       return
    end if
    interaction_count_gpu = 0
    if( gpu_offload_enabled(input_layer%n_used) ) then
       call LayerDeviceEnsure( input_layer )
       retval = CertifyHealingGPU( input_layer%tree%tree_nodes, size(input_layer%tree%tree_nodes,kind=int64), &
            input_layer%layer_boxes(1:input_layer%n_used), input_layer%n_used, input_layer%tree%root_index )
       call LayerDeviceDone( input_layer )
       return
    end if
    call ComputeInteractionsCPU( input_layer%tree%tree_nodes, size(input_layer%tree%tree_nodes,kind=int64),&
         input_layer%layer_boxes, input_layer%n_used, input_layer%tree%root_index, interaction_count_gpu)
    
    retval = interaction_count_gpu == 0
  end function CertifyHealing
  
   module subroutine FinalizeLayer( output_layer )
      type(Layer),intent(inout) :: output_layer
      type(Box), allocatable    :: tempBoxes(:)
      integer(kind=int64)       :: N, i
      N = output_layer%n_used
      if( N == 0 ) then
         call ClearLayer( output_layer )
         return
      end if
      allocate( tempBoxes( N ) )
      do i = 1, N
         tempBoxes(i) = output_layer%layer_boxes(i)
      end do
      call move_alloc( from=tempBoxes, to=output_layer%layer_boxes)
      output_layer%n_alloc = N
      call LayerMark( output_layer, LAYER_STATE_FINAL )
   end subroutine FinalizeLayer


   !=================================================================
   !  AssignFromBox implements the layer = Box
   !
   !=================================================================

   module subroutine AssignFromBox( output_layer, input_box )
      type(Layer),intent(inout) :: output_layer
      type(Box), intent(in) :: input_box
      if(.not. allocated( output_layer%layer_boxes ) ) allocate( output_layer%layer_boxes(1) )
      if(.not. input_box%is_valid() ) error stop "ERROR: input box not valid"
      output_layer%layer_boxes(1) = input_box
      output_layer%n_used = 1
      !> as a rule we dont want these layers to be written to disk
      output_layer%layerState = ior( LAYER_STATE_SORT, LAYER_STATE_HEAL)
      call PreprocessLayer( output_layer )
   end subroutine AssignFromBox

   !=================================================================
   !  FilterLayer uses RTree to quickly O(log N + k) select
   !  candidates from input_layer which are interacting with input_box
   !=================================================================

   module subroutine FilterLayer( input_layer, input_box, output_layer )
      type(Layer), intent(in)    :: input_layer
      type(Layer), intent(inout) :: output_layer
      type(Box),   intent(in)    :: input_box
      type(Box)                  :: tempBox, boxK
      type(RTreeNode)            :: currNode, childNode
      integer(kind=int64), parameter :: K_INIT_BOX_COUNT = 1024
      integer(kind=int64), parameter :: K_DFS_STACK = 256
      integer(kind=int64) :: dfs_stack(K_DFS_STACK)
      integer(kind=int64) :: sp, curr_idx, child_idx, c_end, root_idx, num_boxes, k
      num_boxes = input_layer%n_used
      if( num_boxes == 0 ) then
         call ClearLayer( output_layer )
         return
      end if
      if( NeedsRTree( input_layer ) ) error stop "ERROR: Construct RTRee before this step"
      if( allocated( output_layer%layer_boxes ) ) deallocate( output_layer%layer_boxes )
      allocate( output_layer%layer_boxes( K_INIT_BOX_COUNT ) )
      output_layer%n_alloc = K_INIT_BOX_COUNT
      output_layer%n_used  = 0

      if( size(input_layer%tree%tree_nodes) == 0 ) then
         do k = 1, num_boxes
            boxK = input_layer%layer_boxes(k)
            if( box_interact( input_box, boxK ) ) then
               ! inline intersection: the class(Box) operator(*) / is_valid type-bound calls in
               ! this per-tile task loop are the ifx RTTI-prologue hazard noted in AGENTS.md
               tempBox%x1 = max( input_box%x1, boxK%x1 ); tempBox%y1 = max( input_box%y1, boxK%y1 )
               tempBox%x2 = min( input_box%x2, boxK%x2 ); tempBox%y2 = min( input_box%y2, boxK%y2 )
               if( tempBox%x1 < tempBox%x2 .and. tempBox%y1 < tempBox%y2 ) call push_box( tempBox, output_layer )
            end if
         end do
      else
         root_idx = input_layer%tree%root_index
         childNode = input_layer%tree%tree_nodes(root_idx)
         if( input_box%x1 <= childNode%mbr%x2 .and. input_box%x2 >= childNode%mbr%x1 .and. &
             input_box%y1 <= childNode%mbr%y2 .and. input_box%y2 >= childNode%mbr%y1 ) then
            sp = 1
            dfs_stack(1) = root_idx
            do while( sp > 0 )
               curr_idx = dfs_stack(sp)
               sp = sp - 1
               currNode = input_layer%tree%tree_nodes(curr_idx)
               if( currNode%IsLeaf ) then
                  c_end = min( currNode%ChildStart + int(currNode%NumChildren, kind=int64) - 1_int64, num_boxes )
                  do k = currNode%ChildStart, c_end
                     boxK = input_layer%layer_boxes(k)
                     if( box_interact( input_box, boxK ) ) then
                        ! inline intersection: the class(Box) operator(*) / is_valid type-bound calls in
                        ! this per-tile task loop are the ifx RTTI-prologue hazard noted in AGENTS.md
                        tempBox%x1 = max( input_box%x1, boxK%x1 ); tempBox%y1 = max( input_box%y1, boxK%y1 )
                        tempBox%x2 = min( input_box%x2, boxK%x2 ); tempBox%y2 = min( input_box%y2, boxK%y2 )
                        if( tempBox%x1 < tempBox%x2 .and. tempBox%y1 < tempBox%y2 ) call push_box( tempBox, output_layer )
                     end if
                  end do
               else
                  c_end = currNode%ChildStart + int(currNode%NumChildren, kind=int64) - 1_int64
                  do child_idx = currNode%ChildStart, c_end
                     childNode = input_layer%tree%tree_nodes(child_idx)
                     if( input_box%x1 <= childNode%mbr%x2 .and. input_box%x2 >= childNode%mbr%x1 .and. &
                         input_box%y1 <= childNode%mbr%y2 .and. input_box%y2 >= childNode%mbr%y1 ) then
                        if( sp < K_DFS_STACK ) then
                           sp = sp + 1
                           dfs_stack(sp) = child_idx
                        end if
                     end if
                  end do
               end if
            end do
         end if
      end if
      if( output_layer%n_used == 0 ) then
         call ClearLayer( output_layer )
         return
      end if
      !> we can choose not to perform some operations later
      call FinalizeLayer( output_layer )
      call LayerMark( output_layer, LAYER_STATE_HEAL ) !> otherwise this might merge
      call PreprocessLayer( output_layer )
   end subroutine FilterLayer

   !!=================================================================
   !    Creates GRIDS which are not continuous, for example, one&
   !     & grid will end at (10,10) and the next one will begin&
   !     & at (11,11). Ideally the function should accept an&
   !     & argument called GridOverlap which stitches the grids&
   !     & up and if GridOverlap is 10 then the left and right&
   !     & GRIDs will have an OVERLAP of 10 units. Similarly&
   !     & for TOP and BOTTOM. Devise such a method and&
   !     & regenerate the function. If GridOverlap is 0 then&
   !     & also the GRIDS should touch each other. If one GRID&
   !     & finishes at (10,10) in its upper right top corner,&
   !     & the next GRID bottom left should be (10,10), NOT (11&
   !     &,11).
   !!=================================================================
   module subroutine CreateGrid( input_layer, output_layer, rows, cols, GridOverlap )
      type(Layer), intent(in)    :: input_layer
      type(Layer), intent(inout) :: output_layer
      integer,     intent(in)    :: rows, cols
      integer,     intent(in)    :: GridOverlap
      real(kind=real64)           :: t_start

      type(Box)                  :: input_box
      integer(kind=K_COORDINATE_KIND) :: x_lo, x_hi, y_lo, y_hi
      integer(kind=K_COORDINATE_KIND) :: full_w, full_h
      integer(kind=K_COORDINATE_KIND) :: col_width, row_height
      integer(kind=K_COORDINATE_KIND) :: extra_w, extra_h
      integer(kind=int64)             :: i, j, idx, new_alloc
      type(Box)                       :: subbox

      ! Overlap padding variables
      integer(kind=K_COORDINATE_KIND) :: overlap_val, pad_left, pad_right, pad_bottom, pad_top

      if (profiling_enabled) t_start = get_cpu_time()
      input_box = mbr_of_array( input_layer%layer_boxes, input_layer%n_used )
      if( allocated( output_layer%layer_boxes ) ) then
         deallocate( output_layer%layer_boxes )
         output_layer%n_used = 0
         output_layer%n_alloc = 0
      end if

      !-----------------------------------------------------------------
      !  1. Sanity checks
      !-----------------------------------------------------------------
      if (rows < 1 .or. cols < 1) then
         write(*,*) 'ERROR: rows = ', rows, ' cols = ', cols
         error stop "CreateGrid: rows and cols must be positive"
      end if

      !> Empty input (e.g. "X GRID nothing" on an empty layer): the grid is empty too.
      if (input_layer%n_used == 0) then
         call ClearLayer( output_layer )
         return
      end if

      if (.not. input_box%is_valid()) then
         error stop "CreateGrid: input_box is not a valid rectangle"
      end if

      !-----------------------------------------------------------------
      !  2. Normalise the limits
      !-----------------------------------------------------------------
      x_lo = min(input_box%x1, input_box%x2)
      x_hi = max(input_box%x1, input_box%x2)
      y_lo = min(input_box%y1, input_box%y2)
      y_hi = max(input_box%y1, input_box%y2)

      !-----------------------------------------------------------------
      !  3. Compute continuous width/height (Removed the + 1)
      !-----------------------------------------------------------------
      full_w = x_hi - x_lo
      full_h = y_hi - y_lo

      !-----------------------------------------------------------------
      !  4. Base size + remainder distribution
      !-----------------------------------------------------------------
      col_width = full_w / cols
      extra_w   = mod(full_w, int(cols, kind=K_COORDINATE_KIND))

      row_height = full_h / rows
      extra_h    = mod(full_h, int(rows, kind=K_COORDINATE_KIND))

      !-----------------------------------------------------------------
      !  5. Calculate Padding from GridOverlap
      !-----------------------------------------------------------------
      overlap_val = int(GridOverlap, kind=K_COORDINATE_KIND)
      pad_left    = overlap_val / 2
      pad_right   = overlap_val - pad_left
      pad_bottom  = overlap_val / 2
      pad_top     = overlap_val - pad_bottom

      !-----------------------------------------------------------------
      !  6. Grow the destination array if necessary
      !-----------------------------------------------------------------
      new_alloc = int(rows, kind=int64) * int(cols, kind=int64)
      allocate( output_layer%layer_boxes( new_alloc ) )
      output_layer%n_alloc = new_alloc
      output_layer%n_used  = new_alloc

      !-----------------------------------------------------------------
      !  7. Fill the sub‑boxes
      !-----------------------------------------------------------------
      idx = 1
      do i = 1, rows
         block
            integer(kind=K_COORDINATE_KIND) :: core_y0, core_y1

            ! Calculate exact touching boundaries (0 overlap)
            core_y0 = y_lo + (i-1)*row_height + min(int(i-1, kind=K_COORDINATE_KIND), extra_h)
            core_y1 = y_lo + i*row_height + min(int(i, kind=K_COORDINATE_KIND), extra_h)

            do j = 1, cols
               block
                  integer(kind=K_COORDINATE_KIND) :: core_x0, core_x1

                  ! Calculate exact touching boundaries (0 overlap)
                  core_x0 = x_lo + (j-1)*col_width + min(int(j-1, kind=K_COORDINATE_KIND), extra_w)
                  core_x1 = x_lo + j*col_width + min(int(j, kind=K_COORDINATE_KIND), extra_w)

                  ! Apply padding outward
                  subbox%x1 = core_x0 - pad_left
                  subbox%x2 = core_x1 + pad_right
                  subbox%y1 = core_y0 - pad_bottom
                  subbox%y2 = core_y1 + pad_top

                  ! Clamp to the global layer domain to prevent spilling out of bounds
                  subbox%x1 = max(x_lo, subbox%x1)
                  subbox%x2 = min(x_hi, subbox%x2)
                  subbox%y1 = max(y_lo, subbox%y1)
                  subbox%y2 = min(y_hi, subbox%y2)

                  output_layer%layer_boxes(idx) = subbox
                  idx = idx + 1
               end block
            end do
         end block
      end do
      call LayerMark( output_layer, LAYER_STATE_HEAL ) !> otherwise this might merge
      call PreprocessLayer( output_layer )
       if (profiling_enabled) call RecordTime("CreateGrid", get_cpu_time() - t_start)
   end subroutine CreateGrid

   module subroutine CreateEXTENT( input_layer, output_layer )
      type(Layer),      intent(in)    :: input_layer
      type(Layer),      intent(inout) :: output_layer
      type(Box) :: mbr
      !> EXTENT of an empty layer is empty (its MBR is not a valid box).
      if( input_layer%n_used == 0 ) then
         call ClearLayer( output_layer )
         return
      end if
      !> Compute the MBR before touching the output (output may alias the input).
      mbr = mbr_of_array( input_layer%layer_boxes, input_layer%n_used )
      if( .not. mbr%is_valid() ) error stop "CreateEXTENT: invalid MBR"
      !> The output is overwritten. Layers of an output/file db arrive pre-allocated
      !> (parseMagicLayoutFile reserves INIT_ALLOC boxes with n_used=0), so do not
      !> require an unallocated output: clear it like CopyLayer does.
      call ClearLayer( output_layer )
      allocate( output_layer%layer_boxes(1) )
      output_layer%layer_boxes(1) = mbr
      output_layer%n_alloc = 1
      output_layer%n_used = 1
      output_layer%layerState = LAYER_STATE_HEAL
      call LayerMark( output_layer, LAYER_STATE_SORT )
      call PreprocessLayer( output_layer )
   end subroutine CreateEXTENT

#if defined(MAGPARSER_OFFLOAD)
   module function CalculateOverlapCount( input_layer_A ) result( interaction_count )
      type(Layer), intent(inout) :: input_layer_A
      integer(kind=int64) :: interaction_count, N, total_nodes
      type(RTreeNode), allocatable:: TreeNodes(:)
      integer(kind=int64) :: RootIndex
      integer(kind=int32) :: gpu_overflow
      interaction_count = 0
      if( input_layer_A%n_used == 0 ) then
         return
      end if
      if( .not. NeedsHealing( input_layer_A ) ) then
         write(*,*) 'ERROR: CalculateOverlapCount should be called prior to LAYER HEALING'
         return
      end if
      N = input_layer_A%n_used
      total_nodes = CalculateTotalNodes( N, K_LEAF_CAPACITY ) !> for GPU we might change
      call omt_pack( input_layer_A%layer_boxes , K_LEAF_CAPACITY )
      !call SortBoxesDirect( input_layer_A%layer_boxes, N )
      !> boxes reordered in place: derived structures are stale
      call LayerDeviceRelease( input_layer_A )
      call LayerUnmark( input_layer_A, ior( LAYER_STATE_RTREE, LAYER_STATE_PNUM ) )
      call LayerMark( input_layer_A, LAYER_STATE_SORT )
      allocate( TreeNodes( total_nodes ) )
      call BuildRTree( input_layer_A%layer_boxes(1:N), K_LEAF_CAPACITY, TreeNodes, RootIndex)
      gpu_overflow = 1_int32
      if( gpu_offload_enabled( N ) ) then
         call ComputeInteractionsGPU( TreeNodes, total_nodes, input_layer_A%layer_boxes(1:N), N, RootIndex, &
              interaction_count, gpu_overflow )
      end if
      if( gpu_overflow /= 0_int32 ) then
         call ComputeInteractionsCPU( TreeNodes, total_nodes, input_layer_A%layer_boxes(1:N), N, RootIndex, interaction_count )
      end if
   end function CalculateOverlapCount
#else
   module function CalculateOverlapCount( input_layer_A ) result( interaction_count )
      type(Layer), intent(inout) :: input_layer_A
      integer(kind=int64) :: interaction_count, N, num_squares
      N = input_layer_A%n_used
      if( NeedsSorting( input_layer_A ) ) then
         num_squares = count( is_square(input_layer_A%layer_boxes) )
         if( num_squares*1.0_real64 / (N*1.0_real64) > K_SQUARE_DOMINATION_THRESHOLD ) then
            write(*,*) 'Layer is SQUARE dominated, ', num_squares, ' / ', N
            call MortonSort( input_layer_A%layer_boxes )
         else
            !call SortBoxesDirect( input_layer_A%layer_boxes, N )
            call omt_pack( input_layer_A%layer_boxes , K_LEAF_CAPACITY )
         end if
         call LayerMark( input_layer_A, LAYER_STATE_SORT )
         call BuildRTree( input_layer_A%layer_boxes, K_LEAF_CAPACITY, input_layer_A%tree%tree_nodes, input_layer_A%tree%root_index)
         call LayerMark( input_layer_A, LAYER_STATE_RTREE )
      end if
      call ComputeInteractionsCPU( input_layer_A%tree%tree_nodes, int(size(input_layer_A%tree%tree_nodes),kind=int64),&
         input_layer_A%layer_boxes, N,&
         input_layer_A%tree%root_index, interaction_count )
   end function CalculateOverlapCount
#endif

#if defined(MAGPARSER_OFFLOAD)
   module function CalculateSingletonCount( input_layer, is_singleton ) result( interaction_count )
      type(Layer), intent(inout) :: input_layer
      integer(kind=int64) :: interaction_count, N, total_nodes
      type(RTreeNode), allocatable:: TreeNodes(:)
      integer(kind=int64) :: RootIndex
      logical, allocatable, intent(out) :: is_singleton(:)
      integer(kind=int32) :: gpu_overflow
      interaction_count = 0
      if( input_layer%n_used == 0 ) then
         return
      end if
      N = input_layer%n_used
      total_nodes = CalculateTotalNodes( N, K_LEAF_CAPACITY ) !> for GPU we might change
      !call SortBoxesDirect( input_layer%layer_boxes, N )
      call omt_pack( input_layer%layer_boxes , K_LEAF_CAPACITY )
      !> boxes reordered in place: derived structures are stale
      call LayerDeviceRelease( input_layer )
      call LayerUnmark( input_layer, ior( LAYER_STATE_RTREE, LAYER_STATE_PNUM ) )
      call LayerMark( input_layer, LAYER_STATE_SORT )
      allocate( TreeNodes( total_nodes ) )
      call BuildRTree( input_layer%layer_boxes(1:N), K_LEAF_CAPACITY, TreeNodes, RootIndex)
      gpu_overflow = 1_int32
      if( gpu_offload_enabled( N ) ) then
         call FindSingletonsGPU( N, input_layer%layer_boxes(1:N), total_nodes, TreeNodes, RootIndex, is_singleton, &
              interaction_count, gpu_overflow )
      end if
      if( gpu_overflow /= 0_int32 ) then
         call FindSingletonsCPU( input_layer%layer_boxes(1:N), TreeNodes, RootIndex, is_singleton, interaction_count )
      end if
   end function CalculateSingletonCount
#else
   module function CalculateSingletonCount( input_layer, is_singleton ) result( interaction_count )
      type(Layer), intent(inout) :: input_layer
      logical, allocatable, intent(out) :: is_singleton(:)
      integer(kind=int64) :: interaction_count, N, num_squares
      interaction_count = 0
      N = input_layer%n_used
      if( NeedsSorting( input_layer ) ) then
         if( num_squares*1.0_real64 / (N*1.0_real64) > K_SQUARE_DOMINATION_THRESHOLD ) then
            write(*,*) 'Layer is SQUARE dominated, ', num_squares, ' / ', N
            call MortonSort( input_layer%layer_boxes )
         else
            !call SortBoxesDirect( input_layer%layer_boxes, N )
            call omt_pack( input_layer%layer_boxes , K_LEAF_CAPACITY )
         end if
         call LayerMark( input_layer, LAYER_STATE_SORT )
         call BuildRTree( input_layer%layer_boxes, K_LEAF_CAPACITY, input_layer%tree%tree_nodes, input_layer%tree%root_index)
         call LayerMark( input_layer, LAYER_STATE_RTREE )
      end if

      call FindSingletonsCPU( input_layer%layer_boxes, input_layer%tree%tree_nodes, input_layer%tree%root_index,&
         is_singleton, interaction_count)

   end function CalculateSingletonCount
#endif
   module subroutine CalculateSingleLayerAND( input_layer_A, output_layer )
      type(Layer), intent(inout) :: input_layer_A
      type(Layer), intent(inout) :: output_layer
      integer(kind=int32) :: gpu_overflow
      integer(kind=int64) :: num_boxesA, num_boxesC
      integer(kind=int64) :: leafboxes(K_MAX_SEARCH_LEAVES) ! better choose a large number
      integer(kind=int64) :: number_leaves
      integer(kind=int64) :: i, j, k, interaction_count, N, total_nodes
      integer(kind=int64) :: RootIndex
      type(Layer), allocatable :: buffers(:)
      type(Box) :: tempBox, bbox
      integer :: nthreads, tid, alloc_status
      integer(kind=int64), parameter :: K_INIT_BOX_COUNT = 4096
      !> we cannot call Preprocess and neither should it be called prior
      if( input_layer_A%n_used == 0 ) then
         input_layer_A%layerState = LAYER_STATE_PREPROCESSED !> we set everything
         return
      end if

      if( .not. NeedsHealing( input_layer_A ) ) then
         write(*,*) 'ERROR: SingleLayerAND should be called prior to LAYER HEALING'
         return
      end if

      N = input_layer_A%n_used
      total_nodes = CalculateTotalNodes( N, K_LEAF_CAPACITY ) !> for GPU we might change
      bbox = mbr_of_array( input_layer_A%layer_boxes, N )
      write(*,*) 'Loaded : ', N, ' BBOX = ', bbox, ' |T| = ', total_nodes
      call omt_pack( input_layer_A%layer_boxes , K_LEAF_CAPACITY )
      !call SortBoxesDirect( input_layer_A%layer_boxes, N )
      !> omt_pack reorders the boxes in place, so any existing tree, pnum table or device copy
      !> is stale. Rebuild the layer's own tree once (it is reused by the search below).
      call LayerDeviceRelease( input_layer_A )
      call LayerUnmark( input_layer_A, ior( LAYER_STATE_RTREE, LAYER_STATE_PNUM ) )
      call LayerMark( input_layer_A, LAYER_STATE_SORT )
      if( allocated( input_layer_A%tree%tree_nodes ) ) deallocate( input_layer_A%tree%tree_nodes )
      allocate( input_layer_A%tree%tree_nodes( total_nodes ) )
      call BuildRTree( input_layer_A%layer_boxes(1:N), K_LEAF_CAPACITY, input_layer_A%tree%tree_nodes, &
           input_layer_A%tree%root_index )
      call LayerMark( input_layer_A, LAYER_STATE_RTREE )
      call LayerTreeBuilt( input_layer_A )
      RootIndex = input_layer_A%tree%root_index
      write(*,*) 'Tree constructed: ', RootIndex, ' |RT| = ', size(input_layer_A%tree%tree_nodes)
      gpu_overflow = 1_int32
      if( gpu_offload_enabled( N ) ) then
         call LayerDeviceEnsure( input_layer_A )
         call ComputeInteractionsGPU( input_layer_A%tree%tree_nodes, total_nodes, input_layer_A%layer_boxes(1:N), N, &
              RootIndex, interaction_count, gpu_overflow )
         call LayerDeviceDone( input_layer_A )
      end if
      if( gpu_overflow /= 0_int32 ) then
         call ComputeInteractionsCPU( input_layer_A%tree%tree_nodes, total_nodes, input_layer_A%layer_boxes(1:N), N, &
              RootIndex, interaction_count )
      end if
      if( interaction_count == 0 ) then
         output_layer%n_used = 0
         output_layer%layerState = LAYER_STATE_EVERYTHING
         write(*,*) 'In SingleLayerAND no overlap detected: early exit'
         return
      end if
      if( NeedsRTree( input_layer_A ) ) then
         if( allocated( input_layer_A%tree%tree_nodes ) ) deallocate( input_layer_A%tree%tree_nodes )
         allocate( input_layer_A%tree%tree_nodes( CalculateTotalNodes( input_layer_A%n_used, K_LEAF_CAPACITY ) ) )
         call BuildRTree( input_layer_A%layer_boxes, K_LEAF_CAPACITY, input_layer_A%tree%tree_nodes, input_layer_A%tree%root_index)
         call LayerMark( input_layer_A, LAYER_STATE_RTREE )
      end if

      nthreads = omp_get_max_threads()
      allocate(buffers(nthreads))
      do i=1,nthreads
         !> we may still need some setup
         allocate(buffers(i)%layer_boxes(K_INIT_BOX_COUNT))
         buffers(i)%n_alloc = K_INIT_BOX_COUNT
      end do
      num_boxesA = input_layer_A%n_used
      !write(*,*) 'DBG: ', num_boxesA, ' ', num_boxesB, ' RTB ', size(input_layer_B%tree%tree_nodes)
      !> we may have to do schedule dynamic:     !$omp do schedule(dynamic)
      !$omp parallel do private(leafboxes, number_leaves, i, j, k, tid, tempBox)
      over_all_boxes: do i=1,num_boxesA
         number_leaves = 0
         !> no `leafboxes = 0`: SearchTree fills leafboxes(1:number_leaves) and only that
         !> range is read; zeroing 64K int64 (512 KiB) per query box dominated the loop
         tid = omp_get_thread_num()+1
         call SearchTree( input_layer_A%tree%tree_nodes, input_layer_A%tree%root_index, &
            input_layer_A%layer_boxes(i), leafboxes, number_leaves )
         !write(*,*) 'i=',i,' |Q| = ', number_leaves, ' ', leafboxes(1:number_leaves)
         if( number_leaves > 0 ) then
            !write(*,*) 'i=',i,' |Q| = ', number_leaves, ' ', leafboxes(1:number_leaves)
            outer: do j=1,number_leaves
               over_leaves: do k=leafboxes(j),min(leafboxes(j)+K_LEAF_CAPACITY-1, num_boxesA)
                  if( k <= i ) cycle
                  if( box_interact( input_layer_A%layer_boxes(i), input_layer_A%layer_boxes(k)) ) then
                     tempBox = input_layer_A%layer_boxes(i) * input_layer_A%layer_boxes(k)
                     !$komp critical (console_io)
                     !write(*,*) 'Index ',i, ' ', input_layer_A%layer_boxes(i), ' interacts with ',&
                     !     k, ' ', input_layer_B%layer_boxes(k), &
                     !     ' * ', tempBox, box_area( tempBox )
                     !$komp end critical (console_io)
                     if( box_area( tempBox ) > 0.0 ) then
                        call push_box(tempBox, buffers(tid)) ! Reallocates if capacity exceeded, and here i is very important
                     end if
                  end if
               end do over_leaves
            end do outer
         end if
      end do over_all_boxes

      !print *, "DEBUG: Is this loop in a parallel region? ", omp_in_parallel()
      ! The global Union-Find array is updated strictly sequentially
      num_boxesC = sum([ (buffers(i)%n_used, i=1,nthreads) ])
      !write(*,*) 'OUTPUT_COUNT =', num_boxesC
      if( allocated( output_layer%layer_boxes ) ) then
         deallocate( output_layer%layer_boxes ) !> since we are now doing inout,
      end if
      allocate( output_layer%layer_boxes( num_boxesC ), stat=alloc_status )
      if( alloc_status /= 0 ) then
         error stop "ERROR: ALLOCATION FAILED: "
      end if
      i = 1
      do tid = 1, nthreads
         if( buffers(tid)%n_used == 0 ) cycle
         ! 2. Check if we are writing out of bounds on the destination
         if (i + buffers(tid)%n_used - 1 > size(output_layer%layer_boxes)) then
            print *, "FATAL: Output layer capacity exceeded by thread ", tid
            print *, "Current index: ", i, " Trying to add: ", buffers(tid)%n_used
            print *, "Max capacity: ", size(output_layer%layer_boxes)
            error stop
         end if

         ! 3. Check if we are reading out of bounds on the source
         if (buffers(tid)%n_used > size(buffers(tid)%layer_boxes)) then
            print *, "FATAL: Thread ", tid, " over-reported its used size!"
            print *, "Claimed used: ", buffers(tid)%n_used
            print *, "Actual buffer size: ", size(buffers(tid)%layer_boxes)
            error stop
         end if
         ! Explicit loop strictly prevents temporary stack allocations
         do j = 1, buffers(tid)%n_used
            output_layer%layer_boxes(i + j - 1) = buffers(tid)%layer_boxes(j)
         end do
         i = i + buffers(tid)%n_used
      end do
      output_layer%n_used = num_boxesC
      !> we can use the optimization that by construction the output is HEALED
      call LayerMark( output_layer, LAYER_STATE_HEAL )
   end subroutine CalculateSingleLayerAND


   !> Removes exact adjacent duplicates from a sorted array of Boxes in-place.
   subroutine RemoveIdenticalBoxes(boxes)
      ! allocatable dummy arguments allow us to modify the array bounds (F2003)
      type(Box), allocatable, intent(inout) :: boxes(:)
      integer(kind=int64) :: n, read_idx, write_idx

      if (.not. allocated(boxes)) return
      n = size(boxes)
      if (n <= 1) return

      write_idx = 1

      ! Two-pointer traversal
      do read_idx = 2, n
         ! Using the elemental function keeps the logic highly readable
         if (.not. is_identical(boxes(read_idx), boxes(write_idx))) then
            write_idx = write_idx + 1

            if (write_idx /= read_idx) then
               boxes(write_idx) = boxes(read_idx)
            end if
         end if
      end do

      ! Truncate the array if duplicates were removed
      if (write_idx < n) then
         ! block construct limits the scope of temporary variables (F2008)
         block
            type(Box), allocatable :: temp_boxes(:)
            allocate(temp_boxes(write_idx))

            ! Array slicing handles the subset copy implicitly
            temp_boxes = boxes(1:write_idx)

            ! move_alloc transfers the memory pointer without a deep copy (F2003)
            call move_alloc(from=temp_boxes, to=boxes)
         end block
      end if

   end subroutine RemoveIdenticalBoxes

   !> Helper function to check if two boxes are exactly identical.
   !> 'elemental' implies pure, scalar execution, allowing compiler optimizations.
   elemental function is_identical(b1, b2) result(match)
      type(Box), intent(in) :: b1, b2
      logical :: match

      match = (b1%x1 == b2%x1) .and. (b1%y1 == b2%y1) .and. &
         (b1%x2 == b2%x2) .and. (b1%y2 == b2%y2)
   end function is_identical
   ! ==============================================================================

   module subroutine RemoveIdentical(input_layer)
      type(Layer), intent(inout) :: input_layer
      if( input_layer%n_used < 2 ) return
      call RemoveIdenticalBoxes( input_layer%layer_boxes )
      input_layer%n_used = size( input_layer%layer_boxes )
   end subroutine RemoveIdentical

    module subroutine CalculateGROWLayer( input_layer, output_layer, ivar )
       type(Layer),      intent(in)    :: input_layer
       type(Layer),      intent(inout) :: output_layer
       integer(kind=K_COORDINATE_KIND), intent(in)   :: ivar(4)
       integer(kind=int64), parameter :: K_COORD_LIM = int(huge(0_K_COORDINATE_KIND), int64)
       integer(kind=int64) :: i, n, e, nn, w, s, nx1, ny1, nx2, ny2, nclamp
       n = input_layer%n_used
       if( n == 0 ) then
          call ClearLayer( output_layer )
          return
       end if
       call ClearLayer( output_layer )
       output_layer%layerState = LAYER_STATE_NONE
       allocate( output_layer%layer_boxes(n) )
       output_layer%n_alloc = n
       output_layer%n_used = n
       e = int(ivar(1), int64); nn = int(ivar(2), int64)
       w = int(ivar(3), int64); s  = int(ivar(4), int64)
       nclamp = 0
       !$omp parallel do if(n >= 4096) private(i, nx1, ny1, nx2, ny2) schedule(static) reduction(+:nclamp)
       do i = 1, n
          nx1 = int(input_layer%layer_boxes(i)%x1, int64) - w
          nx2 = int(input_layer%layer_boxes(i)%x2, int64) + e
          ny1 = int(input_layer%layer_boxes(i)%y1, int64) - s
          ny2 = int(input_layer%layer_boxes(i)%y2, int64) + nn
          if( min(nx1,ny1) < -K_COORD_LIM .or. max(nx2,ny2) > K_COORD_LIM ) nclamp = nclamp + 1
          nx1 = max(-K_COORD_LIM, min(K_COORD_LIM, nx1)); nx2 = max(-K_COORD_LIM, min(K_COORD_LIM, nx2))
          ny1 = max(-K_COORD_LIM, min(K_COORD_LIM, ny1)); ny2 = max(-K_COORD_LIM, min(K_COORD_LIM, ny2))
          output_layer%layer_boxes(i)%x1 = int(nx1, kind=K_COORDINATE_KIND)
          output_layer%layer_boxes(i)%y1 = int(ny1, kind=K_COORDINATE_KIND)
          output_layer%layer_boxes(i)%x2 = int(nx2, kind=K_COORDINATE_KIND)
          output_layer%layer_boxes(i)%y2 = int(ny2, kind=K_COORDINATE_KIND)
       end do
       !$omp end parallel do
       if( nclamp > 0 ) write(*,'(A,I0,A)') 'WARNING: GROW clamped ', nclamp, &
            ' boxes to the int32 coordinate range (result is not an exact Minkowski sum)'
       call BuildTree( output_layer )
       call MergeHealLayer( output_layer )
    end subroutine CalculateGROWLayer

   !> Exact morphological erosion (SHRINK) via parallel + GPU-accelerated tiled complement:
   !>   SHRINK_{E,N,W,S}(A) = A \ GROW_{W,S,E,N}(B \ A)
   !> where B is bbox(A) padded outward by max(1, ivar). Both NOT steps run through
   !> CalculateNOT (ComputeNOTGPU on GPU, OpenMP R-tree on CPU); B \ A is partitioned into
   !> disjoint grid tiles so no serial scanline fracture is ever invoked.
   subroutine shrink_via_not_exact( input_layer_A, ivar, output_layer )
      type(Layer), intent(inout) :: input_layer_A
      integer(kind=K_COORDINATE_KIND), intent(in) :: ivar(4) ! E, N, W, S
      type(Layer), intent(inout) :: output_layer
      integer(kind=int64), parameter :: K_COORD_LIM = int(huge(0_K_COORDINATE_KIND), int64)
      type(Box) :: bboxA
      type(Layer) :: tile_layer, comp_layer
      integer(kind=int64) :: nA, bx1, by1, bx2, by2, bw, bh
      integer(kind=int64) :: pad_e, pad_n, pad_w, pad_s
      integer(kind=int64) :: e_sh, n_sh, w_sh, s_sh
      integer(kind=int64) :: target_tiles, nx, ny, ntiles, idx, r, c
      integer(kind=int64) :: tx1, tx2, ty1, ty2, i, nc
      real(kind=real64) :: aspect

      call EnsureLayerHealed( input_layer_A )
      nA = input_layer_A%n_used
      if( nA == 0 ) then
         call ClearLayer( output_layer )
         call LayerMark( output_layer, LAYER_STATE_HEAL )
         return
      end if
      e_sh = max(0_int64, int(ivar(1), int64))
      n_sh = max(0_int64, int(ivar(2), int64))
      w_sh = max(0_int64, int(ivar(3), int64))
      s_sh = max(0_int64, int(ivar(4), int64))
      if( e_sh == 0 .and. n_sh == 0 .and. w_sh == 0 .and. s_sh == 0 ) then
         call CopyLayer( output_layer, input_layer_A )
         return
      end if

      bboxA = mbr_of_array( input_layer_A%layer_boxes, nA )
      pad_e = max(1_int64, e_sh)
      pad_n = max(1_int64, n_sh)
      pad_w = max(1_int64, w_sh)
      pad_s = max(1_int64, s_sh)
      bx1 = max(-K_COORD_LIM, int(bboxA%x1, int64) - pad_w)
      bx2 = min( K_COORD_LIM, int(bboxA%x2, int64) + pad_e)
      by1 = max(-K_COORD_LIM, int(bboxA%y1, int64) - pad_s)
      by2 = min( K_COORD_LIM, int(bboxA%y2, int64) + pad_n)
      bw = bx2 - bx1
      bh = by2 - by1
      if( bw <= 0 .or. bh <= 0 ) then
         call ClearLayer( output_layer )
         call LayerMark( output_layer, LAYER_STATE_HEAL )
         return
      end if

      !> Tile count scales with nA so each tile meets ~16 boxes of A on average (fits GPU
      !> fragment budget in ComputeNOTGPU and L2 cache on CPU), capped at 4M tiles (64 MB).
      target_tiles = min(4000000_int64, max(64_int64, nA / 16_int64))
      aspect = sqrt( real(bw, real64) / real(bh, real64) )
      nx = max(1_int64, min(bw, nint(sqrt(real(target_tiles, real64)) * aspect, int64)))
      ny = max(1_int64, min(bh, (target_tiles + nx - 1_int64) / nx))
      ntiles = nx * ny

      allocate( tile_layer%layer_boxes(ntiles) )
      tile_layer%n_alloc = ntiles
      tile_layer%n_used  = ntiles
      tile_layer%layerState = LAYER_STATE_HEAL
      !$omp parallel do if(ntiles >= 4096) private(r, c, idx, tx1, tx2, ty1, ty2) schedule(static)
      do r = 0_int64, ny - 1_int64
         ty1 = by1 + (bh * r) / ny
         ty2 = by1 + (bh * (r + 1_int64)) / ny
         do c = 0_int64, nx - 1_int64
            tx1 = bx1 + (bw * c) / nx
            tx2 = bx1 + (bw * (c + 1_int64)) / nx
            idx = r * nx + c + 1_int64
            tile_layer%layer_boxes(idx)%x1 = int(tx1, kind=K_COORDINATE_KIND)
            tile_layer%layer_boxes(idx)%y1 = int(ty1, kind=K_COORDINATE_KIND)
            tile_layer%layer_boxes(idx)%x2 = int(tx2, kind=K_COORDINATE_KIND)
            tile_layer%layer_boxes(idx)%y2 = int(ty2, kind=K_COORDINATE_KIND)
         end do
      end do
      !$omp end parallel do

      !> Step 1: exact complement comp = B \ A (GPU + OpenMP via CalculateNOT)
      call CalculateNOT( tile_layer, input_layer_A, comp_layer, preprocess_out=.false. )
      call ClearLayer( tile_layer )

      !> Step 2: directional Minkowski grow of complement with opposite directions (W, S, E, N).
      !> Minkowski sum distributes over union, so comp_layer need not be healed before growing.
      call LayerDeviceRelease( comp_layer )
      nc = comp_layer%n_used
      if( nc > 0 ) then
         !$omp parallel do if(nc >= 4096) private(i, tx1, tx2, ty1, ty2) schedule(static)
         do i = 1_int64, nc
            tx1 = max(-K_COORD_LIM, int(comp_layer%layer_boxes(i)%x1, int64) - e_sh)
            tx2 = min( K_COORD_LIM, int(comp_layer%layer_boxes(i)%x2, int64) + w_sh)
            ty1 = max(-K_COORD_LIM, int(comp_layer%layer_boxes(i)%y1, int64) - n_sh)
            ty2 = min( K_COORD_LIM, int(comp_layer%layer_boxes(i)%y2, int64) + s_sh)
            comp_layer%layer_boxes(i)%x1 = int(tx1, kind=K_COORDINATE_KIND)
            comp_layer%layer_boxes(i)%y1 = int(ty1, kind=K_COORDINATE_KIND)
            comp_layer%layer_boxes(i)%x2 = int(tx2, kind=K_COORDINATE_KIND)
            comp_layer%layer_boxes(i)%y2 = int(ty2, kind=K_COORDINATE_KIND)
         end do
         !$omp end parallel do
         comp_layer%layerState = LAYER_STATE_NONE
         if( allocated( comp_layer%tree%tree_nodes ) ) deallocate( comp_layer%tree%tree_nodes )
      end if

      !> Step 3: output = A \ comp_grown (GPU + OpenMP; overlapping B is exact for NOT)
      call CalculateNOT( input_layer_A, comp_layer, output_layer, preprocess_out=.false., b_needs_heal=.false. )
      call ClearLayer( comp_layer )
   end subroutine shrink_via_not_exact

   module subroutine CalculateSHRINKLayer( input_layer_A, shrink_value, output_layer )
      type(Layer), intent(inout) :: input_layer_A
      type(Layer), intent(inout)   :: output_layer
      integer(kind=K_COORDINATE_KIND), intent(in) :: shrink_value
      integer(kind=K_COORDINATE_KIND) :: ivar(4)
      if( shrink_value <= 0 ) then
         call CopyLayer( output_layer, input_layer_A )
         return
      end if
      ivar = [ shrink_value, shrink_value, shrink_value, shrink_value ]
      call shrink_via_not_exact( input_layer_A, ivar, output_layer )
   end subroutine CalculateSHRINKLayer

   module subroutine CalculateSHRINKDirectional( input_layer, output_layer, ivar )
      type(Layer), intent(inout) :: input_layer
      type(Layer), intent(inout) :: output_layer
      integer(kind=K_COORDINATE_KIND), intent(in) :: ivar(4) ! E,N,W,S
      call shrink_via_not_exact( input_layer, ivar, output_layer )
   end subroutine CalculateSHRINKDirectional

   !> ConvertLayerToBox
   !>
   module subroutine ConvertLayerToBox( input_layer, output_layer, control_parameter )
      type(Layer), intent(inout) :: input_layer
      type(Layer), intent(inout) :: output_layer
      integer(kind=int64), intent(in) :: control_parameter
      call ClearLayer( output_layer )
      allocate( output_layer%layer_boxes( input_layer%n_used ) )
      if( control_parameter == 1 ) then
         !> Convert each polygon separately to its MBR
      elseif( control_parameter == 1 ) then
         !> Convert each polygon's center to a SQUARE marker
      else
         !>
      end if
   end subroutine ConvertLayerToBox

   !> Trying FRAME based OpenMP optimization for A - B (shown as A ~ B)
   subroutine CalculateFrameNOTExplicit( input_layer_A, input_layer_B, output_layer )
      type(Layer), intent(inout) :: input_layer_A, input_layer_B
      type(Layer), intent(inout)   :: output_layer
      type(TrackerCell), allocatable :: trackersGrid(:,:)
      integer(kind=int64) :: total_count, i, number_tree_nodes
      integer(kind=int64), parameter :: K_INIT_BOX_COUNT = 4096
      integer :: K_GRID
      integer :: rows, cols
      type(Layer) :: gridA
      type(Layer), allocatable :: grids(:,:)
      type(Layer), allocatable :: outputGrid(:,:)
      type(Layer), allocatable :: templayerGrid(:,:)
      type(Layer), allocatable :: AinGrid(:,:)
      type(Layer), allocatable :: BinGrid(:,:)       !> I dont know if it makes sense to create so many temp layers
      type(Box)   :: bboxA
      integer(kind=int64), allocatable :: start_tick(:,:), end_tick(:,:)
      integer(kind=int64) :: clock_rate
      real(kind=real64), allocatable :: start_time(:,:), end_time(:,:), elapsed_time(:,:)
      integer(kind=int64), allocatable :: grid_layer_counts(:,:,:)
      integer,parameter :: A_IN_GRID=1, B_IN_GRID=2, TRACKER_GRID=3, TEMP_LAYER_GRID=4, OUTPUT_LAYER_GRID=5
      number_tree_nodes = CalculateTotalNodes( max( input_layer_A%n_used, input_layer_B%n_used ), K_LEAF_CAPACITY )
      !> max(1,..): an empty input gives 0 nodes -> K_GRID 0 -> CreateGrid error stop
      K_GRID = max( 1, int( sqrt( sqrt( real( number_tree_nodes, kind=real64) ) ) ) )
      !write(*,*) '|TREE NODES| = ', number_tree_nodes, '  for ',  max( input_layer_A%n_used, input_layer_B%n_used ), ' -> ', K_GRID

      allocate( grids(K_GRID, K_GRID) )
      allocate( outputGrid( K_GRID, K_GRID) )
      allocate( templayerGrid( K_GRID, K_GRID) )
      allocate( AinGrid(K_GRID, K_GRID) )
      allocate( BinGrid(K_GRID, K_GRID) )
      allocate( start_time(K_GRID,K_GRID) )
      allocate( end_time(K_GRID,K_GRID) )
      allocate( elapsed_time(K_GRID,K_GRID) )
      allocate( start_tick(K_GRID,K_GRID) )
      allocate( end_tick(K_GRID,K_GRID) )
      allocate( grid_layer_counts(K_GRID, K_GRID, OUTPUT_LAYER_GRID) )
      call PreprocessLayer( input_layer_A )
      call CreateGrid( input_layer_A, gridA, K_GRID, K_GRID,0) !> create overlapping GRID
      !call WriteKLBin("MY_gridA_L10_D10.bin", gridA%layer_boxes, gridA%n_used)
      allocate( trackersGrid(K_GRID,K_GRID) )

      call PreprocessLayer( input_layer_B )
      call system_clock(count_rate=clock_rate)

      bboxA = mbr_of_array( input_layer_A%layer_boxes, input_layer_A%n_used )
      !write(*,*) 'BBOX OF A = ', bboxA
      !write(*,*) '|B| = ', input_layer_B%n_used, ' ', input_layer_B%layerState
      if( debug_verbosity > 1 ) then
         write(*,'(A85)') '+----------------------------------------------------------------------------------+'
         write(*,'(A,A3,A,A3,A,A12,A,A12,A,A12,A,A12,A,A12,A,A,A)') &
              '|','RO','|','CO','|','A in Grid','|','B in Grid','|',' Trackers ', &
              '|', ' Comp B', '|', ' A AND COMP B', '|', ' REAL TIME', '|'
         write(*,'(A85)') '+----------------------------------------------------------------------------------+'
      end if

      do rows = 1, K_GRID
         do cols = 1, K_GRID
            call system_clock(count=start_tick(rows,cols))
            call cpu_time(start_time(rows,cols))
            grids(rows,cols) = gridA%layer_boxes( (rows-1)*K_GRID+cols ) !> this does Layer = Box
            !> it is possible that AinGrid or BinGrid is empty, then we have to see what to do
            !> thats why we generate AinGrid asap
            call ClearLayer( AinGrid( rows, cols ) )
            AinGrid(rows,cols)%layerState = LAYER_STATE_EVERYTHING !> we dont any processing
            call FilterLayer( input_layer_A, grids(rows,cols)%layer_boxes(1), AinGrid(rows, cols) )
            if( AinGrid(rows,cols)%n_used == 0 ) then
               cycle
            end if
            grid_layer_counts(rows,cols,A_IN_GRID) = AinGrid(rows,cols)%n_used
            call ClearLayer( BinGrid( rows, cols ) )
            BinGrid( rows, cols )%layerState = LAYER_STATE_EVERYTHING !> we dont want any processing
            call FilterLayer( input_layer_B, grids(rows,cols)%layer_boxes(1), BinGrid(rows, cols) )
            grid_layer_counts(rows,cols,B_IN_GRID) = BinGrid(rows,cols)%n_used
            !write(*,*) '|G| = ', grids(rows,cols)%n_used, ' ', grids(rows,cols)%layerState, ' ', grids(rows,cols)%layer_boxes(1)
            if( BinGrid(rows,cols)%n_used == 0 ) then
               !> this is not a logical problem
               templayerGrid(rows,cols) = grids(rows,cols)%layer_boxes(1)
               grid_layer_counts(rows,cols,TRACKER_GRID) = 0
               grid_layer_counts(rows,cols,TEMP_LAYER_GRID) = 0
            else
               call generate_trackers( BinGrid(rows,cols)%layer_boxes, grids(rows,cols)%layer_boxes(1), &
                  trackersGrid(rows,cols)%trackers ) !> this does CW ordering of inner contours
               grid_layer_counts(rows,cols,TRACKER_GRID) = size( trackersGrid(rows,cols)%trackers )
               call ClearLayer( BinGrid(rows,cols) )
               call scanline_fracture(trackersGrid(rows,cols)%trackers, templayerGrid(rows,cols)%layer_boxes)
               templayerGrid(rows,cols)%n_used = size( templayerGrid(rows,cols)%layer_boxes)
               if( allocated( trackersGrid(rows,cols)%trackers)) deallocate( trackersGrid(rows,cols)%trackers )
               grid_layer_counts(rows,cols,TEMP_LAYER_GRID) = templayerGrid(rows,cols)%n_used
               call LayerMark( templayerGrid(rows,cols), LAYER_STATE_HEAL )
               if( templayerGrid(rows,cols)%n_used == 0 ) error stop "GENERATED TASK 2 FRAME tempLayer EMPTY"
            end if

            if( templayerGrid(rows,cols)%n_used == 0 ) error stop "CONSUMED TASK 3 FRAME tempLayer EMPTY"
            outputGrid(rows,cols)%layerState = LAYER_STATE_EVERYTHING !> since this is just a collector
            call ClearLayer( outputGrid(rows,cols) )
            call CalculateAND( AinGrid(rows,cols), templayerGrid(rows,cols), outputGrid(rows,cols))
            grid_layer_counts(rows,cols,OUTPUT_LAYER_GRID) = outputGrid(rows,cols)%n_used
            call cpu_time(end_time(rows,cols))
            call system_clock(count=end_tick(rows,cols))
            elapsed_time(rows,cols) = real(end_tick(rows,cols) - start_tick(rows,cols), kind=real64) / real(clock_rate, kind=real64)
            if( debug_verbosity > 1 ) then
               write(*,'(A,I3,A,I3,A,I12,A,I12,A,I12,A,I12,A,I12,A,F10.3,A)') '|',rows,'|',cols,'|',&
                  grid_layer_counts(rows,cols,A_IN_GRID),'|',&
                  grid_layer_counts(rows,cols,B_IN_GRID),'|',&
                  grid_layer_counts(rows,cols,TRACKER_GRID),'|',&
                  grid_layer_counts(rows,cols,TEMP_LAYER_GRID),'|',grid_layer_counts(rows,cols,OUTPUT_LAYER_GRID),&
                  '|',elapsed_time(rows,cols), '|'
            end if

            if( allocated( AinGrid(rows,cols)%layer_boxes )) call ClearLayer( AinGrid( rows, cols ) )
            if( allocated( templayerGrid(rows,cols)%layer_boxes )) call ClearLayer( templayerGrid(rows, cols) )
         end do
      end do
      if( debug_verbosity > 1 ) then
         write(*,'(A85)') '+-----------------------------------------------------------------------------------+'
      end if
      total_count = 0
      do rows = 1, K_GRID
         do cols = 1, K_GRID
            total_count = total_count + outputGrid(rows,cols)%n_used
         end do
      end do
      !write(*,*) 'TOTAL COUNT = ', total_count

      deallocate( grids )
      deallocate( templayerGrid )
      deallocate( AinGrid )
      deallocate( BinGrid )
      deallocate( start_time )
      deallocate( end_time )
      deallocate( elapsed_time )
      deallocate( start_tick )
      deallocate( end_tick )

      if( allocated( output_layer%layer_boxes )) deallocate( output_layer%layer_boxes )
      allocate( output_layer%layer_boxes( total_count ) )
      total_count = 0
      do rows = 1, K_GRID
         do cols = 1, K_GRID
            do i = 1, outputGrid(rows,cols)%n_used
               output_layer%layer_boxes( total_count + i ) =  outputGrid(rows,cols)%layer_boxes(i)
            end do
            total_count = total_count + outputGrid(rows,cols)%n_used
         end do
      end do
      deallocate( outputGrid )
      output_layer%n_used = total_count
      call LayerMark( output_layer, LAYER_STATE_HEAL )    !> correct by construction in each GRID
      call PreprocessLayer( output_layer )
      if( debug_verbosity > 2 ) write(*,*) '|FRAME| = ', output_layer%n_used
   end subroutine CalculateFrameNOTExplicit

   ! Convert this function to use OpenMP task with dependencies;
   ! use rows, cols as indices for the dependencies between tiles
   ! all of which are independent. Even within a tile there is a
   ! clear logic and sequence of tasks as shown below. Devise a
   ! method and generate an optimized OpenMP function. Some of
   ! the routines called here also use OpenMP so be aware of
   ! that.
   subroutine CalculateFrameNOTTask( input_layer_A, input_layer_B, output_layer )
      type(Layer), intent(inout) :: input_layer_A, input_layer_B
      type(Layer), intent(inout)   :: output_layer
      type(TrackerCell), allocatable :: trackersGrid(:,:)
      integer(kind=int64) :: total_count, i
      integer(kind=int64), parameter :: K_INIT_BOX_COUNT = 4096
      integer, parameter :: K_GRID = 16
      integer :: rows, cols
      type(Layer) :: gridA
      type(Layer) :: grids(K_GRID,K_GRID)
      type(Layer) :: outputGrid(K_GRID, K_GRID)
      type(Layer) :: templayerGrid(K_GRID, K_GRID)
      type(Layer) :: AinGrid(K_GRID, K_GRID)
      type(Layer) :: BinGrid(K_GRID, K_GRID)       !> I dont know if it makes sense to create so many temp layers
      type(Box)   :: bboxA
      integer(kind=int64) :: start_tick(K_GRID,K_GRID), end_tick(K_GRID,K_GRID), clock_rate
      real(kind=real64) :: start_time(K_GRID, K_GRID), end_time(K_GRID, K_GRID), elapsed_time(K_GRID,K_GRID)
      call CreateGrid( input_layer_A, gridA, K_GRID, K_GRID,0) !> create overlapping GRID
      !call WriteKLBin("MY_gridA_L10_D10.bin", gridA%layer_boxes, gridA%n_used)
      allocate( trackersGrid(K_GRID,K_GRID) )
      call PreprocessLayer( input_layer_A )
      call PreprocessLayer( input_layer_B )
      call system_clock(count_rate=clock_rate)

      bboxA = mbr_of_array( input_layer_A%layer_boxes, input_layer_A%n_used )
      !write(*,*) 'BBOX OF A = ', bboxA
      !write(*,*) '|B| = ', input_layer_B%n_used, ' ', input_layer_B%layerState
      do rows = 1, K_GRID
         do cols = 1, K_GRID
            !write(*,*) 'Processing ', rows, ' ', cols, ' Flat address ', (rows-1)*K_GRID+cols
            grids(rows,cols) = gridA%layer_boxes( (rows-1)*K_GRID+cols ) !> this does Layer = Box
            !write(*,*) '|G| = ', grids(rows,cols)%n_used, ' ', grids(rows,cols)%layerState, ' ', grids(rows,cols)%layer_boxes(1)
            call ClearLayer( AinGrid( rows, cols ) )
            call ClearLayer( BinGrid( rows, cols ) )
         end do
      end do
      write(*,'(A85)') '+----------------------------------------------------------------------------------+'
      write(*,'(A,A3,A,A3,A,A12,A,A12,A,A12,A,A12,A,A12,A,A,A)') &
           '|','RO','|','CO','|','A in Grid','|','B in Grid','|',' Trackers ', &
           '|', ' Comp B', '|', ' A AND COMP B', '|', ' REAL TIME', '|'
      write(*,'(A85)') '+----------------------------------------------------------------------------------+'
      !> Initiate OpenMP Parallel region and spawn tasks from a single thread

      !> Initiate OpenMP Parallel Loop over the independent tiles
      !> schedule(dynamic, 1) means threads grab 1 tile, finish it, and grab the next available.
      !$omp parallel do collapse(2) schedule(dynamic, 1) &
      !$omp& private(rows, cols) &
      !$omp& shared(gridA, input_layer_A, input_layer_B, grids, AinGrid, BinGrid, &
      !$omp&        templayerGrid, trackersGrid, outputGrid)
      do rows = 1, K_GRID
         do cols = 1, K_GRID
            call system_clock(count=start_tick(rows,cols))
            call cpu_time(start_time(rows,cols))
            !> TASK 1: Initialization and Filtering of Layer A
            !$komp task shared(gridA, grids, input_layer_A, AinGrid, outputGrid) &
            !$komp& depend(out: grids(rows,cols), AinGrid(rows,cols)) firstprivate(rows, cols)
            grids(rows,cols) = gridA%layer_boxes( (rows-1)*K_GRID+cols ) !> this does Layer = Box
            !write(*,*) '|G| = ', grids(rows,cols)%n_used, ' ', grids(rows,cols)%layerState, ' ', grids(rows,cols)%layer_boxes(1)
            call ClearLayer( AinGrid( rows, cols ) )
            call ClearLayer( outputGrid(rows,cols) )
            !> find all B inside this GRID
            !write(*,*) 'Now processing B'
            !write(*,*) '|G| = ', grids(rows,cols)%n_used, ' ', grids(rows,cols)%layerState, ' ', grids(rows,cols)%layer_boxes(1)
            call FilterLayer( input_layer_A, grids(rows,cols)%layer_boxes(1), AinGrid(rows, cols) )
            !$komp end task

            !if( AinGrid(rows,cols)%n_used == 0 ) then
            !   cycle
            !end if
            !> TASK 2: Filtering Layer B, Tracking, and Fracturing
            !$komp task shared(input_layer_B, grids, AinGrid, BinGrid, templayerGrid, trackersGrid) &
            !$komp& depend(in: grids(rows,cols), AinGrid(rows,cols)) &
            !$komp& depend(out: BinGrid(rows,cols), templayerGrid(rows,cols), trackersGrid(rows,cols)) firstprivate(rows, cols)

            if( AinGrid(rows,cols)%n_used > 0 ) then
               call ClearLayer( BinGrid( rows, cols ) )
               call FilterLayer( input_layer_B, grids(rows,cols)%layer_boxes(1), BinGrid(rows, cols) )
               !write(*,*) '|G| = ', grids(rows,cols)%n_used, ' ', grids(rows,cols)%layerState, ' ', grids(rows,cols)%layer_boxes(1)
               !> it is possible that AinGrid or BinGrid is empty, then we have to see what to do
               if( BinGrid(rows,cols)%n_used == 0 ) then
                  !> this is not a logical problem
                  templayerGrid(rows,cols) = grids(rows,cols)%layer_boxes(1)
               else
                  call generate_trackers( BinGrid(rows,cols)%layer_boxes, grids(rows,cols)%layer_boxes(1), &
                     trackersGrid(rows,cols)%trackers ) !> this does CW ordering of inner contours
                  call scanline_fracture(trackersGrid(rows,cols)%trackers, templayerGrid(rows,cols)%layer_boxes)
                  call LayerMark( templayerGrid(rows,cols), LAYER_STATE_HEAL )
                  templayerGrid(rows,cols)%n_used = size( templayerGrid(rows,cols)%layer_boxes)
                  if( templayerGrid(rows,cols)%n_used == 0 ) error stop "GENERATED TASK 2 FRAME tempLayer EMPTY"
               end if
            end if
            !$komp end task

            !> TASK 3: Logic AND, I/O Output, and Cleanup
            !$komp task shared(AinGrid, BinGrid, templayerGrid, outputGrid, trackersGrid) &
            !$komp& depend(in: AinGrid(rows,cols), BinGrid(rows,cols), templayerGrid(rows,cols), trackersGrid(rows,cols)) &
            !$komp& depend(out: outputGrid(rows,cols)) firstprivate(rows, cols)
            if( AinGrid(rows,cols)%n_used > 0 ) then
               if( templayerGrid(rows,cols)%n_used == 0 ) error stop "CONSUMED TASK 3 FRAME tempLayer EMPTY"
               !write(*,*) 'Now processing A'
               !write(*,*) '|G| = ', grids(rows,cols)%n_used, ' ', grids(rows,cols)%layerState, ' ', grids(rows,cols)%layer_boxes(1)
               outputGrid(rows,cols)%layerState = LAYER_STATE_EVERYTHING !> since this is just a collector
               !$omp critical (gpu_lock)
               call CalculateAND( AinGrid(rows,cols), templayerGrid(rows,cols), outputGrid(rows,cols))
               !$omp end critical (gpu_lock)
               call cpu_time(end_time(rows,cols))
               call system_clock(count=end_tick(rows,cols))
               elapsed_time(rows,cols) = real(end_tick(rows,cols) - start_tick(rows,cols), kind=real64) / &
                    real(clock_rate, kind=real64)
               !$omp critical (print_lock)
               write(*,'(A,I3,A,I3,A,I12,A,I12,A,I12,A,I12,A,I12,A,F10.3,A)') '|',rows,'|',cols,'|',AinGrid(rows,cols)%n_used,'|',&
                  BinGrid(rows,cols)%n_used,'|', size(trackersGrid(rows,cols)%trackers),'|',&
                  templayerGrid(rows,cols)%n_used,'|', outputGrid(rows,cols)%n_used,'|',elapsed_time(rows,cols), '|'

               if( allocated( BinGrid(rows,cols)%layer_boxes )) call ClearLayer( BinGrid( rows, cols ) )
               if( allocated( trackersGrid(rows,cols)%trackers)) deallocate( trackersGrid(rows,cols)%trackers )
               if( allocated( AinGrid(rows,cols)%layer_boxes )) call ClearLayer( AinGrid( rows, cols ) )
               if( allocated( templayerGrid(rows,cols)%layer_boxes )) call ClearLayer( templayerGrid(rows, cols) )
               !$omp end critical (print_lock)
            end if
            !$komp end task
            !write(*,*) 'Processing ', rows, ' ', cols, ' ', outputGrid(rows,cols)%n_used
         end do
      end do
      !$omp end parallel do
      write(*,'(A85)') '+-----------------------------------------------------------------------------------+'
      total_count = 0
      do rows = 1, K_GRID
         do cols = 1, K_GRID
            total_count = total_count + outputGrid(rows,cols)%n_used
         end do
      end do
      write(*,*) 'TOTAL COUNT = ', total_count

      if( allocated( output_layer%layer_boxes )) deallocate( output_layer%layer_boxes )
      allocate( output_layer%layer_boxes( total_count ) )
      total_count = 0
      do rows = 1, K_GRID
         do cols = 1, K_GRID
            do i = 1, outputGrid(rows,cols)%n_used
               output_layer%layer_boxes( total_count + i ) =  outputGrid(rows,cols)%layer_boxes(i)
            end do
            total_count = total_count + outputGrid(rows,cols)%n_used
         end do
      end do
      output_layer%n_used = total_count
      call LayerMark( output_layer, LAYER_STATE_HEAL )    !> correct by construction in each GRID
      call PreprocessLayer( output_layer )
      if( debug_verbosity > 2 ) write(*,*) '|FRAME| = ', output_layer%n_used
   end subroutine CalculateFrameNOTTask

   module subroutine CalculateBoostOperation( input_layer_A, input_layer_B, output_layer, control_parameter, control_value )
     type(Layer), intent(inout) :: input_layer_A, input_layer_B
     type(Layer), intent(inout)   :: output_layer
     integer(kind=int64), intent(in) :: control_parameter, control_value
     type(Box), allocatable :: empty_boxes(:), sized_boxes(:), result_boxes(:)
     integer(kind=int64) :: i, nA, nB
#if !(defined(__APPLE__) && defined(__INTEL_COMPILER))
     !> Fast path: NOT uses direct parallel R-Tree subtraction (same geometric semantics as @).
     !> Not taken with ifort on macOS, where CalculateNOT falls back to the
     !> scanline formulation (see design_boolean_impl.f90) and Boost fractures less.
     if( control_parameter == K_BOOST_CONTROL_NOT ) then
        call CalculateNOT( input_layer_A, input_layer_B, output_layer )
        return
     end if
     !> Experimental (MAGPARSER_XOR_VIA_NOT=1): A ^ B = (A - B) u (B - A).  The two parts have
     !> disjoint interiors and each is non-overlapping, so concatenation is a healed layer; both
     !> NOTs take the GPU path (ComputeNOTGPU) instead of the serial Boost sweep.  The box
     !> decomposition differs from Boost's (same region/area), so digests differ from '^'.
     !> Experimental (MAGPARSER_OR_VIA_NOT=1): A + B = A u (B - A); A (healed by PreprocessLayer
     !> inside CalculateNOT) and B - A have disjoint interiors, so concatenation is healed.
     if( control_parameter == K_BOOST_CONTROL_OR .and. &
         or_via_not_enabled( input_layer_A%n_used, input_layer_B%n_used ) ) then
        block
          type(Layer) :: bma
          integer(kind=int64) :: na2, nb2
          real(kind=real64) :: tp
          tp = PhaseBegin('or.via_not')
          call CalculateNOT( input_layer_B, input_layer_A, bma, preprocess_out=.false. )
          na2 = input_layer_A%n_used
          nb2 = bma%n_used
          !> build in a temporary first: the LHS may be the same layer as A
          allocate( result_boxes( na2 + nb2 ) )
          if( na2 > 0 ) result_boxes(1:na2) = input_layer_A%layer_boxes(1:na2)
          if( nb2 > 0 ) result_boxes(na2+1:na2+nb2) = bma%layer_boxes(1:nb2)
          call ClearLayer( bma )
          call ClearLayer( output_layer )
          call move_alloc( from=result_boxes, to=output_layer%layer_boxes )
          output_layer%n_used = na2 + nb2
          output_layer%n_alloc = na2 + nb2
          output_layer%layerState = LAYER_STATE_HEAL
          call PhaseEnd('or.via_not', tp, na2 + nb2)
        end block
        return
     end if
     if( control_parameter == K_BOOST_CONTROL_XOR .and. &
         xor_via_not_enabled( input_layer_A%n_used, input_layer_B%n_used ) ) then
        block
          type(Layer) :: amb, bma
          integer(kind=int64) :: na2, nb2
          real(kind=real64) :: tp
          tp = PhaseBegin('xor.via_not')
          call CalculateNOT( input_layer_A, input_layer_B, amb, preprocess_out=.false. )
          call CalculateNOT( input_layer_B, input_layer_A, bma, preprocess_out=.false. )
          na2 = amb%n_used
          nb2 = bma%n_used
          call ClearLayer( output_layer )
          allocate( output_layer%layer_boxes( na2 + nb2 ) )
          if( na2 > 0 ) output_layer%layer_boxes(1:na2) = amb%layer_boxes(1:na2)
          if( nb2 > 0 ) output_layer%layer_boxes(na2+1:na2+nb2) = bma%layer_boxes(1:nb2)
          call ClearLayer( amb )
          call ClearLayer( bma )
          output_layer%n_used = na2 + nb2
          output_layer%n_alloc = na2 + nb2
          output_layer%layerState = LAYER_STATE_HEAL
          call PhaseEnd('xor.via_not', tp, na2 + nb2)
        end block
        return
     end if
#endif
     allocate( empty_boxes(0) )
     nA = input_layer_A%n_used
     nB = input_layer_B%n_used
     !> this function does the allocation; always slice to 1:n_used so uninitialized tail slots are never read
      if( control_parameter == K_BOOST_CONTROL_SIZE ) then
         if (nA == 0) then
            allocate(result_boxes(0))
         else if (nA >= 500000_int64 .and. control_value > 0) then
            !> Large positive SIZE: parallel/GPU GROW instead of single-threaded Boost merge
            block
              integer(kind=K_COORDINATE_KIND) :: d4(4)
              d4 = int(control_value, kind=K_COORDINATE_KIND)
              call CalculateGROWLayer( input_layer_A, output_layer, d4 )
            end block
            return
         else if (nA >= 500000_int64 .and. control_value < 0) then
            !> Large negative SIZE: parallel/GPU tiled SHRINK instead of single-threaded Boost
            call CalculateSHRINKLayer( input_layer_A, int(-control_value, kind=K_COORDINATE_KIND), output_layer )
            return
         else if (control_value > 0) then
            allocate(sized_boxes(nA))
            !$omp parallel do if(nA >= 4096) private(i)
            do i = 1, nA
               sized_boxes(i)%x1 = input_layer_A%layer_boxes(i)%x1 - int(control_value, kind=K_COORDINATE_KIND)
               sized_boxes(i)%y1 = input_layer_A%layer_boxes(i)%y1 - int(control_value, kind=K_COORDINATE_KIND)
               sized_boxes(i)%x2 = input_layer_A%layer_boxes(i)%x2 + int(control_value, kind=K_COORDINATE_KIND)
               sized_boxes(i)%y2 = input_layer_A%layer_boxes(i)%y2 + int(control_value, kind=K_COORDINATE_KIND)
            end do
            call MergeBoxesUsingBoostPolygon(sized_boxes, result_boxes)
            if (allocated(sized_boxes)) deallocate(sized_boxes)
         else
            call OperateBoxesUsingBoostPolygon( input_layer_A%layer_boxes(1:nA), empty_boxes, result_boxes,&
               K_BOOST_CONTROL_SIZE, control_value )
         end if
      else if( control_parameter == K_BOOST_CONTROL_MERGE ) then
         if (nA == 0) then
            allocate(result_boxes(0))
         else
            call OperateBoxesUsingBoostPolygon( input_layer_A%layer_boxes(1:nA), empty_boxes, result_boxes,&
               K_BOOST_CONTROL_MERGE, control_value )
         end if
      else
         if (nA > 0 .and. nB > 0) then
            call OperateBoxesUsingBoostPolygon( input_layer_A%layer_boxes(1:nA), input_layer_B%layer_boxes(1:nB), result_boxes,&
               control_parameter, control_value )
         else if (nA > 0) then
            call OperateBoxesUsingBoostPolygon( input_layer_A%layer_boxes(1:nA), empty_boxes, result_boxes,&
               control_parameter, control_value )
         else if (nB > 0) then
            call OperateBoxesUsingBoostPolygon( empty_boxes, input_layer_B%layer_boxes(1:nB), result_boxes,&
               control_parameter, control_value )
         else
            allocate(result_boxes(0))
         end if
      end if
      call move_alloc( from=result_boxes, to=output_layer%layer_boxes )
      if( allocated( output_layer%tree%tree_nodes ) ) deallocate( output_layer%tree%tree_nodes )
      if( allocated( output_layer%pnumtable%arr ) ) deallocate( output_layer%pnumtable%arr )
      output_layer%layerState = LAYER_STATE_HEAL
      output_layer%n_used = size( output_layer%layer_boxes, kind=int64 )
      output_layer%n_alloc = output_layer%n_used
   end subroutine CalculateBoostOperation

   logical function env_flag_set( name )
     character(len=*), intent(in) :: name
     character(len=8) :: ev
     integer :: evlen, evstat
     call get_environment_variable( name, ev, evlen, evstat )
     env_flag_set = ( evstat == 0 .and. evlen > 0 .and. ev(1:1) /= '0' )
   end function env_flag_set

   logical function or_via_not_enabled( nA, nB )
     integer(kind=int64), intent(in) :: nA, nB
     character(len=8) :: ev
     integer :: evlen, evstat
     call get_environment_variable( 'MAGPARSER_OR_VIA_NOT', ev, evlen, evstat )
     if( evstat == 0 .and. evlen > 0 ) then
        or_via_not_enabled = ( ev(1:1) /= '0' )
     else
        or_via_not_enabled = ( (nA + nB) >= 500000_int64 )
     end if
   end function or_via_not_enabled

   logical function xor_via_not_enabled( nA, nB )
     integer(kind=int64), intent(in) :: nA, nB
     character(len=8) :: ev
     integer :: evlen, evstat
     call get_environment_variable( 'MAGPARSER_XOR_VIA_NOT', ev, evlen, evstat )
     if( evstat == 0 .and. evlen > 0 ) then
        xor_via_not_enabled = ( ev(1:1) /= '0' )
     else
        !> Default to parallel/GPU NOT-based XOR on large layers (>=500k boxes);
        !> small layers keep Boost.Polygon sweep for exact legacy box decomposition.
        xor_via_not_enabled = ( (nA + nB) >= 500000_int64 )
     end if
   end function xor_via_not_enabled

   module subroutine MergeBoxes( input_N, boxes, output_N )
      integer(kind=int64), intent(in) :: input_N
      type(Box), allocatable, intent(inout) :: boxes(:)
      integer(kind=int64), intent(out) :: output_N
      type(Box), allocatable :: tempLayer(:)
      call MergeBoxesUsingBoostPolygon( boxes(1:input_N), tempLayer )
      output_N = size( tempLayer )
      call move_alloc( from=tempLayer, to=boxes )
   end subroutine MergeBoxes

   subroutine CalculateExplicitXOR( input_layer_A, input_layer_B, output_layer )
      type(Layer), intent(inout) :: input_layer_A, input_layer_B
      type(Layer), intent(inout) :: output_layer
      type(Layer)                :: AnotB, BnotA
      call PreprocessLayer( input_layer_A )
      call PreprocessLayer( input_layer_B )

      AnotB%layerState = LAYER_STATE_EVERYTHING
      BnotA%layerState = LAYER_STATE_EVERYTHING
      call CalculateFrameNOT( input_layer_A, input_layer_B, AnotB )
      call CalculateFrameNOT( input_layer_B, input_layer_A, BnotA )
      call CalculateOR( AnotB, BnotA, output_layer )
   end subroutine CalculateExplicitXOR

   module subroutine CalculateFrameFunction2( input_layer_A, input_layer_B, output_layer, &
        kernel, control_opcode, control_parameter )
      type(Layer), intent(inout) :: input_layer_A, input_layer_B
      type(Layer), intent(inout)   :: output_layer
      procedure(LayerKernel)     :: kernel
      integer(kind=int64), intent(in) :: control_opcode, control_parameter
      real(kind=real64)           :: t_start
      integer(kind=int64) :: total_count, i, number_tree_nodes
      integer(kind=int64), parameter :: K_INIT_BOX_COUNT = 4096
      integer :: K_GRID
      integer :: rows, cols
      type(Layer) :: gridA
      type(Layer), allocatable :: grids(:,:)
      type(Layer), allocatable, target :: outputGrid(:,:)
      type(Layer), allocatable, target :: AinGrid(:,:)
      type(Layer), allocatable, target :: BinGrid(:,:)       !> I dont know if it makes sense to create so many temp layers
      type(Box)   :: bboxA
      integer(kind=int64), allocatable :: start_tick(:,:), end_tick(:,:)
      integer(kind=int64) :: clock_rate
      real(kind=real64), allocatable :: start_time(:,:), end_time(:,:), elapsed_time(:,:)
      integer(kind=int64), allocatable :: grid_layer_counts(:,:,:)
      integer,parameter :: A_IN_GRID=1, B_IN_GRID=2, TRACKER_GRID=3, TEMP_LAYER_GRID=4, OUTPUT_LAYER_GRID=5
      type(CGArgument) :: local_arg
      !> see CalculateFrameFunction1: ifx needs a (firstprivate) procedure pointer in the workers
      procedure(LayerKernel), pointer :: kernel_ptr
      integer :: cell
      real(kind=real64) :: tp
      if (profiling_enabled) t_start = get_cpu_time()
      number_tree_nodes = CalculateTotalNodes( max( input_layer_A%n_used, input_layer_B%n_used ), K_LEAF_CAPACITY )
      !> max(1,..): an empty input gives 0 nodes -> K_GRID 0 -> CreateGrid error stop
      K_GRID = max( 1, int( sqrt( sqrt( real( number_tree_nodes, kind=real64) ) ) ) )
      !write(*,*) '|TREE NODES| = ', number_tree_nodes, '  for ',  max( input_layer_A%n_used, input_layer_B%n_used ), ' -> ', K_GRID

      allocate( grids(K_GRID, K_GRID) )
      allocate( outputGrid( K_GRID, K_GRID) )
      allocate( AinGrid(K_GRID, K_GRID) )
      allocate( BinGrid(K_GRID, K_GRID) )
      allocate( start_time(K_GRID,K_GRID) )
      allocate( end_time(K_GRID,K_GRID) )
      allocate( elapsed_time(K_GRID,K_GRID) )
      allocate( start_tick(K_GRID,K_GRID) )
      allocate( end_tick(K_GRID,K_GRID) )
      allocate( grid_layer_counts(K_GRID, K_GRID, OUTPUT_LAYER_GRID) )
      if( NeedsHealing( input_layer_A ) ) call MergeHealLayer( input_layer_A )
      call PreprocessLayer( input_layer_A )
      call CreateGrid( input_layer_A, gridA, K_GRID, K_GRID,0) !> create overlapping GRID

      if( NeedsHealing( input_layer_B ) ) call MergeHealLayer( input_layer_B )
      call PreprocessLayer( input_layer_B )
      call system_clock(count_rate=clock_rate)

      if( debug_verbosity > 1 ) then
         bboxA = mbr_of_array( input_layer_A%layer_boxes, input_layer_A%n_used )
         write(*,*) 'BBOX OF A = ', bboxA
         write(*,*) '|A| = ', input_layer_A%n_used, ' ', input_layer_A%layerState
         write(*,*) '|B| = ', input_layer_B%n_used, ' ', input_layer_B%layerState
         write(*,'(A85)') '+----------------------------------------------------------------------------------+'
         write(*,'(A,A3,A,A3,A,A12,A,A12,A,A12,A,A,A)') &
              '|','RO','|','CO','|','A in Grid','|','B in Grid','|',' Trackers ', &
              '|', ' Comp B', '|', ' A AND COMP B', '|', ' REAL TIME', '|'
         write(*,'(A85)') '+----------------------------------------------------------------------------------+'
      end if
      !> Grid cells run in parallel, one cell per thread at a time (schedule(dynamic,1)): every
      !> cell's AinGrid/BinGrid is cleared before the thread takes the next one, so at most
      !> nthreads cells' intermediates are alive (the earlier task version also kept every
      !> BinGrid, which OOM'd MW4x4_FLAT, commit 7960d43). Each cell's result depends only on
      !> its own inputs and the cells are concatenated in (rows, cols) order below, so the
      !> output is the same as the serial loop's.
      kernel_ptr => kernel
      tp = PhaseBegin('frame2.cells')
      !$omp parallel do default(shared) schedule(dynamic,1) firstprivate(kernel_ptr) &
      !$omp private(cell, rows, cols, local_arg)
      do cell = 1, K_GRID*K_GRID
            rows = (cell-1)/K_GRID + 1
            cols = mod(cell-1, K_GRID) + 1
            call system_clock(count=start_tick(rows,cols))
            call cpu_time(start_time(rows,cols))
            grids(rows,cols) = gridA%layer_boxes( (rows-1)*K_GRID+cols ) !> this does Layer = Box
            !> it is possible that AinGrid or BinGrid is empty, then we have to see what to do
            !> thats why we generate AinGrid asap
            call ClearLayer( AinGrid( rows, cols ) )
            AinGrid(rows,cols)%layerState = LAYER_STATE_EVERYTHING !> we dont any processing
            call FilterLayer( input_layer_A, grids(rows,cols)%layer_boxes(1), AinGrid(rows, cols) )
            grid_layer_counts(rows,cols,A_IN_GRID) = AinGrid(rows,cols)%n_used
            call ClearLayer( BinGrid( rows, cols ) )
            call FilterLayer( input_layer_B, grids(rows,cols)%layer_boxes(1), BinGrid(rows, cols) )
            grid_layer_counts(rows,cols,B_IN_GRID) = BinGrid(rows,cols)%n_used
            !write(*,*) '|G| = ', grids(rows,cols)%n_used, ' ', grids(rows,cols)%layerState, ' ', grids(rows,cols)%layer_boxes(1)
            call ClearLayer( outputGrid(rows,cols) )
            outputGrid(rows,cols)%layerState = LAYER_STATE_EVERYTHING
            local_arg%A => AinGrid(rows,cols)
            local_arg%B => BinGrid(rows,cols)
            local_arg%C => outputGrid(rows,cols)
            local_arg%control_opcode = control_opcode
            local_arg%control_parameter = control_parameter
            call kernel_ptr( local_arg )
            grid_layer_counts(rows,cols,OUTPUT_LAYER_GRID) = outputGrid(rows,cols)%n_used
            call cpu_time(end_time(rows,cols))
            call system_clock(count=end_tick(rows,cols))
            elapsed_time(rows,cols) = real(end_tick(rows,cols) - start_tick(rows,cols), kind=real64) / real(clock_rate, kind=real64)
            if( debug_verbosity > 1 ) then
               !$omp critical(print_lock)
               write(*,'(A,I3,A,I3,A,I12,A,I12,A,I12,A,F10.3,A)') '|',rows,'|',cols,'|',&
                  grid_layer_counts(rows,cols,A_IN_GRID),'|',&
                  grid_layer_counts(rows,cols,B_IN_GRID),'|',&
                  grid_layer_counts(rows,cols,OUTPUT_LAYER_GRID),&
                  '|',elapsed_time(rows,cols), '|'
               !$omp end critical(print_lock)
            end if
            if( allocated( AinGrid(rows,cols)%layer_boxes )) call ClearLayer( AinGrid( rows, cols ) )
            if( allocated( BinGrid(rows,cols)%layer_boxes )) call ClearLayer( BinGrid( rows, cols ) )
      end do
      !$omp end parallel do
      call PhaseEnd('frame2.cells', tp, int( K_GRID, int64 )**2 )
      if( debug_verbosity > 1 ) then
         write(*,'(A85)') '+-----------------------------------------------------------------------------------+'
      end if
      total_count = 0
      do rows = 1, K_GRID
         do cols = 1, K_GRID
            total_count = total_count + outputGrid(rows,cols)%n_used
         end do
      end do
      !write(*,*) 'TOTAL COUNT = ', total_count

      deallocate( grids )
      deallocate( AinGrid )
      deallocate( BinGrid )
      deallocate( start_time )
      deallocate( end_time )
      deallocate( elapsed_time )
      deallocate( start_tick )
      deallocate( end_tick )

      if( allocated( output_layer%layer_boxes )) deallocate( output_layer%layer_boxes )
      allocate( output_layer%layer_boxes( total_count ) )
      total_count = 0
      do rows = 1, K_GRID
         do cols = 1, K_GRID
            do i = 1, outputGrid(rows,cols)%n_used
               output_layer%layer_boxes( total_count + i ) =  outputGrid(rows,cols)%layer_boxes(i)
            end do
            total_count = total_count + outputGrid(rows,cols)%n_used
            call ClearLayer( outputGrid(rows,cols) )
         end do
      end do
      deallocate( outputGrid )
      output_layer%n_used = total_count
      !output_layer%layerState = ior( output_layer%layerState, LAYER_STATE_HEAL )    !> correct by construction in each GRID
      !> to merge something we have to construct its RTree
      tp = PhaseBegin('frame2.merge')
      call BuildTree( output_layer )
      call MergeHealLayer( output_layer )
      call PreprocessLayer( output_layer )
      call PhaseEnd('frame2.merge', tp, output_layer%n_used)
      if( debug_verbosity > 2 ) write(*,*) '|FRAME| = ', output_layer%n_used
      if (profiling_enabled) call RecordTime("CalculateFrameFunction2", get_cpu_time() - t_start)
   end subroutine CalculateFrameFunction2

   !> Frame kernels: C = boost_op(A [, B]) on one tile
   subroutine BoostKernelUnary(arg)
      type(CGArgument), intent(inout) :: arg
      type(Layer)                     :: empty_layer
      call CalculateBoostOperation( arg%A, empty_layer, arg%C, arg%control_opcode, arg%control_parameter )
   end subroutine BoostKernelUnary

   subroutine BoostKernelBinary(arg)
      type(CGArgument), intent(inout) :: arg
      call CalculateBoostOperation( arg%A, arg%B, arg%C, arg%control_opcode, arg%control_parameter )
   end subroutine BoostKernelBinary

   module subroutine CalculateFrameNOT( input_layer_A, input_layer_B, output_layer )
     type(Layer), intent(inout) :: input_layer_A, input_layer_B
     type(Layer), intent(inout) :: output_layer
#if defined(__APPLE__) && defined(__INTEL_COMPILER)
     !> The frame grid is built over A's MBR: handle empty operands up front.
     if( input_layer_A%n_used == 0 ) then
        call ClearLayer( output_layer )
        return
     else if( input_layer_B%n_used == 0 ) then
        call CopyLayer( output_layer, input_layer_A )
        return
     end if
     !> CalculateNOT falls back to the scanline formulation on this platform
     !> (see design_boolean_impl.f90), which fractures far more; keep Boost here.
     call CalculateFrameFunction2( input_layer_A, input_layer_B, output_layer, BoostKernelBinary, K_BOOST_CONTROL_NOT, 0_int64 )
     if( allocated( output_layer%tree%tree_nodes ) ) deallocate( output_layer%tree%tree_nodes )
     output_layer%layerState = LAYER_STATE_HEAL
     call PreprocessLayer( output_layer )
#else
     !> Fast path: direct parallel R-Tree subtraction (same geometric semantics as @/!).
     call CalculateNOT( input_layer_A, input_layer_B, output_layer )
#endif
   end subroutine CalculateFrameNOT

   module subroutine CalculateXOR( input_layer_A, input_layer_B, output_layer )
      type(Layer), intent(inout) :: input_layer_A, input_layer_B
      type(Layer), intent(inout) :: output_layer

      !> The frame grid is built over A's MBR, so an empty operand must not reach it.
      if( input_layer_A%n_used == 0 .and. input_layer_B%n_used == 0 ) then
         call ClearLayer( output_layer )
         return
      else if( input_layer_A%n_used == 0 ) then
         call CopyLayer( output_layer, input_layer_B )
         return
      else if( input_layer_B%n_used == 0 ) then
         call CopyLayer( output_layer, input_layer_A )
         return
      end if
      call CalculateFrameFunction2( input_layer_A, input_layer_B, output_layer, BoostKernelBinary, K_BOOST_CONTROL_XOR, 0_int64 )
      output_layer%layerState = LAYER_STATE_HEAL
      call PreprocessLayer( output_layer )
   end subroutine CalculateXOR

   module subroutine CalculateFrameAND( input_layer_A, input_layer_B, output_layer )
      type(Layer), intent(inout) :: input_layer_A, input_layer_B
      type(Layer), intent(inout) :: output_layer

      !> Empty operand: result is empty (and the frame grid over A's MBR would error stop).
      if( input_layer_A%n_used == 0 .or. input_layer_B%n_used == 0 ) then
         call ClearLayer( output_layer )
         return
      end if
      call CalculateFrameFunction2( input_layer_A, input_layer_B, output_layer, BoostKernelBinary, K_BOOST_CONTROL_AND, 0_int64 )
      output_layer%layerState = LAYER_STATE_HEAL
      call PreprocessLayer( output_layer )
    end subroutine CalculateFrameAND
   
   !> Single layer FRAME function wrapper
   module subroutine CalculateFrameFunction1( input_layer_A, output_layer, kernel, control_opcode, control_parameter )
      type(Layer), intent(inout) :: input_layer_A
      type(Layer), intent(inout)   :: output_layer
      procedure(LayerKernel)     :: kernel
      !> ifx does not carry a dummy procedure into an OpenMP task correctly (the task saw a
      !> garbage address and GROW/MERGE crashed); hand the task a firstprivate procedure pointer.
      procedure(LayerKernel), pointer :: kernel_ptr
      integer(kind=int64), intent(in) :: control_opcode, control_parameter
      integer(kind=int64) :: total_count, i, number_tree_nodes
      integer(kind=int64), parameter :: K_INIT_BOX_COUNT = 4096
      integer :: K_GRID
      integer :: rows, cols
      type(Layer) :: gridA
      type(Layer), allocatable :: grids(:,:)
      type(Layer), allocatable, target :: outputGrid(:,:)
      type(Layer), allocatable, target :: AinGrid(:,:)
      !type(Layer), allocatable :: BinGrid(:,:)       !> I dont know if it makes sense to create so many temp layers
      type(Box)   :: bboxA
      integer(kind=int64), allocatable :: start_tick(:,:), end_tick(:,:)
      integer(kind=int64) :: clock_rate
      real(kind=real64), allocatable :: start_time(:,:), end_time(:,:), elapsed_time(:,:)
      integer(kind=int64), allocatable :: grid_layer_counts(:,:,:)
      integer,parameter :: A_IN_GRID=1, B_IN_GRID=2, TRACKER_GRID=3, TEMP_LAYER_GRID=4, OUTPUT_LAYER_GRID=5
      type(CGArgument) :: local_arg
      if( input_layer_A%n_used == 0 ) then
         call ClearLayer( output_layer )
         return
      end if
      number_tree_nodes = CalculateTotalNodes( input_layer_A%n_used, K_LEAF_CAPACITY )
      !> max(1,..): an empty input gives 0 nodes -> K_GRID 0 -> CreateGrid error stop
      K_GRID = max( 1, int( sqrt( sqrt( real( number_tree_nodes, kind=real64) ) ) ) )
      !write(*,*) '|TREE NODES| = ', number_tree_nodes, '  for ',  max( input_layer_A%n_used, input_layer_B%n_used ), ' -> ', K_GRID

      allocate( grids(K_GRID, K_GRID) )
      allocate( outputGrid( K_GRID, K_GRID) )
      allocate( AinGrid(K_GRID, K_GRID) )
      allocate( start_time(K_GRID,K_GRID) )
      allocate( end_time(K_GRID,K_GRID) )
      allocate( elapsed_time(K_GRID,K_GRID) )
      allocate( start_tick(K_GRID,K_GRID) )
      allocate( end_tick(K_GRID,K_GRID) )
      allocate( grid_layer_counts(K_GRID, K_GRID, OUTPUT_LAYER_GRID) )
      call CreateGrid( input_layer_A, gridA, K_GRID, K_GRID,0) !> create overlapping GRID

      call system_clock(count_rate=clock_rate)

      bboxA = mbr_of_array( input_layer_A%layer_boxes, input_layer_A%n_used )
      if( debug_verbosity > 1 ) then
         write(*,*) 'BBOX OF A = ', bboxA
         write(*,*) '|A| = ', input_layer_A%n_used, ' ', input_layer_A%layerState
         write(*,'(A85)') '+----------------------------------------------------------------------------------+'
         write(*,'(A,A3,A,A3,A,A12,A,A12,A,A,A)') '|','RO','|','CO','|','A in Grid','|', ' A AND COMP B', '|', ' REAL TIME', '|'
         write(*,'(A85)') '+----------------------------------------------------------------------------------+'
      end if
      kernel_ptr => kernel
      !$omp parallel default(shared)
      !$omp single
      do rows = 1, K_GRID
         do cols = 1, K_GRID
            !$omp task default(shared) firstprivate(rows, cols, kernel_ptr) private(local_arg)
            call system_clock(count=start_tick(rows,cols))
            call cpu_time(start_time(rows,cols))
            grids(rows,cols) = gridA%layer_boxes( (rows-1)*K_GRID+cols ) !> this does Layer = Box
            !> it is possible that AinGrid or BinGrid is empty, then we have to see what to do
            !> thats why we generate AinGrid asap
            call ClearLayer( AinGrid( rows, cols ) )
            call FilterLayer( input_layer_A, grids(rows,cols)%layer_boxes(1), AinGrid(rows, cols) )
            if( AinGrid(rows,cols)%n_used > 0 ) then
               call PreprocessLayer( AinGrid(rows,cols) )
               grid_layer_counts(rows,cols,A_IN_GRID) = AinGrid(rows,cols)%n_used
               grid_layer_counts(rows,cols,B_IN_GRID) = 0
               !write(*,*) '|G| = ', grids(rows,cols)%n_used, ' ', grids(rows,cols)%layerState, ' ', grids(rows,cols)%layer_boxes(1)
               call ClearLayer( outputGrid(rows,cols) )
               local_arg%A => AinGrid(rows,cols)
               local_arg%C => outputGrid(rows,cols)
               local_arg%control_opcode = control_opcode
               local_arg%control_parameter = control_parameter
               call kernel_ptr( local_arg )
               grid_layer_counts(rows,cols,OUTPUT_LAYER_GRID) = outputGrid(rows,cols)%n_used
               call cpu_time(end_time(rows,cols))
               call system_clock(count=end_tick(rows,cols))
               elapsed_time(rows,cols) = real(end_tick(rows,cols) - start_tick(rows,cols), kind=real64) / &
                    real(clock_rate, kind=real64)
               if( debug_verbosity > 1 ) then
                  !$omp critical(print_lock)
                  write(*,'(A,I3,A,I3,A,I12,A,I12,A,F10.3,A)') '|',rows,'|',cols,'|',&
                     grid_layer_counts(rows,cols,A_IN_GRID),'|',&
                     grid_layer_counts(rows,cols,OUTPUT_LAYER_GRID),&
                     '|',elapsed_time(rows,cols), '|'
                  !$omp end critical(print_lock)
               end if
               if( allocated( AinGrid(rows,cols)%layer_boxes )) call ClearLayer( AinGrid( rows, cols ) )
            end if
            !$omp end task
         end do
      end do
      !$omp end single
      !$omp end parallel
      if( debug_verbosity > 1 ) then
         write(*,'(A85)') '+-----------------------------------------------------------------------------------+'
      end if
      total_count = 0
      do rows = 1, K_GRID
         do cols = 1, K_GRID
            total_count = total_count + outputGrid(rows,cols)%n_used
         end do
      end do
      !write(*,*) 'TOTAL COUNT = ', total_count

      deallocate( grids )
      deallocate( AinGrid )
      !> Every frame has been filtered from the input: release it before the frame outputs are
      !> concatenated (the only caller, MergeHealLayer, replaces the input by the output), so
      !> the heal peak is frame outputs + output instead of input + frame outputs + output.
      call LayerDeviceRelease( input_layer_A )
      if( allocated( input_layer_A%layer_boxes ) ) deallocate( input_layer_A%layer_boxes )
      if( allocated( input_layer_A%tree%tree_nodes ) ) deallocate( input_layer_A%tree%tree_nodes )
      if( allocated( input_layer_A%pnumtable%arr ) ) deallocate( input_layer_A%pnumtable%arr )
      input_layer_A%n_used = 0; input_layer_A%n_alloc = 0; input_layer_A%tree%root_index = 0
      call ClearLayer( gridA )
      deallocate( start_time )
      deallocate( end_time )
      deallocate( elapsed_time )
      deallocate( start_tick )
      deallocate( end_tick )

      if( allocated( output_layer%layer_boxes )) deallocate( output_layer%layer_boxes )
      allocate( output_layer%layer_boxes( total_count ) )
      total_count = 0
      do rows = 1, K_GRID
         do cols = 1, K_GRID
            do i = 1, outputGrid(rows,cols)%n_used
               output_layer%layer_boxes( total_count + i ) =  outputGrid(rows,cols)%layer_boxes(i)
            end do
            total_count = total_count + outputGrid(rows,cols)%n_used
         end do
      end do
      deallocate( outputGrid )
      output_layer%n_used = total_count
      call LayerMark( output_layer, LAYER_STATE_HEAL )    !> correct by construction in each GRID
      call PreprocessLayer( output_layer )
      if( debug_verbosity > 2 ) write(*,*) '|FRAME| = ', output_layer%n_used
   end subroutine CalculateFrameFunction1

   module subroutine MergeHealLayer( input_layer )
      type(Layer), intent( inout ), target :: input_layer
      type(Layer)                  :: tempLayer
      integer(kind=int64)          :: output_box_count
      call LayerDeviceRelease( input_layer )   !> boxes are healed in place / replaced below
      !if( CertifyHealing( input_layer ) ) return
      !write(*,*) 'INFO: Even GPU says, merge is needed.'
      if( input_layer%n_used < K_FRAME_THRESHOLD ) then
         call heal_boxes( input_layer%n_used, input_layer%layer_boxes, output_box_count )
         input_layer%n_used = output_box_count
         input_layer%n_alloc = output_box_count
         if( allocated( input_layer%tree%tree_nodes ) ) deallocate( input_layer%tree%tree_nodes )
         input_layer%layerState = LAYER_STATE_HEAL
         return
      end if
      call CalculateFrameFunction1( input_layer, tempLayer, BoostKernelUnary, K_BOOST_CONTROL_MERGE, 0_int64 )
      call swap_layer( input_layer, tempLayer, .false. ) !> do NOT swap filenames
      !> any time you move down from RTree state you have to delete the tree
      if( allocated( input_layer%tree%tree_nodes ) ) deallocate( input_layer%tree%tree_nodes )
      input_layer%layerState = LAYER_STATE_HEAL
   end subroutine MergeHealLayer
end submodule DesignImplModule
