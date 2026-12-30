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
   use BoxTransformModule, only: grow_box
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

  !> Aliasing guard: `X = X op Y` (the output is one of the inputs). The body frees or
  !> replaces the output while it still reads the inputs, so it computes into a scratch
  !> layer that is then swapped into the output.
  module subroutine CalculateGROWLayer(input_layer, output_layer, ivar)
    type(Layer), intent(in) :: input_layer
    type(Layer), intent(inout) :: output_layer
    integer(kind=K_COORDINATE_KIND), intent(in) :: ivar(4)
    type(Layer) :: scratch
    if( LayersAliased( output_layer, input_layer ) ) then
       call grow_body(input_layer, scratch, ivar)
       call swap_layer( output_layer, scratch, .false. )
       call ClearLayer( scratch )
    else
       call grow_body(input_layer, output_layer, ivar)
    end if
  end subroutine CalculateGROWLayer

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
      if(.not. is_valid(input_box) ) error stop "ERROR: input box not valid"
      call ClearLayer( output_layer )
      allocate( output_layer%layer_boxes(1) )
      output_layer%layer_boxes(1) = input_box
      output_layer%n_used = 1
      output_layer%n_alloc = 1
      !> as a rule we dont want these layers to be written to disk
      output_layer%layerState = ior( LAYER_STATE_SORT, LAYER_STATE_HEAL)
      call PreprocessLayer( output_layer )
   end subroutine AssignFromBox

   !=================================================================
   !  FilterLayer uses RTree to quickly O(log N + k) select
   !  candidates from input_layer which are interacting with input_box
   !=================================================================

   module subroutine FilterLayer( input_layer, input_box, output_layer, boxes_only )
      type(Layer), intent(in)    :: input_layer
      type(Layer), intent(inout) :: output_layer
      type(Box),   intent(in)    :: input_box
      logical, intent(in), optional :: boxes_only      !> no order, tree or polygon numbers needed
      type(Layer) :: scratch
      if( LayersAliased( output_layer, input_layer ) ) then
         call filter_layer_body( input_layer, input_box, scratch, boxes_only )
         call swap_layer( output_layer, scratch, .false. )
         call ClearLayer( scratch )
      else
         call filter_layer_body( input_layer, input_box, output_layer, boxes_only )
      end if
   end subroutine FilterLayer

   subroutine filter_layer_body( input_layer, input_box, output_layer, boxes_only )
      type(Layer), intent(in)    :: input_layer
      type(Layer), intent(inout) :: output_layer
      type(Box),   intent(in)    :: input_box
      logical, intent(in), optional :: boxes_only      !> no order, tree or polygon numbers needed
      type(Box)                  :: tempBox, boxK
      integer(kind=int64), parameter :: K_INIT_BOX_COUNT = 1024
      integer(kind=int64) :: dfs_stack(K_RTREE_DFS_STACK)
      integer(kind=int64) :: sp, lo, c_end, root_idx, num_boxes, k
      logical :: got, ovf
      num_boxes = input_layer%n_used
      call ClearLayer( output_layer )
      if( num_boxes == 0 ) return
      if( NeedsRTree( input_layer ) ) error stop "ERROR: Construct RTRee before this step"
      allocate( output_layer%layer_boxes( K_INIT_BOX_COUNT ) )
      output_layer%n_alloc = K_INIT_BOX_COUNT
      output_layer%n_used  = 0
      output_layer%layerState = LAYER_STATE_NONE

      if( size(input_layer%tree%tree_nodes) == 0 ) then
         do k = 1, num_boxes
            boxK = input_layer%layer_boxes(k)
            if( box_interact( input_box, boxK ) ) then
               tempBox%x1 = max( input_box%x1, boxK%x1 ); tempBox%y1 = max( input_box%y1, boxK%y1 )
               tempBox%x2 = min( input_box%x2, boxK%x2 ); tempBox%y2 = min( input_box%y2, boxK%y2 )
               if( tempBox%x1 < tempBox%x2 .and. tempBox%y1 < tempBox%y2 ) call push_box( tempBox, output_layer )
            end if
         end do
      else
         root_idx = input_layer%tree%root_index
         ovf = .false.
         call RTreeQueryStart( input_layer%tree%tree_nodes, root_idx, input_box, .true., dfs_stack, sp )
         do
            call RTreeQueryNextLeaf( input_layer%tree%tree_nodes, input_box, .true., dfs_stack, sp, &
                 lo, c_end, got, ovf )
            if( .not. got ) exit
            do k = lo, min( c_end, num_boxes )
               boxK = input_layer%layer_boxes(k)
               if( box_interact( input_box, boxK ) ) then
                  tempBox%x1 = max( input_box%x1, boxK%x1 ); tempBox%y1 = max( input_box%y1, boxK%y1 )
                  tempBox%x2 = min( input_box%x2, boxK%x2 ); tempBox%y2 = min( input_box%y2, boxK%y2 )
                  if( tempBox%x1 < tempBox%x2 .and. tempBox%y1 < tempBox%y2 ) call push_box( tempBox, output_layer )
               end if
            end do
         end do
         if( ovf ) call RTreeDfsOverflow( 'FilterLayer' )
      end if
      if( output_layer%n_used == 0 ) then
         call ClearLayer( output_layer )
         return
      end if
      if( present( boxes_only ) ) then
         if( boxes_only ) then
            output_layer%layerState = LAYER_STATE_NONE
            return
         end if
      end if
      !> we can choose not to perform some operations later
      call FinalizeLayer( output_layer )
      output_layer%layerState = LAYER_STATE_HEAL !> fresh boxes: SORT/RTREE/PNUM must be built cleanly
      call PreprocessLayer( output_layer )
   end subroutine filter_layer_body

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
   !> Interior tile lines of one axis of a frame grid, placed by the copies of the layer (lattice
   !> aligned cuts). The projection of the boxes on the axis, each padded by 2 units, leaves gaps;
   !> the long ones (at least half of the longest) separate CELLS, e.g. the dies of a stepped array.
   !>   * at least as many cells as tiles: the lines are gap middles, so no box is cut;
   !>   * fewer: every cell is cut at its own lowest coordinate + j * W, with one W for all cells.
   !> Either way two cells that are translates of each other are cut at the same places, which a
   !> grid laid over the bounding box of the layer does not give (the orbit proof of band_exec.f90
   !> compares box sets). found = .false.: no gap, the caller keeps the even split. At most
   !> ntile - 1 lines come back. Any set of lines is a correct partition: only the boxes of the
   !> result depend on it, never the region.
   subroutine aligned_axis( boxes, n, axis, a0, a1, ntile, lines, found )
      type(Box), intent(in) :: boxes(:)
      integer(kind=int64), intent(in) :: n, a0, a1
      integer, intent(in) :: axis, ntile
      integer(kind=int64), allocatable, intent(out) :: lines(:)
      logical, intent(out) :: found
      integer(kind=int64), parameter :: PAD = 2
      integer(kind=int64) :: nbin, w, k, b0, b1, lo, hi, run0, rmax, pass, nc, nl, tot, step, c, j, l
      integer(kind=int64), allocatable :: cov(:), cuts(:), mn(:), mx(:)
      found = .false.
      allocate( lines(0) )
      if( ntile < 2 .or. n < 2 .or. a1 - a0 < 8 ) return
      nbin = min( 4194304_int64, max( 4096_int64, 4*n ) )
      w = (a1 - a0 + 2*PAD) / nbin + 1
      allocate( cov(0:nbin+1) )
      cov = 0
      do k = 1, n
         if( axis == 1 ) then
            lo = boxes(k)%x1; hi = boxes(k)%x2
         else
            lo = boxes(k)%y1; hi = boxes(k)%y2
         end if
         b0 = (lo - a0) / w; b1 = (hi - a0 + 2*PAD) / w
         cov(b0) = cov(b0) + 1; cov(b1+1) = cov(b1+1) - 1
      end do
      do k = 1, nbin + 1
         cov(k) = cov(k) + cov(k-1)
      end do
      !> two passes over the runs of empty bins: the longest interior run, then the cuts
      rmax = 0; nc = 0
      do pass = 1, 2
         if( pass == 2 ) then
            if( rmax < 2 ) return                      !> no gap two bins long: one cell
            allocate( cuts(nc) ); nc = 0
         end if
         run0 = -1
         do k = 0, nbin + 1
            if( cov(k) == 0 .and. k <= nbin ) then
               if( run0 < 0 ) run0 = k
            else if( run0 >= 0 ) then
               if( run0 > 0 .and. k <= nbin ) then     !> an interior run [run0, k-1]
                  if( pass == 1 ) then
                     rmax = max( rmax, k - run0 )
                     nc = nc + 1                       !> an upper bound of the number of cuts
                  else if( 2*(k - run0) >= rmax ) then
                     nc = nc + 1
                     cuts(nc) = a0 - PAD + ((run0 + k) * w) / 2
                  end if
               end if
               run0 = -1
            end if
         end do
      end do
      deallocate( cov )
      if( nc < 1 ) return
      !> a cut must lie strictly inside the layer and in no box: check, then drop the lot if not
      if( cuts(1) <= a0 .or. cuts(nc) >= a1 ) return
      found = .true.
      deallocate( lines )
      if( nc + 1 >= ntile ) then                        !> whole cells per tile: lines in gaps only
         allocate( lines(ntile - 1) )
         do k = 1, ntile - 1
            lines(k) = cuts( (k * (nc + 1)) / ntile )
         end do
         return
      end if
      allocate( mn(nc + 1), mx(nc + 1) )
      mn = huge(0_int64); mx = -huge(0_int64)
      !$omp parallel do schedule(static) private(k, lo, hi, c, b0, b1) reduction(min:mn) reduction(max:mx) if(n > 1000000)
      do k = 1, n
         if( axis == 1 ) then
            lo = boxes(k)%x1; hi = boxes(k)%x2
         else
            lo = boxes(k)%y1; hi = boxes(k)%y2
         end if
         b0 = 1; b1 = nc + 1                           !> the cell of lo: cuts(c-1) < lo < cuts(c)
         do while( b0 < b1 )
            c = (b0 + b1) / 2
            if( cuts(c) < lo ) then
               b0 = c + 1
            else
               b1 = c
            end if
         end do
         mn(b0) = min( mn(b0), lo ); mx(b0) = max( mx(b0), hi )
      end do
      !$omp end parallel do
      tot = 0
      do c = 1, nc + 1
         if( mx(c) > mn(c) ) tot = tot + (mx(c) - mn(c))
      end do
      step = max( 1_int64, (tot + (ntile - nc - 1) - 1) / (ntile - nc - 1) )
      allocate( lines(ntile) )
      nl = 0
      do c = 1, nc + 1
         if( mx(c) > mn(c) ) then
            j = 1
            do
               l = mn(c) + j*step
               if( l >= mx(c) ) exit
               nl = nl + 1; lines(nl) = l
               j = j + 1
            end do
         end if
         if( c <= nc ) then
            nl = nl + 1; lines(nl) = cuts(c)
         end if
      end do
      lines = lines(1:nl)
   end subroutine aligned_axis

   module subroutine CreateGrid( input_layer, output_layer, rows, cols, GridOverlap, aligned )
      type(Layer), intent(in)    :: input_layer
      type(Layer), intent(inout) :: output_layer
      integer,     intent(in)    :: rows, cols
      integer,     intent(in)    :: GridOverlap
      logical,     intent(in), optional :: aligned
      integer(kind=int64), allocatable :: lx(:), ly(:)
      logical :: fx, fy
      integer :: ncol, nrow
      real(kind=real64)           :: t_start

      type(Box)           :: input_box
      integer(kind=int64) :: x0, y0, w, h, i, j, idx, padl, padr
      integer(kind=int64), allocatable :: xs(:), ys(:)

      if (profiling_enabled) t_start = get_cpu_time()

      !-----------------------------------------------------------------
      !  1. Sanity checks (must precede touching output_layer in case of aliasing)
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

      input_box = mbr_of_array( input_layer%layer_boxes, input_layer%n_used )
      if (.not. is_valid(input_box)) then
         error stop "CreateGrid: input_box is not a valid rectangle"
      end if

      !> Tile boundaries xs(0:cols), ys(0:rows): the remainder goes one unit each to the first
      !> tiles. A grid finer than the layer has zero-width tiles; they are left out.
      x0 = input_box%x1; w = int(input_box%x2, int64) - x0
      y0 = input_box%y1; h = int(input_box%y2, int64) - y0
      ncol = cols; nrow = rows
      fx = .false.; fy = .false.
      if( present(aligned) ) then
         if( aligned .and. GridOverlap == 0 .and. .not. grid_unaligned() ) then
            !> lines placed by the copies of the layer; an axis without gaps keeps the even split
            call aligned_axis( input_layer%layer_boxes, input_layer%n_used, 1, x0, x0 + w, cols, lx, fx )
            call aligned_axis( input_layer%layer_boxes, input_layer%n_used, 2, y0, y0 + h, rows, ly, fy )
            if( fx ) ncol = size(lx) + 1
            if( fy ) nrow = size(ly) + 1
         end if
      end if
      allocate( xs(0:ncol), ys(0:nrow) )
      if( fx ) then
         xs(0) = x0; xs(ncol) = x0 + w
         if( ncol > 1 ) xs(1:ncol-1) = lx
      else
         xs = [( x0 + i*(w/cols) + min( i, mod(w, int(cols,int64)) ), i = 0, cols )]
      end if
      if( fy ) then
         ys(0) = y0; ys(nrow) = y0 + h
         if( nrow > 1 ) ys(1:nrow-1) = ly
      else
         ys = [( y0 + i*(h/rows) + min( i, mod(h, int(rows,int64)) ), i = 0, rows )]
      end if
      padl = GridOverlap / 2
      padr = GridOverlap - padl

      call ClearLayer( output_layer )              !> input_box is known: the output may alias the input
      idx = count( xs(1:) > xs(:ncol-1), kind=int64 ) * count( ys(1:) > ys(:nrow-1), kind=int64 )
      allocate( output_layer%layer_boxes( idx ) )
      output_layer%n_alloc = idx
      output_layer%n_used  = idx
      idx = 0
      do i = 1, nrow
         if( ys(i) == ys(i-1) ) cycle
         do j = 1, ncol
            if( xs(j) == xs(j-1) ) cycle
            idx = idx + 1
            associate( tile => output_layer%layer_boxes(idx) )
              tile%x1 = int( max( x0,     xs(j-1) - padl ), K_COORDINATE_KIND )
              tile%x2 = int( min( x0 + w, xs(j)   + padr ), K_COORDINATE_KIND )
              tile%y1 = int( max( y0,     ys(i-1) - padl ), K_COORDINATE_KIND )
              tile%y2 = int( min( y0 + h, ys(i)   + padr ), K_COORDINATE_KIND )
            end associate
         end do
      end do
      output_layer%layerState = LAYER_STATE_NONE
      if( GridOverlap == 0 ) call LayerMark( output_layer, LAYER_STATE_HEAL ) !> a partition: do not merge it
      call PreprocessLayer( output_layer )
       if (profiling_enabled) call RecordTime("CreateGrid", get_cpu_time() - t_start)
   end subroutine CreateGrid

   !> MAGPARSER_GRID_ALIGN=0: frame grids over the bounding box, as before 2026-12-29
   logical function grid_unaligned()
      character(len=8) :: v
      integer :: l, st
      grid_unaligned = .false.
      call get_environment_variable( 'MAGPARSER_GRID_ALIGN', v, length=l, status=st )
      if( st == 0 .and. l > 0 ) grid_unaligned = v(1:1) == '0'
   end function grid_unaligned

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
      if( .not. is_valid(mbr) ) error stop "CreateEXTENT: invalid MBR"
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

   !> Single-layer AND (CTR keyword `AND`, `d:x AND nothing`): the region covered by two or
   !> more of the layer's own (unhealed, as drawn) boxes, i.e. the union of the pairwise
   !> intersections with positive area. The result is healed (pairwise intersections of three
   !> or more mutually overlapping boxes overlap each other) and marked HEAL truthfully.
   !>
   !> The drawn boxes are only available until something heals the layer in place (every design
   !> loader heals overlapping layers in PNumLoop; OR/OR2 and the booleans heal). A healed layer:
   !>  - that never had overlapping interiors (overlap_merged false): the answer is empty;
   !>  - whose overlaps were merged (overlap_merged true): the answer is unknowable, so the
   !>    output is cleared and status = 1 (absent status: error stop with a clear message).
   module subroutine CalculateSingleLayerAND( input_layer_A, output_layer, status )
      type(Layer), intent(inout) :: input_layer_A
      type(Layer), intent(inout) :: output_layer
      integer, intent(out), optional :: status
      type(Layer) :: scratch
      integer :: st
      if( LayersAliased( output_layer, input_layer_A ) ) then
         call single_layer_and_body( input_layer_A, scratch, st )
         call swap_layer( output_layer, scratch, .false. )
         call ClearLayer( scratch )
      else
         call single_layer_and_body( input_layer_A, output_layer, st )
      end if
      if( present( status ) ) then
         status = st
      else if( st /= 0 ) then
         error stop "ERROR: single-layer AND: the layer's overlapping shapes were already merged"
      end if
   end subroutine CalculateSingleLayerAND

   subroutine single_layer_and_body( input_layer_A, output_layer, status )
      type(Layer), intent(inout) :: input_layer_A
      type(Layer), intent(inout) :: output_layer
      integer, intent(out) :: status
      integer(kind=int32) :: gpu_overflow
      integer(kind=int64) :: num_boxesC, i, j, k, lo, hi, sp, N, total_nodes, interaction_count
      integer(kind=int64) :: dfs_stack(K_RTREE_DFS_STACK)
      type(Layer), allocatable :: buffers(:)
      type(Box) :: qbox, kbox, tempBox
      integer :: nthreads, tid, alloc_status
      logical :: got, ovf, any_ovf
      integer(kind=int64), parameter :: K_INIT_BOX_COUNT = 4096

      status = 0
      !> every exit leaves a well-defined output: start from an empty, consistent layer
      call ClearLayer( output_layer )
      N = input_layer_A%n_used
      if( N == 0 ) return

      if( .not. NeedsHealing( input_layer_A ) ) then
         if( input_layer_A%overlap_merged ) then
            write(*,'(A)') 'ERROR: single-layer AND (`AND nothing`): this layer''s overlapping shapes were '// &
                 'merged when it was loaded or used by an earlier operation, so its self-overlap is gone.'
            write(*,'(A)') '       The result is left empty. The interpreter heals every layer on load and after '// &
                 'OR/OR2, so this operator only works on unhealed layers through the API (see resolution_w3.md).'
            status = 1
         end if
         !> healed and never overlapping: the self-overlap is empty
         return
      end if

      !> omt_pack reorders boxes(1:N) in place, so any tree, pnum table or device copy is
      !> stale; rebuild the layer's own tree once (the self query below uses it).
      call LayerDeviceRelease( input_layer_A )
      call omt_pack( input_layer_A%layer_boxes(1:N), K_LEAF_CAPACITY )
      call LayerUnmark( input_layer_A, ior( LAYER_STATE_RTREE, LAYER_STATE_PNUM ) )
      call LayerMark( input_layer_A, LAYER_STATE_SORT )
      total_nodes = CalculateTotalNodes( N, K_LEAF_CAPACITY )
      if( allocated( input_layer_A%tree%tree_nodes ) ) deallocate( input_layer_A%tree%tree_nodes )
      allocate( input_layer_A%tree%tree_nodes( total_nodes ) )
      call BuildRTree( input_layer_A%layer_boxes(1:N), K_LEAF_CAPACITY, input_layer_A%tree%tree_nodes, &
           input_layer_A%tree%root_index )
      call LayerMark( input_layer_A, LAYER_STATE_RTREE )
      call LayerTreeBuilt( input_layer_A )

      !> cheap early exit when no two boxes overlap (GPU count, CPU fallback)
      gpu_overflow = 1_int32
      if( gpu_offload_enabled( N ) ) then
         call LayerDeviceEnsure( input_layer_A )
         call ComputeInteractionsGPU( input_layer_A%tree%tree_nodes, total_nodes, input_layer_A%layer_boxes(1:N), N, &
              input_layer_A%tree%root_index, interaction_count, gpu_overflow )
         call LayerDeviceDone( input_layer_A )
      end if
      if( gpu_overflow /= 0_int32 ) then
         call ComputeInteractionsCPU( input_layer_A%tree%tree_nodes, total_nodes, input_layer_A%layer_boxes(1:N), N, &
              input_layer_A%tree%root_index, interaction_count )
      end if
      if( interaction_count == 0 ) return

      nthreads = max( 1, omp_get_max_threads() )
      allocate( buffers(nthreads) )
      do i = 1, nthreads
         allocate( buffers(i)%layer_boxes(K_INIT_BOX_COUNT) )
         buffers(i)%n_alloc = K_INIT_BOX_COUNT
         buffers(i)%n_used = 0
      end do
      any_ovf = .false.
      !$omp parallel do schedule(dynamic, 256) private(k, lo, hi, sp, dfs_stack, qbox, kbox, tempBox, tid, got, ovf) &
      !$omp reduction(.or.:any_ovf)
      do i = 1, N
         tid = omp_get_thread_num() + 1
         qbox = input_layer_A%layer_boxes(i)
         ovf = .false.
         call RTreeQueryStart( input_layer_A%tree%tree_nodes, input_layer_A%tree%root_index, qbox, .false., &
              dfs_stack, sp )
         do
            call RTreeQueryNextLeaf( input_layer_A%tree%tree_nodes, qbox, .false., dfs_stack, sp, lo, hi, got, ovf )
            if( .not. got ) exit
            do k = max( lo, i + 1 ), min( hi, N )      !> each unordered pair once
               kbox = input_layer_A%layer_boxes(k)
               tempBox%x1 = max( qbox%x1, kbox%x1 ); tempBox%y1 = max( qbox%y1, kbox%y1 )
               tempBox%x2 = min( qbox%x2, kbox%x2 ); tempBox%y2 = min( qbox%y2, kbox%y2 )
               if( tempBox%x1 < tempBox%x2 .and. tempBox%y1 < tempBox%y2 ) call push_box( tempBox, buffers(tid) )
            end do
         end do
         if( ovf ) any_ovf = .true.
      end do
      if( any_ovf ) call RTreeDfsOverflow( 'CalculateSingleLayerAND' )

      num_boxesC = sum( [ ( buffers(i)%n_used, i = 1, nthreads ) ] )
      if( num_boxesC == 0 ) return
      allocate( output_layer%layer_boxes( num_boxesC ), stat=alloc_status )
      if( alloc_status /= 0 ) error stop "ERROR: ALLOCATION FAILED in CalculateSingleLayerAND"
      j = 0
      do tid = 1, nthreads
         do i = 1, buffers(tid)%n_used
            output_layer%layer_boxes(j + i) = buffers(tid)%layer_boxes(i)
         end do
         j = j + buffers(tid)%n_used
         call ClearLayer( buffers(tid) )
      end do
      output_layer%n_used = num_boxesC
      output_layer%n_alloc = num_boxesC
      output_layer%layerState = LAYER_STATE_NONE
      call EnsureLayerHealed( output_layer )
      !> the intersections overlapping each other is not a lost self-overlap of a drawn layer
      output_layer%overlap_merged = .false.
   end subroutine single_layer_and_body

    subroutine grow_body( input_layer, output_layer, ivar )
       type(Layer),      intent(in)    :: input_layer
       type(Layer),      intent(inout) :: output_layer
       integer(kind=K_COORDINATE_KIND), intent(in)   :: ivar(4)
       integer(kind=int64) :: i, n, e, nn, w, s, nclamp
       logical :: ok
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
       !$omp parallel do if(n >= 4096) private(i, ok) schedule(static) reduction(+:nclamp)
       do i = 1, n
          call grow_box( e, nn, w, s, input_layer%layer_boxes(i), output_layer%layer_boxes(i), ok )
          nclamp = nclamp + merge( 0_int64, 1_int64, ok )
       end do
       !$omp end parallel do
       call warn_clamped( 'GROW', nclamp )
       if( min(e, nn, w, s) < 0_int64 ) then      !> inward: boxes thinner than the inset vanish
          call drop_empty_boxes( output_layer )
          if( output_layer%n_used == 0 ) then
             call ClearLayer( output_layer )
             return
          end if
       end if
       call BuildTree( output_layer )
       call MergeHealLayer( output_layer )
    end subroutine grow_body

    subroutine warn_clamped( op, nclamp )
       character(len=*), intent(in) :: op
       integer(kind=int64), intent(in) :: nclamp
       if( nclamp > 0 ) write(*,'(3A,I0,A)') 'WARNING: ', op, ' clamped ', nclamp, &
            ' boxes to the int32 coordinate range (result is not an exact Minkowski sum)'
    end subroutine warn_clamped

    !> Remove boxes without positive width and height, keeping the order.
    subroutine drop_empty_boxes( L )
       type(Layer), intent(inout) :: L
       integer(kind=int64) :: i, k
       k = 0
       do i = 1, L%n_used
          if( L%layer_boxes(i)%x2 <= L%layer_boxes(i)%x1 .or. L%layer_boxes(i)%y2 <= L%layer_boxes(i)%y1 ) cycle
          k = k + 1
          if( k /= i ) L%layer_boxes(k) = L%layer_boxes(i)
       end do
       L%n_used = k
    end subroutine drop_empty_boxes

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
      nx = max(1_int64, min(bw, min(target_tiles, nint(min(real(target_tiles, real64), &
           sqrt(real(target_tiles, real64)) * aspect), int64))))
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
      associate(u1 => input_layer, u2 => output_layer, u3 => control_parameter); end associate
      error stop "ConvertLayerToBox: not implemented"
   end subroutine ConvertLayerToBox



   module subroutine CalculateBoostOperation( input_layer_A, input_layer_B, output_layer, control_parameter, &
        control_value, status )
     type(Layer), intent(inout) :: input_layer_A, input_layer_B
     type(Layer), intent(inout)   :: output_layer
     integer(kind=int64), intent(in) :: control_parameter, control_value
     integer, intent(out), optional :: status
     type(Box), allocatable :: empty_boxes(:), sized_boxes(:), result_boxes(:)
     integer(kind=int64) :: nclamp
     logical :: ok
     integer(kind=int64) :: i, nA, nB
     integer :: bst
     if( present( status ) ) status = 0
     bst = 0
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
         else if (nA >= 500000_int64 .and. control_value > 0_int64 .and. &
                  control_value <= int(huge(0_K_COORDINATE_KIND), int64)) then
            !> Large positive SIZE: parallel/GPU GROW instead of single-threaded Boost merge
            block
              integer(kind=K_COORDINATE_KIND) :: d4(4)
              d4 = int(control_value, kind=K_COORDINATE_KIND)
              call CalculateGROWLayer( input_layer_A, output_layer, d4 )
            end block
            return
         else if (nA >= 500000_int64 .and. control_value < 0_int64 .and. &
                  control_value >= -int(huge(0_K_COORDINATE_KIND), int64)) then
            !> Large negative SIZE: parallel/GPU tiled SHRINK instead of single-threaded Boost
            call CalculateSHRINKLayer( input_layer_A, int(-control_value, kind=K_COORDINATE_KIND), output_layer )
            return
         else if (control_value > 0) then
            allocate(sized_boxes(nA))
            nclamp = 0_int64
            !$omp parallel do if(nA >= 4096) private(i, ok) reduction(+:nclamp)
            do i = 1, nA
               call grow_box( control_value, control_value, control_value, control_value, &
                    input_layer_A%layer_boxes(i), sized_boxes(i), ok )
               nclamp = nclamp + merge( 0_int64, 1_int64, ok )
            end do
            call warn_clamped( 'SIZE', nclamp )
            call MergeBoxesUsingBoostPolygon(sized_boxes, result_boxes, bst)
            if (allocated(sized_boxes)) deallocate(sized_boxes)
         else
            call OperateBoxesUsingBoostPolygon( input_layer_A%layer_boxes(1:nA), empty_boxes, result_boxes,&
               K_BOOST_CONTROL_SIZE, control_value, bst )
         end if
      else if( control_parameter == K_BOOST_CONTROL_MERGE ) then
         if (nA == 0) then
            allocate(result_boxes(0))
         else
            call OperateBoxesUsingBoostPolygon( input_layer_A%layer_boxes(1:nA), empty_boxes, result_boxes,&
               K_BOOST_CONTROL_MERGE, control_value, bst )
         end if
      else
         if (nA > 0 .and. nB > 0) then
            call OperateBoxesUsingBoostPolygon( input_layer_A%layer_boxes(1:nA), input_layer_B%layer_boxes(1:nB), result_boxes,&
               control_parameter, control_value, bst )
         else if (nA > 0) then
            call OperateBoxesUsingBoostPolygon( input_layer_A%layer_boxes(1:nA), empty_boxes, result_boxes,&
               control_parameter, control_value, bst )
         else if (nB > 0) then
            call OperateBoxesUsingBoostPolygon( empty_boxes, input_layer_B%layer_boxes(1:nB), result_boxes,&
               control_parameter, control_value, bst )
         else
            allocate(result_boxes(0))
         end if
      end if
      if( bst /= 0 ) then
         !> Boost.Polygon failed (already reported): never leave a stale or partial result
         call ClearLayer( output_layer )
         if( present( status ) ) then
            status = bst
         else
            error stop "ERROR: Boost.Polygon operation failed"
         end if
         return
      end if
      call ClearLayer( output_layer )             !> old boxes, traps, tree, PNUM and properties
      call move_alloc( from=result_boxes, to=output_layer%layer_boxes )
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
      type(Box) :: cell_box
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

      allocate( outputGrid( K_GRID, K_GRID) )
      allocate( AinGrid(K_GRID, K_GRID) )
      allocate( BinGrid(K_GRID, K_GRID) )
      allocate( start_time(K_GRID,K_GRID) )
      allocate( end_time(K_GRID,K_GRID) )
      allocate( elapsed_time(K_GRID,K_GRID) )
      allocate( start_tick(K_GRID,K_GRID) )
      allocate( end_tick(K_GRID,K_GRID) )
      allocate( grid_layer_counts(K_GRID, K_GRID, OUTPUT_LAYER_GRID) )
      call PreprocessLayer( input_layer_A )      !> heals (with the tree the frame merge needs), sorts, indexes
      call CreateGrid( input_layer_A, gridA, K_GRID, K_GRID, 0, aligned=.true. )   !> a partition into tiles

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
      !$omp private(cell, rows, cols, local_arg, cell_box)
      do cell = 1, int( gridA%n_used )     !> a grid finer than the layer has fewer tiles
            rows = (cell-1)/K_GRID + 1
            cols = mod(cell-1, K_GRID) + 1
            call system_clock(count=start_tick(rows,cols))
            call cpu_time(start_time(rows,cols))
            !> the cell is a plain Box (no Layer with allocatable components is built or copied
            !> per cell inside this parallel loop)
            cell_box = gridA%layer_boxes( (rows-1)*K_GRID+cols )
            !> it is possible that AinGrid or BinGrid is empty, then we have to see what to do
            !> thats why we generate AinGrid asap
            call ClearLayer( AinGrid( rows, cols ) )
            AinGrid(rows,cols)%layerState = LAYER_STATE_EVERYTHING !> we dont any processing
            call FilterLayer( input_layer_A, cell_box, AinGrid(rows, cols) )
            grid_layer_counts(rows,cols,A_IN_GRID) = AinGrid(rows,cols)%n_used
            call ClearLayer( BinGrid( rows, cols ) )
            call FilterLayer( input_layer_B, cell_box, BinGrid(rows, cols) )
            grid_layer_counts(rows,cols,B_IN_GRID) = BinGrid(rows,cols)%n_used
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

      deallocate( AinGrid )
      deallocate( BinGrid )
      call ClearLayer( gridA )
      deallocate( start_time )
      deallocate( end_time )
      deallocate( elapsed_time )
      deallocate( start_tick )
      deallocate( end_tick )

      call ClearLayer( output_layer )
      output_layer%layerState = LAYER_STATE_NONE
      allocate( output_layer%layer_boxes( total_count ) )
      output_layer%n_alloc = total_count
      total_count = 0
      do rows = 1, K_GRID
         do cols = 1, K_GRID
            !$omp parallel do simd schedule(static) if(outputGrid(rows,cols)%n_used >= 65536)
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
     !> CalculateFrameFunction2 already finishes with PreprocessLayer(output_layer).
     call CalculateFrameFunction2( input_layer_A, input_layer_B, output_layer, BoostKernelBinary, K_BOOST_CONTROL_NOT, 0_int64 )
#else
     !> Fast path: direct parallel R-Tree subtraction (same geometric semantics as @/!).
     call CalculateNOT( input_layer_A, input_layer_B, output_layer )
#endif
   end subroutine CalculateFrameNOT

   module subroutine CalculateXOR( input_layer_A, input_layer_B, output_layer )
      type(Layer), intent(inout) :: input_layer_A, input_layer_B
      type(Layer), intent(inout) :: output_layer

      !> Not framed: the frame grid covers A only and would lose the parts of B outside it.
      call CalculateBoostOperation( input_layer_A, input_layer_B, output_layer, K_BOOST_CONTROL_XOR, 0_int64 )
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
      type(Box) :: cell_box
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

      allocate( outputGrid( K_GRID, K_GRID) )
      allocate( AinGrid(K_GRID, K_GRID) )
      allocate( start_time(K_GRID,K_GRID) )
      allocate( end_time(K_GRID,K_GRID) )
      allocate( elapsed_time(K_GRID,K_GRID) )
      allocate( start_tick(K_GRID,K_GRID) )
      allocate( end_tick(K_GRID,K_GRID) )
      allocate( grid_layer_counts(K_GRID, K_GRID, OUTPUT_LAYER_GRID) )
      call CreateGrid( input_layer_A, gridA, K_GRID, K_GRID, 0, aligned=.true. )   !> a partition into tiles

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
            if( int(rows-1,int64)*K_GRID + cols > gridA%n_used ) cycle   !> grid finer than the layer
            !$omp task default(shared) firstprivate(rows, cols, kernel_ptr) private(local_arg, cell_box)
            call system_clock(count=start_tick(rows,cols))
            call cpu_time(start_time(rows,cols))
            cell_box = gridA%layer_boxes( (rows-1)*K_GRID+cols )
            !> it is possible that AinGrid or BinGrid is empty, then we have to see what to do
            !> thats why we generate AinGrid asap
            call ClearLayer( AinGrid( rows, cols ) )
            !> the only kernel used here (Boost, one operand) reads the boxes and nothing else
            call FilterLayer( input_layer_A, cell_box, AinGrid(rows, cols), boxes_only=.true. )
            if( AinGrid(rows,cols)%n_used > 0 ) then
               grid_layer_counts(rows,cols,A_IN_GRID) = AinGrid(rows,cols)%n_used
               grid_layer_counts(rows,cols,B_IN_GRID) = 0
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

      call ClearLayer( output_layer )
      output_layer%layerState = LAYER_STATE_NONE
      allocate( output_layer%layer_boxes( total_count ) )
      output_layer%n_alloc = total_count
      total_count = 0
      do rows = 1, K_GRID
         do cols = 1, K_GRID
            !$omp parallel do simd schedule(static) if(outputGrid(rows,cols)%n_used >= 65536)
            do i = 1, outputGrid(rows,cols)%n_used
               output_layer%layer_boxes( total_count + i ) =  outputGrid(rows,cols)%layer_boxes(i)
            end do
            total_count = total_count + outputGrid(rows,cols)%n_used
            call ClearLayer( outputGrid(rows,cols) )
         end do
      end do
      deallocate( outputGrid )
      output_layer%n_used = total_count
      !> Correct by construction in each GRID. Not sorted, indexed or numbered here: the only
      !> caller, MergeHealLayer, keeps the boxes and the HEAL state and drops everything else.
      call LayerMark( output_layer, LAYER_STATE_HEAL )
      if( debug_verbosity > 2 ) write(*,*) '|FRAME| = ', output_layer%n_used
   end subroutine CalculateFrameFunction1

   module subroutine MergeHealLayer( input_layer )
      type(Layer), intent( inout ), target :: input_layer
      type(Layer)                  :: tempLayer
      integer(kind=int64)          :: output_box_count, raw_area
      logical                      :: was_merged
      call LayerDeviceRelease( input_layer )   !> boxes are healed in place / replaced below
      raw_area = layer_raw_area_i64( input_layer )
      was_merged = input_layer%overlap_merged
      if( input_layer%n_used < K_FRAME_THRESHOLD ) then
         call heal_boxes( input_layer%n_used, input_layer%layer_boxes, output_box_count )
         input_layer%n_used = output_box_count
         input_layer%n_alloc = output_box_count
         if( allocated( input_layer%tree%tree_nodes ) ) deallocate( input_layer%tree%tree_nodes )
         input_layer%tree%root_index = 0
         input_layer%layerState = LAYER_STATE_HEAL
      else
         call CalculateFrameFunction1( input_layer, tempLayer, BoostKernelUnary, K_BOOST_CONTROL_MERGE, 0_int64 )
         call swap_layer( input_layer, tempLayer, .false. ) !> do NOT swap filenames
         call ClearLayer( tempLayer )
         !> any time you move down from RTree state you have to delete the tree
         if( allocated( input_layer%tree%tree_nodes ) ) deallocate( input_layer%tree%tree_nodes )
         input_layer%tree%root_index = 0
         input_layer%layerState = LAYER_STATE_HEAL
      end if
      !> overlapping interiors were merged: the drawn self-overlap is no longer recoverable
      input_layer%overlap_merged = was_merged .or. &
           ( layer_raw_area_i64( input_layer ) /= raw_area )
   end subroutine MergeHealLayer

end submodule DesignImplModule
