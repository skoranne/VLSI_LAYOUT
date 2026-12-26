! File   : design_topo_impl.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: Submodule for box-level topological selection operations

submodule (DesignModule) DesignTopoImplModule
  use iso_fortran_env, only: int8, int32, int64
  use CommonModule
  use GeometryModule
  use RTreeBuilder
  use EdgeCoverModule, only: classify_edge
  use RTreeBuilderGPU, only: gpu_offload_enabled, ComputeTopoSelectGPU, ComputeEdgeSelectGPU
  use omp_lib
  implicit none

contains

  !> Aliasing guard: `X = X op Y` (the output is one of the inputs). The body frees or
  !> replaces the output while it still reads the inputs, so it computes into a scratch
  !> layer that is then swapped into the output.
  module subroutine CalculateTopologicalSelect(input_layer_A, input_layer_B, output_layer, topo_op)
    type(Layer), intent(inout) :: input_layer_A, input_layer_B
    type(Layer), intent(inout) :: output_layer
    integer(kind=int64), intent(in) :: topo_op
    type(Layer) :: scratch
    if( LayersAliased( output_layer, input_layer_A ) .or. LayersAliased( output_layer, input_layer_B ) ) then
       call topo_select_body(input_layer_A, input_layer_B, scratch, topo_op)
       call swap_layer( output_layer, scratch, .false. )
       call ClearLayer( scratch )
    else
       call topo_select_body(input_layer_A, input_layer_B, output_layer, topo_op)
    end if
  end subroutine CalculateTopologicalSelect

  !=================================================================
  !  Topological select: select boxes from A by relation to B.
  !  Semantics (box-level, consistent with complement/exclusion chains):
  !    INTERACT      : A box has positive-area overlap with any B box
  !    NOT_INTERACT  : no positive-area overlap with any B box
  !    INSIDE        : A box is fully contained in some B box
  !    NOT_INSIDE    : not fully contained in any B box
  !    OUTSIDE       : A box has no contact with B (no overlap, no edge touch)
  !    NOT_OUTSIDE   : A box has contact with B (overlap or edge touch)
  !    TOUCH         : A box touches B on edge but has no positive-area overlap
  !    NOT_TOUCH     : complement of TOUCH
  !    CUT           : A box has positive-area overlap with B but is not inside any B box
  !    NOT_CUT       : complement of CUT
  !=================================================================
  subroutine topo_select_body( input_layer_A, input_layer_B, output_layer, topo_op )
    type(Layer), intent(inout) :: input_layer_A, input_layer_B
    type(Layer), intent(inout) :: output_layer
    integer(kind=int64), intent(in) :: topo_op
    integer(kind=int64) :: i, j, k, numA, numB, nthreads, tid, root_idx
    !> DFS stack: the shared CPU bound (rtree.f90 K_RTREE_DFS_STACK, > the proven 226); a push
    !> beyond it fails loudly (RTreeDfsOverflow), it never skips children silently
    integer(kind=int64), parameter :: K_DFS_STACK = K_RTREE_DFS_STACK
    integer(kind=int64) :: dfs_stack(K_DFS_STACK)
    integer(kind=int64) :: sp, curr_idx, child_idx, c_end
    logical :: overlap_any, touch_any, inside_any, outside_all, select_it, early_done, any_ovf
    logical :: contains_any,covers_any,coveredby_any,equal_any,proper_overlap_any,point_touch_any
    logical :: a_contains_b,b_contains_a,has_1d
    integer(kind=K_COORDINATE_KIND) :: ix1,iy1,ix2,iy2
    type(Layer), allocatable :: buffers(:)
    integer :: alloc_status
    integer(kind=int64), parameter :: K_INIT_BOX_COUNT = 4096
    type(Box) :: abox, ibox
    type(RTreeNode) :: currNode, childNode
    integer(kind=int8), allocatable :: keep_mask(:)
    integer(kind=int32) :: gpu_overflow
    integer(kind=int64) :: numNodesB, kept_count

    logical :: done

    call EnsureLayerHealed( input_layer_A )
    call box_kernel_select( input_layer_A, input_layer_B, output_layer, topo_op, done )
    if( done ) return
    call EnsureLayerRTree( input_layer_B )
    numA = input_layer_A%n_used
    numB = input_layer_B%n_used
    call ClearLayer( output_layer )   !> drop all stale boxes, traps, compact state, props & GPU handles
    if( numA == 0 ) then
       call LayerMark( output_layer, LAYER_STATE_HEAL )
       return
    end if

    ! Edge-selection ops: output edge segments (thin boxes) instead of A boxes.
    if( topo_op >= K_TOPO_INSIDE_EDGE .and. topo_op <= K_TOPO_NOT_COINCIDENT_OUTSIDE_EDGE ) then
       call CalculateTopologicalEdgeSelect( input_layer_A, input_layer_B, output_layer, topo_op )
       return
    end if

    if( numB > 0 .and. allocated(input_layer_B%tree%tree_nodes) ) then
       numNodesB = size(input_layer_B%tree%tree_nodes, kind=int64)
       if( numNodesB > 0 .and. input_layer_B%tree%root_index > 0 .and. gpu_offload_enabled(numA) .and. &
            ( (topo_op >= K_TOPO_INTERACT .and. topo_op <= K_TOPO_NOT_OUTSIDE) .or. &
              (topo_op >= K_TOPO_EQUAL    .and. topo_op <= K_TOPO_NOT_CONTAINS) ) ) then
          allocate(keep_mask(numA), stat=alloc_status)
          if( alloc_status == 0 ) then
             gpu_overflow = 0_int32
             call LayerDeviceEnsure( input_layer_A, input_layer_B )
             call ComputeTopoSelectGPU(input_layer_B%tree%tree_nodes, numNodesB, &
                  input_layer_B%layer_boxes(1:numB), numB, input_layer_B%tree%root_index, &
                  input_layer_A%layer_boxes(1:numA), numA, topo_op, keep_mask, gpu_overflow)
             call LayerDeviceDone( input_layer_A, input_layer_B )
             if( gpu_overflow == 0_int32 ) then
                block
                  integer :: nt, t_id
                  integer(int64) :: chunk, lo_i, hi_i, c_loc, pos_i
                  integer(int64), allocatable :: tcnt(:), toff(:)
                  nt = max(1, omp_get_max_threads())
                  if( numA < 65536_int64 ) nt = 1
                  allocate(tcnt(nt), toff(nt))
                  tcnt = 0_int64
                  chunk = (numA + int(nt, int64) - 1_int64) / int(nt, int64)
                  !$omp parallel do if(nt > 1) num_threads(nt) private(t_id, lo_i, hi_i, i, c_loc) schedule(static, 1)
                  do t_id = 1, nt
                     lo_i = int(t_id - 1, int64) * chunk + 1_int64
                     hi_i = min(numA, lo_i + chunk - 1_int64)
                     c_loc = 0_int64
                     do i = lo_i, hi_i
                        if( keep_mask(i) /= 0_int8 ) c_loc = c_loc + 1_int64
                     end do
                     tcnt(t_id) = c_loc
                  end do
                  !$omp end parallel do
                  kept_count = 0_int64
                  do t_id = 1, nt
                     toff(t_id) = kept_count
                     kept_count = kept_count + tcnt(t_id)
                  end do
                  if( kept_count == 0_int64 ) then
                     call ClearLayer( output_layer )
                     output_layer%layerState = ior( output_layer%layerState, LAYER_STATE_HEAL )
                  else
                     allocate( output_layer%layer_boxes( kept_count ), stat=alloc_status )
                     if( alloc_status /= 0 ) error stop "ALLOCATION FAILED in CalculateTopologicalSelect (GPU)"
                     !$omp parallel do if(nt > 1) num_threads(nt) private(t_id, lo_i, hi_i, i, pos_i) schedule(static, 1)
                     do t_id = 1, nt
                        if( tcnt(t_id) == 0_int64 ) cycle
                        lo_i = int(t_id - 1, int64) * chunk + 1_int64
                        hi_i = min(numA, lo_i + chunk - 1_int64)
                        pos_i = toff(t_id)
                        do i = lo_i, hi_i
                           if( keep_mask(i) /= 0_int8 ) then
                              pos_i = pos_i + 1_int64
                              output_layer%layer_boxes(pos_i) = input_layer_A%layer_boxes(i)
                           end if
                        end do
                     end do
                     !$omp end parallel do
                     output_layer%n_used = kept_count
                     output_layer%n_alloc = kept_count
                     output_layer%device_resident = .false.
                     output_layer%layerState = LAYER_STATE_HEAL
                     if( LayerHas( input_layer_A, LAYER_STATE_SORT ) ) &
                          output_layer%layerState = ior( output_layer%layerState, LAYER_STATE_SORT )
                  end if
                  deallocate(tcnt, toff)
                end block
                deallocate(keep_mask)
                return
             end if
             deallocate(keep_mask)
          end if
       end if
    end if

    if( numB == 0 ) then
       ! B empty: short-circuit directly to CopyLayer or empty layer
       select case(topo_op)
       case(K_TOPO_OUTSIDE, K_TOPO_NOT_INTERACT, K_TOPO_NOT_INSIDE, K_TOPO_NOT_TOUCH, K_TOPO_NOT_CUT, &
            K_TOPO_DISJOINT, K_TOPO_NOT_MEET, K_TOPO_NOT_OVERLAPS, K_TOPO_NOT_COVERS, &
            K_TOPO_NOT_COVEREDBY, K_TOPO_NOT_CONTAINS, K_TOPO_NOT_EQUAL)
          call CopyLayer( output_layer, input_layer_A )
          call LayerMark( output_layer, LAYER_STATE_HEAL )
       case default
          call ClearLayer( output_layer )
          call LayerMark( output_layer, LAYER_STATE_HEAL )
       end select
       return
    end if

    nthreads = max(1, omp_get_max_threads())
    allocate(buffers(nthreads))
    do i=1,nthreads
       allocate(buffers(i)%layer_boxes(K_INIT_BOX_COUNT))
       buffers(i)%n_alloc = K_INIT_BOX_COUNT
       buffers(i)%n_used = 0
    end do

    if( .not. allocated(input_layer_B%tree%tree_nodes) ) &
         error stop "topological select: operand B has no R-tree"

    root_idx = input_layer_B%tree%root_index
    any_ovf = .false.
    !$omp parallel do schedule(dynamic, 256) private(i,k,tid,dfs_stack,sp,curr_idx,child_idx,c_end,overlap_any, &
    !$omp   touch_any,inside_any,outside_all,select_it,early_done,abox,ibox, &
    !$omp   currNode,childNode,contains_any,covers_any,coveredby_any,equal_any, &
    !$omp   proper_overlap_any,point_touch_any,a_contains_b,b_contains_a,has_1d,ix1,iy1,ix2,iy2) &
    !$omp reduction(.or.:any_ovf)
    do i=1,numA
       tid = omp_get_thread_num()+1
       abox = input_layer_A%layer_boxes(i)
       overlap_any = .false.
       touch_any = .false.
       inside_any = .false.
       outside_all = .true.
       early_done = .false.
       contains_any=.false.; covers_any=.false.; coveredby_any=.false.; equal_any=.false.
       proper_overlap_any=.false.; point_touch_any=.false.

       childNode = input_layer_B%tree%tree_nodes(root_idx)
       if (abox%x1 <= childNode%mbr%x2 .and. abox%x2 >= childNode%mbr%x1 .and. &
           abox%y1 <= childNode%mbr%y2 .and. abox%y2 >= childNode%mbr%y1) then
          sp = 1
          dfs_stack(1) = root_idx
          do while (sp > 0 .and. .not. early_done)
             curr_idx = dfs_stack(sp)
             sp = sp - 1
             currNode = input_layer_B%tree%tree_nodes(curr_idx)
             if (currNode%IsLeaf) then
                c_end = min(currNode%ChildStart + int(currNode%NumChildren, kind=int64) - 1_int64, numB)
                do k = currNode%ChildStart, c_end
                   ibox = input_layer_B%layer_boxes(k)
                   if (abox%x1 > ibox%x2 .or. abox%x2 < ibox%x1 .or. &
                       abox%y1 > ibox%y2 .or. abox%y2 < ibox%y1) cycle
                   b_contains_a = (abox%x1 >= ibox%x1 .and. abox%y1 >= ibox%y1 .and. abox%x2 <= ibox%x2 .and. abox%y2 <= ibox%y2)
                   a_contains_b = (ibox%x1 >= abox%x1 .and. ibox%y1 >= abox%y1 .and. ibox%x2 <= abox%x2 .and. ibox%y2 <= abox%y2)
                   if( b_contains_a ) inside_any = .true.
                   if( a_contains_b ) contains_any = .true.
                   if( abox%x1==ibox%x1 .and. abox%x2==ibox%x2 .and. abox%y1==ibox%y1 .and. abox%y2==ibox%y2 ) equal_any=.true.
                   ix1=max(abox%x1,ibox%x1); iy1=max(abox%y1,ibox%y1)
                   ix2=min(abox%x2,ibox%x2); iy2=min(abox%y2,ibox%y2)
                   has_1d = (ix1 < ix2 .and. iy1 == iy2) .or. (ix1 == ix2 .and. iy1 < iy2)
                   if( ix1 < ix2 .and. iy1 < iy2 ) then
                      overlap_any = .true.
                      outside_all = .false.
                      if( .not. b_contains_a .and. .not. a_contains_b ) proper_overlap_any = .true.
                   else if( has_1d ) then
                      touch_any = .true.
                      outside_all = .false.
                   else if( ix1==ix2 .and. iy1==iy2 ) then
                      point_touch_any = .true.
                      outside_all = .false.
                   end if
                   if( b_contains_a .and. (abox%x1==ibox%x1 .or. abox%x2==ibox%x2 .or. abox%y1==ibox%y1 .or. abox%y2==ibox%y2) ) coveredby_any=.true.
                   if( a_contains_b .and. (abox%x1==ibox%x1 .or. abox%x2==ibox%x2 .or. abox%y1==ibox%y1 .or. abox%y2==ibox%y2) ) covers_any=.true.
                   select case(topo_op)
                   case(K_TOPO_INTERACT, K_TOPO_NOT_INTERACT)
                      if (overlap_any) then; early_done = .true.; exit; end if
                   case(K_TOPO_INSIDE, K_TOPO_NOT_INSIDE)
                      if (inside_any) then; early_done = .true.; exit; end if
                   case(K_TOPO_OUTSIDE, K_TOPO_NOT_OUTSIDE, K_TOPO_DISJOINT, K_TOPO_NOT_DISJOINT)
                      if (.not. outside_all) then; early_done = .true.; exit; end if
                   case(K_TOPO_TOUCH, K_TOPO_NOT_TOUCH, K_TOPO_MEET, K_TOPO_NOT_MEET)
                      if (overlap_any) then; early_done = .true.; exit; end if
                   case(K_TOPO_CUT, K_TOPO_NOT_CUT)
                      if (inside_any) then; early_done = .true.; exit; end if
                   case(K_TOPO_EQUAL, K_TOPO_NOT_EQUAL)
                      if (equal_any) then; early_done = .true.; exit; end if
                   case(K_TOPO_CONTAINS, K_TOPO_NOT_CONTAINS)
                      if (contains_any) then; early_done = .true.; exit; end if
                   case(K_TOPO_COVERS, K_TOPO_NOT_COVERS)
                      if (covers_any) then; early_done = .true.; exit; end if
                   case(K_TOPO_COVEREDBY, K_TOPO_NOT_COVEREDBY)
                      if (coveredby_any) then; early_done = .true.; exit; end if
                   case(K_TOPO_OVERLAPS, K_TOPO_NOT_OVERLAPS)
                      if (proper_overlap_any) then; early_done = .true.; exit; end if
                   end select
                end do
             else
                c_end = currNode%ChildStart + int(currNode%NumChildren, kind=int64) - 1_int64
                do child_idx = currNode%ChildStart, c_end
                   childNode = input_layer_B%tree%tree_nodes(child_idx)
                   if (abox%x1 <= childNode%mbr%x2 .and. abox%x2 >= childNode%mbr%x1 .and. &
                       abox%y1 <= childNode%mbr%y2 .and. abox%y2 >= childNode%mbr%y1) then
                      if (sp >= K_DFS_STACK) then
                         any_ovf = .true.; sp = 0; early_done = .true.; exit
                      end if
                      sp = sp + 1
                      dfs_stack(sp) = child_idx
                   end if
                end do
             end if
          end do
       end if
       select case(topo_op)
       case(K_TOPO_INTERACT);      select_it = overlap_any
       case(K_TOPO_NOT_INTERACT);  select_it = .not. overlap_any
       case(K_TOPO_INSIDE);        select_it = inside_any
       case(K_TOPO_NOT_INSIDE);    select_it = .not. inside_any
       case(K_TOPO_OUTSIDE);       select_it = outside_all
       case(K_TOPO_NOT_OUTSIDE);   select_it = .not. outside_all
       case(K_TOPO_TOUCH);         select_it = touch_any .and. .not. overlap_any
       case(K_TOPO_NOT_TOUCH);     select_it = .not. (touch_any .and. .not. overlap_any)
       case(K_TOPO_CUT);           select_it = overlap_any .and. .not. inside_any
       case(K_TOPO_NOT_CUT);       select_it = .not. (overlap_any .and. .not. inside_any)
       case(K_TOPO_DISJOINT);      select_it = outside_all
       case(K_TOPO_NOT_DISJOINT);  select_it = .not. outside_all
       case(K_TOPO_MEET);          select_it = (touch_any .or. point_touch_any) .and. .not. overlap_any
       case(K_TOPO_NOT_MEET);      select_it = .not. ((touch_any .or. point_touch_any) .and. .not. overlap_any)
       case(K_TOPO_EQUAL);         select_it = equal_any
       case(K_TOPO_NOT_EQUAL);     select_it = .not. equal_any
       case(K_TOPO_CONTAINS);      select_it = contains_any
       case(K_TOPO_NOT_CONTAINS);  select_it = .not. contains_any
       case(K_TOPO_COVERS);        select_it = covers_any
       case(K_TOPO_NOT_COVERS);    select_it = .not. covers_any
       case(K_TOPO_COVEREDBY);     select_it = coveredby_any
       case(K_TOPO_NOT_COVEREDBY); select_it = .not. coveredby_any
       case(K_TOPO_OVERLAPS);      select_it = proper_overlap_any
       case(K_TOPO_NOT_OVERLAPS);  select_it = .not. proper_overlap_any
       case default;               select_it = .false.
       end select
       if( select_it ) call push_box( abox, buffers(tid) )
    end do
    !$omp end parallel do
    if( any_ovf ) call RTreeDfsOverflow('CalculateTopologicalSelect')

    output_layer%n_used = sum([ (buffers(i)%n_used, i=1,nthreads) ])
    if( output_layer%n_used == 0 ) then
       do tid = 1, nthreads
          call ClearLayer( buffers(tid) )
       end do
       call ClearLayer( output_layer )
       call LayerMark( output_layer, LAYER_STATE_HEAL )
    else
       allocate( output_layer%layer_boxes( output_layer%n_used ), stat=alloc_status )
       if( alloc_status /= 0 ) error stop "ALLOCATION FAILED in CalculateTopologicalSelect"
       i = 1
       do tid = 1, nthreads
          if( buffers(tid)%n_used == 0 ) cycle
          do j = 1, buffers(tid)%n_used
             output_layer%layer_boxes(i + j - 1) = buffers(tid)%layer_boxes(j)
          end do
          i = i + buffers(tid)%n_used
          call ClearLayer( buffers(tid) )
       end do
       output_layer%n_alloc = output_layer%n_used
       output_layer%device_resident = .false.
       output_layer%layerState = LAYER_STATE_HEAL
    end if
  end subroutine topo_select_body

  !> The same selection by lookups in a grid over B that is kept between operations
  !> (db/box_select.cpp), for operands of MAGPARSER_BOX_KERNEL_MIN boxes together (default 100000,
  !> negative: never).  Same boxes as below, in the order of A.  Left to the GPU where that is used.
  subroutine box_kernel_select( A, B, C, topo_op, done )
    use iso_c_binding, only: c_int, c_int64_t, c_ptr, c_loc, c_null_ptr
    type(Layer), intent(inout), target :: A, B
    type(Layer), intent(inout), target :: C
    integer(kind=int64), intent(in) :: topo_op
    logical, intent(out) :: done
    interface
       function ldb_box_select_c(a, na, b, nb, op, res) bind(C, name="ldb_box_select")
         import :: c_int, c_int64_t, c_ptr
         integer(c_int) :: ldb_box_select_c
         type(c_ptr), value :: a, b
         integer(c_int64_t), value :: na, nb
         integer(c_int), value :: op
         type(c_ptr), intent(out) :: res
       end function ldb_box_select_c
       function ldb_hier_result_count_c(res) bind(C, name="ldb_hier_result_count")
         import :: c_int64_t, c_ptr
         integer(c_int64_t) :: ldb_hier_result_count_c
         type(c_ptr), value :: res
       end function ldb_hier_result_count_c
       function ldb_hier_result_fill_c(res, xyxy, cap) bind(C, name="ldb_hier_result_fill")
         import :: c_int, c_int64_t, c_ptr
         integer(c_int) :: ldb_hier_result_fill_c
         type(c_ptr), value :: res, xyxy
         integer(c_int64_t), value :: cap
       end function ldb_hier_result_fill_c
       subroutine ldb_hier_result_free_c(res) bind(C, name="ldb_hier_result_free")
         import :: c_ptr
         type(c_ptr), value :: res
       end subroutine ldb_hier_result_free_c
    end interface
    integer(kind=int64), save :: nmin = -2_int64
    integer(kind=int64) :: n, lim
    character(len=32) :: ev
    integer :: l, st
    integer(c_int) :: rc
    type(c_ptr) :: res, pb
    done = .false.
    !$omp atomic read
    lim = nmin
    if( lim == -2_int64 ) then
       lim = 100000_int64
       call get_environment_variable( 'MAGPARSER_BOX_KERNEL_MIN', ev, l, st )
       if( st == 0 .and. l > 0 ) then
          read(ev, *, iostat=st) lim
          if( st /= 0 ) lim = 100000_int64
          lim = max( lim, -1_int64 )
       end if
       !$omp atomic write
       nmin = lim
    end if
    if( lim < 0_int64 .or. A%n_used == 0 .or. A%n_used + B%n_used < lim ) return
    if( gpu_offload_enabled( A%n_used ) ) return
    call EnsureLayerHealed( B )
    pb = c_null_ptr
    if( B%n_used > 0 ) pb = c_loc( B%layer_boxes(1) )
    res = c_null_ptr
    if( ldb_box_select_c( c_loc( A%layer_boxes(1) ), int(A%n_used,c_int64_t), pb, int(B%n_used,c_int64_t), &
         int(topo_op,c_int), res ) /= 0 ) return
    n = ldb_hier_result_count_c( res )
    call LayerDeviceRelease( C )
    call ClearLayer( C )
    rc = 0
    if( n > 0 ) then
       allocate( C%layer_boxes( n ) )
       rc = ldb_hier_result_fill_c( res, c_loc( C%layer_boxes(1) ), int(n,c_int64_t) )
       if( rc /= 0 ) error stop "box selector: the result could not be read"
       C%n_used = n
       C%n_alloc = n
       C%device_resident = .false.
       C%layerState = LAYER_STATE_HEAL
    else
       call LayerMark( C, LAYER_STATE_HEAL )
    end if
    call ldb_hier_result_free_c( res )
    done = .true.
  end subroutine box_kernel_select

  !-----------------------------------------------------------------
  ! Edge-selection topological ops (DE-9IM based for rectilinear layouts).
  ! Output: 1-unit-thick Boxes representing selected A edges.
  ! INSIDE_EDGE: edges of A purely inside layer B (B(A)∩I(B)=1, B(A)∩B(B)=F, B(A)∩E(B)=F).
  ! OUTSIDE_EDGE: edges of A purely outside B.
  ! COINCIDENT_INSIDE_EDGE: A,B share edge segment and interior side/direction is same.
  ! COINCIDENT_OUTSIDE_EDGE: A,B share edge segment and interior side/direction is opposite.
  ! NOT_* are complements over all A edges.
  !-----------------------------------------------------------------
  subroutine CalculateTopologicalEdgeSelect( input_layer_A, input_layer_B, output_layer, topo_op )
    type(Layer), intent(inout) :: input_layer_A, input_layer_B
    type(Layer), intent(inout) :: output_layer
    integer(kind=int64), intent(in) :: topo_op
    integer(kind=int64) :: i, k, numA, numB, nthreads, tid, root_idx
    integer(int32) :: overflow
    type(Layer), allocatable :: buffers(:)
    integer :: alloc_status
    integer(kind=int64), parameter :: K_INIT_BOX_COUNT = 4096
    type(Box) :: abox, ebox
    integer(kind=K_COORDINATE_KIND) :: ex1,ey1,ex2,ey2
    integer :: e
    logical :: select_it, purely_inside, purely_outside, coinc_in, coinc_out

    call EnsureLayerHealed( input_layer_A )
    call EnsureLayerRTree( input_layer_B )
    numA = input_layer_A%n_used
    numB = input_layer_B%n_used
    call ClearLayer( output_layer )
    if( numA == 0 ) then
       call LayerMark( output_layer, LAYER_STATE_HEAL ); return
    end if

    nthreads = max(1, omp_get_max_threads())
    allocate(buffers(nthreads))
    do i=1,nthreads
       allocate(buffers(i)%layer_boxes(K_INIT_BOX_COUNT))
       buffers(i)%n_alloc = K_INIT_BOX_COUNT
       buffers(i)%n_used = 0
    end do

    if( numB > 0 .and. allocated(input_layer_B%tree%tree_nodes) ) then
       block
         integer(int64) :: numNodesB, kept_edges, chunk, lo_i, hi_i, c_loc, pos_i
         integer(int8), allocatable :: emask(:,:)
         integer(int32) :: gpu_ovf
         integer(int64), allocatable :: tcnt(:), toff(:)
         integer :: nt, t_id, ee
         numNodesB = size(input_layer_B%tree%tree_nodes, kind=int64)
         if( numNodesB > 0 .and. input_layer_B%tree%root_index > 0 .and. gpu_offload_enabled(numA) ) then
            allocate(emask(4, numA), stat=alloc_status)
            if( alloc_status == 0 ) then
               gpu_ovf = 0_int32
               call LayerDeviceEnsure( input_layer_A, input_layer_B )
               call ComputeEdgeSelectGPU(input_layer_B%tree%tree_nodes, numNodesB, &
                    input_layer_B%layer_boxes(1:numB), numB, input_layer_B%tree%root_index, &
                    input_layer_A%layer_boxes(1:numA), numA, topo_op, emask, gpu_ovf)
               call LayerDeviceDone( input_layer_A, input_layer_B )
               if( gpu_ovf == 0_int32 ) then
                  nt = max(1, omp_get_max_threads())
                  if( numA < 65536_int64 ) nt = 1
                  allocate(tcnt(nt), toff(nt))
                  tcnt = 0_int64
                  chunk = (numA + int(nt, int64) - 1_int64) / int(nt, int64)
                  !$omp parallel do if(nt > 1) num_threads(nt) private(t_id, lo_i, hi_i, i, ee, c_loc) schedule(static, 1)
                  do t_id = 1, nt
                     lo_i = int(t_id - 1, int64) * chunk + 1_int64
                     hi_i = min(numA, lo_i + chunk - 1_int64)
                     c_loc = 0_int64
                     do i = lo_i, hi_i
                        do ee = 1, 4
                           if( emask(ee, i) /= 0_int8 ) c_loc = c_loc + 1_int64
                        end do
                     end do
                     tcnt(t_id) = c_loc
                  end do
                  !$omp end parallel do
                  kept_edges = 0_int64
                  do t_id = 1, nt
                     toff(t_id) = kept_edges
                     kept_edges = kept_edges + tcnt(t_id)
                  end do
                  if( kept_edges == 0_int64 ) then
                     call ClearLayer( output_layer )
                     output_layer%layerState = ior( output_layer%layerState, LAYER_STATE_HEAL )
                  else
                     allocate( output_layer%layer_boxes( kept_edges ), stat=alloc_status )
                     if( alloc_status /= 0 ) error stop "ALLOCATION FAILED in CalculateTopologicalEdgeSelect (GPU)"
                     !$omp parallel do if(nt > 1) num_threads(nt) private(t_id, lo_i, hi_i, i, ee, pos_i, abox, ex1, ey1, ex2, ey2, ebox) schedule(static, 1)
                     do t_id = 1, nt
                        if( tcnt(t_id) == 0_int64 ) cycle
                        lo_i = int(t_id - 1, int64) * chunk + 1_int64
                        hi_i = min(numA, lo_i + chunk - 1_int64)
                        pos_i = toff(t_id)
                        do i = lo_i, hi_i
                           abox = input_layer_A%layer_boxes(i)
                           do ee = 1, 4
                              if( emask(ee, i) /= 0_int8 ) then
                                 call edge_from_box(abox, ee, ex1, ey1, ex2, ey2)
                                 call edge_to_box(ex1, ey1, ex2, ey2, ee, ebox)
                                 pos_i = pos_i + 1_int64
                                 output_layer%layer_boxes(pos_i) = ebox
                              end if
                           end do
                        end do
                     end do
                     !$omp end parallel do
                     output_layer%n_used = kept_edges
                     output_layer%n_alloc = kept_edges
                     output_layer%device_resident = .false.
                     output_layer%layerState = LAYER_STATE_NONE
                  end if
                  deallocate(tcnt, toff, emask)
                  do tid = 1, nthreads; call ClearLayer(buffers(tid)); end do
                  return
               end if
               deallocate(emask)
            end if
         end if
       end block
    end if

    if( numB > 0 .and. .not. allocated(input_layer_B%tree%tree_nodes) ) &
         error stop "topological select: operand B has no R-tree"
    if( numB == 0 ) then
       !> purely_*/coinc_* are written per edge: they must be private (were shared -> data race).
       !$omp parallel do private(i,e,tid,abox,ex1,ey1,ex2,ey2,ebox,select_it, &
       !$omp   purely_inside,purely_outside,coinc_in,coinc_out)
       do i=1,numA
          tid = omp_get_thread_num()+1
          abox = input_layer_A%layer_boxes(i)
          do e=1,4
             call edge_from_box(abox,e,ex1,ey1,ex2,ey2)
             call edge_to_box(ex1,ey1,ex2,ey2,e,ebox)
             purely_inside=.false.; purely_outside=.true.; coinc_in=.false.; coinc_out=.false.
             call edge_select_decide(topo_op,purely_inside,purely_outside,coinc_in,coinc_out,select_it)
             if( select_it ) call push_box(ebox,buffers(tid))
          end do
       end do
    else
       root_idx = input_layer_B%tree%root_index
       overflow = 0_int32
       !$omp parallel do schedule(dynamic, 256) private(i,e,tid,abox,ebox,ex1,ey1,ex2,ey2,select_it, &
       !$omp   purely_inside,purely_outside,coinc_in,coinc_out)
       do i=1,numA
          tid = omp_get_thread_num()+1
          abox = input_layer_A%layer_boxes(i)
          do e=1,4
             call edge_from_box(abox,e,ex1,ey1,ex2,ey2)
             call edge_to_box(ex1,ey1,ex2,ey2,e,ebox)
             call classify_edge( abox, e, input_layer_B%tree%tree_nodes, size(input_layer_B%tree%tree_nodes, kind=int64), &
                  input_layer_B%layer_boxes, numB, root_idx, purely_inside, purely_outside, coinc_in, coinc_out, overflow )
             call edge_select_decide(topo_op,purely_inside,purely_outside,coinc_in,coinc_out,select_it)
             if( select_it ) call push_box(ebox,buffers(tid))
          end do
       end do
       if( overflow /= 0_int32 ) call RTreeDfsOverflow('CalculateTopologicalEdgeSelect')
    end if

    output_layer%n_used = sum([ (buffers(i)%n_used, i=1,nthreads) ])
    if( output_layer%n_used == 0 ) then
       do tid=1,nthreads; call ClearLayer(buffers(tid)); end do
       call ClearLayer( output_layer )
       output_layer%layerState = ior(output_layer%layerState,LAYER_STATE_HEAL)
    else
       allocate( output_layer%layer_boxes( output_layer%n_used ), stat=alloc_status )
       if( alloc_status /= 0 ) error stop "ALLOCATION FAILED in CalculateTopologicalEdgeSelect"
       i = 1
       do tid=1,nthreads
          if( buffers(tid)%n_used == 0 ) cycle
          !> Explicit loop: the array-section form made ifx build a stack temporary of
          !> n_used boxes, which overflowed the 8 MB default stack (SIGSEGV) on MW_FLAT poly.
          do k = 1, buffers(tid)%n_used
             output_layer%layer_boxes(i + k - 1) = buffers(tid)%layer_boxes(k)
          end do
          i = i + buffers(tid)%n_used
          call ClearLayer(buffers(tid))
       end do
       output_layer%n_alloc = output_layer%n_used
       output_layer%device_resident = .false.
       output_layer%layerState = LAYER_STATE_NONE
    end if
  end subroutine CalculateTopologicalEdgeSelect

  pure subroutine edge_from_box(b,e,ex1,ey1,ex2,ey2)
    type(Box), intent(in) :: b
    integer, intent(in) :: e ! 1=bottom,2=top,3=left,4=right
    integer(kind=K_COORDINATE_KIND), intent(out) :: ex1,ey1,ex2,ey2
    select case(e)
    case(1); ex1=b%x1; ey1=b%y1; ex2=b%x2; ey2=b%y1
    case(2); ex1=b%x1; ey1=b%y2; ex2=b%x2; ey2=b%y2
    case(3); ex1=b%x1; ey1=b%y1; ex2=b%x1; ey2=b%y2
    case default; ex1=b%x2; ey1=b%y1; ex2=b%x2; ey2=b%y2
    end select
  end subroutine edge_from_box

  pure subroutine edge_to_box(ex1,ey1,ex2,ey2,edir,ebox)
    integer(kind=K_COORDINATE_KIND), intent(in) :: ex1,ey1,ex2,ey2
    integer, intent(in) :: edir
    type(Box), intent(out) :: ebox
    integer(kind=K_COORDINATE_KIND), parameter :: K_MAXC = huge(0_K_COORDINATE_KIND)
    integer(kind=int64) :: x1, x2, y1, y2
    ! Dummies kept for interface compatibility (silences ifx remark #7712)
    associate(unused_ => edir); end associate
    ! Represent edge as 1-unit-thick box, shrunk by 1 at both ends to avoid corner overlap.
    ! Arithmetic in int64 + boundary clamp avoids int32 wrap-around at huge(0_int32).
    if( ey1 == ey2 ) then ! horizontal
       x1 = int(ex1, int64) + 1_int64; x2 = int(ex2, int64) - 1_int64
       if( x2 <= x1 ) then
          x1 = int(ex1, int64); x2 = int(ex2, int64)
          if( x2 <= x1 ) then
             if( x1 < int(K_MAXC, int64) ) then; x2 = x1 + 1_int64; else; x1 = x2 - 1_int64; end if
          end if
       end if
       if( ey1 < K_MAXC ) then
          y1 = int(ey1, int64); y2 = y1 + 1_int64
       else
          y2 = int(ey1, int64); y1 = y2 - 1_int64
       end if
    else ! vertical
       y1 = int(ey1, int64) + 1_int64; y2 = int(ey2, int64) - 1_int64
       if( y2 <= y1 ) then
          y1 = int(ey1, int64); y2 = int(ey2, int64)
          if( y2 <= y1 ) then
             if( y1 < int(K_MAXC, int64) ) then; y2 = y1 + 1_int64; else; y1 = y2 - 1_int64; end if
          end if
       end if
       if( ex1 < K_MAXC ) then
          x1 = int(ex1, int64); x2 = x1 + 1_int64
       else
          x2 = int(ex1, int64); x1 = x2 - 1_int64
       end if
    end if
    ebox%x1 = int(x1, K_COORDINATE_KIND); ebox%x2 = int(x2, K_COORDINATE_KIND)
    ebox%y1 = int(y1, K_COORDINATE_KIND); ebox%y2 = int(y2, K_COORDINATE_KIND)
  end subroutine edge_to_box

  pure subroutine edge_select_decide(topo_op,purely_inside,purely_outside,coinc_in,coinc_out,select_it)
    integer(kind=int64), intent(in) :: topo_op
    logical, intent(in) :: purely_inside,purely_outside,coinc_in,coinc_out
    logical, intent(out) :: select_it
    select case(topo_op)
    case(K_TOPO_INSIDE_EDGE);              select_it = purely_inside
    case(K_TOPO_NOT_INSIDE_EDGE);          select_it = .not. purely_inside
    case(K_TOPO_OUTSIDE_EDGE);             select_it = purely_outside
    case(K_TOPO_NOT_OUTSIDE_EDGE);         select_it = .not. purely_outside
    case(K_TOPO_COINCIDENT_INSIDE_EDGE);   select_it = coinc_in
    case(K_TOPO_NOT_COINCIDENT_INSIDE_EDGE); select_it = .not. coinc_in
    case(K_TOPO_COINCIDENT_OUTSIDE_EDGE);  select_it = coinc_out
    case(K_TOPO_NOT_COINCIDENT_OUTSIDE_EDGE); select_it = .not. coinc_out
    case default; select_it = .false.
    end select
  end subroutine edge_select_decide


end submodule DesignTopoImplModule
