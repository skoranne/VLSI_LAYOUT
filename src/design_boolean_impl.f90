! File   : design_boolean_impl.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: Submodule for core boolean operations (OR, AND, NOT)

submodule (DesignModule) DesignBooleanImplModule
  use iso_fortran_env, only: int32, int64, real64
  use CommonModule
  use GeometryModule
  use RTreeBuilder
  use RTreeBuilderGPU
  use BoxNotNativeModule, only: ComputeNOTNative
  use KernelDumpModule, only: dump_not_input
  use PNumCCModule, only: pnum_cc_impl, K_CC_NATIVE
  use PolygonFractureModule
  use ProfilerModule, only: get_cpu_time, RecordTime, PhaseBegin, PhaseEnd
  use omp_lib
  implicit none

contains

  !> Aliasing guard: `X = X op Y` (the output is one of the inputs). The body frees or
  !> replaces the output while it still reads the inputs, so it computes into a scratch
  !> layer that is then swapped into the output.
  module subroutine CalculateNOT(input_layer_A, input_layer_B, output_layer, preprocess_out, b_needs_heal)
    type(Layer), intent(inout) :: input_layer_A, input_layer_B
    type(Layer), intent(inout) :: output_layer
    logical, intent(in), optional :: preprocess_out, b_needs_heal
    type(Layer) :: scratch
    if( LayersAliased( output_layer, input_layer_A ) .or. LayersAliased( output_layer, input_layer_B ) ) then
       call not_body(input_layer_A, input_layer_B, scratch, preprocess_out, b_needs_heal)
       call swap_layer( output_layer, scratch, .false. )
       call ClearLayer( scratch )
    else
       call not_body(input_layer_A, input_layer_B, output_layer, preprocess_out, b_needs_heal)
    end if
  end subroutine CalculateNOT

  !> Aliasing guard: `X = X op Y` (the output is one of the inputs). The body frees or
  !> replaces the output while it still reads the inputs, so it computes into a scratch
  !> layer that is then swapped into the output.
  module subroutine CalculateAND(input_layer_A, input_layer_B, output_layer, preprocess_out)
    type(Layer), intent(inout) :: input_layer_A, input_layer_B
    type(Layer), intent(inout) :: output_layer
    logical, intent(in), optional :: preprocess_out
    type(Layer) :: scratch
    if( LayersAliased( output_layer, input_layer_A ) .or. LayersAliased( output_layer, input_layer_B ) ) then
       call and_body(input_layer_A, input_layer_B, scratch, preprocess_out)
       call swap_layer( output_layer, scratch, .false. )
       call ClearLayer( scratch )
    else
       call and_body(input_layer_A, input_layer_B, output_layer, preprocess_out)
    end if
  end subroutine CalculateAND

  module subroutine CalculateOR( input_layer_A, input_layer_B, output_layer )
    type(Layer), intent(inout) :: input_layer_A, input_layer_B
    type(Layer), intent(inout) :: output_layer
    integer :: alloc_status
    integer(kind=int64) :: nA, nB, nTot

    nA = input_layer_A%n_used
    nB = input_layer_B%n_used
    nTot = nA + nB

    if( nTot == 0 ) then
       call ClearLayer( output_layer )
       return
    end if

    !> Gather into a local array first: the output may be the same layer as A or B
    !> (`X = X + Y`), so it must not be freed before the inputs are read. Explicit
    !> loops: the array-section assignments made ifx build a stack temporary of the
    !> whole layer (the same pattern overflowed the 8 MB stack in the edge selectors).
    block
      type(Box), allocatable :: merged(:)
      integer(kind=int64) :: k
      allocate( merged( nTot ), stat=alloc_status )
      if( alloc_status /= 0 ) error stop "ALLOCATION FAILED in CalculateOR"
      !$omp parallel do schedule(static) if(nA >= 65536)
      do k = 1, nA
         merged(k) = input_layer_A%layer_boxes(k)
      end do
      !$omp parallel do schedule(static) if(nB >= 65536)
      do k = 1, nB
         merged(nA + k) = input_layer_B%layer_boxes(k)
      end do
      call ClearLayer( output_layer )
      call move_alloc( from=merged, to=output_layer%layer_boxes )
    end block
    output_layer%n_used = nTot
    output_layer%n_alloc = nTot
    output_layer%layerState = LAYER_STATE_NONE
    call PreprocessLayer( output_layer )
  end subroutine CalculateOR

  subroutine and_body( input_layer_A, input_layer_B, output_layer, preprocess_out )
    type(Layer), intent(inout) :: input_layer_A, input_layer_B
    type(Layer), intent(inout) :: output_layer
    logical, intent(in), optional :: preprocess_out
    real(kind=real64) :: t_start
    integer(kind=int64) :: num_boxesA, num_boxesB, num_boxesC, numNodesB
    integer(kind=int64) :: i, j
    type(Layer), allocatable :: buffers(:)
    integer :: nthreads, tid, alloc_status
    integer(kind=int32) :: gpu_overflow
    integer(kind=int64), parameter :: K_INIT_BOX_COUNT = 4096
    logical :: use_gpu, swap_ab, has_tree_A, has_tree_B, tree_is_A, do_pre_out
    integer(kind=int64) :: numNodesA

    if (profiling_enabled) t_start = get_cpu_time()
    do_pre_out = .true.
    if (present(preprocess_out)) do_pre_out = preprocess_out

    !> Sequential healing (keeps full OpenMP team available inside Heal/OMT/RTree).
    !> Only one operand needs an R-tree; neither operand needs PNum for AND.
    call EnsureLayerHealed( input_layer_A )
    call EnsureLayerHealed( input_layer_B )

    num_boxesA = input_layer_A%n_used
    num_boxesB = input_layer_B%n_used
    if (num_boxesA == 0 .or. num_boxesB == 0) then
       call ClearLayer(output_layer)
       output_layer%layerState = ior(output_layer%layerState, LAYER_STATE_HEAL)
       if (profiling_enabled) call RecordTime("CalculateAND", get_cpu_time() - t_start)
       return
    end if

    has_tree_A = (.not. NeedsRTree(input_layer_A)) .and. allocated(input_layer_A%tree%tree_nodes)
    if (has_tree_A) has_tree_A = (size(input_layer_A%tree%tree_nodes, kind=int64) > 0 .and. input_layer_A%tree%root_index > 0)
    has_tree_B = (.not. NeedsRTree(input_layer_B)) .and. allocated(input_layer_B%tree%tree_nodes)
    if (has_tree_B) has_tree_B = (size(input_layer_B%tree%tree_nodes, kind=int64) > 0 .and. input_layer_B%tree%root_index > 0)

    if (has_tree_A .and. .not. has_tree_B) then
       tree_is_A = .true.
    else if (has_tree_B .and. .not. has_tree_A) then
       tree_is_A = .false.
    else if (has_tree_A .and. has_tree_B) then
       tree_is_A = (num_boxesA < num_boxesB)
    else if (num_boxesA < num_boxesB) then
       call EnsureLayerRTree( input_layer_A )
       tree_is_A = .true.
    else
       call EnsureLayerRTree( input_layer_B )
       tree_is_A = .false.
    end if

    use_gpu = .false.
    swap_ab = tree_is_A
    if (gpu_offload_enabled(min(num_boxesA, num_boxesB))) then
       if (tree_is_A .and. allocated(input_layer_A%tree%tree_nodes)) then
          numNodesA = size(input_layer_A%tree%tree_nodes, kind=int64)
          if (numNodesA > 0 .and. input_layer_A%tree%root_index > 0) then
             use_gpu = .true.
             swap_ab = .true.
          end if
       else if (.not. tree_is_A .and. allocated(input_layer_B%tree%tree_nodes)) then
          numNodesB = size(input_layer_B%tree%tree_nodes, kind=int64)
          if (numNodesB > 0 .and. input_layer_B%tree%root_index > 0) then
             use_gpu = .true.
             swap_ab = .false.
          end if
       end if
    end if

    if (use_gpu) then
       gpu_overflow = 0_int32
       ! Output buffer is replaced (intent(out) allocatable): clear all stale state/payloads first,
       ! then make both operands (boxes + tree) resident / revalidate them for this GPU scope.
       call ClearLayer(output_layer)
       call LayerDeviceEnsure(input_layer_A, input_layer_B)
       if (swap_ab) then
          call ComputeANDPairsGPU(input_layer_A%tree%tree_nodes, numNodesA, &
               input_layer_A%layer_boxes(1:num_boxesA), num_boxesA, input_layer_A%tree%root_index, &
               input_layer_B%layer_boxes(1:num_boxesB), num_boxesB, output_layer%layer_boxes, num_boxesC, gpu_overflow)
       else
          call ComputeANDPairsGPU(input_layer_B%tree%tree_nodes, numNodesB, &
               input_layer_B%layer_boxes(1:num_boxesB), num_boxesB, input_layer_B%tree%root_index, &
               input_layer_A%layer_boxes(1:num_boxesA), num_boxesA, output_layer%layer_boxes, num_boxesC, gpu_overflow)
       end if
       call LayerDeviceDone(input_layer_A, input_layer_B)
       if (gpu_overflow == 0_int32) then
          output_layer%n_used = num_boxesC
          output_layer%n_alloc = size(output_layer%layer_boxes, kind=int64)
          output_layer%device_resident = .false.
          output_layer%layerState = LAYER_STATE_HEAL
          if (do_pre_out) call PreprocessLayer(output_layer)
          if (profiling_enabled) call RecordTime("CalculateAND", get_cpu_time() - t_start)
          return
       end if
       ! If GPU stack overflowed or allocation failed, cleanly fall through to CPU direct-DFS
       if (allocated(output_layer%layer_boxes)) deallocate(output_layer%layer_boxes)
    end if

    !> CPU fallback (multithreaded direct RTree DFS; avoids 512 KB leafboxes stack array & 65536-leaf cap)
    nthreads = max(1, omp_get_max_threads())
    allocate(buffers(nthreads))
    do i=1,nthreads
       allocate(buffers(i)%layer_boxes(K_INIT_BOX_COUNT))
       buffers(i)%n_alloc = K_INIT_BOX_COUNT
       buffers(i)%n_used = 0
    end do
    if (tree_is_A) then
       call and_cpu_query(input_layer_B%layer_boxes, num_boxesB, &
            input_layer_A%layer_boxes, num_boxesA, &
            input_layer_A%tree%tree_nodes, input_layer_A%tree%root_index, buffers)
    else
       call and_cpu_query(input_layer_A%layer_boxes, num_boxesA, &
            input_layer_B%layer_boxes, num_boxesB, &
            input_layer_B%tree%tree_nodes, input_layer_B%tree%root_index, buffers)
    end if

    num_boxesC = sum([ (buffers(i)%n_used, i=1,nthreads) ])
    call ClearLayer( output_layer )
    allocate( output_layer%layer_boxes( num_boxesC ), stat=alloc_status )
    if( alloc_status /= 0 ) then
       error stop "ALLOCATION FAILED in CalculateAND"
    end if
    !> num_boxesC is the sum of the per-thread counts, so the copies below cannot overrun
    !> (the former capacity checks with `error stop` were unreachable and are gone).
    i = 1
    do tid = 1, nthreads
       if( buffers(tid)%n_used == 0 ) cycle
       do j = 1, buffers(tid)%n_used
          output_layer%layer_boxes(i + j - 1) = buffers(tid)%layer_boxes(j)
       end do
       i = i + buffers(tid)%n_used
       call ClearLayer( buffers(tid) )
    end do
    output_layer%n_used = num_boxesC
    output_layer%n_alloc = num_boxesC
    output_layer%device_resident = .false.
    output_layer%layerState = LAYER_STATE_HEAL
    if (do_pre_out) call PreprocessLayer( output_layer )

    if (profiling_enabled) call RecordTime("CalculateAND", get_cpu_time() - t_start)
  contains

    subroutine and_cpu_query(q_boxes, n_q, t_boxes, n_t, t_nodes, r_idx, bufs)
      type(Box), intent(in) :: q_boxes(:), t_boxes(:)
      integer(kind=int64), intent(in) :: n_q, n_t, r_idx
      type(RTreeNode), intent(in) :: t_nodes(:)
      type(Layer), intent(inout) :: bufs(:)
      integer(kind=int64) :: dfs_stack(K_RTREE_DFS_STACK)
      integer(kind=int64) :: sp, lo, hi, qi, tk
      integer :: ltid
      logical :: got, ovf, any_ovf
      type(Box) :: boxQ, boxT, tmpB

      any_ovf = .false.
      !$omp parallel do schedule(dynamic, 256) private(dfs_stack, sp, lo, hi, qi, tk, ltid, boxQ, boxT, tmpB, got, ovf) &
      !$omp reduction(.or.:any_ovf)
      do qi = 1, n_q
         ltid = omp_get_thread_num() + 1
         boxQ = q_boxes(qi)
         if (size(t_nodes) == 0) then
            sp = 0; lo = 1; hi = n_t
            got = .true.
         else
            ovf = .false.
            call RTreeQueryStart(t_nodes, r_idx, boxQ, .false., dfs_stack, sp)
            call RTreeQueryNextLeaf(t_nodes, boxQ, .false., dfs_stack, sp, lo, hi, got, ovf)
         end if
         do while (got)
            do tk = lo, min(hi, n_t)
               boxT = t_boxes(tk)
               if (boxQ%x1 < boxT%x2 .and. boxQ%x2 > boxT%x1 .and. &
                   boxQ%y1 < boxT%y2 .and. boxQ%y2 > boxT%y1) then
                  tmpB%x1 = max(boxQ%x1, boxT%x1)
                  tmpB%y1 = max(boxQ%y1, boxT%y1)
                  tmpB%x2 = min(boxQ%x2, boxT%x2)
                  tmpB%y2 = min(boxQ%y2, boxT%y2)
                  call push_box(tmpB, bufs(ltid))
               end if
            end do
            if (size(t_nodes) == 0) exit
            call RTreeQueryNextLeaf(t_nodes, boxQ, .false., dfs_stack, sp, lo, hi, got, ovf)
         end do
         if (size(t_nodes) /= 0) then
            if (ovf) any_ovf = .true.
         end if
      end do
      if (any_ovf) call RTreeDfsOverflow('CalculateAND')
    end subroutine and_cpu_query
  end subroutine and_body

  !> Direct multithreaded R-Tree box-subtraction algorithm for A NOT B
#if defined(__APPLE__) && defined(__INTEL_COMPILER)
  !> ifort 2022.2 on macOS: the parallel R-tree subtraction below aborts when it
  !> frees its per-thread buffers ("allocatable array is not allocated" or a
  !> segmentation fault, also with unmodified sources), so this platform keeps
  !> the scanline formulation  A NOT B = A AND complement(B within bbox(A)).
  subroutine not_body( input_layer_A, input_layer_B, output_layer, preprocess_out, b_needs_heal )
    type(Layer), intent(inout) :: input_layer_A, input_layer_B
    type(Layer), intent(inout) :: output_layer
    logical, intent(in), optional :: preprocess_out, b_needs_heal
    type(XYTracker), allocatable :: trackers(:)
    type(Box) :: bboxA
    type(Layer) :: temp_layer
    real(kind=real64) :: t_start
    logical :: do_pre_out

    if (profiling_enabled) t_start = get_cpu_time()
    do_pre_out = .true.
    if (present(preprocess_out)) do_pre_out = preprocess_out
    if (present(b_needs_heal)) then
       ! macOS scanline path always preprocesses B
    end if
    call PreprocessLayer( input_layer_A )
    call PreprocessLayer( input_layer_B )

    if (input_layer_A%n_used == 0) then
       call ClearLayer(output_layer)
    else if (input_layer_B%n_used == 0) then
       call CopyLayer(output_layer, input_layer_A)
    else
       bboxA = mbr_of_array( input_layer_A%layer_boxes, input_layer_A%n_used )
       call generate_trackers( input_layer_B%layer_boxes(1:input_layer_B%n_used), bboxA, trackers )
       call scanline_fracture(trackers, temp_layer%layer_boxes)
       call LayerMark( temp_layer, LAYER_STATE_HEAL )
       temp_layer%n_used = size( temp_layer%layer_boxes, kind=int64 )
       temp_layer%n_alloc = temp_layer%n_used
       call CalculateAND( input_layer_A, temp_layer, output_layer, preprocess_out=do_pre_out )
       call ClearLayer( temp_layer )
    end if
    if (profiling_enabled) call RecordTime("CalculateNOT", get_cpu_time() - t_start)
  end subroutine not_body
#else
  subroutine not_body( input_layer_A, input_layer_B, output_layer, preprocess_out, b_needs_heal )
    type(Layer), intent(inout) :: input_layer_A, input_layer_B
    type(Layer), intent(inout) :: output_layer
    logical, intent(in), optional :: preprocess_out, b_needs_heal
    real(kind=real64) :: t_start
    integer(kind=int64) :: num_boxesA, num_boxesB, num_boxesC
    integer(kind=int64), parameter :: K_INIT_BOX_COUNT = 4096
    integer(kind=int64), parameter :: K_INIT_FRAG_CAP = 64
    integer(kind=int64) :: dfs_stack(K_RTREE_DFS_STACK)
    integer(kind=int64) :: sp, lo, c_end, root_idx
    integer(kind=int64) :: i, j, k, m, n_frags, n_next, cur_buf
    logical :: changed
    integer(kind=int64) :: init_cap, offset
    integer(kind=int64), allocatable :: offsets(:)
    type(Layer), allocatable :: buffers(:)
    type(Box), allocatable :: frag_a(:), frag_b(:)
    type(Box) :: boxA, boxB, root_mbr, remB
    integer(kind=K_COORDINATE_KIND) :: rem_x1, rem_y1, rem_x2, rem_y2
    logical :: got, ovf, any_ovf
    integer :: nthreads, tid, alloc_status, sched_chunk
    logical :: has_tree, use_gpu_not, do_pre_out, heal_b
    ! GPU path (ComputeNOTGPU): its output plus the A boxes it hands back for CPU recompute
    type(Box), allocatable :: gpu_out(:)
    integer(kind=int64), allocatable :: fallback(:)
    integer(kind=int64) :: gpu_count, n_fallback, n_work, ii, numNodesB
    integer(kind=int32) :: gpu_status
    real(kind=real64) :: tp

    if (profiling_enabled) t_start = get_cpu_time()
    do_pre_out = .true.
    if (present(preprocess_out)) do_pre_out = preprocess_out
    heal_b = .true.
    if (present(b_needs_heal)) heal_b = b_needs_heal

    !> A only needs HEAL (streamed linearly); B needs SORT+RTREE (queried); neither needs PNum.
    !> Set subtraction A \ (U b_j) is exact even when B's boxes overlap (heal_b = .false.).
    call EnsureLayerHealed( input_layer_A )
    if (heal_b) call EnsureLayerHealed( input_layer_B )

    num_boxesA = input_layer_A%n_used
    num_boxesB = input_layer_B%n_used

    if (num_boxesA == 0) then
       call ClearLayer(output_layer)
       call LayerMark( output_layer, LAYER_STATE_HEAL )
       if (profiling_enabled) call RecordTime("CalculateNOT", get_cpu_time() - t_start)
       return
    end if
    if (num_boxesB == 0) then
       call CopyLayer(output_layer, input_layer_A)
       if (do_pre_out) call PreprocessLayer(output_layer)
       if (profiling_enabled) call RecordTime("CalculateNOT", get_cpu_time() - t_start)
       return
    end if

    call EnsureLayerRTree( input_layer_B, heal=heal_b )
    num_boxesB = input_layer_B%n_used
    if (num_boxesB == 0) then
       call CopyLayer(output_layer, input_layer_A)
       if (do_pre_out) call PreprocessLayer(output_layer)
       if (profiling_enabled) call RecordTime("CalculateNOT", get_cpu_time() - t_start)
       return
    end if

    root_idx = input_layer_B%tree%root_index
    has_tree = allocated(input_layer_B%tree%tree_nodes)
    if (has_tree) then
       has_tree = (size(input_layer_B%tree%tree_nodes) > 0 .and. root_idx > 0)
    end if
    if (has_tree) root_mbr = input_layer_B%tree%tree_nodes(root_idx)%mbr

    !> GPU path: every A box is processed by ComputeNOTGPU; boxes it cannot finish within its
    !> fixed fragment/stack budget come back in fallback(:) and go through the CPU loop below.
    gpu_count = 0_int64
    n_fallback = 0_int64
    use_gpu_not = .false.
    if (has_tree) use_gpu_not = gpu_offload_enabled(num_boxesA)
    if (use_gpu_not) then
       numNodesB = size(input_layer_B%tree%tree_nodes, kind=int64)
       call LayerDeviceRelease(output_layer)
       call LayerDeviceEnsure(input_layer_A, input_layer_B)
       tp = PhaseBegin('not.gpu')
       call dump_not_input(input_layer_B%tree%tree_nodes, numNodesB, input_layer_B%layer_boxes(1:num_boxesB), &
            num_boxesB, root_idx, input_layer_A%layer_boxes(1:num_boxesA), num_boxesA)
       if (pnum_cc_impl() == K_CC_NATIVE) then
          ! MAGPARSER_KERNEL_IMPL=native: CUDA/HIP port of the same kernel (box_not_gpu.cu)
          call ComputeNOTNative(input_layer_B%tree%tree_nodes, numNodesB, input_layer_B%layer_boxes(1:num_boxesB), &
               num_boxesB, root_idx, input_layer_A%layer_boxes(1:num_boxesA), num_boxesA, &
               gpu_out, gpu_count, fallback, n_fallback, gpu_status)
       else
          call ComputeNOTGPU(input_layer_B%tree%tree_nodes, numNodesB, input_layer_B%layer_boxes(1:num_boxesB), &
               num_boxesB, root_idx, input_layer_A%layer_boxes(1:num_boxesA), num_boxesA, &
               gpu_out, gpu_count, fallback, n_fallback, gpu_status)
       end if
       call PhaseEnd('not.gpu', tp, num_boxesA)
       call LayerDeviceDone(input_layer_A, input_layer_B)
       if (gpu_status /= 0_int32) then
          use_gpu_not = .false.
          gpu_count = 0_int64
          n_fallback = 0_int64
          if (allocated(gpu_out)) deallocate(gpu_out)
       end if
    end if
    if (use_gpu_not) then
       n_work = n_fallback
       tp = PhaseBegin('not.cpu_fallback')
    else
       n_work = num_boxesA
       tp = PhaseBegin('not.cpu')
    end if

    any_ovf = .false.
    nthreads = max(1, omp_get_max_threads())
    !> Nothing came back from the GPU for the CPU (the usual case): one empty buffer and no thread
    !> team, instead of a buffer per thread and two parallel regions for no work.
    if (use_gpu_not .and. n_work == 0_int64) nthreads = 1
    !> The GPU fallback list holds only the heavy A boxes (too many fragments for the kernel's
    !> fixed budget), often adjacent: chunks of 256 handed a few threads all the work (small
    !> SDT FRAMENOT/SIZE: fallback took 2x the whole CPU NOT). Hand them out one at a time.
    sched_chunk = 256
    if (use_gpu_not) sched_chunk = 1
    allocate(buffers(nthreads))
    init_cap = max(K_INIT_BOX_COUNT, n_work / int(nthreads, kind=int64) + 1024_int64)
    if (n_work == 0_int64) init_cap = 1_int64
    do i = 1, nthreads
       allocate(buffers(i)%layer_boxes(init_cap))
       buffers(i)%n_alloc = init_cap
       buffers(i)%n_used = 0
    end do

    if (n_work > 0_int64) then
    !$omp parallel default(shared) &
    !$omp private(dfs_stack, sp, lo, c_end, i, ii, k, m, tid, got, ovf, remB, &
    !$omp         boxA, boxB, frag_a, frag_b, &
    !$omp         n_frags, n_next, cur_buf, changed, rem_x1, rem_y1, rem_x2, rem_y2) &
    !$omp reduction(.or.:any_ovf)
    tid = omp_get_thread_num() + 1
    allocate(frag_a(K_INIT_FRAG_CAP), frag_b(K_INIT_FRAG_CAP))

    !$omp do schedule(dynamic, sched_chunk)
    over_all_boxes: do ii = 1, n_work
       if (use_gpu_not) then
          i = fallback(ii)
       else
          i = ii
       end if
       boxA = input_layer_A%layer_boxes(i)

       if (.not. has_tree) then
          n_frags = 1
          cur_buf = 1
          frag_a(1) = boxA
          rem_x1 = boxA%x1; rem_y1 = boxA%y1; rem_x2 = boxA%x2; rem_y2 = boxA%y2
          do k = 1, num_boxesB
             boxB = input_layer_B%layer_boxes(k)
             if (rem_x1 < boxB%x2 .and. rem_x2 > boxB%x1 .and. &
                 rem_y1 < boxB%y2 .and. rem_y2 > boxB%y1) then
                if (cur_buf == 1) then
                   call subtract_box_from_frags(boxB, frag_a, n_frags, frag_b, n_next, rem_x1, rem_y1, rem_x2, rem_y2, changed)
                   if (changed) then
                      n_frags = n_next
                      cur_buf = 2
                   end if
                else
                   call subtract_box_from_frags(boxB, frag_b, n_frags, frag_a, n_next, rem_x1, rem_y1, rem_x2, rem_y2, changed)
                   if (changed) then
                      n_frags = n_next
                      cur_buf = 1
                   end if
                end if
                if (n_frags == 0) exit
             end if
          end do
          if (cur_buf == 1) then
             do m = 1, n_frags
                call push_box(frag_a(m), buffers(tid))
             end do
          else
             do m = 1, n_frags
                call push_box(frag_b(m), buffers(tid))
             end do
          end if
          cycle over_all_boxes
       end if

       ! Quick accept if boxA is completely outside B's root MBR
       if (boxA%x1 >= root_mbr%x2 .or. boxA%x2 <= root_mbr%x1 .or. &
           boxA%y1 >= root_mbr%y2 .or. boxA%y2 <= root_mbr%y1) then
          call push_box(boxA, buffers(tid))
          cycle over_all_boxes
       end if

       n_frags = 1
       cur_buf = 1
       frag_a(1) = boxA
       rem_x1 = boxA%x1; rem_y1 = boxA%y1; rem_x2 = boxA%x2; rem_y2 = boxA%y2

       remB%x1 = rem_x1; remB%y1 = rem_y1; remB%x2 = rem_x2; remB%y2 = rem_y2
       ovf = .false.
       call RTreeQueryStart(input_layer_B%tree%tree_nodes, root_idx, remB, .false., dfs_stack, sp)
       dfs_loop: do
          !> the query box shrinks to the remaining fragments' bbox as B boxes are subtracted
          remB%x1 = rem_x1; remB%y1 = rem_y1; remB%x2 = rem_x2; remB%y2 = rem_y2
          call RTreeQueryNextLeaf(input_layer_B%tree%tree_nodes, remB, .false., dfs_stack, sp, &
               lo, c_end, got, ovf)
          if (.not. got) exit dfs_loop
          c_end = min(c_end, num_boxesB)
          do k = lo, c_end
             boxB = input_layer_B%layer_boxes(k)
             if (rem_x1 < boxB%x2 .and. rem_x2 > boxB%x1 .and. &
                 rem_y1 < boxB%y2 .and. rem_y2 > boxB%y1) then
                if (cur_buf == 1) then
                   call subtract_box_from_frags(boxB, frag_a, n_frags, frag_b, n_next, rem_x1, rem_y1, rem_x2, rem_y2, changed)
                   if (changed) then
                      n_frags = n_next
                      cur_buf = 2
                   end if
                else
                   call subtract_box_from_frags(boxB, frag_b, n_frags, frag_a, n_next, rem_x1, rem_y1, rem_x2, rem_y2, changed)
                   if (changed) then
                      n_frags = n_next
                      cur_buf = 1
                   end if
                end if
                if (n_frags == 0) exit dfs_loop
             end if
          end do
       end do dfs_loop
       !> never drop a subtree: a silently skipped B box would leave area in A-B
       if (ovf) any_ovf = .true.

       if (n_frags > 0) then
          if (cur_buf == 1) then
             do m = 1, n_frags
                call push_box(frag_a(m), buffers(tid))
             end do
          else
             do m = 1, n_frags
                call push_box(frag_b(m), buffers(tid))
             end do
          end if
       end if
    end do over_all_boxes
    !$omp end do

    deallocate(frag_a, frag_b)
    !$omp end parallel
    end if
    if (any_ovf) call RTreeDfsOverflow('CalculateNOT')

    num_boxesC = gpu_count + sum([ (buffers(i)%n_used, i=1,nthreads) ])
    if (use_gpu_not) then
       call PhaseEnd('not.cpu_fallback', tp, n_fallback)
    else
       call PhaseEnd('not.cpu', tp, num_boxesA)
    end if
    call ClearLayer(output_layer)

    if (num_boxesC == 0) then
       if (allocated(gpu_out)) deallocate(gpu_out)
       do tid = 1, nthreads
          call ClearLayer(buffers(tid))
       end do
       deallocate(buffers)
       output_layer%n_used = 0
       output_layer%n_alloc = 0
       output_layer%layerState = LAYER_STATE_EVERYTHING
       if (profiling_enabled) call RecordTime("CalculateNOT", get_cpu_time() - t_start)
       return
    end if

    if (gpu_count > 0 .and. gpu_count == num_boxesC .and. size(gpu_out, kind=int64) == gpu_count) then
       call move_alloc(from=gpu_out, to=output_layer%layer_boxes)   !> no CPU fallback output: no copy
    else
       allocate(output_layer%layer_boxes(num_boxesC), stat=alloc_status)
       if (alloc_status /= 0) error stop "ALLOCATION FAILED in CalculateNOT"
       if (gpu_count > 0) output_layer%layer_boxes(1:gpu_count) = gpu_out(1:gpu_count)
    end if
    if (allocated(gpu_out)) deallocate(gpu_out)

    allocate(offsets(nthreads))
    offset = gpu_count + 1
    do tid = 1, nthreads
       offsets(tid) = offset
       offset = offset + buffers(tid)%n_used
    end do

    !$omp parallel do default(shared) private(tid, j, offset) schedule(static, 1) if(nthreads > 1)
    do tid = 1, nthreads
       if (buffers(tid)%n_used == 0) cycle
       offset = offsets(tid)
       do j = 1, buffers(tid)%n_used
          output_layer%layer_boxes(offset + j - 1) = buffers(tid)%layer_boxes(j)
       end do
       call ClearLayer(buffers(tid))
    end do
    !$omp end parallel do
    deallocate(offsets, buffers)

    output_layer%n_used = num_boxesC
    output_layer%n_alloc = num_boxesC
    output_layer%layerState = LAYER_STATE_HEAL
    if (do_pre_out) call PreprocessLayer( output_layer )

    if (profiling_enabled) call RecordTime("CalculateNOT", get_cpu_time() - t_start)
  contains

    subroutine subtract_box_from_frags(clip, src, n_src, dst, n_dst, rx1, ry1, rx2, ry2, did_clip)
      type(Box), intent(in) :: clip
      type(Box), intent(in) :: src(:)
      integer(kind=int64), intent(in) :: n_src
      type(Box), allocatable, intent(inout) :: dst(:)
      integer(kind=int64), intent(out) :: n_dst
      integer(kind=K_COORDINATE_KIND), intent(inout) :: rx1, ry1, rx2, ry2
      logical, intent(out) :: did_clip
      integer(kind=int64) :: idx, cap, new_cap
      integer(kind=K_COORDINATE_KIND) :: fx1, fy1, fx2, fy2, ix1, iy1, ix2, iy2
      type(Box), allocatable :: tmp(:)

      did_clip = .false.
      ! Fast path: single fragment completely covered by clip
      if (n_src == 1) then
         if (clip%x1 <= src(1)%x1 .and. clip%x2 >= src(1)%x2 .and. &
             clip%y1 <= src(1)%y1 .and. clip%y2 >= src(1)%y2) then
            n_dst = 0
            did_clip = .true.
            return
         end if
         if (src(1)%x1 >= clip%x2 .or. src(1)%x2 <= clip%x1 .or. &
             src(1)%y1 >= clip%y2 .or. src(1)%y2 <= clip%y1) then
            n_dst = 1
            return
         end if
      else
         ! Skip copying and bbox rescan when clip misses every fragment
         do idx = 1, n_src
            if (src(idx)%x1 < clip%x2 .and. src(idx)%x2 > clip%x1 .and. &
                src(idx)%y1 < clip%y2 .and. src(idx)%y2 > clip%y1) then
               did_clip = .true.
               exit
            end if
         end do
         if (.not. did_clip) then
            n_dst = n_src
            return
         end if
      end if

      did_clip = .true.
      n_dst = 0
      cap = size(dst, kind=int64)
      do idx = 1, n_src
         fx1 = src(idx)%x1; fy1 = src(idx)%y1
         fx2 = src(idx)%x2; fy2 = src(idx)%y2

         if (fx1 >= clip%x2 .or. fx2 <= clip%x1 .or. &
             fy1 >= clip%y2 .or. fy2 <= clip%y1) then
            if (n_dst + 1 > cap) then
               new_cap = max(cap * 2_int64, n_dst + 4_int64)
               allocate(tmp(new_cap))
               if (n_dst > 0) tmp(1:n_dst) = dst(1:n_dst)
               call move_alloc(tmp, dst)
               cap = new_cap
            end if
            n_dst = n_dst + 1
            dst(n_dst) = src(idx)
         else
            if (n_dst + 4 > cap) then
               new_cap = max(cap * 2_int64, n_dst + 4_int64)
               allocate(tmp(new_cap))
               if (n_dst > 0) tmp(1:n_dst) = dst(1:n_dst)
               call move_alloc(tmp, dst)
               cap = new_cap
            end if
            ix1 = max(fx1, clip%x1); iy1 = max(fy1, clip%y1)
            ix2 = min(fx2, clip%x2); iy2 = min(fy2, clip%y2)
            if (fx1 < ix1) then
               n_dst = n_dst + 1
               dst(n_dst)%x1 = fx1; dst(n_dst)%y1 = fy1
               dst(n_dst)%x2 = ix1; dst(n_dst)%y2 = fy2
            end if
            if (fx2 > ix2) then
               n_dst = n_dst + 1
               dst(n_dst)%x1 = ix2; dst(n_dst)%y1 = fy1
               dst(n_dst)%x2 = fx2; dst(n_dst)%y2 = fy2
            end if
            if (fy1 < iy1) then
               n_dst = n_dst + 1
               dst(n_dst)%x1 = ix1; dst(n_dst)%y1 = fy1
               dst(n_dst)%x2 = ix2; dst(n_dst)%y2 = iy1
            end if
            if (fy2 > iy2) then
               n_dst = n_dst + 1
               dst(n_dst)%x1 = ix1; dst(n_dst)%y1 = iy2
               dst(n_dst)%x2 = ix2; dst(n_dst)%y2 = fy2
            end if
         end if
      end do

      if (n_dst > 0) then
         rx1 = dst(1)%x1; ry1 = dst(1)%y1
         rx2 = dst(1)%x2; ry2 = dst(1)%y2
         do idx = 2, n_dst
            rx1 = min(rx1, dst(idx)%x1)
            ry1 = min(ry1, dst(idx)%y1)
            rx2 = max(rx2, dst(idx)%x2)
            ry2 = max(ry2, dst(idx)%y2)
         end do
      end if
    end subroutine subtract_box_from_frags

  end subroutine not_body
#endif

end submodule DesignBooleanImplModule
