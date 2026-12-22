! File    : pnummerge.f90
! Author  : Sandeep Koranne (C) All rights reserved.
! Purpose : OpenMP example for complex reduction
!In modern Fortran I am writing a function ST(boxes) which find pairwise intersection of
! box 'i' with 'j' and then uses an UnionFind data structure function called merge(i,j)
!to merge the indices together. The problem is that the pairwise intersection is happening
!inside a OpenMP parallel for do loop; how can I synchronize the merge(i,j) without using
!atomics or copying the whole unionfind array for each thread and merging a reduction later.
!Is there any better idea for this ?

module PNumMergeModule
  use ProfilerModule, only: PhaseBegin, PhaseEnd
  use iso_fortran_env, only : int32, int64, real64
  use CommonModule
  use GeometryModule
  use RTreeBuilder
  use RTreeBuilderGPU, only: gpu_offload_enabled, ComputeMergeEdgesGPU
  use PNumCCModule, only: pnum_cc_label, pnum_cc_impl, K_CC_SERIAL
  use KernelDumpModule, only: dump_cc_input
  use DataStructuresModule
  use Utilities
  use omp_lib
  implicit none
#include "omp_requires.inc"
  ! Explicitly define what is exposed to the rest of the program
  private
  public :: EdgeBuffer, init_buffer, push_edge, PerformMerge, FindSingletonsCPU, ComputeInteractionsCPU,&
       PerformMergeWithOverlapDetection
  type :: EdgeBuffer
     integer(8), allocatable :: pairs(:,:) ! 2 x Capacity
     integer(8) :: count
     integer(8) :: capacity
  end type EdgeBuffer
  type :: IntBuffer
     integer(kind=int64), allocatable :: data(:)
     integer(kind=int64) :: count
  end type IntBuffer

contains

  subroutine init_int_buffer(buf, initial_capacity)
    type(IntBuffer), intent(out) :: buf
    integer(kind=int64), intent(in) :: initial_capacity
    allocate(buf%data(initial_capacity))
    buf%count = 0
  end subroutine init_int_buffer

  subroutine push_int(buf, val)
    type(IntBuffer), intent(inout) :: buf
    integer(kind=int64), intent(in) :: val
    integer(kind=int64), allocatable :: temp(:)

    if (buf%count == size(buf%data, kind=int64)) then
       ! Double the capacity when full
       allocate(temp(size(buf%data, kind=int64) * 2))
       temp(1:buf%count) = buf%data(1:buf%count)
       call move_alloc(temp, buf%data)
    end if
    buf%count = buf%count + 1
    buf%data(buf%count) = val
  end subroutine push_int

  ! ---------------------------------------------------------
  ! Initializes the thread-local edge buffer
  ! ---------------------------------------------------------
  subroutine init_buffer(buffer, initial_capacity)
    type(EdgeBuffer), intent(out) :: buffer
    integer(8), intent(in) :: initial_capacity

    buffer%capacity = initial_capacity
    buffer%count = 0

    ! Fix the first dimension to 2 here
    allocate(buffer%pairs(2, buffer%capacity))
  end subroutine init_buffer
  subroutine push_edge(buffer, i, j)
    type(EdgeBuffer), intent(inout) :: buffer
    integer(8), intent(in) :: i, j

    integer(8) :: new_capacity
    integer(8), allocatable :: temp_pairs(:,:)

    ! 1. Check if the buffer has reached its capacity limit
    if (buffer%count == buffer%capacity) then
       ! Standard geometric growth to maintain O(1) amortized insertion
       new_capacity = buffer%capacity * 2
       ! Allocate a temporary array with the new capacity
       allocate(temp_pairs(2, new_capacity))
       ! Copy existing data using Fortran's optimized array slicing
       temp_pairs(:, 1:buffer%count) = buffer%pairs(:, 1:buffer%count)
       ! Efficiently transfer the allocation descriptor from temp to buffer.
       ! This automatically deallocates the old buffer%pairs memory and
       ! points buffer%pairs to the new memory block.
       call move_alloc(from=temp_pairs, to=buffer%pairs)
       ! Update the capacity tracker
       buffer%capacity = new_capacity
    end if
    ! 2. Increment the edge count
    buffer%count = buffer%count + 1
    ! 3. Store the intersecting indices
    buffer%pairs(1, buffer%count) = i
    buffer%pairs(2, buffer%count) = j
  end subroutine push_edge

  !> Pair search of PerformMergeWithOverlapDetection (body of its parallel region, every thread).
  !> The thread's edge buffer (and overlap id buffer) and overlap sums are locals of this call while the loop runs
  !> (moved in from / back to the shared per-thread arrays once): updating buffers(tid)%count and
  !> overlap_areas(tid) per pair wrote cache lines shared with the neighbouring threads' entries.
  !> Per thread the additions happen in the same order, so the sums are bit-identical.
  subroutine overlap_edges_worker(sorted_boxes, num_boxes, tree_nodes, root_index, buffers, area_buffers, &
       overlap_areas, overlap_perimeters, any_ovf)
    type(Box), intent(in)        :: sorted_boxes(:)
    integer(kind=int64), intent(in) :: num_boxes, root_index
    type(RTreeNode), intent(in)  :: tree_nodes(:)
    type(EdgeBuffer), intent(inout) :: buffers(:)
    type(IntBuffer), intent(inout) :: area_buffers(:)
    real(kind=real64), intent(inout) :: overlap_areas(:), overlap_perimeters(:)
    logical, intent(inout) :: any_ovf
    type(EdgeBuffer) :: eb
    type(IntBuffer) :: ib
    real(kind=real64) :: oa, op
    integer(kind=int64) :: i, k, Stack(K_RTREE_DFS_STACK), StackPtr, lo, hi
    logical             :: overlapx, overlapy, got, ovf, lovf
    type(Box)           :: tempBox, boxI, boxK
    integer :: tid
    tid = omp_get_thread_num() + 1
    call move_alloc(buffers(tid)%pairs, eb%pairs)
    eb%count = buffers(tid)%count; eb%capacity = buffers(tid)%capacity
    call move_alloc(area_buffers(tid)%data, ib%data); ib%count = area_buffers(tid)%count
    oa = overlap_areas(tid); op = overlap_perimeters(tid); lovf = .false.
    !$omp do schedule(dynamic)
    do i = 1, num_boxes
       boxI = sorted_boxes(i)

       ovf = .false.
       call RTreeQueryStart(tree_nodes, root_index, boxI, .true., Stack, StackPtr)
       do
             call RTreeQueryNextLeaf(tree_nodes, boxI, .true., Stack, StackPtr, lo, hi, got, ovf)
             if (.not. got) exit
                do k = lo, hi
                   if (k <= i) cycle
                   boxK = sorted_boxes(k)

                   ! Inlined box_interact
                   overlapx = max(boxI%x1, boxK%x1) <= min(boxI%x2, boxK%x2)
                   overlapy = max(boxI%y1, boxK%y1) <= min(boxI%y2, boxK%y2)

                   if (overlapx .and. overlapy) then
                      call push_edge(eb, i, k)

                      ! Calculate intersection box manually
                      tempBox%x1 = max(boxI%x1, boxK%x1)
                      tempBox%y1 = max(boxI%y1, boxK%y1)
                      tempBox%x2 = min(boxI%x2, boxK%x2)
                      tempBox%y2 = min(boxI%y2, boxK%y2)

                      ! Inlined area/perimeter logic
                      if (box_area(tempBox) > 0.0) then
                         oa = oa + box_area(tempBox)

                         ! --- NEW: Record sparse overlap IDs ---
                         call push_int(ib, i)
                         call push_int(ib, k)
                      else
                         op = op + box_perimeter(tempBox)
                      end if
                   end if
                end do
       end do
       if (ovf) lovf = .true.
    end do
    !$omp end do nowait
    call move_alloc(eb%pairs, buffers(tid)%pairs)
    buffers(tid)%count = eb%count; buffers(tid)%capacity = eb%capacity
    call move_alloc(ib%data, area_buffers(tid)%data); area_buffers(tid)%count = ib%count
    overlap_areas(tid) = oa; overlap_perimeters(tid) = op
    if (lovf) then
       !$omp atomic write
       any_ovf = .true.
    end if
  end subroutine overlap_edges_worker

  !> Pair search of PerformMerge (body of its parallel region, run by every thread).
  !> The thread's edge buffer and overlap sums are locals of this call while the loop runs
  !> (moved in from / back to the shared per-thread arrays once): updating buffers(tid)%count and
  !> overlap_areas(tid) per pair wrote cache lines shared with the neighbouring threads' entries.
  !> Per thread the additions happen in the same order, so the sums are bit-identical.
  subroutine merge_edges_worker(sorted_boxes, num_boxes, tree_nodes, root_index, buffers, &
       overlap_areas, overlap_perimeters, any_ovf)
    type(Box), intent(in)        :: sorted_boxes(:)
    integer(kind=int64), intent(in) :: num_boxes, root_index
    type(RTreeNode), intent(in)  :: tree_nodes(:)
    type(EdgeBuffer), intent(inout) :: buffers(:)
    real(kind=real64), intent(inout) :: overlap_areas(:), overlap_perimeters(:)
    logical, intent(inout) :: any_ovf
    type(EdgeBuffer) :: eb
    real(kind=real64) :: oa, op
    integer(kind=int64) :: i, k, Stack(K_RTREE_DFS_STACK), StackPtr, lo, hi
    logical             :: overlapx, overlapy, got, ovf, lovf
    type(Box)           :: tempBox, boxI, boxK
    integer :: tid
    tid = omp_get_thread_num() + 1
    call move_alloc(buffers(tid)%pairs, eb%pairs)
    eb%count = buffers(tid)%count; eb%capacity = buffers(tid)%capacity
    oa = overlap_areas(tid); op = overlap_perimeters(tid); lovf = .false.
    !$omp do schedule(dynamic, 1024)
    do i = 1, num_boxes
       boxI = sorted_boxes(i)

       ovf = .false.
       call RTreeQueryStart(tree_nodes, root_index, boxI, .true., Stack, StackPtr)
       do
             call RTreeQueryNextLeaf(tree_nodes, boxI, .true., Stack, StackPtr, lo, hi, got, ovf)
             if (.not. got) exit
                do k = lo, hi
                   if (k <= i) cycle
                   boxK = sorted_boxes(k)

                   ! Inlined box_interact
                   overlapx = max(boxI%x1, boxK%x1) <= min(boxI%x2, boxK%x2)
                   overlapy = max(boxI%y1, boxK%y1) <= min(boxI%y2, boxK%y2)

                   if (overlapx .and. overlapy) then
                      call push_edge(eb, i, k)

                      ! Calculate intersection box manually
                      tempBox%x1 = max(boxI%x1, boxK%x1)
                      tempBox%y1 = max(boxI%y1, boxK%y1)
                      tempBox%x2 = min(boxI%x2, boxK%x2)
                      tempBox%y2 = min(boxI%y2, boxK%y2)

                      ! Inlined area/perimeter logic
                      if (box_area(tempBox) > 0.0) then
                         oa = oa + box_area(tempBox)
                      else
                         op = op + box_perimeter(tempBox)
                      end if
                   end if
                end do
       end do
       if (ovf) lovf = .true.
    end do
    !$omp end do nowait
    call move_alloc(eb%pairs, buffers(tid)%pairs)
    buffers(tid)%count = eb%count; buffers(tid)%capacity = eb%capacity
    overlap_areas(tid) = oa; overlap_perimeters(tid) = op
    if (lovf) then
       !$omp atomic write
       any_ovf = .true.
    end if
  end subroutine merge_edges_worker

  subroutine process_edges(uf,eb)
    ! We fix the first dimension to 2, and leave the second as assumed-shape
    type(UnionFind), intent(inout) :: uf
    type(EdgeBuffer), intent(in) :: eb
    integer :: k
    do k = 1, eb%count
       call uf%insert( eb%pairs(1,k) )
       call uf%insert( eb%pairs(2, k) )
       !write(*,*) 'Merging: ', eb%pairs(1, k), ' with ', eb%pairs(2, k)
       call uf%merge(eb%pairs(1, k), eb%pairs(2, k))
    end do
  end subroutine process_edges
  recursive subroutine PerformMergeWithOverlapDetection(uf, sorted_boxes, capacity, tree_nodes, &
       root_index, overlap_area, overlap_perimeter, area_overlap_roots)
    type(UnionFind), intent(out) :: uf
    type(Box), intent(in)        :: sorted_boxes(:)
    integer(kind=int64), intent(in) :: capacity
    type(RTreeNode), intent(in)  :: tree_nodes(:)
    integer(kind=int64), intent(in) :: root_index
    real(kind=real64), intent(out)  :: overlap_area
    real(kind=real64), intent(out)  :: overlap_perimeter
    ! --- NEW OUTPUT: Returns unique roots of components with finite area overlap ---
    integer(kind=int64), allocatable, intent(out) :: area_overlap_roots(:) 

    integer(kind=int64) :: num_boxes, i, k, j
    integer(kind=int64) :: Stack(K_RTREE_DFS_STACK), StackPtr, lo, hi
    logical             :: overlapx, overlapy, got, ovf, any_ovf
    type(Box)           :: tempBox, boxI, boxK
    type(EdgeBuffer), allocatable :: buffers(:)

    real(kind=real64), allocatable :: overlap_areas(:), overlap_perimeters(:)
    integer :: nthreads, tid

    ! --- NEW VARIABLES FOR SPARSE COLLECTION ---
    type(IntBuffer), allocatable :: area_buffers(:)
    integer(kind=int64) :: total_area_overlaps, unique_count, box_id
    integer(kind=int64), allocatable :: raw_roots(:)

    ! Dummies kept for interface compatibility (silences ifx remark #7712)
    associate(unused_ => capacity); end associate
    nthreads = omp_get_max_threads()
    allocate(buffers(nthreads), overlap_areas(nthreads), overlap_perimeters(nthreads), area_buffers(nthreads))

    do i = 1, nthreads
       call init_buffer(buffers(i), initial_capacity=10000_int64)
       call init_int_buffer(area_buffers(i), initial_capacity=1024_int64) ! Initialize sparse buffer
       overlap_areas(i) = 0.0
       overlap_perimeters(i) = 0.0
    end do

    num_boxes = size(sorted_boxes, kind=int64)
    call uf%init(num_boxes)

    if( num_boxes <= 1 ) then
       if( num_boxes == 1 ) uf%arr(1) = 0
       overlap_area = 0.0_real64
       overlap_perimeter = 0.0_real64
       allocate(area_overlap_roots(0))
       return
    end if
    if( root_index <= 0 .or. size(tree_nodes, kind=int64) == 0 ) then
       !> no tree supplied: build one over the boxes as given (any order gives a valid tree)
       block
         type(RTreeNode), allocatable :: tmp_nodes(:)
         integer(kind=int64) :: tmp_root
         allocate(tmp_nodes(CalculateTotalNodes(num_boxes, K_LEAF_CAPACITY)))
         call BuildRTree(sorted_boxes, K_LEAF_CAPACITY, tmp_nodes, tmp_root)
         call PerformMergeWithOverlapDetection(uf, sorted_boxes, capacity, tmp_nodes, tmp_root, &
              overlap_area, overlap_perimeter, area_overlap_roots)
       end block
       return
    end if

    any_ovf = .false.
    !$omp parallel
    call overlap_edges_worker(sorted_boxes, num_boxes, tree_nodes, root_index, buffers, area_buffers, &
         overlap_areas, overlap_perimeters, any_ovf)
    !$omp end parallel

    if (any_ovf) call RTreeDfsOverflow('PerformMergeWithOverlapDetection')
    ! Sequential reduction
    overlap_area = sum(overlap_areas)
    overlap_perimeter = sum(overlap_perimeters)
    if (abs(overlap_area) > K_SMALL_EPSILON) overlap_perimeter = 0.0

    do tid = 1, nthreads
       call process_edges(uf, buffers(tid))
    end do

    ! Ensure all components point directly to their absolute root
    call uf%fullreduce()

    ! ---------------------------------------------------------
    ! NEW: Harvest, Resolve Roots, and Unique the Sparse Output
    ! ---------------------------------------------------------

    ! 1. Count total elements to allocate flat array
    total_area_overlaps = 0
    do tid = 1, nthreads
       total_area_overlaps = total_area_overlaps + area_buffers(tid)%count
    end do

    allocate(raw_roots(total_area_overlaps))

    ! 2. Flatten buffers and resolve to their ultimate Union-Find roots
    unique_count = 1
    do tid = 1, nthreads
       do j = 1, area_buffers(tid)%count
          box_id = area_buffers(tid)%data(j)
          ! Replace uf%arr(box_id) with your UnionFind root accessor if different
          raw_roots(unique_count) = uf%arr(box_id) 
          unique_count = unique_count + 1
       end do
    end do

    ! 3. Sort the roots array (you will need to provide/call a standard quicksort/radixsort here)
    if (total_area_overlaps > 0) then
       call sort_int64(raw_roots)

       ! 4. Remove duplicates in-place
       unique_count = 1
       do j = 2, total_area_overlaps
          if (raw_roots(j) /= raw_roots(unique_count)) then
             unique_count = unique_count + 1
             raw_roots(unique_count) = raw_roots(j)
          end if
       end do

       ! 5. Allocate and populate the final output array
       allocate(area_overlap_roots(unique_count))
       area_overlap_roots(1:unique_count) = raw_roots(1:unique_count)
    else
       allocate(area_overlap_roots(0))
    end if

  end subroutine PerformMergeWithOverlapDetection

  recursive subroutine PerformMerge(uf, sorted_boxes, capacity, tree_nodes, root_index, overlap_area, overlap_perimeter)
    type(UnionFind), intent(out) :: uf
    type(Box), intent(in)        :: sorted_boxes(:)
    integer(kind=int64), intent(in) :: capacity
    type(RTreeNode), intent(in)  :: tree_nodes(:)
    integer(kind=int64), intent(in) :: root_index
    real(kind=real64), intent(out)  :: overlap_area
    real(kind=real64), intent(out)  :: overlap_perimeter

    integer(kind=int64) :: num_boxes, i, k
    integer(kind=int64) :: Stack(K_RTREE_DFS_STACK), StackPtr, lo, hi
    logical             :: overlapx, overlapy, got, ovf, any_ovf
    type(Box)           :: tempBox, boxI, boxK
    type(EdgeBuffer), allocatable :: buffers(:)

    real(kind=real64), allocatable :: overlap_areas(:), overlap_perimeters(:)
    integer :: nthreads, tid
    integer(kind=int64) :: num_nodes, gpu_edge_count, e
    integer(kind=int64), allocatable :: gpu_edges(:,:)
    integer(kind=int32) :: gpu_overflow
    real(kind=real64)   :: tp
    integer :: cc_impl
    logical :: cc_ok
    integer(kind=int64) :: cc_iters

    ! Dummies kept for interface compatibility (silences ifx remark #7712)
    associate(unused_ => capacity); end associate
    num_boxes = size(sorted_boxes, kind=int64)
    call uf%init(num_boxes)
    if( num_boxes <= 1 ) then
       if( num_boxes == 1 ) uf%arr(1) = 0
       overlap_area = 0.0_real64
       overlap_perimeter = 0.0_real64
       return
    end if
    if( root_index <= 0 .or. size(tree_nodes, kind=int64) == 0 ) then
       !> no tree supplied: build one over the boxes as given (any order gives a valid tree)
       block
         type(RTreeNode), allocatable :: tmp_nodes(:)
         integer(kind=int64) :: tmp_root
         allocate(tmp_nodes(CalculateTotalNodes(num_boxes, K_LEAF_CAPACITY)))
         call BuildRTree(sorted_boxes, K_LEAF_CAPACITY, tmp_nodes, tmp_root)
         call PerformMerge(uf, sorted_boxes, capacity, tmp_nodes, tmp_root, overlap_area, overlap_perimeter)
       end block
       return
    end if

    num_nodes = size(tree_nodes, kind=int64)
    if( num_nodes > 0 .and. gpu_offload_enabled(num_boxes) ) then
       gpu_overflow = 0_int32
       tp = PhaseBegin('pnum.edges_gpu')
       call ComputeMergeEdgesGPU(tree_nodes, num_nodes, sorted_boxes, num_boxes, root_index, &
            gpu_edges, gpu_edge_count, overlap_area, overlap_perimeter, gpu_overflow)
       call PhaseEnd('pnum.edges_gpu', tp, gpu_edge_count)
       if( gpu_overflow == 0_int32 ) then
          tp = PhaseBegin('pnum.unionfind')
          if (abs(overlap_area) > K_SMALL_EPSILON) overlap_perimeter = 0.0_real64
          call dump_cc_input(num_boxes, gpu_edge_count, gpu_edges)
          cc_impl = pnum_cc_impl()
          cc_ok = .false.
          if (cc_impl /= K_CC_SERIAL .and. gpu_edge_count > 0) &
               cc_ok = pnum_cc_label(num_boxes, gpu_edge_count, gpu_edges, uf%arr, &
                    gpu_offload_enabled(gpu_edge_count) .and. num_boxes >= 1000000_int64, &
                    cc_impl, cc_iters)
          if (.not. cc_ok) then
             do e = 1_int64, gpu_edge_count
                call uf%insert(gpu_edges(1, e))
                call uf%insert(gpu_edges(2, e))
                call uf%merge(gpu_edges(1, e), gpu_edges(2, e))
             end do
             call uf%fullreduce()
          end if
          call PhaseEnd('pnum.unionfind', tp, gpu_edge_count)
          if (allocated(gpu_edges)) deallocate(gpu_edges)
          return
       end if
       if (allocated(gpu_edges)) deallocate(gpu_edges)
    end if

    tp = PhaseBegin('pnum.edges_cpu')
    nthreads = omp_get_max_threads()
    allocate(buffers(nthreads), overlap_areas(nthreads), overlap_perimeters(nthreads))

    do i = 1, nthreads
       call init_buffer(buffers(i), initial_capacity=10000_int64)
       overlap_areas(i) = 0.0
       overlap_perimeters(i) = 0.0
    end do

    any_ovf = .false.
    !$omp parallel
    call merge_edges_worker(sorted_boxes, num_boxes, tree_nodes, root_index, buffers, &
         overlap_areas, overlap_perimeters, any_ovf)
    !$omp end parallel

    if (any_ovf) call RTreeDfsOverflow('PerformMerge')
    ! Sequential reduction
    overlap_area = sum(overlap_areas)
    overlap_perimeter = sum(overlap_perimeters)
    if (abs(overlap_area) > K_SMALL_EPSILON) overlap_perimeter = 0.0
    call PhaseEnd('pnum.edges_cpu', tp, num_boxes)

    tp = PhaseBegin('pnum.unionfind')
    gpu_edge_count = 0
    do tid = 1, nthreads
       gpu_edge_count = gpu_edge_count + buffers(tid)%count
    end do
    cc_ok = .false.
    cc_impl = pnum_cc_impl()
    ! Host label propagation sweeps all n nodes per iteration: it only beats the serial
    ! union-find on dense edge sets (MW4x4: 13M nodes / 2.7M edges -> serial 0.32 s, host CC
    ! 0.58 s; synthetic 30M / 60M -> serial 44-74 s, host CC 18-27 s).
    if (gpu_edge_count >= max(1000000_int64, num_boxes) .and. cc_impl /= K_CC_SERIAL) then
       ! CPU-only builds (ifx, gfortran, AMD host fallback): parallel components on the host
       allocate(gpu_edges(2, gpu_edge_count))
       e = 0
       do tid = 1, nthreads
          if (buffers(tid)%count > 0) gpu_edges(:, e+1:e+buffers(tid)%count) = buffers(tid)%pairs(:, 1:buffers(tid)%count)
          e = e + buffers(tid)%count
       end do
       cc_ok = pnum_cc_label(num_boxes, gpu_edge_count, gpu_edges, uf%arr, .false., cc_impl, cc_iters)
       deallocate(gpu_edges)
    end if
    if (.not. cc_ok) then
       do tid = 1, nthreads
          call process_edges(uf, buffers(tid))
       end do
       call uf%fullreduce()
    end if
    call PhaseEnd('pnum.unionfind', tp, num_boxes)
  end subroutine PerformMerge

  !> Check for Single computation vs GPU
  subroutine FindSingletonsCPU(sorted_boxes, tree_nodes, root_index, is_singleton, num_singletons)
    type(Box), intent(in)             :: sorted_boxes(:)
    type(RTreeNode), intent(in)       :: tree_nodes(:)
    integer(kind=int64), intent(in)   :: root_index
    logical, allocatable, intent(out) :: is_singleton(:)
    integer(kind=int64), intent(out)  :: num_singletons

    integer(kind=int64) :: num_boxes, i, j, lo, hi, sp
    integer(kind=int64) :: stack(K_RTREE_DFS_STACK)
    type(Box) :: qbox, targetbox
    logical   :: got, ovf, any_ovf

    num_boxes = size(sorted_boxes, kind=int64)
    allocate(is_singleton(num_boxes))
    !> a box is a singleton when no other box meets it (closed test: touching counts)
    is_singleton = .true.
    num_singletons = 0
    any_ovf = .false.

    !$omp parallel do schedule(dynamic) private(i, j, lo, hi, sp, stack, qbox, targetbox, got, ovf) &
    !$omp reduction(.or.:any_ovf)
    do i = 1, num_boxes
       qbox = sorted_boxes(i)
       ovf = .false.
       call RTreeQueryStart(tree_nodes, root_index, qbox, .true., stack, sp)
       search_tree: do
          call RTreeQueryNextLeaf(tree_nodes, qbox, .true., stack, sp, lo, hi, got, ovf)
          if (.not. got) exit search_tree
          do j = lo, hi
             if (j == i) cycle
             targetbox = sorted_boxes(j)
             if (max(targetbox%x1, qbox%x1) <= min(targetbox%x2, qbox%x2) .and. &
                 max(targetbox%y1, qbox%y1) <= min(targetbox%y2, qbox%y2)) then
                is_singleton(i) = .false.
                exit search_tree
             end if
          end do
       end do search_tree
       if (ovf) any_ovf = .true.
    end do
    if (any_ovf) call RTreeDfsOverflow('FindSingletonsCPU')

    num_singletons = count(is_singleton)
  end subroutine FindSingletonsCPU
  !> Number of pairs (i<k) of boxes whose interiors overlap (touching pairs are not counted).
  subroutine ComputeInteractionsCPU( tree_nodes, number_nodes, sorted_boxes, num_boxes, root_index, interaction_count )
    integer(kind=int64), intent(in) :: number_nodes, num_boxes
    type(Box), intent(in)           :: sorted_boxes(num_boxes)
    type(RTreeNode), intent(in)     :: tree_nodes(number_nodes)
    integer(kind=int64), intent(in) :: root_index
    integer(kind=int64), intent(out):: interaction_count

    integer(kind=int64) :: i, k, lo, hi, sp
    integer(kind=int64) :: Stack(K_RTREE_DFS_STACK)
    type(Box)           :: qbox
    logical             :: got, ovf, any_ovf

    interaction_count = 0
    if( number_nodes == 0 ) return
    any_ovf = .false.

    !$omp parallel do schedule(dynamic) private(i, k, lo, hi, sp, Stack, qbox, got, ovf) &
    !$omp reduction(+:interaction_count) reduction(.or.:any_ovf)
    do i = 1, num_boxes
       qbox = sorted_boxes(i)
       ovf = .false.
       call RTreeQueryStart(tree_nodes, root_index, qbox, .true., Stack, sp)
       do
          call RTreeQueryNextLeaf(tree_nodes, qbox, .true., Stack, sp, lo, hi, got, ovf)
          if (.not. got) exit
          do k = max(lo, i + 1), hi
             if (max(qbox%x1, sorted_boxes(k)%x1) < min(qbox%x2, sorted_boxes(k)%x2) .and. &
                 max(qbox%y1, sorted_boxes(k)%y1) < min(qbox%y2, sorted_boxes(k)%y2)) then
                interaction_count = interaction_count + 1
             end if
          end do
       end do
       if (ovf) any_ovf = .true.
    end do
    if (any_ovf) call RTreeDfsOverflow('ComputeInteractionsCPU')
  end subroutine ComputeInteractionsCPU

end module PNumMergeModule


