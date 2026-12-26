! File    : rle_merge_gpu.f90
! Author  : Sandeep Koranne (C) 2026. (Adapted for RLE Compression)
! Purpose : Extracts Union-Find edges using Run-Length Encoding

module RLEMergeModule
  use iso_fortran_env, only : int32, int64, real64
  use GeometryModule
  use RTreeBuilderGPU
  use RTreeBuilder  
  use DataStructuresModule
  use omp_lib
  implicit none
#include "omp_requires.inc"

  private
  public :: PerformRLEMergeGPU

contains

  subroutine PerformRLEMergeGPU(uf, sorted_boxes, capacity, tree_nodes, root_index, overlap_area, overlap_perimeter)
    type(UnionFind), intent(inout) :: uf        
    type(Box), intent(in) :: sorted_boxes(:)
    integer(kind=int64), intent(in) :: capacity
    type(RTreeNode), intent(in) :: tree_nodes(:)
    integer(kind=int64), intent(in) :: root_index
    real(kind=real64), intent(out) :: overlap_area
    real(kind=real64), intent(out) :: overlap_perimeter

    integer(kind=int64) :: num_boxes, num_nodes
    integer(kind=int64) :: global_rle_count, limit_rle, valid_runs
    ! Array dimensions: 3 rows (I, J_Start, J_End)
    integer(kind=int64), allocatable :: d_rle(:,:) 
    
    integer(kind=int64), parameter :: CHUNK_SIZE = 1000000_int64
    integer(kind=int64) :: chunk_start, chunk_end, c, run_j
    real(kind=real64)   :: chunk_area, chunk_perimeter
    
    integer(kind=int64) :: i, j, k, childidx, currnode
    integer(kind=int64) :: idx
    integer(kind=int32), parameter :: K_STACK_SIZE = K_GPU_DFS_STACK
    integer(kind=int32) :: stack(K_STACK_SIZE), stackptr
    integer(kind=int32) :: stack_overflow
    
    ! RLE Thread-Local Trackers
    integer(kind=int64) :: j_start, j_end
    
    type(Box) :: qbox, nodembr, targetbox, tempBox
    logical :: overlapx, overlapy
    real(kind=real64) :: w, h

    ! Dummies kept for interface compatibility (silences ifx remark #7712)
    associate(unused_ => capacity); end associate
    num_boxes = size(sorted_boxes, kind=int64)
    num_nodes = size(tree_nodes, kind=int64)
    overlap_area = 0.0_real64
    overlap_perimeter = 0.0_real64
    call uf%init(num_boxes)
    if (num_boxes <= 1_int64 .or. num_nodes <= 0_int64 .or. root_index <= 0_int64) then
       call uf%fullreduce()
       return
    end if
    if (num_nodes > int(huge(stackptr), int64)) error stop "PerformRLEMergeGPU: more than 2**31 R-tree nodes"

    ! With RLE compression, we need significantly fewer allocated edges.
    ! 10 runs per box per chunk is exceptionally safe for sorted data.
    limit_rle = CHUNK_SIZE * 10_int64
    allocate(d_rle(3, limit_rle))

    ! Map immutable geometry and the RLE buffer
    call prep_nodes(tree_nodes, num_nodes); call prep_boxes(sorted_boxes, num_boxes)
    call prep_i64(d_rle, 3_int64 * limit_rle)
    !$omp target data map(to: tree_nodes(1:num_nodes), sorted_boxes(1:num_boxes)) &
    !$omp map(alloc: d_rle(1:3, 1:limit_rle)) &
    !$omp map(tofrom: global_rle_count, stack_overflow)

    do chunk_start = 1, num_boxes, CHUNK_SIZE
       chunk_end = min(chunk_start + CHUNK_SIZE - 1, num_boxes)
       
       global_rle_count = 0
       stack_overflow = 0_int32
       !$omp target update to(global_rle_count, stack_overflow)

       chunk_area = 0.0_real64
       chunk_perimeter = 0.0_real64

       ! Explicit tofrom keeps the counter/flag/reductions shared across all OpenMP versions.
       !$omp target teams distribute parallel do map(tofrom: global_rle_count, stack_overflow, chunk_area, chunk_perimeter) &
       !$omp private(i, j, k, childidx, currnode, stack, stackptr, qbox, &
       !$omp   nodembr, targetbox, tempBox, overlapx, overlapy, idx, w, h, j_start, j_end) &
       !$omp reduction(+:chunk_area, chunk_perimeter)
       do i = chunk_start, chunk_end
          qbox = sorted_boxes(i)
          nodembr = tree_nodes(root_index)%mbr
          if (qbox%X1 > nodembr%X2 .or. qbox%X2 < nodembr%X1 .or. &
              qbox%Y1 > nodembr%Y2 .or. qbox%Y2 < nodembr%Y1) cycle
          stackptr = 1_int32
          stack(1) = int(root_index, int32)

          do while (stackptr > 0_int32)
             currnode = int(stack(stackptr), int64)
             stackptr = stackptr - 1_int32

             if (tree_nodes(currnode)%IsLeaf) then
                
                ! Reset RLE tracker at the start of every leaf node
                j_start = -1_int64
                j_end   = -1_int64

                do k = 0, tree_nodes(currnode)%NumChildren - 1
                   j = tree_nodes(currnode)%ChildStart + k
                   if (j <= i) cycle 
                   
                   targetbox = sorted_boxes(j)
                   ! Closed contact test (<=): touching boxes belong to the same polygon component
                   overlapx = max(targetbox%X1, qbox%X1) <= min(targetbox%X2, qbox%X2)
                   overlapy = max(targetbox%Y1, qbox%Y1) <= min(targetbox%Y2, qbox%Y2)

                   if (overlapx .and. overlapy) then
                      tempBox%X1 = max(qbox%X1, targetbox%X1)
                      tempBox%Y1 = max(qbox%Y1, targetbox%Y1)
                      tempBox%X2 = min(qbox%X2, targetbox%X2)
                      tempBox%Y2 = min(qbox%Y2, targetbox%Y2)

                      w = real(max(0_int64, int(tempBox%X2, int64) - int(tempBox%X1, int64)), real64)
                      h = real(max(0_int64, int(tempBox%Y2, int64) - int(tempBox%Y1, int64)), real64)

                      if ((w * h) > 0.0_real64) then
                         chunk_area = chunk_area + (w * h)
                      else
                         chunk_perimeter = chunk_perimeter + (2.0_real64 * (w + h))
                      end if

                      ! --- RLE TRACKING LOGIC ---
                      if (j_start == -1_int64) then
                         ! Start a new run
                         j_start = j
                         j_end   = j
                      else if (j == j_end + 1_int64) then
                         ! Extend the contiguous run
                         j_end = j
                      else
                         ! Run broken. Flush the old run to global memory.
                         !$omp atomic capture
                         idx = global_rle_count
                         global_rle_count = global_rle_count + 1
                         !$omp end atomic
                         
                         if (idx < limit_rle) then
                            d_rle(1, idx + 1) = i
                            d_rle(2, idx + 1) = j_start
                            d_rle(3, idx + 1) = j_end
                         end if
                         
                         ! Start a new run with current j
                         j_start = j
                         j_end   = j
                      end if
                   end if
                end do
                
                ! Flush any remaining run at the end of the leaf
                if (j_start /= -1_int64) then
                   !$omp atomic capture
                   idx = global_rle_count
                   global_rle_count = global_rle_count + 1
                   !$omp end atomic
                   
                   if (idx < limit_rle) then
                      d_rle(1, idx + 1) = i
                      d_rle(2, idx + 1) = j_start
                      d_rle(3, idx + 1) = j_end
                   end if
                end if

             else
                ! Internal Node Push (child MBR pruned before push)
                do k = 0, tree_nodes(currnode)%NumChildren - 1
                   childidx = tree_nodes(currnode)%ChildStart + k
                   nodembr = tree_nodes(childidx)%mbr
                   if (qbox%X1 <= nodembr%X2 .and. qbox%X2 >= nodembr%X1 .and. &
                       qbox%Y1 <= nodembr%Y2 .and. qbox%Y2 >= nodembr%Y1) then
                      if (stackptr < K_STACK_SIZE) then
                         stackptr = stackptr + 1_int32
                         stack(stackptr) = int(childidx, int32)
                      else
                         !$omp atomic write
                         stack_overflow = 1_int32
                      end if
                   end if
                end do
             end if
          end do
       end do
       
       ! Fetch data
       !$omp target update from(global_rle_count, stack_overflow)
       if (stack_overflow /= 0_int32) error stop "PerformRLEMergeGPU: R-tree stack overflow (connectivity would be lost)"
       overlap_area = overlap_area + chunk_area
       overlap_perimeter = overlap_perimeter + chunk_perimeter
       
       valid_runs = min(global_rle_count, limit_rle)
       if (global_rle_count > limit_rle) then
          ! Dropped runs silently break Union-Find connectivity; fail loudly instead.
          print *, "ERROR: Chunk ", chunk_start, " to ", chunk_end, " exceeded RLE buffer!"
          error stop "PerformRLEMergeGPU: RLE buffer overflow"
       end if

       if (valid_runs > 0) then
          !$omp target update from(d_rle(1:3, 1:valid_runs))
          
          ! --- CPU HOST EXPANSION AND MERGE ---
          do c = 1, valid_runs
             i = d_rle(1, c)
             call uf%insert(i)
             
             ! Expand the RLE run on the CPU
             do run_j = d_rle(2, c), d_rle(3, c)
                call uf%insert(run_j)
                call uf%merge(i, run_j)
             end do
          end do
       end if

    end do 
    !$omp end target data

    if (overlap_area > 0.0_real64) overlap_perimeter = 0.0_real64
    call uf%fullreduce()

    deallocate(d_rle)

  end subroutine PerformRLEMergeGPU

end module RLEMergeModule
