! File    : gpu_pnummerge.f90
! Author  : Sandeep Koranne (C) 2026. (Adapted for GPU Offload)
! Purpose : Combines GPU R-Tree traversal with edge extraction for Union-Find
! File    : gpu_pnummerge.f90
! Author  : Sandeep Koranne (C) 2026. 
! Purpose : Handles massive-scale R-Tree Union-Find using GPU chunking without mapping segfaults

module GPUMergeModule
  use, intrinsic :: iso_fortran_env, only : int8, int32, int64, real64
  use GeometryModule
  use RTreeBuilder
  use DataStructuresModule
  use RTreeBuilderGPU, only: prep_boxes, prep_nodes, prep_i64, prep_i8, K_GPU_DFS_STACK
  use omp_lib
  implicit none
#include "omp_requires.inc"

  private
  public :: PerformMergeGPU, FindSingletonsGPU

contains

  subroutine PerformMergeGPU(uf, sorted_boxes, num_boxes, capacity, tree_nodes, &
       num_nodes, root_index, overlap_area, overlap_perimeter)
    type(UnionFind), intent(inout) :: uf
    integer(kind=int64),intent(in) :: num_boxes, num_nodes    
    type(Box), intent(in) :: sorted_boxes(num_boxes)
    integer(kind=int64), intent(in) :: capacity
    type(RTreeNode), intent(in) :: tree_nodes(num_nodes)
    integer(kind=int64), intent(in) :: root_index
    real(kind=real64), intent(out) :: overlap_area
    real(kind=real64), intent(out) :: overlap_perimeter
    integer(kind=int64) :: global_edge_count, limit_edges, valid_edges
    integer(kind=int64), allocatable :: d_edges(:,:)

    ! Batching Parameters
    integer(kind=int64), parameter :: CHUNK_SIZE = 262144_int64
    integer(kind=int64) :: chunk_start, chunk_end, c
    real(kind=real64)   :: chunk_area, chunk_perimeter

    integer(kind=int64) :: i, j, k, childidx, currnode
    integer(kind=int64) :: idx
    integer(kind=int32), parameter :: K_STACK_SIZE = K_GPU_DFS_STACK
    integer(kind=int32) :: stack(K_STACK_SIZE), stackptr
    integer(kind=int32) :: stack_overflow

    type(Box) :: qbox, nodembr, targetbox, tempBox
    logical :: overlapx, overlapy
    real(kind=real64) :: w, h

    ! Dummies kept for interface compatibility (silences ifx remark #7712)
    associate(unused_ => capacity); end associate

    overlap_area = 0.0_real64
    overlap_perimeter = 0.0_real64
    stack_overflow = 0_int32
    call uf%init(num_boxes)
    if (num_boxes <= 1_int64 .or. num_nodes <= 0_int64 .or. root_index <= 0_int64) then
       call uf%fullreduce()
       return
    end if
    if (num_nodes > int(huge(stackptr), int64)) error stop "PerformMergeGPU: more than 2**31 R-tree nodes"

    limit_edges = min(num_boxes, CHUNK_SIZE) * 50_int64
    allocate(d_edges(2, limit_edges))

    call prep_nodes(tree_nodes, num_nodes); call prep_boxes(sorted_boxes, num_boxes)
    call prep_i64(d_edges, 2_int64 * limit_edges)
    ! CRITICAL FIX 1: global_edge_count MUST be in this map to prevent Error 719 Segfaults
    !$omp target data map(to: tree_nodes(1:num_nodes), sorted_boxes(1:num_boxes)) &
    !$omp map(alloc: d_edges(1:2, 1:limit_edges)) &
    !$omp map(tofrom: global_edge_count, stack_overflow)

    do chunk_start = 1, num_boxes, CHUNK_SIZE
       chunk_end = min(chunk_start + CHUNK_SIZE - 1, num_boxes)
       ! Because global_edge_count is mapped above, this update is safe
       global_edge_count = 0
       !$omp target update to(global_edge_count)

       chunk_area = 0.0_real64
       chunk_perimeter = 0.0_real64

       !$omp target teams distribute parallel do map(tofrom: global_edge_count, stack_overflow, chunk_area, chunk_perimeter) &
       !$omp private(i, j, k, childidx, currnode, stack, stackptr, qbox, nodembr, targetbox, tempBox, overlapx, overlapy, idx, w, h) &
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
                do k = 0, tree_nodes(currnode)%NumChildren - 1
                   j = tree_nodes(currnode)%ChildStart + k
                   if (j <= i) cycle 

                   targetbox = sorted_boxes(j)
                   !> boxes that share a segment or area are connected, point contact is not: the same
                   !> as production PNUM (PerformMerge / ComputeMergeEdgesGPU); only used by tests
                   overlapx = max(targetbox%X1, qbox%X1) <= min(targetbox%X2, qbox%X2)
                   overlapy = max(targetbox%Y1, qbox%Y1) <= min(targetbox%Y2, qbox%Y2)

                   if (overlapx .and. overlapy .and. (max(targetbox%X1, qbox%X1) < min(targetbox%X2, qbox%X2) .or. &
                        max(targetbox%Y1, qbox%Y1) < min(targetbox%Y2, qbox%Y2))) then
                      tempBox%X1 = max(qbox%X1, targetbox%X1)
                      tempBox%Y1 = max(qbox%Y1, targetbox%Y1)
                      tempBox%X2 = min(qbox%X2, targetbox%X2)
                      tempBox%Y2 = min(qbox%Y2, targetbox%Y2)

                      !> widen before subtracting: x2 - x1 overflows int32 for boxes wider than 2**31
                      w = real(max(0_int64, int(tempBox%X2, int64) - int(tempBox%X1, int64)), real64)
                      h = real(max(0_int64, int(tempBox%Y2, int64) - int(tempBox%Y1, int64)), real64)

                      if ((w * h) > 0.0_real64) then
                         chunk_area = chunk_area + (w * h)
                      else
                         chunk_perimeter = chunk_perimeter + (2.0_real64 * (w + h))
                      end if

                      !$omp atomic capture
                      idx = global_edge_count
                      global_edge_count = global_edge_count + 1
                      !$omp end atomic

                      if (idx < limit_edges) then
                         d_edges(1, idx + 1) = i
                         d_edges(2, idx + 1) = j
                      end if
                   end if
                end do
             else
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

       ! Fetch counts safely back to the host
       !$omp target update from(global_edge_count, stack_overflow)
       if (stack_overflow /= 0_int32) error stop "PerformMergeGPU: R-tree stack overflow (connectivity would be lost)"

       ! Accumulate the strictly local reductions into the global trackers
       overlap_area = overlap_area + chunk_area
       overlap_perimeter = overlap_perimeter + chunk_perimeter

       valid_edges = min(global_edge_count, limit_edges)
       if (global_edge_count > limit_edges) then
          ! Dropping edges silently breaks Union-Find connectivity; fail loudly instead.
          ! (Production code uses ComputeMergeEdgesGPU, which sizes its output exactly.)
          print *, "ERROR: Chunk ", chunk_start, " to ", chunk_end, " exceeded buffer! Found ", global_edge_count, " edges."
          error stop "PerformMergeGPU: edge buffer overflow"
       end if

       if (valid_edges > 0) then
          !$omp target update from(d_edges(1:2, 1:valid_edges))
          do c = 1, valid_edges
             call uf%insert(d_edges(1, c))
             call uf%insert(d_edges(2, c))
             call uf%merge(d_edges(1, c), d_edges(2, c))
          end do
       end if

    end do
    !$omp end target data

    if (overlap_area > 0.0_real64) overlap_perimeter = 0.0_real64
    call uf%fullreduce()

    deallocate(d_edges)

  end subroutine PerformMergeGPU

  ! Proven more difficult than estimated
  ! Author  : Sandeep Koranne (C) 2026. (Adapted for GPU Offload)
  ! Purpose : Identifies boxes that share no area or edges with any other box
  subroutine FindSingletonsGPU(num_boxes, sorted_boxes, num_nodes, tree_nodes, root_index, is_singleton, num_singletons, &
       overflow_flag)
    integer(kind=int64), intent(in) :: num_boxes, num_nodes  
    type(Box), intent(in)             :: sorted_boxes(num_boxes)
    type(RTreeNode), intent(in)    :: tree_nodes(num_nodes)
    integer(kind=int64), intent(in)   :: root_index
    logical, allocatable, intent(out) :: is_singleton(:)
    integer(kind=int64), intent(out)  :: num_singletons
    !> 1 if a traversal overflowed its stack (result unreliable); stops if absent and overflow occurs.
    integer(kind=int32), intent(out), optional :: overflow_flag
    integer(kind=int32) :: stack_overflow
    integer(kind=int64) :: i, j, currnode
    integer(kind=int8), allocatable :: sing_flag(:)
    ! Children are tested before they are pushed, so the stack only holds nodes that
    ! overlap qbox: depth x fanout stays below 160 for trees up to 10 levels. int32 node indices (nodes < 2**31)
    ! keep the per-thread stack at 640 B instead of the former 2 KB int64(256).
    integer(kind=int32), parameter :: K_STACK_SIZE = K_GPU_DFS_STACK
    integer(kind=int32) :: stack(K_STACK_SIZE)
    integer(kind=int32) :: stackptr
    type(Box) :: qbox, nodembr, targetbox
    ! Notice: All 'logical' variables have been completely removed from the device kernel.
    allocate(is_singleton(num_boxes))
    num_singletons = 0_int64
    stack_overflow = 0_int32
    if (present(overflow_flag)) overflow_flag = 0_int32
    if (num_boxes <= 0_int64 .or. num_nodes <= 0_int64 .or. root_index <= 0_int64) then
       is_singleton = .true.
       num_singletons = num_boxes
       return
    end if
    if (num_nodes > int(huge(stackptr), int64)) error stop "FindSingletonsGPU: more than 2**31 R-tree nodes"

    ! 1-byte device flag (map(from:), initialized on device) cuts PCIe traffic 8x vs map(tofrom: logical).
    allocate(sing_flag(num_boxes))
    call prep_nodes(tree_nodes, num_nodes); call prep_boxes(sorted_boxes, num_boxes)
    call prep_i8(sing_flag, num_boxes)
    !$omp target data map(to: tree_nodes(1:num_nodes), sorted_boxes(1:num_boxes)) &
    !$omp map(from: sing_flag(1:num_boxes)) map(tofrom: stack_overflow)

    !$omp target teams distribute parallel do map(tofrom: stack_overflow, num_singletons) &
    !$omp private(i, j, currnode, stack, stackptr, qbox, nodembr, targetbox) &
    !$omp reduction(+:num_singletons)
    do i = 1, num_boxes
       sing_flag(i) = 1_int8
       qbox = sorted_boxes(i)
       stackptr = 0_int32
       nodembr = tree_nodes(root_index)%mbr
       if (max(nodembr%x1, qbox%x1) <= min(nodembr%x2, qbox%x2)) then
          if (max(nodembr%y1, qbox%y1) <= min(nodembr%y2, qbox%y2)) then
             stackptr = 1_int32
             stack(1) = int(root_index, int32)
          end if
       end if

       do while (stackptr > 0_int32)
          ! Pop current node (it overlaps qbox: tested before it was pushed)
          currnode = int(stack(stackptr), int64)
          stackptr = stackptr - 1_int32

          ! 2. Process based on node type
          if (tree_nodes(currnode)%IsLeaf) then
             do j = tree_nodes(currnode)%ChildStart, tree_nodes(currnode)%ChildStart + tree_nodes(currnode)%NumChildren - 1
                ! Replace 'cycle' with an active check to maintain strict warp sync
                if (j /= i) then
                   targetbox = sorted_boxes(j)

                   ! Direct evaluation for final intersection check
                   if (max(targetbox%x1, qbox%x1) <= min(targetbox%x2, qbox%x2)) then
                      if (max(targetbox%y1, qbox%y1) <= min(targetbox%y2, qbox%y2) .and. &
                          (max(targetbox%x1, qbox%x1) < min(targetbox%x2, qbox%x2) .or. &
                           max(targetbox%y1, qbox%y1) < min(targetbox%y2, qbox%y2))) then
                         ! Interaction found (a shared segment or area; point contact does not count)
                         sing_flag(i) = 0_int8

                         ! Safely kill both loops without using named exits
                         stackptr = 0_int32 ! Forces the outer while-loop to terminate
                         exit         ! Escapes the inner do-j loop
                      end if
                   end if
                end if

             end do

          else
             ! Internal node: push only the children whose MBR overlaps qbox
             ! (evaluate DIRECTLY inside the IF to avoid NVFORTRAN scalar logical bugs)
             do j = tree_nodes(currnode)%ChildStart, tree_nodes(currnode)%ChildStart + tree_nodes(currnode)%NumChildren - 1
                nodembr = tree_nodes(j)%mbr
                if (max(nodembr%x1, qbox%x1) <= min(nodembr%x2, qbox%x2)) then
                   if (max(nodembr%y1, qbox%y1) <= min(nodembr%y2, qbox%y2)) then
                      if (stackptr < K_STACK_SIZE) then
                         stackptr = stackptr + 1_int32
                         stack(stackptr) = int(j, int32)
                      else
                         !$omp atomic write
                         stack_overflow = 1_int32
                      end if
                   end if
                end if
             end do
          end if
       end do
       if (sing_flag(i) /= 0_int8) num_singletons = num_singletons + 1_int64
    end do

    !$omp end target data

    !$omp parallel do if(num_boxes > 65536_int64) schedule(static)
    do i = 1, num_boxes
       is_singleton(i) = (sing_flag(i) /= 0_int8)
    end do
    deallocate(sing_flag)
    if (stack_overflow /= 0_int32) then
       if (present(overflow_flag)) then
          overflow_flag = 1_int32
       else
          error stop "FindSingletonsGPU: R-tree stack overflow (singleton flags unreliable)"
       end if
    end if
  end subroutine FindSingletonsGPU

end module GPUMergeModule

#ifdef DOCUMENTATION_RESUTLS
(base) skoranne@spark-bc08:~/GITHUB/VLSI_LAYOUT/src$ ./test_interaction.exe /scratch1/skoranne/OSS_EDA_TOOLS/DESIGNS/MW16_DATA/MW64_L67_D20.bin z.bin 1 2 3 4
 Reading 1st filename:
 /scratch1/skoranne/OSS_EDA_TOOLS/DESIGNS/MW16_DATA/MW64_L67_D20.bin                                                          
 TOTAL NODES FOR CPU RT =                  54978018
         CPUSortTree     71.60 CPU seconds.     71.60 REAL seconds. FULL TIME:    71.60 MEM: VM    116204836 RSS:     15333472
 |CPU TOTAL INTERACTIONS| =                 255079360
     CPUInteractions     92.15 CPU seconds.     92.15 REAL seconds. FULL TIME:   163.76 MEM: VM    116361892 RSS:     15336548
 |CPU NUM_SINGLETONS| =                  11319424
        CPUSingleton     66.67 CPU seconds.     66.67 REAL seconds. FULL TIME:   230.43 MEM: VM    116363684 RSS:     18557928
CPU OVLP AREA = ****************** CPU OVLP PERIMETER =             0.0000                                                    
 |Roots| =                 114184192 |Rects| =                         0                                                      
             CPUPNUM    147.84 CPU seconds.    147.84 REAL seconds. FULL TIME:   378.27 MEM: VM    145967140 RSS:     25198616
 ===============================GPU MODE ========================================                                             
Loaded :    824670208 BBOX =         5520       43357    23944100    29341447 |T| =     54978018                              
             GPUSort     67.98 CPU seconds.     67.98 REAL seconds. FULL TIME:   450.58 MEM: VM    145967140 RSS:     28420004
 Tree constructed:                  54978018  |RT| =      54978018
            GPURTree      1.11 CPU seconds.      1.11 REAL seconds. FULL TIME:   451.69 MEM: VM    145967140 RSS:     30567592
 |GPU TOTAL INTERACTIONS| =                 255079360
     GPUInteractions      9.12 CPU seconds.      9.12 REAL seconds. FULL TIME:   460.81 MEM: VM    148588580 RSS:     30567596
 |GPU NUM_SINGLETONS| =                  11319424
        GPUSingleton     37.88 CPU seconds.     37.88 REAL seconds. FULL TIME:   498.69 MEM: VM    152258596 RSS:     30567612
GPU OVLP AREA =             0.0000 GPU OVLP PERIMETER =             0.0000
                PNUM      0.00 CPU seconds.      0.00 REAL seconds. FULL TIME:   498.69 MEM: VM    152258596 RSS:     30567612
RLE GPU OVLP AREA =             0.0000 RLE GPU OVLP PERIMETER =             0.0000
             PNUMRLW      0.00 CPU seconds.      0.00 REAL seconds. FULL TIME:   498.69 MEM: VM    152258596 RSS:     30567612
(base) skoranne@spark-bc08:~/GITHUB/VLSI_LAYOUT/src$ 
#endif
