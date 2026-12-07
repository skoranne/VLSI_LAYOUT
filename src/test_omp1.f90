module tiny
  use iso_fortran_env, only: int64, int32, real64
  implicit none

  type :: Box
     real(real64) :: X1, Y1, X2, Y2
  end type Box

contains

subroutine PerformMergeGPU(sorted_boxes, num_boxes, root_index, tree_nodes, num_nodes, nedges)
  type(Box), intent(in) :: sorted_boxes(num_boxes)
  integer(kind=int64), intent(in) :: num_boxes, root_index, num_nodes
  type(Box), intent(in) :: tree_nodes(num_nodes)   ! pretend a leaf‑only tree
  integer(kind=int32), intent(out) :: nedges
  integer(kind=int32) :: global_edge_count
  integer(kind=int32), parameter :: CHUNK_SIZE = 256
  integer(kind=int32), parameter :: LIMIT_EDGES = CHUNK_SIZE*50
  integer(kind=int32) :: i, j, idx
  integer(kind=int32), allocatable :: d_edges(:,:)

  allocate(d_edges(2, LIMIT_EDGES))

  global_edge_count = 0
  !$omp target data map(to: sorted_boxes(1:num_boxes), &
  !$omp                tree_nodes(1:num_nodes)) &
  !$omp               map(tofrom: d_edges) &
  !$omp               map(tofrom: global_edge_count)

  do i = 1, num_boxes
     ! No reduction on global_edge_count: the atomic capture below updates it. It must be mapped
     ! on this construct: a scalar is otherwise implicitly firstprivate in a target region and
     ! every increment is lost (0 edges with OMP_TARGET_OFFLOAD=DISABLED).
     !$omp target teams distribute parallel do &
     !$omp   private(j, idx) map(tofrom: global_edge_count) map(tofrom: d_edges)
     do j = i+1, num_boxes
        if (abs(sorted_boxes(i)%X1 - sorted_boxes(j)%X1) < 1.0) then
           !$omp atomic capture
           idx = global_edge_count
           global_edge_count = global_edge_count + 1
           !$omp end atomic
           if (idx < LIMIT_EDGES) then
              d_edges(1, idx+1) = i
              d_edges(2, idx+1) = j
           end if
        end if
     end do
  end do
  !$omp end target data

  print *, "edges generated:", global_edge_count
  nedges = global_edge_count
end subroutine PerformMergeGPU

end module tiny

! Pairs (i < j) with |x1(i) - x1(j)| < 1, counted on the device and checked against the host.
program test_omp1
  use tiny
  implicit none
  integer(kind=int64), parameter :: n = 300
  type(Box) :: b(n), t(1)
  integer(kind=int32) :: got, want
  integer :: i, j
  do i = 1, int(n)
     b(i) = Box(real(mod(i * 37, 50), real64) * 0.75_real64, 0.0_real64, 1.0_real64, 1.0_real64)
  end do
  t(1) = b(1)
  want = 0
  do i = 1, int(n)
     do j = i + 1, int(n)
        if (abs(b(i)%X1 - b(j)%X1) < 1.0) want = want + 1
     end do
  end do
  call PerformMergeGPU(b, n, 1_int64, t, 1_int64, got)
  if (got /= want) then
     print *, 'device edges', got, ' host edges', want
     error stop 'test_omp1: edge count differs from the host count'
  end if
  print *, 'test_omp1: PASS'
end program test_omp1
