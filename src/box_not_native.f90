! File    : box_not_native.f90
! Purpose : Fortran binding of the native (CUDA/HIP) box NOT kernel in box_not_gpu.cu.
!           ComputeNOTNative has exactly the interface and results of ComputeNOTGPU
!           (interaction.f90, Fortran OpenMP target) so CalculateNOT can switch between them
!           with MAGPARSER_KERNEL_IMPL=native for an end-to-end A/B on the same run.
module BoxNotNativeModule
  use, intrinsic :: iso_fortran_env, only: int8, int32, int64
  use, intrinsic :: iso_c_binding
  use GeometryModule, only: Box
  use RTreeBuilder, only: RTreeNode
  implicit none
  private
  public :: ComputeNOTNative

  interface
     type(c_ptr) function box_not_native_count(nodes, nnodes, bB, nB, root, bA, nA, cnt, nfb, status) &
          bind(C, name='box_not_native_count')
       import :: c_ptr, c_int64_t, c_int
       type(c_ptr), value :: nodes, bB, bA
       integer(c_int64_t), value :: nnodes, nB, root, nA
       integer(c_int64_t), intent(out) :: cnt, nfb
       integer(c_int), intent(out) :: status
     end function box_not_native_count
     integer(c_int) function box_not_native_fill(h, outp, flags) bind(C, name='box_not_native_fill')
       import :: c_ptr, c_int
       type(c_ptr), value :: h, outp, flags
     end function box_not_native_fill
  end interface

contains

  subroutine ComputeNOTNative(TreeNodes, NumNodes, SortedBoxesB, NumBoxesB, RootIndex, &
       BoxesA, NumBoxesA, OutBoxes, OutCount, Fallback, NumFallback, Status)
    integer(kind=int64), intent(in) :: NumNodes, NumBoxesB, NumBoxesA, RootIndex
    type(RTreeNode), intent(in), target :: TreeNodes(NumNodes)
    type(Box), intent(in), target       :: SortedBoxesB(NumBoxesB)
    type(Box), intent(in), target       :: BoxesA(NumBoxesA)
    type(Box), allocatable, intent(out), target :: OutBoxes(:)
    integer(kind=int64), intent(out) :: OutCount
    integer(kind=int64), allocatable, intent(out) :: Fallback(:)
    integer(kind=int64), intent(out) :: NumFallback
    integer(kind=int32), intent(out) :: Status
    integer(kind=int8), allocatable, target :: Flags(:)
    type(c_ptr) :: h
    integer(c_int) :: st, rc
    integer(int64) :: I, K
    OutCount = 0; NumFallback = 0; Status = 0
    if (NumBoxesA <= 0 .or. NumBoxesB <= 0 .or. NumNodes <= 0 .or. RootIndex <= 0) then
       Status = 1; allocate(OutBoxes(0), Fallback(0)); return
    end if
    h = box_not_native_count(c_loc(TreeNodes), NumNodes, c_loc(SortedBoxesB), NumBoxesB, RootIndex, &
         c_loc(BoxesA), NumBoxesA, OutCount, NumFallback, st)
    if (.not. c_associated(h)) then
       Status = 5; OutCount = 0; allocate(OutBoxes(0), Fallback(0)); return
    end if
    allocate(OutBoxes(max(OutCount, 1_int64)), Flags(NumBoxesA))
    rc = box_not_native_fill(h, c_loc(OutBoxes), c_loc(Flags))
    if (rc /= 0) then
       Status = 6; OutCount = 0; deallocate(OutBoxes); allocate(OutBoxes(0), Fallback(0)); return
    end if
    allocate(Fallback(NumFallback))
    K = 0
    do I = 1, NumBoxesA
       if (Flags(I) /= 0_int8) then
          K = K + 1; Fallback(K) = I
       end if
    end do
  end subroutine ComputeNOTNative
end module BoxNotNativeModule
