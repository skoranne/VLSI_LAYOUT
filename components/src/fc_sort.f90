!> Stable argsort (bottom-up merge, O(n log n), no recursion, no stack temporaries).
module fc_sort
  use fc_kinds, only: dp, i8
  implicit none
  private
  public :: argsort

  interface argsort
     module procedure argsort_i8, argsort_dp
  end interface argsort

contains

  !> key(perm(1)) <= key(perm(2)) <= ...; equal keys keep their order. size(perm) >= size(key).
  pure subroutine argsort_i8(key, perm)
    integer(i8), intent(in)  :: key(:)
    integer(i8), intent(out) :: perm(:)
    integer(i8), allocatable :: work(:)
    integer(i8) :: n, width, lo, mid, hi, i, j, k
    n = size(key, kind=i8)
    do i = 1, n
       perm(i) = i
    end do
    allocate(work(n))
    width = 1
    do while (width < n)
       do lo = 1, n, 2*width
          mid = min(lo + width - 1, n); hi = min(lo + 2*width - 1, n)
          i = lo; j = mid + 1
          do k = lo, hi
             if (j > hi) then
                work(k) = perm(i); i = i + 1
             else if (i > mid) then
                work(k) = perm(j); j = j + 1
             else if (key(perm(j)) < key(perm(i))) then
                work(k) = perm(j); j = j + 1
             else
                work(k) = perm(i); i = i + 1
             end if
          end do
       end do
       do i = 1, n
          perm(i) = work(i)
       end do
       width = 2*width
    end do
  end subroutine argsort_i8

  !> Real keys, by the order-preserving map of IEEE doubles to integers: -0 = +0, NaNs last.
  pure subroutine argsort_dp(key, perm)
    real(dp), intent(in)     :: key(:)
    integer(i8), intent(out) :: perm(:)
    integer(i8), allocatable :: ikey(:)
    integer(i8) :: i
    allocate(ikey(size(key, kind=i8)))
    do i = 1, size(key, kind=i8)
       if (key(i) /= key(i)) then
          ikey(i) = huge(0_i8)
       else
          ikey(i) = transfer(key(i) + 0.0_dp, 0_i8)
          if (ikey(i) < 0) ikey(i) = -ibclr(ikey(i), 63)
       end if
    end do
    call argsort_i8(ikey, perm)
  end subroutine argsort_dp
end module fc_sort
