! File   : region_split.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: k-d splits of a set of segments: finds the pairs that may meet without testing all
!          pairs, when the segments can be separated.
!
!   * RegionPlan picks the cut: the middle of the occupied extent, along the axis that separates
!     the items better.  RegionPack makes the item lists of the two halves. An item whose clipped
!     extent (with a margin) meets both halves goes to both.
!   * The halves partition the integer cells of the region, so every meeting point of two items lies
!     in one part that holds both.
! Items that cannot be separated (long, close, parallel) make many parts, so callers bound the work.
module RegionSplitModule
  use, intrinsic :: iso_fortran_env, only: int64, real64
  implicit none
  private
  public :: Region, RegionPlan, RegionPack, RegionHalves, SegmentExtent

  integer(int64), parameter, public :: K_REGION_LEAF = 32      !< all pairs up to this many items
  integer(int64), parameter :: K_MIN_SIDE = 8                  !< margins dominate below this side

  !> The points whose integer floor lies in [x0, x1] x [y0, y1].
  type :: Region
     integer(int64) :: x0 = 0, x1 = 0, y0 = 0, y1 = 0
  end type Region

contains

  !> Extent (xa, xb, ya, yb), margin 2, of the part of segment (x1,y1)-(x2,y2), y1 <= y2, in the
  !> rows of r (margin 2). Empty (xa > xb) when there is none.
  pure function SegmentExtent(x1, y1, x2, y2, r) result(e)
    integer(int64), intent(in) :: x1, y1, x2, y2
    type(Region), intent(in) :: r
    integer(int64) :: e(4), ya, yb
    real(real64) :: slope, a, b
    ya = max(y1, r%y0 - 2); yb = min(y2, r%y1 + 3)
    if (ya > yb) then
       e = [1_int64, 0_int64, 1_int64, 0_int64]
    else if (y1 == y2) then
       e = [min(x1, x2) - 2, max(x1, x2) + 2, ya - 2, yb + 2]
    else
       slope = real(x2 - x1, real64) / real(y2 - y1, real64)
       a = real(x1, real64) + real(ya - y1, real64) * slope
       b = real(x1, real64) + real(yb - y1, real64) * slope
       e = [floor(min(a, b), int64) - 2, ceiling(max(a, b), int64) + 2, ya - 2, yb + 2]
    end if
  end function SegmentExtent

  !> Cut of region r for items with extents ext(4, 1:n): axis 1 = x, 2 = y, 0 = do not split.
  !> The first half ends at coordinate `at`.
  pure subroutine RegionPlan(ext, n, r, axis, at)
    integer(int64), intent(in) :: ext(:, :), n
    type(Region), intent(in) :: r
    integer, intent(out) :: axis
    integer(int64), intent(out) :: at
    integer(int64) :: lo(2), hi(2), cut(2), na(2), nb(2), cost(2), i
    integer :: k
    axis = 0; at = 0
    lo = huge(lo); hi = -huge(hi)
    do i = 1, n
       if (ext(1, i) > r%x1 .or. ext(2, i) < r%x0 .or. ext(3, i) > r%y1 .or. ext(4, i) < r%y0) cycle
       lo(1) = min(lo(1), max(ext(1, i), r%x0)); hi(1) = max(hi(1), min(ext(2, i), r%x1))
       lo(2) = min(lo(2), max(ext(3, i), r%y0)); hi(2) = max(hi(2), min(ext(4, i), r%y1))
    end do
    if (lo(1) > hi(1)) return
    cut = lo + (hi - lo) / 2
    na = 0; nb = 0
    do i = 1, n
       if (ext(1, i) > r%x1 .or. ext(2, i) < r%x0 .or. ext(3, i) > r%y1 .or. ext(4, i) < r%y0) cycle
       do k = 1, 2
          if (ext(2*k - 1, i) <= cut(k)) na(k) = na(k) + 1
          if (ext(2*k, i) > cut(k)) nb(k) = nb(k) + 1
       end do
    end do
    cost = max(na, nb)
    where (hi - lo < K_MIN_SIDE) cost = huge(cost)
    if (all(cost == huge(cost))) return
    if (cost(1) == cost(2)) then                ! neither is better: cut the longer side
       axis = merge(1, 2, hi(1) - lo(1) >= hi(2) - lo(2))
    else
       axis = merge(1, 2, cost(1) < cost(2))
    end if
    at = cut(axis)
  end subroutine RegionPlan

  pure subroutine RegionHalves(r, axis, at, a, b)
    type(Region), intent(in) :: r
    integer, intent(in) :: axis
    integer(int64), intent(in) :: at
    type(Region), intent(out) :: a, b
    a = r; b = r
    if (axis == 1) then
       a%x1 = at; b%x0 = at + 1
    else
       a%y1 = at; b%y0 = at + 1
    end if
  end subroutine RegionHalves

  !> The items of list(1:n) whose extent meets region r.
  pure subroutine RegionPack(ext, list, n, r, sub, m)
    integer(int64), intent(in) :: ext(:, :), list(:), n
    type(Region), intent(in) :: r
    integer(int64), allocatable, intent(out) :: sub(:)
    integer(int64), intent(out) :: m
    integer(int64) :: i
    allocate(sub(n))
    m = 0
    do i = 1, n
       if (ext(1, i) > r%x1 .or. ext(2, i) < r%x0 .or. ext(3, i) > r%y1 .or. ext(4, i) < r%y0) cycle
       m = m + 1; sub(m) = list(i)
    end do
  end subroutine RegionPack
end module RegionSplitModule
