!> Exact predicates on integer polygons (|coordinate| <= K_SAFE_COORD = 2**30 - 1), built on the
!> layout engine's ExactPredicatesModule. No tolerances.
module fc_polygon
  use fc_kinds, only: i4, i8
  use ExactPredicatesModule, only: orient2d, in_box => on_closed_segment, seg_intersect_kind, K_SEG_NONE
  implicit none
  private
  public :: twice_signed_area, locate_point, is_simple
  integer, parameter, public :: OUTSIDE = -1, ON_BOUNDARY = 0, INSIDE = 1

contains

  !> > 0 counter-clockwise. Exact while the result fits int64 (any simple polygon in range does);
  !> the partial sums may wrap, which two's complement addition undoes.
  pure function twice_signed_area(x, y) result(a)
    integer(i8), intent(in) :: x(:), y(:)
    integer(i8) :: a
    integer :: k, l
    a = 0
    do k = 1, size(x)
       l = mod(k, size(x)) + 1
       a = a + ((x(k) - x(1))*(y(l) - y(1)) - (x(l) - x(1))*(y(k) - y(1)))
    end do
  end function twice_signed_area

  !> Even-odd rule, with the boundary reported separately.
  pure function locate_point(x, y, px, py) result(where_)
    integer(i8), intent(in) :: x(:), y(:), px, py
    integer :: where_
    integer :: k, l
    logical :: odd
    odd = .false.
    do k = 1, size(x)
       l = mod(k, size(x)) + 1
       if (on_edge(x(k), y(k), x(l), y(l), px, py)) then
          where_ = ON_BOUNDARY; return
       end if
       if ((y(k) > py) .neqv. (y(l) > py)) then
          if ((orient2d(x(k), y(k), x(l), y(l), px, py) > 0) .eqv. (y(l) > y(k))) odd = .not. odd
       end if
    end do
    where_ = merge(INSIDE, OUTSIDE, odd)
  end function locate_point

  !> No two edges meet except consecutive ones at their common vertex. O(n**2): for checks.
  pure logical function is_simple(x, y)
    integer(i8), intent(in) :: x(:), y(:)
    integer :: n, a, b, a2, b2
    n = size(x)
    is_simple = n >= 3
    do a = 1, n
       if (.not. is_simple) return
       a2 = mod(a, n) + 1
       if (x(a) == x(a2) .and. y(a) == y(a2)) is_simple = .false.
       do b = a + 1, n
          b2 = mod(b, n) + 1
          if (a2 == b) then                 ! consecutive: the free ends must not fold back
             if (folds_back(a, b, b2)) is_simple = .false.
          else if (b2 == a) then
             if (folds_back(b, a, a2)) is_simple = .false.
          else if (seg_intersect_kind(x(a), y(a), x(a2), y(a2), x(b), y(b), x(b2), y(b2)) /= K_SEG_NONE) then
             is_simple = .false.
          end if
       end do
    end do
  contains
    pure logical function folds_back(p, q, r)
      integer, intent(in) :: p, q, r
      folds_back = on_edge(x(p), y(p), x(q), y(q), x(r), y(r)) .or. &
                   on_edge(x(q), y(q), x(r), y(r), x(p), y(p))
    end function folds_back
  end function is_simple

  !> c on the closed segment a-b (the engine's on_closed_segment presumes collinear points).
  elemental logical function on_edge(ax, ay, bx, by, cx, cy)
    integer(i8), intent(in) :: ax, ay, bx, by, cx, cy
    on_edge = in_box(ax, ay, bx, by, cx, cy)
    if (on_edge) on_edge = orient2d(ax, ay, bx, by, cx, cy) == 0
  end function on_edge
end module fc_polygon
