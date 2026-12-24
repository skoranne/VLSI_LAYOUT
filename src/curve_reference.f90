! File   : curve_reference.f90
! Purpose: What PostScript and Inkscape do with curves, to compare C2NurbsModule against.  Written
!          from the published descriptions; used by C2CURVE.exe and test_c2_nurbs.exe only.
!   ps_path          PostScript paths: lines and cubic Bezier segments (PostScript Language Reference,
!                    3rd ed., section 4.4.1; its operator arc makes "one or more" of them, Ghostscript
!                    one per quadrant)
!   ps_path_refined  the same with arcs divided until they are within a tolerance
!   ps_flatten       flattenpath as Ghostscript does it: 2^k equal parameter steps, k from the
!                    second differences (rule stated in gxpflat.c)
!   cairo_flatten    recursive halving until the handles are within the tolerance (cairo, which
!                    draws for Inkscape)
!   schneider_fit    P. J. Schneider, "An Algorithm for Automatically Fitting Digitized Curves",
!                    Graphics Gems, 1990: Inkscape's pencil tool and path simplification
module CurveReferenceModule
  use, intrinsic :: iso_fortran_env, only: int32, int64, real64
  use NurbsCurveModule, only: BezSpan, bez_eval, bez_eval_deriv, bez_subspan
  implicit none
  private
  public :: ps_path, ps_path_refined, ps_flatten, cairo_flatten, schneider_fit
  public :: chain_deviation, polygon_deviation, chain_jumps, dense_loop, quantize

contains

  pure function ps_segment(a) result(c)
    type(BezSpan), intent(in) :: a
    type(BezSpan) :: b, c
    real(real64)  :: k
    b = standard(a); c = b
    if (b%degree /= 2) return
    k = 4.0_real64 * b%cw(2) / (3.0_real64 * (1.0_real64 + b%cw(2)))    ! arc with end weights 1
    c = BezSpan(degree=3, owner=b%owner)
    c%cx = [b%cx(1), b%cx(1) + k * (b%cx(2) - b%cx(1)), b%cx(3) + k * (b%cx(2) - b%cx(3)), b%cx(3)]
    c%cy = [b%cy(1), b%cy(1) + k * (b%cy(2) - b%cy(1)), b%cy(3) + k * (b%cy(2) - b%cy(3)), b%cy(3)]
  end function ps_segment

  subroutine ps_path(p, q)
    type(BezSpan), intent(in) :: p(:)
    type(BezSpan), allocatable, intent(out) :: q(:)
    integer(int32) :: i
    allocate(q(size(p)))
    do i = 1, size(p)
       q(i) = ps_segment(p(i))
    end do
  end subroutine ps_path

  subroutine ps_path_refined(p, tol, q)
    type(BezSpan), intent(in) :: p(:)
    real(real64),  intent(in) :: tol
    type(BezSpan), allocatable, intent(out) :: q(:)
    type(BezSpan)  :: s
    integer(int32) :: i, j, n, m(size(p))
    real(real64)   :: half, r
    m = 1
    do i = 1, size(p)
       if (p(i)%degree /= 2) cycle
       s = standard(p(i)); half = acos(min(1.0_real64, s%cw(2)))
       r = hypot(p(i)%cx(3) - p(i)%cx(1), p(i)%cy(3) - p(i)%cy(1)) / (2.0_real64 * max(sin(half), 1.0e-12_real64))
       ! error of a 90 degree segment 2.73e-4 r, falling with the 6th power of the angle; a third
       ! more because equal parameter steps are not equal angles
       m(i) = max(1, ceiling(half / 0.78539816339744831_real64 * (3.6e-4_real64 * r / tol)**(1.0_real64 / 6.0_real64)))
    end do
    allocate(q(sum(m))); n = 0
    do i = 1, size(p)
       do j = 1, m(i)
          call bez_subspan(p(i), real(j - 1, real64) / m(i), real(j, real64) / m(i), s)
          n = n + 1; q(n) = ps_segment(s)
       end do
    end do
  end subroutine ps_path_refined

  !> A rational quadratic with end weights 1.
  pure function standard(b) result(c)
    type(BezSpan), intent(in) :: b
    type(BezSpan) :: c
    c = b
    if (b%degree /= 2) return
    c%cw(1:3) = [1.0_real64, b%cw(2) / sqrt(b%cw(1) * b%cw(3)), 1.0_real64]
  end function standard

  !> Points rounded to multiples of unit, as in a file or a fixed point path.
  elemental subroutine quantize(b, unit)
    type(BezSpan), intent(inout) :: b
    real(real64),  intent(in)    :: unit
    b%cx = anint(b%cx / unit) * unit; b%cy = anint(b%cy / unit) * unit
  end subroutine quantize

  subroutine push(xy, n, x, y)
    real(real64), allocatable, intent(inout) :: xy(:,:)
    integer(int64), intent(inout) :: n
    real(real64),   intent(in)    :: x, y
    real(real64), allocatable :: t(:,:)
    if (n == size(xy, 2, kind=int64)) then
       allocate(t(2, 2 * n + 64)); t(:, 1:n) = xy(:, 1:n); call move_alloc(t, xy)
    end if
    n = n + 1; xy(1, n) = x; xy(2, n) = y
  end subroutine push

  subroutine ps_flatten(p, flat, xy, n)
    type(BezSpan), intent(in) :: p(:)
    real(real64),  intent(in) :: flat
    real(real64), allocatable, intent(inout) :: xy(:,:)
    integer(int64), intent(out) :: n
    integer(int32) :: i, j, k, m
    real(real64)   :: d, q, h, ax, bx, cx, ay, by, cy, x, y, d1x, d2x, d3x, d1y, d2y, d3y
    if (.not. allocated(xy)) allocate(xy(2, 1024))
    n = 0
    do i = 1, size(p)
       call push(xy, n, p(i)%cx(1), p(i)%cy(1))
       if (p(i)%degree == 1) cycle
       associate (px => p(i)%cx, py => p(i)%cy)
         d = max(abs(px(1) - 2 * px(2) + px(3)), abs(px(2) - 2 * px(3) + px(4))) &
              + max(abs(py(1) - 2 * py(2) + py(3)), abs(py(2) - 2 * py(3) + py(4)))
         q = 0.75_real64 * d / flat; k = 0
         do while (q > 1.0_real64)
            k = k + 1; q = q / 4.0_real64
         end do
         m = 2**k; h = 1.0_real64 / m
         cx = 3 * (px(2) - px(1)); bx = 3 * (px(3) - px(2)) - cx; ax = px(4) - px(1) - cx - bx
         cy = 3 * (py(2) - py(1)); by = 3 * (py(3) - py(2)) - cy; ay = py(4) - py(1) - cy - by
         x = px(1); y = py(1)                          ! forward differences
         d1x = ((ax * h + bx) * h + cx) * h; d2x = (6 * ax * h + 2 * bx) * h * h; d3x = 6 * ax * h**3
         d1y = ((ay * h + by) * h + cy) * h; d2y = (6 * ay * h + 2 * by) * h * h; d3y = 6 * ay * h**3
         do j = 1, m - 1
            x = x + d1x; d1x = d1x + d2x; d2x = d2x + d3x
            y = y + d1y; d1y = d1y + d2y; d2y = d2y + d3y
            call push(xy, n, x, y)
         end do
       end associate
    end do
  end subroutine ps_flatten

  subroutine cairo_flatten(p, tol, xy, n)
    type(BezSpan), intent(in) :: p(:)
    real(real64),  intent(in) :: tol
    real(real64), allocatable, intent(inout) :: xy(:,:)
    integer(int64), intent(out) :: n
    integer(int32) :: i
    if (.not. allocated(xy)) allocate(xy(2, 1024))
    n = 0
    do i = 1, size(p)
       if (p(i)%degree == 1) then
          call push(xy, n, p(i)%cx(1), p(i)%cy(1))
       else
          call halve(p(i)%cx, p(i)%cy, 0)
       end if
    end do
  contains
    recursive subroutine halve(x, y, depth)
      real(real64),   intent(in) :: x(4), y(4)
      integer(int32), intent(in) :: depth
      real(real64) :: l(4), r(4), lx(4), rx(4)
      if (depth >= 24 .or. max(handle(x, y, 2), handle(x, y, 3)) < tol * tol) then
         call push(xy, n, x(1), y(1)); return
      end if
      call split(x, lx, rx); call split(y, l, r)
      call halve(lx, l, depth + 1); call halve(rx, r, depth + 1)
    end subroutine halve
    pure real(real64) function handle(x, y, k) result(d)   ! squared distance of a handle from the chord
      real(real64),   intent(in) :: x(4), y(4)
      integer(int32), intent(in) :: k
      real(real64) :: vx, vy, wx, wy, t
      vx = x(4) - x(1); vy = y(4) - y(1); wx = x(k) - x(1); wy = y(k) - y(1)
      t = 0.0_real64
      if (vx * vx + vy * vy > 0.0_real64) t = min(1.0_real64, max(0.0_real64, (wx * vx + wy * vy) / (vx * vx + vy * vy)))
      d = (wx - t * vx)**2 + (wy - t * vy)**2
    end function handle
    pure subroutine split(v, l, r)
      real(real64), intent(in)  :: v(4)
      real(real64), intent(out) :: l(4), r(4)
      real(real64) :: m
      m = 0.5_real64 * (v(2) + v(3))
      l(1) = v(1); r(4) = v(4)
      l(2) = 0.5_real64 * (v(1) + v(2)); r(3) = 0.5_real64 * (v(3) + v(4))
      l(3) = 0.5_real64 * (l(2) + m);    r(2) = 0.5_real64 * (m + r(3))
      l(4) = 0.5_real64 * (l(3) + r(2)); r(1) = l(4)
    end subroutine split
  end subroutine cairo_flatten

  !> Cubic segments within tol of the closed point sequence d (the first point is repeated at the end).
  subroutine schneider_fit(d, tol, q, nq)
    real(real64), intent(in) :: d(:,:), tol
    type(BezSpan), allocatable, intent(inout) :: q(:)
    integer(int64), intent(out) :: nq
    real(real64) :: t(2)
    integer(int32) :: n
    n = size(d, 2)
    if (.not. allocated(q)) allocate(q(256))
    nq = 0
    t = unit(d(:, 2) - d(:, n - 1))                    ! closed: one tangent for both ends
    call cubic(1, n, t, -t)
  contains
    pure function unit(v) result(u)
      real(real64), intent(in) :: v(2)
      real(real64) :: u(2)
      u = v / max(norm2(v), 1.0e-30_real64)
    end function unit
    pure subroutine at(c, t, p, p1, p2)
      real(real64), intent(in)  :: c(2, 4), t
      real(real64), intent(out) :: p(2), p1(2), p2(2)
      real(real64) :: s
      s = 1 - t
      p  = s**3 * c(:, 1) + 3 * s * s * t * c(:, 2) + 3 * s * t * t * c(:, 3) + t**3 * c(:, 4)
      p1 = 3 * (s * s * (c(:, 2) - c(:, 1)) + 2 * s * t * (c(:, 3) - c(:, 2)) + t * t * (c(:, 4) - c(:, 3)))
      p2 = 6 * (s * (c(:, 1) - 2 * c(:, 2) + c(:, 3)) + t * (c(:, 2) - 2 * c(:, 3) + c(:, 4)))
    end subroutine at
    recursive subroutine cubic(a, b, ta, tb)
      integer(int32), intent(in) :: a, b
      real(real64),   intent(in) :: ta(2), tb(2)
      real(real64), allocatable :: u(:)
      real(real64)   :: c(2, 4), len, e, emax, p(2), p1(2), p2(2), den, tc(2)
      integer(int32) :: i, it, m
      type(BezSpan), allocatable :: g(:)
      len = norm2(d(:, b) - d(:, a))
      c(:, 1) = d(:, a); c(:, 4) = d(:, b)
      c(:, 2) = c(:, 1) + ta * len / 3; c(:, 3) = c(:, 4) + tb * len / 3
      if (b - a > 1) then
         allocate(u(a:b)); u(a) = 0
         do i = a + 1, b
            u(i) = u(i - 1) + norm2(d(:, i) - d(:, i - 1))
         end do
         u = u / u(b)
         do it = 0, 4                                  ! fit, reparameterize (Newton), fit again
            call least_squares(a, b, u, ta, tb, c)
            emax = 0; m = (a + b) / 2
            do i = a + 1, b - 1
               call at(c, u(i), p, p1, p2)
               e = sum((p - d(:, i))**2)
               if (e > emax) then
                  emax = e; m = i
               end if
            end do
            if (emax <= tol * tol) exit
            if (emax > 16 * tol * tol .or. it == 4) exit
            do i = a + 1, b - 1
               call at(c, u(i), p, p1, p2)
               den = sum(p1 * p1) + sum((p - d(:, i)) * p2)
               if (den /= 0) u(i) = min(1.0_real64, max(0.0_real64, u(i) - sum((p - d(:, i)) * p1) / den))
            end do
         end do
         if (emax > tol * tol) then
            tc = unit(d(:, m - 1) - d(:, m + 1))
            deallocate(u)
            call cubic(a, m, ta, tc); call cubic(m, b, -tc, tb)
            return
         end if
      end if
      if (nq == size(q)) then
         allocate(g(2 * nq)); g(1:nq) = q(1:nq); call move_alloc(g, q)
      end if
      nq = nq + 1
      q(nq) = BezSpan(degree=3); q(nq)%cx = c(1, :); q(nq)%cy = c(2, :)
    end subroutine cubic
    subroutine least_squares(a, b, u, ta, tb, c)
      integer(int32), intent(in) :: a, b
      real(real64),   intent(in) :: u(a:b), ta(2), tb(2)
      real(real64),   intent(inout) :: c(2, 4)
      real(real64) :: c11, c12, c22, x1, x2, s, t, b0, b1, b2, b3, r(2), det, l1, l2, len
      integer(int32) :: i
      c11 = 0; c12 = 0; c22 = 0; x1 = 0; x2 = 0
      do i = a, b
         t = u(i); s = 1 - t
         b0 = s**3; b1 = 3 * s * s * t; b2 = 3 * s * t * t; b3 = t**3
         r = d(:, i) - c(:, 1) * (b0 + b1) - c(:, 4) * (b2 + b3)
         c11 = c11 + b1 * b1; c22 = c22 + b2 * b2; c12 = c12 + b1 * b2 * dot_product(ta, tb)
         x1 = x1 + b1 * dot_product(ta, r); x2 = x2 + b2 * dot_product(tb, r)
      end do
      det = c11 * c22 - c12 * c12; len = norm2(c(:, 4) - c(:, 1))
      l1 = 0; l2 = 0
      if (abs(det) > 1.0e-12_real64 * c11 * c22) then
         l1 = (x1 * c22 - x2 * c12) / det; l2 = (c11 * x2 - c12 * x1) / det
      end if
      if (l1 < 1.0e-6_real64 * len .or. l2 < 1.0e-6_real64 * len) then
         l1 = len / 3; l2 = l1
      end if
      c(:, 2) = c(:, 1) + ta * l1; c(:, 3) = c(:, 4) + tb * l2
    end subroutine least_squares
  end subroutine schneider_fit

  ! ---------------------------------------------------------------------------------- measuring
  !> The loop as points no further apart than a chord error of eps allows; the first is repeated.
  subroutine dense_loop(p, eps, d)
    type(BezSpan), intent(in) :: p(:)
    real(real64),  intent(in) :: eps
    real(real64), allocatable, intent(out) :: d(:,:)
    integer(int32) :: i, k, n, m(size(p))
    real(real64)   :: x, y, dx, dy, ddx, ddy, g
    do i = 1, size(p)
       g = 0
       do k = 0, 8
          call bez_eval_deriv(p(i), k / 8.0_real64, x, y, dx, dy, ddx, ddy)
          g = max(g, hypot(ddx, ddy))
       end do
       m(i) = max(4, ceiling(sqrt(g / (8 * eps))))
    end do
    allocate(d(2, sum(m) + 1)); n = 0
    do i = 1, size(p)
       do k = 0, m(i) - 1
          n = n + 1; call bez_eval(p(i), real(k, real64) / m(i), d(1, n), d(2, n))
       end do
    end do
    d(:, n + 1) = d(:, 1)
  end subroutine dense_loop

  !> Distance of a point from the loop d near segment j; j follows a point that moves along the loop.
  subroutine follow(d, x, y, j, dist)
    real(real64),   intent(in)    :: d(:,:), x, y
    integer(int32), intent(inout) :: j
    real(real64),   intent(out)   :: dist
    integer(int32) :: n, k, jb, miss
    real(real64)   :: e, best
    n = size(d, 2) - 1; best = seg(j); jb = j
    do k = -1, 1, 2                                    ! both ways until it has got worse for a while
       miss = 0
       do while (miss < 200 .and. miss < n)
          miss = miss + 1
          e = seg(modulo(jb + k * miss - 1, n) + 1)
          if (e < best) then
             best = e; jb = modulo(jb + k * miss - 1, n) + 1; miss = 0
          end if
       end do
    end do
    if (best > 1.0_real64) then                        ! perhaps across a corner: look at all
       jb = nearest_segment(d, x, y); best = seg(jb)
    end if
    j = jb; dist = sqrt(best)
  contains
    pure real(real64) function seg(i) result(r)
      integer(int32), intent(in) :: i
      real(real64) :: vx, vy, wx, wy, t
      vx = d(1, i + 1) - d(1, i); vy = d(2, i + 1) - d(2, i); wx = x - d(1, i); wy = y - d(2, i)
      t = min(1.0_real64, max(0.0_real64, (wx * vx + wy * vy) / max(vx * vx + vy * vy, 1.0e-30_real64)))
      r = (wx - t * vx)**2 + (wy - t * vy)**2
    end function seg
  end subroutine follow

  pure integer(int32) function nearest_segment(d, x, y) result(j)
    real(real64), intent(in) :: d(:,:), x, y
    real(real64)   :: vx, vy, wx, wy, t, e, best
    integer(int32) :: i
    best = huge(best); j = 1
    do i = 1, size(d, 2) - 1
       vx = d(1, i + 1) - d(1, i); vy = d(2, i + 1) - d(2, i); wx = x - d(1, i); wy = y - d(2, i)
       t = min(1.0_real64, max(0.0_real64, (wx * vx + wy * vy) / max(vx * vx + vy * vy, 1.0e-30_real64)))
       e = (wx - t * vx)**2 + (wy - t * vy)**2
       if (e < best) then
          best = e; j = i
       end if
    end do
  end function nearest_segment

  real(real64) function chain_deviation(d, q) result(e)
    real(real64),  intent(in) :: d(:,:)
    type(BezSpan), intent(in) :: q(:)
    integer(int32), parameter :: K = 16
    integer(int32) :: i, m, j
    real(real64)   :: x, y, r
    e = 0; j = nearest_segment(d, q(1)%cx(1), q(1)%cy(1))
    do i = 1, size(q)
       do m = 0, K - 1
          call bez_eval(q(i), real(m, real64) / K, x, y); call follow(d, x, y, j, r); e = max(e, r)
       end do
    end do
  end function chain_deviation

  real(real64) function polygon_deviation(d, xy) result(e)
    real(real64), intent(in) :: d(:,:), xy(:,:)
    integer(int32) :: i, m, j, n, i1
    real(real64)   :: r, p(2)
    n = size(xy, 2); e = 0; j = nearest_segment(d, xy(1, 1), xy(2, 1))
    do i = 1, n
       i1 = modulo(i, n) + 1
       do m = 0, 7
          p = xy(:, i) + (xy(:, i1) - xy(:, i)) * m / 8.0_real64
          call follow(d, p(1), p(2), j, r); e = max(e, r)
       end do
    end do
  end function polygon_deviation

  !> Largest turn (rad) and curvature step (1/dbu) at the joints of a closed chain.
  subroutine chain_jumps(q, turn, dkappa)
    type(BezSpan), intent(in)  :: q(:)
    real(real64),  intent(out) :: turn, dkappa
    integer(int32) :: i, j
    real(real64)   :: x, y, a(4), b(4), ka, kb
    turn = 0; dkappa = 0
    do i = 1, size(q)
       j = modulo(i, size(q)) + 1
       call bez_eval_deriv(q(i), 1.0_real64, x, y, a(1), a(2), a(3), a(4))
       call bez_eval_deriv(q(j), 0.0_real64, x, y, b(1), b(2), b(3), b(4))
       if (hypot(a(1), a(2)) < 1.0e-9_real64 .or. hypot(b(1), b(2)) < 1.0e-9_real64) cycle
       turn = max(turn, atan2(abs(a(1) * b(2) - a(2) * b(1)), a(1) * b(1) + a(2) * b(2)))
       ka = (a(1) * a(4) - a(2) * a(3)) / hypot(a(1), a(2))**3
       kb = (b(1) * b(4) - b(2) * b(3)) / hypot(b(1), b(2))**3
       dkappa = max(dkappa, abs(ka - kb))
    end do
  end subroutine chain_jumps
end module CurveReferenceModule
