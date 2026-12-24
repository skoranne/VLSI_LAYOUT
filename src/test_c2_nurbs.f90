! File   : test_c2_nurbs.f90
! Purpose: Tests of C2NurbsModule.
!   1. any control points, knots and weights give a curve with continuous first and second derivative
!   2. a span equals the curve of the same knots by de Boor's recursion
!   3. fitted circles, rounded polygons and arc chains keep the tolerance, measured along the whole curve
!   4. loops that cannot be C2 are refused
!   5. polygons stay within the chord error of the curve, and need few vertices
!   6. areas agree with Green's theorem on the Bezier spans and with the circle
program test_c2_nurbs
  use, intrinsic :: iso_fortran_env, only: int32, int64, real32, real64
  use NurbsCurveModule
  use C2NurbsModule
  use CurveReferenceModule, only: dense_loop, polygon_deviation, chain_deviation, chain_jumps
  implicit none
  real(real64), parameter :: PI = acos(-1.0_real64)
  integer(int32) :: checks = 0, fails = 0, k
  integer(int32), allocatable :: seed(:)
  call random_seed(size=k); allocate(seed(k)); seed = 20261224; call random_seed(put=seed)
  call smooth_joints(.false.); call smooth_joints(.true.)
  do k = 1, 5
     call circle(10.0_real64**k * 1.7_real64, 0.25_real64)
     call circle(10.0_real64**k * 1.7_real64, 0.01_real64)
  end do
  call polygons()
  call refused()
  write(*, '(A,I0,A,I0,A)') merge('PASS', 'FAIL', fails == 0)//' test_c2_nurbs: ', checks, ' checks, ', fails, ' failures'
  if (fails > 0) error stop 1

contains

  subroutine check(ok, what, x)
    logical,          intent(in) :: ok
    character(len=*), intent(in) :: what
    real(real64),     intent(in) :: x
    checks = checks + 1
    if (ok) return
    fails = fails + 1
    write(*, '(A,ES14.5)') 'FAIL '//what, x
  end subroutine check

  subroutine smooth_joints(rational)
    logical, intent(in) :: rational
    integer(int32), parameter :: N = 40
    real(real64)   :: d(2, N), r(N), p(2, 0:2), q(2, 0:2), e, t, m, s(2)
    real(real32)   :: h(N), w(N)
    integer(int64) :: i, first(3)
    integer(int32) :: rep, o
    type(C2Set)    :: c
    type(BezSpan), allocatable :: b(:)
    real(real64),  allocatable :: l(:,:)
    do rep = 1, 10
       call random_number(d); d = d * 2.0e4_real64 - 1.0e4_real64
       call random_number(r); h = real(10.0_real64**(3.0_real64 * r), real32)      ! 1 .. 1000: uneven knots
       call random_number(r); w = real(0.2_real64 + 2.0_real64 * r, real32)
       first = [1_int64, 24_int64, N + 1_int64]
       if (rational) then
          call c2_make(d, h, first, c, w)
       else
          call c2_make(d, h, first, c)
       end if
       do k = 1, 2
          m = 0
          do i = 1, first(k + 1) - first(k)
             call c2_eval(c, int(k, int64), i, 1.0_real64, p(:, 0), p(:, 1), p(:, 2))
             call c2_eval(c, int(k, int64), modulo(i, first(k + 1) - first(k)) + 1, 0.0_real64, q(:, 0), q(:, 1), q(:, 2))
             do o = 0, 2
                e = norm2(p(:, o) - q(:, o)) / (1.0_real64 + norm2(p(:, o)))
                m = max(m, e)
             end do
             call random_number(t)
             call c2_eval(c, int(k, int64), i, t, p(:, 0), p(:, 1), p(:, 2))
             call de_boor(c, k, i, t, s)
             call check(norm2(s - p(:, 0)) < 1.0e-5_real64, 'de Boor', norm2(s - p(:, 0)))
          end do
          call check(m < 1.0e-7_real64, 'C2 at the knots', m)
          call c2_to_bez(c, int(k, int64), b)
          call dense_loop(b, 0.001_real64, l)
          e = 0.5_real64 * sum(l(1, :size(l, 2) - 1) * l(2, 2:) - l(1, 2:) * l(2, :size(l, 2) - 1))
          t = c2_area(c, int(k, int64))
          call check(abs(t - e) < 0.001_real64 * sum(norm2(l(:, 2:) - l(:, :size(l, 2) - 1), 1)), 'area', t - e)
          call flat_check(c, int(k, int64), b, 1.0_real64)
       end do
    end do
  end subroutine smooth_joints

  !> The same point from the textbook recursion on the unrolled knot vector.
  subroutine de_boor(c, k, i, t, s)
    type(C2Set),    intent(in)  :: c
    integer(int32), intent(in)  :: k
    integer(int64), intent(in)  :: i
    real(real64),   intent(in)  :: t
    real(real64),   intent(out) :: s(2)
    real(real64)   :: u(-2:3), g(3, 0:3), x, a, w
    integer(int64) :: n, f, j
    integer(int32) :: r, m
    f = c%first(k) - 1; n = c%first(k + 1) - c%first(k)
    u(0) = 0
    do m = 1, 3
       u(m) = u(m - 1) + c%h(f + modulo(i + m - 2, n) + 1)
       if (m < 3) u(-m) = u(1 - m) - c%h(f + modulo(i - m - 1, n) + 1)
    end do
    x = t * u(1)
    do m = 0, 3
       j = f + modulo(i + m - 2, n) + 1; w = 1
       if (allocated(c%w)) w = c%w(j)
       g(1, m) = c%xy(1, j) * c%unit * w; g(2, m) = c%xy(2, j) * c%unit * w; g(3, m) = w
    end do
    do r = 1, 3
       do m = 3, r, -1
          a = (x - u(m - 3)) / (u(m + 1 - r) - u(m - 3))
          g(:, m) = (1 - a) * g(:, m - 1) + a * g(:, m)
       end do
    end do
    s = g(1:2, 3) / g(3, 3)
  end subroutine de_boor

  subroutine flat_check(c, k, b, tol)
    type(C2Set),    intent(in) :: c
    integer(int64), intent(in) :: k
    type(BezSpan),  intent(in) :: b(:)
    real(real64),   intent(in) :: tol
    integer(int64), allocatable :: pf(:)
    integer(int32), allocatable :: xy(:,:)
    real(real64), allocatable :: d(:,:), p(:,:)
    real(real64) :: e
    call c2_flatten(c, tol, pf, xy, sub=8)
    p = xy(:, pf(k):pf(k + 1) - 1) / 256.0_real64
    call check(size(p, 2) >= 3, 'polygon size', real(size(p, 2), real64))
    call dense_loop(b, 0.005_real64 * tol, d)
    e = polygon_deviation(d, p)
    call check(e <= tol + 0.003_real64, 'chord error', e / tol)
  end subroutine flat_check

  subroutine circle(r, tol)
    real(real64), intent(in) :: r, tol
    type(BezSpan)   :: s(4)
    type(C2Set)     :: c
    type(C2FitStat) :: st
    type(BezSpan), allocatable :: b(:)
    integer(int64), allocatable :: pf(:)
    integer(int32), allocatable :: xy(:,:)
    real(real64)    :: e, p(2), d1(2), d2(2), kap, a
    integer(int64)  :: i
    integer(int32)  :: j
    call nurbs_circle_bez(3.0_real64 * r, -r, r, s)
    call c2_fit(s, [1_int64, 5_int64], tol, 0.0_real64, c, st)
    call check(st%status == C2_OK, 'circle fit', r)
    if (st%status /= C2_OK) return
    e = 0; kap = 0
    do i = 1, c2_spans(c)
       do j = 0, 20
          call c2_eval(c, 1_int64, i, j / 20.0_real64, p, d1, d2)
          e = max(e, abs(hypot(p(1) - 3 * r, p(2) + r) - r))
          kap = max(kap, abs((d1(1) * d2(2) - d1(2) * d2(1)) / norm2(d1)**3 * r - 1))
       end do
    end do
    call check(e <= tol, 'circle error', e / tol)
    call check(kap < 0.2_real64, 'circle curvature', kap)
    a = c2_area(c, 1_int64)
    call check(abs(a - PI * r * r) <= 2 * PI * r * tol, 'circle area', a / (PI * r * r) - 1)
    call check(c2_bytes(c) == 12 * c2_spans(c) + 16, 'bytes', real(c2_bytes(c), real64))
    call check(c2_spans(c) <= 6 + 2 * PI / min(1.0_real64, (768 * 0.9_real64 * tol / r)**0.25_real64), 'circle spans', real(c2_spans(c), real64))
    call c2_to_bez(c, 1_int64, b)
    call flat_check(c, 1_int64, b, 1.0_real64)
    call c2_flatten(c, 1.0_real64, pf, xy)
    call check(size(xy, 2) <= max(3, ceiling(1.05_real64 * PI * sqrt(r / 2)) + 1), 'circle vertices', real(size(xy, 2), real64))
  end subroutine circle

  !> Star polygons and arc chains with rounded corners, in one pool.
  subroutine polygons()
    integer(int32), parameter :: NL = 12
    real(real64),   parameter :: TOLS(3) = [0.05_real64, 0.25_real64, 2.0_real64], RNDS(3) = [20.0_real64, 100.0_real64, 1500.0_real64]
    type(BezSpan)   :: s(20 * NL)
    integer(int64)  :: first(NL + 1), l
    real(real64)    :: p(2, 20), r, a, e, tu, dk, tol, rnd, u(NL)
    integer(int32)  :: i, j, n, m, nc, sts
    type(C2Set)     :: c
    type(C2FitStat) :: st
    type(BezSpan), allocatable :: q(:), b(:)
    real(real64), allocatable :: d(:,:)
    call random_number(u)
    m = 0; first(1) = 1
    do l = 1, NL
       n = 3 + int(l, int32)
       do i = 1, n
          a = 2 * PI * i / n + u(l); r = merge(40000.0_real64, 18000.0_real64, mod(i, 2) == 0) * (0.1_real64 + u(l))
          p(:, i) = [r * cos(a), r * sin(a)] + 3.0e6_real64 * u(l)
       end do
       do i = 1, n
          j = modulo(i, n) + 1; m = m + 1
          s(m) = bez_line(p(1, i), p(2, i), p(1, j), p(2, j))
          if (mod(l, 3_int64) == 0) then               ! an arc of 80 degrees over the chord instead
             s(m)%degree = 2; s(m)%cx(3) = p(1, j); s(m)%cy(3) = p(2, j); s(m)%cw(2) = cos(40 * PI / 180)
             s(m)%cx(2) = 0.5_real64 * (p(1, i) + p(1, j)) + 0.5_real64 * tan(40 * PI / 180) * (p(2, j) - p(2, i))
             s(m)%cy(2) = 0.5_real64 * (p(2, i) + p(2, j)) - 0.5_real64 * tan(40 * PI / 180) * (p(1, j) - p(1, i))
          end if
       end do
       first(l + 1) = m + 1
    end do
    do i = 1, 3
       tol = TOLS(i); rnd = RNDS(i)
       call c2_fit(s(1:m), first, tol, rnd, c, st)
       call check(st%status == C2_OK .and. st%corners >= m - 20, 'polygon fit', real(st%corners, real64))
       if (st%status /= C2_OK) cycle
       do l = 1, NL
          call c2_round_corners(s(first(l):first(l + 1) - 1), rnd, q, nc, sts)
          call dense_loop(q, tol / 100, d)
          call c2_to_bez(c, l, b)
          e = chain_deviation(d, b); call check(e <= tol, 'polygon error', e / tol)
          call chain_jumps(b, tu, dk)
          call check(tu < 1.0e-6_real64 .and. dk < 1.0e-6_real64, 'polygon joints', max(tu, dk))
          call flat_check(c, l, b, 1.0_real64)
       end do
    end do
  end subroutine polygons

  subroutine refused()
    type(BezSpan)   :: s(4)
    type(C2Set)     :: c
    type(C2FitStat) :: st
    s(1) = bez_line(0.0_real64, 0.0_real64, 1000.0_real64, 0.0_real64)
    s(2) = bez_line(1000.0_real64, 0.0_real64, 1000.0_real64, 1000.0_real64)
    s(3) = bez_line(1000.0_real64, 1000.0_real64, 0.0_real64, 1000.0_real64)
    s(4) = bez_line(0.0_real64, 1000.0_real64, 0.0_real64, 0.0_real64)
    call c2_fit(s, [1_int64, 5_int64], 0.1_real64, 0.0_real64, c, st)
    call check(st%status == C2_CORNER .and. c2_spans(c) == 0, 'corner refused', real(st%status, real64))
    call c2_fit(s, [1_int64, 5_int64], 0.1_real64, 50.0_real64, c, st)
    call check(st%status == C2_OK .and. st%corners == 4, 'square', real(st%status, real64))
    if (st%status == C2_OK) call check(abs(c2_area(c, 1_int64) - (1.0e6_real64 - (4 - PI) * 2500)) < 400.0_real64, &
         'square area', c2_area(c, 1_int64))
    call c2_fit(s(1:3), [1_int64, 4_int64], 0.1_real64, 50.0_real64, c, st)
    call check(st%status == C2_NOT_CLOSED, 'open loop refused', real(st%status, real64))
    s = bez_line(5.0_real64, 5.0_real64, 5.0_real64, 5.0_real64)
    call c2_fit(s, [1_int64, 5_int64], 0.1_real64, 50.0_real64, c, st)
    call check(st%status == C2_DEGENERATE, 'point refused', real(st%status, real64))
  end subroutine refused
end program test_c2_nurbs
