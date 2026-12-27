! File   : c2_nurbs.f90
! Purpose: Closed curves with continuous curvature: periodic cubic NURBS with simple knots.
!          A curve of n spans is n control points and n knot intervals and nothing else, so C2 holds
!          by construction and rounding the control points cannot break it (a chain of Bezier
!          segments loses it, and its tangents, with the first rounded handle).
!            12 bytes per span: control point 2 x int32 in units of 2^-q dbu, interval real32;
!            16 when rational (weight real32).  A BezSpan is 120 bytes.
!          c2_fit      any closed loop of lines, conics and cubics -> C2 curves within a tolerance
!          c2_flatten  C2 curves -> polygons within a tolerance.  The vertex density is continuous
!                      along the whole curve, so vertices are spread over it and not rounded up span
!                      by span.
!          No type-bound procedures and no class(...): see AGENTS.md on ifx.
! Numbering: curve c owns entries first(c) .. first(c+1)-1 of xy, h, w.  Span i lies between knots
!          u(i) and u(i) + h(i) and depends on control points i-1 .. i+2 and intervals i-2 .. i+2
!          (cyclic); control point i is the one whose support is centred on u(i).
module C2NurbsModule
  use, intrinsic :: iso_fortran_env, only: int32, int64, real32, real64
  use NurbsCurveModule, only: BezSpan, bez_eval, bez_eval_deriv, bez_subspan, bez_curvature
  implicit none
  private

  public :: C2Set, C2FitStat
  public :: C2_OK, C2_CORNER, C2_DEGENERATE, C2_NOT_CONVERGED, C2_NOT_CLOSED
  public :: c2_fit, c2_make, c2_flatten, c2_eval, c2_area, c2_bytes, c2_spans, c2_to_bez, c2_write_dxf
  public :: c2_round_corners, c2_status_text

  integer(int32), parameter :: C2_OK = 0, C2_CORNER = 1, C2_DEGENERATE = 2, C2_NOT_CONVERGED = 3, C2_NOT_CLOSED = 4
  integer(int32), parameter :: MIN_SPANS = 4          ! fewer wrap a basis function onto itself
  integer(int32), parameter :: NTAB = 16              ! arc length table intervals per source piece
  real(real64),   parameter :: GRADE = 0.5_real64     ! growth of the knot distance; above 0.8 the spline rings
  real(real64),   parameter :: JUMP  = 20.0_real64    ! see wanted_steps
  real(real64),   parameter :: CORNER = 1.0e-2_real64 ! rad: a smaller kink is absorbed by the tolerance

  !> A pool of closed C2 curves.
  type :: C2Set
     integer(int32), allocatable :: xy(:,:)           ! (2, nspans)
     real(real32),   allocatable :: h(:)
     real(real32),   allocatable :: w(:)              ! allocated only when some curve is rational
     integer(int64), allocatable :: first(:)          ! (ncurves + 1)
     real(real64) :: unit = 1.0_real64                ! dbu per count of xy
  end type C2Set

  type :: C2FitStat
     integer(int32) :: status = C2_OK, curve = 0      ! the first curve that failed
     integer(int32) :: corners = 0, iterations = 0
     real(real64)   :: max_error = 0.0_real64         ! dbu, at the check points
  end type C2FitStat

  !> The source loop by arc length.
  type :: ArcTable
     type(BezSpan), allocatable :: p(:)
     real(real64),  allocatable :: s(:)               ! (0:np) arc length at the joints
     real(real64),  allocatable :: ts(:,:), tds(:,:)  ! (0:NTAB, np) arc length and dt/ds at t = k/NTAB
  end type ArcTable

  type :: FitResult
     real(real64), allocatable :: d(:,:)
     real(real32), allocatable :: h(:)
     type(C2FitStat) :: st
  end type FitResult

  type :: Points
     integer(int32), allocatable :: xy(:,:)
  end type Points

contains

  pure function c2_status_text(st) result(s)
    integer(int32), intent(in) :: st
    character(len=:), allocatable :: s
    select case (st)
    case (C2_OK);            s = 'ok'
    case (C2_CORNER);        s = 'the loop has a corner: C2 needs a rounding radius > 0'
    case (C2_DEGENERATE);    s = 'the loop has no length'
    case (C2_NOT_CONVERGED); s = 'tolerance not reached'
    case (C2_NOT_CLOSED);    s = 'the pieces do not form a closed loop'
    case default;            s = 'unknown'
    end select
  end function c2_status_text

  pure integer(int64) function c2_spans(c) result(n)
    type(C2Set), intent(in) :: c
    n = c%first(size(c%first)) - 1
  end function c2_spans

  !> Memory of the representation.
  pure integer(int64) function c2_bytes(c) result(n)
    type(C2Set), intent(in) :: c
    n = 12 * c2_spans(c) + 8 * size(c%first, kind=int64)
    if (allocated(c%w)) n = n + 4 * c2_spans(c)
  end function c2_bytes

  ! ---------------------------------------------------------------------------------- one span
  !> Homogeneous Bezier points of a span from control points g(:, i-1 .. i+2) and intervals a .. e.
  pure subroutine span_bezier(g, a, b, c, d, e, q)
    real(real64), intent(in)  :: g(3, 4), a, b, c, d, e
    real(real64), intent(out) :: q(3, 0:3)
    real(real64) :: l(3), r(3), bcd
    bcd = 1.0_real64 / (b + c + d)
    l = g(:, 1) + (g(:, 2) - g(:, 1)) * ((a + b) / (a + b + c))
    r = g(:, 3) + (g(:, 4) - g(:, 3)) * (c / (c + d + e))
    q(:, 1) = g(:, 2) + (g(:, 3) - g(:, 2)) * (b * bcd)
    q(:, 2) = g(:, 2) + (g(:, 3) - g(:, 2)) * ((b + c) * bcd)
    q(:, 0) = l + (q(:, 1) - l) * (b / (b + c))
    q(:, 3) = q(:, 2) + (r - q(:, 2)) * (c / (c + d))
  end subroutine span_bezier

  pure integer(int64) function cyc(i, n) result(j)
    integer(int64), intent(in) :: i, n
    j = modulo(i - 1, n) + 1
  end function cyc

  pure subroutine load_span(c, f, n, i, q)
    type(C2Set),    intent(in)  :: c
    integer(int64), intent(in)  :: f, n, i          ! f + 1 .. f + n are the entries of the curve
    real(real64),   intent(out) :: q(3, 0:3)
    real(real64)   :: g(3, 4), h(-2:2), w
    integer(int64) :: j
    integer(int32) :: k
    do k = 1, 4
       j = f + cyc(i + k - 2, n)
       w = 1.0_real64
       if (allocated(c%w)) w = c%w(j)
       g(1:2, k) = c%xy(:, j) * (c%unit * w); g(3, k) = w
    end do
    do k = -2, 2
       h(k) = c%h(f + cyc(i + k, n))
    end do
    call span_bezier(g, h(-2), h(-1), h(0), h(1), h(2), q)
  end subroutine load_span

  !> Point and derivatives with respect to the knot parameter at fraction t of span i of curve k.
  pure subroutine c2_eval(c, k, i, t, p, d1, d2)
    type(C2Set),    intent(in)  :: c
    integer(int64), intent(in)  :: k, i
    real(real64),   intent(in)  :: t
    real(real64),   intent(out) :: p(2), d1(2), d2(2)
    real(real64) :: q(3, 0:3), v(3, 0:2)
    call load_span(c, c%first(k) - 1, c%first(k + 1) - c%first(k), i, q)
    call bezier_at(q, t, real(c%h(c%first(k) - 1 + i), real64), v)
    call project(v, p, d1, d2)
  end subroutine c2_eval

  pure subroutine bezier_at(q, t, h, v)
    real(real64), intent(in)  :: q(3, 0:3), t, h
    real(real64), intent(out) :: v(3, 0:2)
    real(real64) :: a(3), b(3), c(3), s
    s = 1.0_real64 - t
    a = s * q(:, 0) + t * q(:, 1); b = s * q(:, 1) + t * q(:, 2); c = s * q(:, 2) + t * q(:, 3)
    v(:, 2) = 6.0_real64 * (s * (q(:, 0) - 2.0_real64 * q(:, 1) + q(:, 2)) + t * (q(:, 1) - 2.0_real64 * q(:, 2) + q(:, 3))) / h**2
    a = s * a + t * b; b = s * b + t * c
    v(:, 1) = 3.0_real64 * (b - a) / h
    v(:, 0) = s * a + t * b
  end subroutine bezier_at

  pure subroutine project(v, p, d1, d2)
    real(real64), intent(in)  :: v(3, 0:2)
    real(real64), intent(out) :: p(2), d1(2), d2(2)
    real(real64) :: r
    r  = 1.0_real64 / v(3, 0)
    p  = v(1:2, 0) * r
    d1 = (v(1:2, 1) - v(3, 1) * p) * r
    d2 = (v(1:2, 2) - 2.0_real64 * v(3, 1) * d1 - v(3, 2) * p) * r
  end subroutine project

  pure real(real64) function cross(a, b) result(x)
    real(real64), intent(in) :: a(2), b(2)
    x = a(1) * b(2) - a(2) * b(1)
  end function cross

  ! ---------------------------------------------------------------------------------- construction
  !> A set from control points in dbu: curve c has entries first(c) .. first(c+1)-1.
  subroutine c2_make(d, h, first, c, w)
    real(real64),   intent(in) :: d(:,:)
    real(real32),   intent(in) :: h(:)
    integer(int64), intent(in) :: first(:)
    type(C2Set),    intent(out) :: c
    real(real32),   intent(in), optional :: w(:)
    integer(int64) :: n
    n = size(h, kind=int64)
    if (n <= 0_int64) then
       c%unit = unit_for(0.0_real64)
       allocate(c%xy(2, 0), c%h(0))
       c%first = first
       if (present(w)) allocate(c%w(0))
       return
    end if
    c%unit = unit_for(maxval(abs(d)))
    allocate(c%xy(2, n))
    c%xy = sat_i32(d / c%unit)
    c%h = h; c%first = first
    if (present(w)) c%w = w
  end subroutine c2_make

  !> Round a double coordinate to int32 with saturation so extreme values never wrap.
  pure elemental integer(int32) function sat_i32(v) result(r)
    real(real64), intent(in) :: v
    real(real64), parameter :: LO = -2147483648.0_real64, HI = 2147483647.0_real64
    r = int(nint(max(LO, min(HI, v)), int64), int32)
  end function sat_i32

  !> The finest power of two, 2^-16 at best, at which coordinates up to m fit into 31 bits.
  pure real(real64) function unit_for(m) result(u)
    real(real64), intent(in) :: m
    integer(int32) :: q
    q = 16
    if (m > 1.0_real64) q = min(16, 30 - exponent(m))
    u = scale(1.0_real64, -q)
  end function unit_for

  !> C2 curves within tol (dbu) of closed loops.  Loop l is pieces lfirst(l) .. lfirst(l+1)-1.
  !> A corner is first replaced by a fillet of radius `rounding` (less where the sides are short);
  !> the tolerance is against that loop.  rounding = 0 refuses loops with corners.
  subroutine c2_fit(src, lfirst, tol, rounding, c, st)
    type(BezSpan),   intent(in)  :: src(:)
    integer(int64),  intent(in)  :: lfirst(:)
    real(real64),    intent(in)  :: tol, rounding
    type(C2Set),     intent(out) :: c
    type(C2FitStat), intent(out) :: st
    type(FitResult), allocatable :: r(:)
    integer(int64) :: l, nl, a, n, j
    real(real64)   :: m
    nl = size(lfirst, kind=int64) - 1
    allocate(r(nl), c%first(nl + 1))
    !$omp parallel do schedule(dynamic) default(none) shared(nl, src, lfirst, tol, rounding, r)
    do l = 1, nl
       call fit_loop(src(lfirst(l):lfirst(l + 1) - 1), tol, rounding, r(l))
    end do
    c%first(1) = 1; m = 1.0_real64
    do l = 1, nl
       if (r(l)%st%status /= C2_OK .and. st%status == C2_OK) then
          st%status = r(l)%st%status; st%curve = int(l, int32)
       end if
       st%corners    = st%corners + r(l)%st%corners
       st%iterations = max(st%iterations, r(l)%st%iterations)
       st%max_error  = max(st%max_error, r(l)%st%max_error)
       n = 0
       if (allocated(r(l)%h)) n = size(r(l)%h, kind=int64)
       if (n > 0) m = max(m, maxval(abs(r(l)%d)))
       c%first(l + 1) = c%first(l) + n
    end do
    if (st%status /= C2_OK) then                       ! no partial result
       c%first = 1
       allocate(c%xy(2, 0), c%h(0))
       return
    end if
    c%unit = unit_for(m)
    allocate(c%xy(2, c%first(nl + 1) - 1), c%h(c%first(nl + 1) - 1))
    !$omp parallel do schedule(dynamic) default(none) shared(nl, c, r) private(a, n, j)
    do l = 1, nl
       a = c%first(l); n = c%first(l + 1)
       do j = 1_int64, n - a
          c%xy(1, a + j - 1_int64) = sat_i32(r(l)%d(1, j) / c%unit)
          c%xy(2, a + j - 1_int64) = sat_i32(r(l)%d(2, j) / c%unit)
       end do
       c%h(a:n - 1) = r(l)%h
    end do
  end subroutine c2_fit

  subroutine fit_loop(src, tol, rounding, r)
    type(BezSpan),   intent(in)  :: src(:)
    real(real64),    intent(in)  :: tol, rounding
    type(FitResult), intent(out) :: r
    integer(int32), parameter  :: MAX_ITER = 60
    type(ArcTable) :: a
    real(real64), allocatable :: u(:), q(:,:), nq(:,:), off(:), e(:), eq(:), s(:), hs(:)
    integer(int32) :: i, j, n, it
    call c2_round_corners(src, rounding, a%p, r%st%corners, r%st%status)
    if (r%st%status /= C2_OK) return
    call arc_table(a)
    call wanted_steps(a, tol, s, hs)
    do it = 1, MAX_ITER
       call place_knots(s, hs, u)
       n = size(u) - 1
       r%h = real(u(1:n) - u(0:n - 1), real32)
       if (n < MIN_SPANS .or. minval(r%h) <= 0.0_real32) exit
       if (allocated(q)) deallocate(q, nq, off, e, eq, r%d)
       allocate(q(2, n), nq(2, n), off(n), e(n), eq(n), r%d(2, n))
       do i = 1, n
          call source_at(a, u(i - 1), q(:, i), nq(:, i))
       end do
       call interpolate(r%h, q, r%d)
       call span_errors(a, u, r%h, r%d, e, eq)
       ! The error is 0 at the knots and one sided between them: move the knots half of it out.
       do i = 1, n
          j = modulo(i - 2, n) + 1
          off(i) = 0.0_real64
          if (e(i) * e(j) > 0.0_real64) off(i) = -sign(min(abs(e(i)), abs(e(j))), e(i)) / 2.0_real64
          q(:, i) = q(:, i) + off(i) * nq(:, i)
       end do
       call interpolate(r%h, q, r%d)
       call span_errors(a, u, r%h, r%d, e, eq)
       do i = 1, n
          eq(i) = max(eq(i), abs(off(i)), abs(off(modulo(i, n) + 1)))
       end do
       r%st%iterations = it; r%st%max_error = maxval(eq)
       if (r%st%max_error <= 0.93_real64 * tol) return    ! the points measured may miss the maximum
       if (minval(r%h) < 1.0e-3_real32 .or. n > 50000000) exit
       ! shorter steps where the error is too large (single O(n) batched merge per iteration)
       call shorten_batch(s, hs, u, r%h, eq, n, tol)
    end do
    r%st%status = C2_NOT_CONVERGED
  end subroutine fit_loop

  !> The knot distance hs the loop needs at arc length s: on an arc of curvature k a cubic spline with
  !> centred error is off by h^4 k^3 / 768; at a step of the curvature by dk, by about h^2 dk / JUMP.
  subroutine wanted_steps(a, tol, s, hs)
    type(ArcTable),            intent(in)  :: a
    real(real64),              intent(in)  :: tol
    real(real64), allocatable, intent(out) :: s(:), hs(:)
    integer(int32), parameter :: M = 4                 ! parts per piece
    real(real64)   :: kap(0:M, size(a%p)), rho, g, h
    integer(int32) :: j, k, n, i
    n = size(a%p)
    do j = 1, n
       do k = 0, M
          call bez_curvature(a%p(j), real(k, real64) / M, kap(k, j), rho)
       end do
    end do
    allocate(s(0:M * n), hs(0:M * n))
    hs = a%s(n) / MIN_SPANS
    do j = 1, n
       do k = 0, M
          i = M * (j - 1) + k
          s(i) = a%s(j - 1) + a%ts(k * (NTAB / M), j)
          g = abs(kap(k, j))
          if (g > 0.0_real64) hs(i) = min(hs(i), 1.0_real64 / g, (768.0_real64 * tol / g**3)**0.25_real64)
       end do
       g = abs(kap(0, j) - kap(M, modulo(j - 2, n) + 1))
       if (g > 0.0_real64) then
          h = sqrt(JUMP * tol / g); i = M * (j - 1)
          hs(i) = min(hs(i), h)
          if (i == 0) hs(M * n) = min(hs(M * n), h)
       end if
    end do
    hs(0) = min(hs(0), hs(M * n)); hs(M * n) = hs(0)
  end subroutine wanted_steps

  !> Single-pass O(n) batched version of shorten() for all failing spans of fit_loop.
  subroutine shorten_batch(s, hs, u, rh, eq, n, tol)
    real(real64), allocatable, intent(inout) :: s(:), hs(:)
    real(real64), intent(in) :: u(0:), eq(:), tol
    real(real32), intent(in) :: rh(:)
    integer(int32), intent(in) :: n
    real(real64), allocatable :: t(:), g(:)
    real(real64) :: s0_orig, sN_orig, u0c, u1c, hnew, hmin
    integer(int32) :: n0, i, k, p, m, nf
    integer(int32), allocatable :: fidx(:)
    real(real64),   allocatable :: fh(:)
    n0 = ubound(s, 1)
    s0_orig = s(0); sN_orig = s(n0)
    allocate(fidx(n), fh(n))
    nf = 0
    do i = 1, n
       if (eq(i) > 0.93_real64 * tol) then
          nf = nf + 1
          fidx(nf) = i
          fh(nf) = real(rh(i), real64) / min(2.0_real64, 1.05_real64 * (eq(i) / tol)**0.25_real64)
       end if
    end do
    if (nf == 0) return
    allocate(t(0:n0 + 3 * nf + 4), g(0:n0 + 3 * nf + 4))
    m = -1; p = 0
    do k = 1, nf
       i = fidx(k); hnew = fh(k)
       u0c = max(s0_orig, min(sN_orig, u(i - 1)))
       u1c = max(u0c, min(sN_orig, u(i)))
       if (u1c - u0c <= 1.0e-12_real64) cycle
       do while (p <= n0)
          if (s(p) >= u0c - 1.0e-9_real64) exit
          m = m + 1; t(m) = s(p); g(m) = hs(p)
          p = p + 1
       end do
       hmin = hnew
       do while (p <= n0)
          if (s(p) > u1c + 1.0e-9_real64) exit
          hmin = min(hmin, hs(p))
          p = p + 1
       end do
       if (m < 0) u0c = s0_orig
       if (p > n0) u1c = sN_orig
       if (m >= 0) then
          if (abs(t(m) - u0c) <= 1.0e-9_real64) then
             g(m) = min(g(m), hmin)
          else
             m = m + 1; t(m) = u0c; g(m) = hmin
          end if
       else
          m = m + 1; t(m) = u0c; g(m) = hmin
       end if
       m = m + 1; t(m) = 0.5_real64 * (u0c + u1c); g(m) = hmin
       m = m + 1; t(m) = u1c; g(m) = hmin
    end do
    do while (p <= n0)
       if (m >= 0) then
          if (abs(t(m) - s(p)) <= 1.0e-9_real64) then
             g(m) = min(g(m), hs(p)); p = p + 1; cycle
          end if
       end if
       m = m + 1; t(m) = s(p); g(m) = hs(p)
       p = p + 1
    end do
    t(0) = s0_orig; t(m) = sN_orig
    g(0) = min(g(0), g(m)); g(m) = g(0)
    deallocate(s, hs); allocate(s(0:m), hs(0:m))
    s = t(0:m); hs = g(0:m)
  end subroutine shorten_batch

  !> Steps of at most h between u0 and u1 (preserving exact loop endpoints s(0) and s(n)).
  subroutine shorten(s, hs, u0, u1, h)
    real(real64), allocatable, intent(inout) :: s(:), hs(:)
    real(real64), intent(in)  :: u0, u1, h
    real(real64), allocatable :: t(:), g(:)
    real(real64) :: s0_orig, sN_orig, u0c, u1c
    integer(int32) :: a, b, n0, ntail, nnew
    n0 = ubound(s, 1)
    s0_orig = s(0); sN_orig = s(n0)
    u0c = max(s0_orig, min(sN_orig, u0))
    u1c = max(u0c, min(sN_orig, u1))
    if (u1c - u0c <= 1.0e-12_real64) return
    a = count(s < u0c - 1.0e-9_real64)                 ! s(0:a-1) lie strictly before u0c
    b = n0 + 1 - count(s > u1c + 1.0e-9_real64)        ! s(b:n0) lie strictly behind u1c
    if (a == 0) u0c = s0_orig
    if (b > n0) u1c = sN_orig
    ntail = n0 - b + 1
    allocate(t(0:a + ntail + 4), g(0:a + ntail + 4))
    t(0:a - 1) = s(0:a - 1); g(0:a - 1) = hs(0:a - 1)
    t(a:a + 2) = [u0c, 0.5_real64 * (u0c + u1c), u1c]
    if (b - a > 0) then
       g(a:a + 2) = min(h, minval(hs(a:b - 1)))
    else
       g(a:a + 2) = h
    end if
    t(a + 3:a + 2 + ntail) = s(b:b + ntail - 1); g(a + 3:a + 2 + ntail) = hs(b:b + ntail - 1)
    nnew = a + 2 + ntail
    t(0) = s0_orig; t(nnew) = sN_orig
    deallocate(s, hs); allocate(s(0:nnew), hs(0:nnew))
    s = t(0:nnew); hs = g(0:nnew)
    hs(0) = min(hs(0), hs(nnew)); hs(nnew) = hs(0)
  end subroutine shorten

  !> Knots that divide the integral of 1/h evenly, h being the largest function below the wanted steps
  !> that changes by at most GRADE per unit of length.
  subroutine place_knots(s, hs, u)
    real(real64),              intent(in)  :: s(0:), hs(0:)
    real(real64), allocatable, intent(out) :: u(:)
    real(real64), allocatable :: h(:)
    integer(int32) :: i, n, turn, k, m
    real(real64)   :: total, step, acc, part, x, goal
    n = ubound(s, 1)
    allocate(h(0:n)); h = hs
    do turn = 1, 2
       do i = 1, n
          h(i) = min(h(i), h(i - 1) + GRADE * (s(i) - s(i - 1)))
       end do
       h(0) = min(h(0), h(n))
       do i = n - 1, 0, -1
          h(i) = min(h(i), h(i + 1) + GRADE * (s(i + 1) - s(i)))
       end do
       h(n) = min(h(0), h(n))
    end do
    total = 0.0_real64
    do i = 1, n
       total = total + count_in(h(i - 1), h(i), s(i) - s(i - 1))
    end do
    m = max(MIN_SPANS, ceiling(total)); step = total / m
    allocate(u(0:m)); u(0) = s(0); u(m) = s(n)
    acc = 0.0_real64; k = 1
    do i = 1, n
       part = count_in(h(i - 1), h(i), s(i) - s(i - 1))
       do while (k < m)
          goal = k * step
          if (goal > acc + part) exit
          x = place_in(h(i - 1), h(i), s(i) - s(i - 1), goal - acc)
          u(k) = min(s(i), s(i - 1) + x); k = k + 1
       end do
       acc = acc + part
    end do
    do i = k, m - 1                                    ! rounding of the sum
       u(i) = u(k - 1) + (u(m) - u(k - 1)) * (i - k + 1) / (m - k + 1)
    end do
  contains
    ! Between two points h rises from both ends with slope GRADE until it meets the cap of the
    ! larger wanted step; the wanted step itself is linear.  The tent is integrated in closed form.
    pure subroutine tent(h0, h1, len, cap, x0, x1)
      real(real64), intent(in)  :: h0, h1, len
      real(real64), intent(out) :: cap, x0, x1
      cap = min(max(h0, h1), 0.5_real64 * (h0 + h1 + GRADE * len))
      x0 = max(0.0_real64, (cap - h0) / GRADE); x1 = max(0.0_real64, (cap - h1) / GRADE)
    end subroutine tent
    pure real(real64) function count_in(h0, h1, len) result(c)
      real(real64), intent(in) :: h0, h1, len
      real(real64) :: cap, x0, x1
      call tent(h0, h1, len, cap, x0, x1)
      c = (log(cap / h0) + log(cap / h1)) / GRADE + max(0.0_real64, len - x0 - x1) / cap
    end function count_in
    pure real(real64) function place_in(h0, h1, len, c) result(x)
      real(real64), intent(in) :: h0, h1, len, c
      real(real64) :: cap, x0, x1, c0, c1
      call tent(h0, h1, len, cap, x0, x1)
      c0 = log(cap / h0) / GRADE; c1 = max(0.0_real64, len - x0 - x1) / cap
      if (c <= c0) then
         x = h0 * (exp(GRADE * c) - 1.0_real64) / GRADE
      else if (c <= c0 + c1) then
         x = x0 + (c - c0) * cap
      else
         x = len - x1 + cap * (1.0_real64 - exp(-GRADE * (c - c0 - c1))) / GRADE
      end if
    end function place_in
  end subroutine place_knots

  !> Signed error at mid span and the largest at PARTS - 1 points, measured along the normal of the source.
  subroutine span_errors(a, u, h, d, e, emax)
    type(ArcTable), intent(in)  :: a
    real(real64),   intent(in)  :: u(0:), d(:,:)
    real(real32),   intent(in)  :: h(:)
    real(real64),   intent(out) :: e(:), emax(:)
    integer(int32), parameter :: PARTS = 6
    real(real64)   :: g(3, 4), hh(-2:2), b(3, 0:3), v(3, 0:2), p(2), nrm(2), x, off, s, f
    integer(int32) :: i, j, k, n
    n = size(h)
    g(3, :) = 1.0_real64
    do i = 1, n
       do k = 1, 4
          g(1:2, k) = d(:, modulo(i + k - 3, n) + 1)
       end do
       do k = -2, 2
          hh(k) = h(modulo(i + k - 1, n) + 1)
       end do
       call span_bezier(g, hh(-2), hh(-1), hh(0), hh(1), hh(2), b)
       emax(i) = 0.0_real64
       do j = 1, PARTS - 1
          f = real(j, real64) / PARTS
          call bezier_at(b, f, hh(0), v)
          s = u(i - 1) + f * (u(i) - u(i - 1))
          do k = 1, 3                                  ! to the foot of the perpendicular
             call source_at(a, s, p, nrm)
             off = (v(1, 0) - p(1)) * nrm(2) - (v(2, 0) - p(2)) * nrm(1)   ! along the tangent (n2, -n1)
             if (abs(off) < 1.0e-3_real64) exit
             s = s + off
          end do
          x = dot_product(v(1:2, 0) - p, nrm)
          if (abs(off) >= 1.0e-3_real64) x = sign(norm2(v(1:2, 0) - p), x)
          if (2 * j == PARTS) e(i) = x
          emax(i) = max(emax(i), abs(x))
       end do
    end do
  end subroutine span_errors

  !> Control points of the periodic cubic B-spline through q(:, i) at knot i.
  subroutine interpolate(h, q, d)
    real(real32), intent(in)  :: h(:)
    real(real64), intent(in)  :: q(:,:)
    real(real64), intent(out) :: d(:,:)
    real(real64), allocatable :: lo(:), di(:), up(:), z(:), cp(:)
    real(real64)   :: a, b, c, e, beta, lam, mu, gam, m, f(2)
    integer(int32) :: i, n
    n = size(h)
    allocate(lo(n), di(n), up(n), z(n), cp(n))
    do i = 1, n
       a = h(modulo(i - 3, n) + 1); b = h(modulo(i - 2, n) + 1); c = h(i); e = h(modulo(i, n) + 1)
       beta = b / (b + c); lam = (a + b) / (a + b + c); mu = b / (b + c + e)
       lo(i) = (1.0_real64 - beta) * (1.0_real64 - lam)
       up(i) = beta * mu
       di(i) = 1.0_real64 - lo(i) - up(i)
    end do
    ! cyclic tridiagonal system: Thomas plus one rank-one correction (Sherman-Morrison)
    gam = -di(1)
    di(1) = di(1) - gam
    di(n) = di(n) - up(n) * lo(1) / gam
    z = 0.0_real64; z(1) = gam; z(n) = up(n)
    d = q
    cp(1) = up(1) / di(1); d(:, 1) = d(:, 1) / di(1); z(1) = z(1) / di(1)
    do i = 2, n
       m = 1.0_real64 / (di(i) - lo(i) * cp(i - 1))
       cp(i) = up(i) * m
       d(:, i) = (d(:, i) - lo(i) * d(:, i - 1)) * m
       z(i) = (z(i) - lo(i) * z(i - 1)) * m
    end do
    do i = n - 1, 1, -1
       d(:, i) = d(:, i) - cp(i) * d(:, i + 1)
       z(i) = z(i) - cp(i) * z(i + 1)
    end do
    f = (d(:, 1) + lo(1) / gam * d(:, n)) / (1.0_real64 + z(1) + lo(1) / gam * z(n))
    do i = 1, n
       d(:, i) = d(:, i) - f * z(i)
    end do
  end subroutine interpolate

  ! ---------------------------------------------------------------------------------- the source loop
  subroutine arc_table(a)
    type(ArcTable), intent(inout) :: a
    ! 5-point Gauss-Legendre on [0, 1]
    real(real64), parameter :: X(5) = [0.046910077030668004_real64, 0.23076534494715845_real64, 0.5_real64, &
         0.76923465505284155_real64, 0.95308992296933200_real64]
    real(real64), parameter :: W(5) = [0.11846344252809454_real64, 0.23931433524968324_real64, 0.28444444444444444_real64, &
         0.23931433524968324_real64, 0.11846344252809454_real64]
    integer(int32) :: j, k, g
    real(real64)   :: px, py, dx, dy, s
    allocate(a%s(0:size(a%p)), a%ts(0:NTAB, size(a%p)), a%tds(0:NTAB, size(a%p)))
    a%s(0) = 0.0_real64
    do j = 1, size(a%p)
       s = 0.0_real64
       do k = 0, NTAB
          call bez_eval_deriv(a%p(j), real(k, real64) / NTAB, px, py, dx, dy)
          a%ts(k, j) = s
          a%tds(k, j) = 1.0_real64 / max(hypot(dx, dy), 1.0e-30_real64)
          if (k == NTAB) exit
          do g = 1, 5
             call bez_eval_deriv(a%p(j), (k + X(g)) / NTAB, px, py, dx, dy)
             s = s + W(g) * hypot(dx, dy) / NTAB
          end do
       end do
       a%s(j) = a%s(j - 1) + s
    end do
  end subroutine arc_table

  !> Point and left normal of the source at arc length s (cyclic).  t(s) is a cubic Hermite inverse:
  !> its error moves the point along the source, never off it.
  subroutine source_at(a, s, p, nrm)
    type(ArcTable), intent(in)  :: a
    real(real64),   intent(in)  :: s
    real(real64),   intent(out) :: p(2), nrm(2)
    real(real64)   :: r, t, x, ds, dx, dy, h, total
    integer(int32) :: lo, hi, m, j
    total = a%s(size(a%p))
    r = modulo(s, total)
    lo = 0; hi = size(a%p)
    do while (hi - lo > 1)
       m = (lo + hi) / 2
       if (a%s(m) <= r) then
          lo = m
       else
          hi = m
       end if
    end do
    j = hi; r = r - a%s(j - 1)
    lo = 0; hi = NTAB
    do while (hi - lo > 1)
       m = (lo + hi) / 2
       if (a%ts(m, j) <= r) then
          lo = m
       else
          hi = m
       end if
    end do
    ds = a%ts(hi, j) - a%ts(lo, j)
    if (ds > 0.0_real64) then
       x = min(1.0_real64, max(0.0_real64, (r - a%ts(lo, j)) / ds))
    else
       x = 0.0_real64
    end if
    t = (lo + x * x * (3.0_real64 - 2.0_real64 * x)) / NTAB &
         + ds * x * (1.0_real64 - x) * ((1.0_real64 - x) * a%tds(lo, j) - x * a%tds(hi, j))
    call bez_eval_deriv(a%p(j), min(1.0_real64, max(0.0_real64, t)), p(1), p(2), dx, dy)
    h = max(hypot(dx, dy), 1.0e-30_real64)
    nrm = [-dy / h, dx / h]
  end subroutine source_at

  !> The loop with every corner cut back by R tan(turn / 2) and closed by the cubic that PostScript's
  !> arct would draw, for the angle that is left.  Pieces without length are dropped.
  subroutine c2_round_corners(src, rounding, out, ncorners, status)
    type(BezSpan),              intent(in)  :: src(:)
    real(real64),               intent(in)  :: rounding
    type(BezSpan), allocatable, intent(out) :: out(:)
    integer(int32),             intent(out) :: ncorners, status
    type(BezSpan), allocatable :: p(:), o(:)
    real(real64),  allocatable :: t0(:, :), t1(:, :), len(:), cut(:)
    integer(int32) :: n, i, j, m
    real(real64)   :: th, a, b, x, y, dx, dy, q0(2), q1(2), u0(2), u1(2), k
    status = C2_OK; ncorners = 0
    allocate(p(size(src))); n = 0
    do i = 1, size(src)
       if (piece_length(src(i)) > 1.0e-6_real64) then
          n = n + 1; p(n) = src(i)
       end if
    end do
    if (n == 0) then
       status = C2_DEGENERATE; allocate(out(0)); return
    end if
    allocate(t0(2, n), t1(2, n), len(n), cut(n))
    do i = 1, n
       len(i) = piece_length(p(i))
       call unit_tangent(p(i), 0.0_real64, t0(:, i)); call unit_tangent(p(i), 1.0_real64, t1(:, i))
    end do
    do i = 1, n                                        ! cut(i): at the joint after piece i
       j = modulo(i, n) + 1
       m = p(i)%degree + 1
       if (hypot(p(i)%cx(m) - p(j)%cx(1), p(i)%cy(m) - p(j)%cy(1)) > 1.0_real64) then
          status = C2_NOT_CLOSED; allocate(out(0)); return
       end if
       th = atan2(abs(cross(t1(:, i), t0(:, j))), dot_product(t1(:, i), t0(:, j)))
       cut(i) = 0.0_real64
       if (th <= CORNER) cycle
       ncorners = ncorners + 1
       if (rounding <= 0.0_real64) then
          status = C2_CORNER; allocate(out(0)); return
       end if
       cut(i) = min(rounding * tan(min(th, 3.1_real64) / 2.0_real64), 0.4_real64 * len(i), 0.4_real64 * len(j))
    end do
    allocate(o(2 * n)); m = 0
    do i = 1, n
       j = modulo(i - 2, n) + 1
       a = 0.0_real64; b = 1.0_real64
       if (cut(j) > 0.0_real64) a = param_at(p(i), cut(j))
       if (cut(i) > 0.0_real64) b = param_at(p(i), len(i) - cut(i))
       m = m + 1
       call bez_subspan(p(i), a, b, o(m))
       if (cut(i) > 0.0_real64) m = m + 1              ! filled below
    end do
    out = o(1:m); m = 0
    do i = 1, n
       m = m + 1
       if (cut(i) <= 0.0_real64) cycle
       j = modulo(m + 1, size(out)) + 1
       call bez_eval(out(m), 1.0_real64, x, y); q0 = [x, y]; call unit_tangent(out(m), 1.0_real64, u0)
       call bez_eval(out(j), 0.0_real64, x, y); q1 = [x, y]; call unit_tangent(out(j), 0.0_real64, u1)
       dx = q1(1) - q0(1); dy = q1(2) - q0(2)
       th = max(1.0e-6_real64, atan2(abs(cross(u0, u1)), dot_product(u0, u1)))
       k = 4.0_real64 / 3.0_real64 * tan(th / 4.0_real64) * hypot(dx, dy) / (2.0_real64 * sin(th / 2.0_real64))
       m = m + 1
       out(m) = BezSpan(degree=3, owner=src(1)%owner)
       out(m)%cx = [q0(1), q0(1) + k * u0(1), q1(1) - k * u1(1), q1(1)]
       out(m)%cy = [q0(2), q0(2) + k * u0(2), q1(2) - k * u1(2), q1(2)]
    end do
  end subroutine c2_round_corners

  pure subroutine unit_tangent(b, t, u)
    type(BezSpan), intent(in)  :: b
    real(real64),  intent(in)  :: t
    real(real64),  intent(out) :: u(2)
    real(real64) :: x, y, h
    call bez_eval_deriv(b, t, x, y, u(1), u(2))
    h = hypot(u(1), u(2))
    if (h <= 1.0e-9_real64) then                       ! handle of length 0: the chord decides
       u = [b%cx(b%degree + 1) - b%cx(1), b%cy(b%degree + 1) - b%cy(1)]
       h = max(hypot(u(1), u(2)), 1.0e-30_real64)
    end if
    u = u / h
  end subroutine unit_tangent

  pure real(real64) function piece_length(b, upto) result(s)
    type(BezSpan), intent(in) :: b
    real(real64),  intent(in), optional :: upto
    real(real64)   :: t1, x, y, dx, dy, m, d
    integer(int32) :: k
    integer(int32), parameter :: N = 32                ! two Gauss points in each of N parts
    t1 = 1.0_real64
    if (present(upto)) t1 = upto
    s = 0.0_real64; d = 0.28867513459481288_real64
    do k = 1, N
       m = k - 0.5_real64
       call bez_eval_deriv(b, (m - d) / N * t1, x, y, dx, dy); s = s + hypot(dx, dy)
       call bez_eval_deriv(b, (m + d) / N * t1, x, y, dx, dy); s = s + hypot(dx, dy)
    end do
    s = s * t1 / (2 * N)
  end function piece_length

  !> Parameter at arc length s: 16-panel Gauss-2 table bracket + safeguarded Newton-bisection.
  pure real(real64) function param_at(b, s) result(t)
    type(BezSpan), intent(in) :: b
    real(real64),  intent(in) :: s
    integer(int32), parameter :: NP = 16
    real(real64), parameter :: D = 0.28867513459481288_real64
    real(real64) :: tab(0:NP), lo, hi, slo, shi, x, y, dx, dy, spd, st, dt, tmid, m
    integer(int32) :: k
    if (s <= 0.0_real64) then
       t = 0.0_real64; return
    end if
    tab(0) = 0.0_real64
    do k = 1, NP
       m = real(k, real64) - 0.5_real64
       call bez_eval_deriv(b, (m - D) / NP, x, y, dx, dy); st = hypot(dx, dy)
       call bez_eval_deriv(b, (m + D) / NP, x, y, dx, dy); st = st + hypot(dx, dy)
       tab(k) = tab(k - 1) + st / (2 * NP)
    end do
    if (s >= tab(NP)) then
       t = 1.0_real64; return
    end if
    lo = 0.0_real64; hi = 1.0_real64; slo = 0.0_real64; shi = tab(NP)
    do k = 1, NP
       if (tab(k) >= s) then
          lo = real(k - 1, real64) / NP; hi = real(k, real64) / NP
          slo = tab(k - 1); shi = tab(k)
          exit
       end if
    end do
    t = lo + (hi - lo) * (s - slo) / max(shi - slo, 1.0e-30_real64)
    do k = 1, 14
       dt = t - lo
       tmid = 0.5_real64 * (lo + t)
       call bez_eval_deriv(b, tmid - D * dt, x, y, dx, dy); st = hypot(dx, dy)
       call bez_eval_deriv(b, tmid + D * dt, x, y, dx, dy); st = st + hypot(dx, dy)
       st = slo + 0.5_real64 * dt * st
       if (abs(st - s) <= 1.0e-12_real64 * max(1.0_real64, tab(NP))) return
       if (st < s) then
          lo = t; slo = st
       else
          hi = t; shi = st
       end if
       if (hi - lo <= 1.0e-12_real64) exit
       call bez_eval_deriv(b, t, x, y, dx, dy)
       spd = hypot(dx, dy)
       if (spd > 1.0e-15_real64) then
          tmid = t - (st - s) / spd
          if (tmid > lo .and. tmid < hi) then
             t = tmid; cycle
          end if
       end if
       t = 0.5_real64 * (lo + hi)
    end do
    t = 0.5_real64 * (lo + hi)
  end function param_at

  ! ---------------------------------------------------------------------------------- polygons
  !> Polygons within tol (dbu) of the curves: vertices on the curves, rounded to 2^-sub dbu.
  !> Polygon c is pfirst(c) .. pfirst(c+1)-1 of xy.
  subroutine c2_flatten(c, tol, pfirst, xy, sub)
    type(C2Set),                 intent(in)  :: c
    real(real64),                intent(in)  :: tol
    integer(int64), allocatable, intent(out) :: pfirst(:)
    integer(int32), allocatable, intent(out) :: xy(:,:)
    integer(int32), optional,    intent(in)  :: sub
    type(Points), allocatable :: p(:)
    integer(int64) :: k, n
    real(real64)   :: scale
    n = size(c%first, kind=int64) - 1
    scale = 1.0_real64
    if (present(sub)) scale = 2.0_real64**sub
    allocate(p(n), pfirst(n + 1))
    !$omp parallel do schedule(dynamic) default(none) shared(n, c, tol, scale, p)
    do k = 1, n
       call flatten_one(c, k, 0.93_real64 * tol, scale, p(k)%xy)  ! the rule below is asymptotic
    end do
    pfirst(1) = 1
    do k = 1, n
       pfirst(k + 1) = pfirst(k) + size(p(k)%xy, 2, kind=int64)
    end do
    allocate(xy(2, pfirst(n + 1) - 1))
    !$omp parallel do schedule(dynamic) default(none) shared(n, p, pfirst, xy)
    do k = 1, n
       xy(:, pfirst(k):pfirst(k + 1) - 1) = p(k)%xy
    end do
  end subroutine c2_flatten

  !> A chord over dt is off by dt^2 |C' x C''| / (8 |C'|): the largest step s(t) that keeps tol varies
  !> continuously along a C2 curve.  It may grow by at most GROW per unit, or a chord that starts on a
  !> straight part would reach too far into the next bend.  Vertices divide the integral of 1/s evenly.
  !> That holds where s and the speed change little.  Chords along which s changes by more than EVEN,
  !> and all chords of a rational curve or one with uneven speed (a fitted curve has speed 1), are
  !> checked one by one and halved where they are too long.
  subroutine flatten_one(c, k, tol, scale, xy)
    type(C2Set),    intent(in) :: c
    integer(int64), intent(in) :: k
    real(real64),   intent(in) :: tol, scale
    integer(int32), allocatable, intent(out) :: xy(:,:)
    integer(int32), parameter :: M = 4                 ! nodes per span
    real(real64),   parameter :: GROW = 1.0_real64, EVEN = 1.05_real64
    logical, allocatable :: doubt(:)
    real(real64), allocatable :: x(:,:), y(:,:), w(:,:), h(:), r(:), t(:)
    integer(int32), allocatable :: at(:)
    integer(int32) :: n, i, j, a, nv, v, turn
    integer(int64) :: f
    real(real64)   :: total, step, goal, acc, area, r0, r1, dt, z, g, top, ts, sx, sy, slow, fast, lo, hi
    logical        :: rational
    f = c%first(k) - 1; n = int(c%first(k + 1) - c%first(k), int32)
    if (n == 0) then
       allocate(xy(2, 0)); return
    end if
    rational = allocated(c%w)
    allocate(x(n, 0:3), y(n, 0:3), w(n, merge(0, 1, rational):merge(3, 0, rational)), h(n), r(0:M * n))
    call power_basis(c, f, n, x, y, w, h)
    total = sum(h); top = total / 3.0_real64
    slow = huge(slow); fast = 0.0_real64
    do a = 0, M - 1
       ts = real(a, real64) / M
       if (rational) then
          call steps_rational(x, y, w, h, ts, 8.0_real64 * tol, top, r(a:), M)
       else
          !$omp simd private(sx, sy, z, g) reduction(min:slow) reduction(max:fast)
          do i = 1, n
             sx = (3.0_real64 * ts * x(i, 3) + 2.0_real64 * x(i, 2)) * ts + x(i, 1)
             sy = (3.0_real64 * ts * y(i, 3) + 2.0_real64 * y(i, 2)) * ts + y(i, 1)
             g = abs(sx * (6.0_real64 * ts * y(i, 3) + 2.0_real64 * y(i, 2)) - sy * (6.0_real64 * ts * x(i, 3) + 2.0_real64 * x(i, 2)))
             z = sqrt(sx * sx + sy * sy)
             slow = min(slow, z / h(i)); fast = max(fast, z / h(i))
             z = 8.0_real64 * tol * z
             r((i - 1) * M + a) = min(top, h(i) * sqrt(z / max(g, tiny(g))))
          end do
       end if
    end do
    r(M * n) = r(0)
    do turn = 1, 2                                     ! twice round: the limit passes the start
       g = r(0)
       do i = 1, n
          dt = GROW * h(i) / M
          do j = (i - 1) * M + 1, i * M
             g = min(r(j), g + dt); r(j) = g
          end do
       end do
       r(0) = g
       do i = n, 1, -1
          dt = GROW * h(i) / M
          do j = i * M - 1, (i - 1) * M, -1
             g = min(r(j), g + dt); r(j) = g
          end do
       end do
       r(M * n) = g
    end do
    r = 1.0_real64 / r
    total = 0.0_real64
    do i = 1, n
       j = (i - 1) * M
       total = total + (0.5_real64 * (r(j) + r(j + 4)) + r(j + 1) + r(j + 2) + r(j + 3)) * h(i) / M
    end do
    nv = max(3, ceiling(total)); step = total / nv
    allocate(xy(2, nv), t(nv), at(nv), doubt(0:nv))
    lo = r(0); hi = r(0)                               ! of 1/s along the current chord
    acc = 0.0_real64; v = 1; goal = 0.0_real64
    do i = 1, n                                        ! span and fraction of every vertex
       dt = h(i) / M
       do a = 0, M - 1
          r0 = r((i - 1) * M + a); r1 = r((i - 1) * M + a + 1); area = 0.5_real64 * (r0 + r1) * dt
          lo = min(lo, r0, r1); hi = max(hi, r0, r1)
          do while (v <= nv .and. goal < acc + area)
             z = goal - acc
             at(v) = i
             t(v) = (a + min(1.0_real64, 2.0_real64 * z / (dt * (r0 + sqrt(max(0.0_real64, r0 * r0 + 2.0_real64 * z * (r1 - r0) / dt)))))) / M
             doubt(v - 1) = hi > EVEN * lo; lo = min(r0, r1); hi = max(r0, r1)
             goal = v * step; v = v + 1
          end do
          acc = acc + area
       end do
    end do
    nv = v - 1                                         ! the sum may round to one vertex less
    doubt(nv) = hi > EVEN * lo
    if (rational .or. 0.5_real64 * fast > slow) doubt = .true.
    if (any(doubt(1:nv))) then
       call checked_polygon(x, y, w, h, at(1:nv), t(1:nv), doubt(1:nv), tol, scale, xy)
       return
    end if
    !$omp simd private(i, ts)
    do v = 1, nv
       i = at(v); ts = t(v)
       xy(1, v) = sat_i32((((x(i, 3) * ts + x(i, 2)) * ts + x(i, 1)) * ts + x(i, 0)) * scale)
       xy(2, v) = sat_i32((((y(i, 3) * ts + y(i, 2)) * ts + y(i, 1)) * ts + y(i, 0)) * scale)
    end do
    if (nv < size(xy, 2)) xy = xy(:, 1:nv)
  end subroutine flatten_one

  !> The polygon of a curve from the vertices (at, t), with the chords in doubt halved until
  !> the curve is within tol of each at SAMPLES - 1 points between its ends, or at FINE - 1 points where
  !> the samples are unevenly spaced and the largest distance could lie between two of them.
  subroutine checked_polygon(x, y, w, h, at, t, doubt, tol, scale, xy)
    real(real64),   intent(in) :: x(:, 0:), y(:, 0:), w(:, 0:), h(:), t(:), tol, scale
    integer(int32), intent(in) :: at(:)
    logical,        intent(in) :: doubt(:)
    integer(int32), allocatable, intent(out) :: xy(:,:)
    integer(int32), parameter :: SAMPLES = 8, FINE = 64, DEEPEST = 40
    real(real64), allocatable :: u(:), p(:,:), g(:,:)
    real(real64)   :: a, b, pa(2), pb(2)
    integer(int32) :: i, v, n, m, last
    n = size(h); allocate(u(0:n), p(2, 2 * size(at) + 16)); u(0) = 0.0_real64
    do i = 1, n
       u(i) = u(i - 1) + h(i)
    end do
    m = 0; last = 1
    do v = 1, size(at)
       a = u(at(v) - 1) + t(v) * h(at(v)); b = u(n)
       if (v < size(at)) b = u(at(v + 1) - 1) + t(v + 1) * h(at(v + 1))
       last = at(v)
       pa = point(a)
       if (doubt(v)) then
          pb = point(b)
          call chord(a, pa, b, pb, 0)
       else
          call add(pa)
       end if
    end do
    xy = sat_i32(p(:, 1:m) * scale)
  contains
    function point(q) result(r)
      real(real64), intent(in) :: q
      real(real64) :: r(2), f
      integer(int32) :: j
      j = last
      do while (j < n .and. q > u(j))
         j = j + 1
      end do
      do while (j > 1 .and. q < u(j - 1))
         j = j - 1
      end do
      f = (q - u(j - 1)) / h(j); last = j
      r = [((x(j, 3) * f + x(j, 2)) * f + x(j, 1)) * f + x(j, 0), ((y(j, 3) * f + y(j, 2)) * f + y(j, 1)) * f + y(j, 0)]
      if (size(w, 2) > 1) r = r / (((w(j, 3) * f + w(j, 2)) * f + w(j, 1)) * f + w(j, 0))
    end function point
    recursive subroutine chord(a, pa, b, pb, depth)
      real(real64),   intent(in) :: a, pa(2), b, pb(2)
      integer(int32), intent(in) :: depth
      real(real64)   :: d(2), l, e, mid(2), even, unused(2)
      d = pb - pa; l = max(dot_product(d, d), tiny(l))
      call farthest(SAMPLES, a, pa, b, pb, d, l, e, mid, even)
      if (e <= 0.9_real64 * tol * tol .and. even > 1.5_real64) call farthest(FINE, a, pa, b, pb, d, l, e, unused, even)
      if (e <= 0.9_real64 * tol * tol .or. depth >= DEEPEST) then
         call add(pa)
      else
         call chord(a, pa, 0.5_real64 * (a + b), mid, depth + 1)
         call chord(0.5_real64 * (a + b), mid, b, pb, depth + 1)
      end if
    end subroutine chord
    subroutine add(q)
      real(real64), intent(in) :: q(2)
      if (m == size(p, 2)) then
         allocate(g(2, 2 * m)); g(:, 1:m) = p; call move_alloc(g, p)
      end if
      m = m + 1; p(:, m) = q
    end subroutine add
    !> e: largest squared distance of m - 1 points of the curve from the chord; even: longest step
    !> between the points over the mean step.
    subroutine farthest(m, a, pa, b, pb, d, l, e, mid, even)
      integer(int32), intent(in)  :: m
      real(real64),   intent(in)  :: a, pa(2), b, pb(2), d(2), l
      real(real64),   intent(out) :: e, mid(2), even
      real(real64)   :: q(2), old(2), f, g, long, total
      integer(int32) :: k
      e = 0.0_real64; long = 0.0_real64; total = 0.0_real64; old = pa; mid = pa
      do k = 1, m
         q = pb
         if (k < m) q = point(a + (b - a) * k / m)
         if (k == m / 2) mid = q
         g = norm2(q - old); long = max(long, g); total = total + g; old = q
         q = q - pa; f = min(1.0_real64, max(0.0_real64, dot_product(q, d) / l))
         e = max(e, sum((q - f * d)**2))
      end do
      even = long * m / max(total, tiny(total))
    end subroutine farthest
  end subroutine checked_polygon

  !> Homogeneous coefficients of every span of a curve in the fraction t: x(i, 0) + x(i, 1) t + ...
  subroutine power_basis(c, f, n, x, y, w, h)
    type(C2Set),    intent(in)  :: c
    integer(int64), intent(in)  :: f
    integer(int32), intent(in)  :: n
    real(real64),   intent(out) :: x(:, 0:), y(:, 0:), w(:, 0:), h(:)
    real(real64), allocatable :: g(:), gx(:), gy(:), gw(:)
    integer(int32) :: i
    allocate(g(-1:n + 3), gx(0:n + 2), gy(0:n + 2))    ! with the neighbours across the start
    g(1:n) = c%h(f + 1:f + n); h = g(1:n)
    g(-1:0) = g(n - 1:n); g(n + 1:n + 2) = g(1:2)
    gx(1:n) = c%xy(1, f + 1:f + n) * c%unit; gy(1:n) = c%xy(2, f + 1:f + n) * c%unit
    if (size(w, 2) > 1) then
       allocate(gw(0:n + 2))
       gw(1:n) = c%w(f + 1:f + n)
       gx(1:n) = gx(1:n) * gw(1:n); gy(1:n) = gy(1:n) * gw(1:n)
       gw(0) = gw(n); gw(n + 1:n + 2) = gw(1:2)
       call one(gw, w)
    end if
    gx(0) = gx(n); gx(n + 1:n + 2) = gx(1:2); gy(0) = gy(n); gy(n + 1:n + 2) = gy(1:2)
    call one(gx, x); call one(gy, y)
  contains
    subroutine one(d, p)
      real(real64), intent(in)  :: d(0:)
      real(real64), intent(out) :: p(:, 0:)
      real(real64) :: q0, q1, q2, q3, l, r, s
      !$omp simd private(q0, q1, q2, q3, l, r, s)
      do i = 1, n
         s  = 1.0_real64 / (g(i - 1) + g(i) + g(i + 1))
         l  = d(i - 1) + (d(i) - d(i - 1)) * ((g(i - 2) + g(i - 1)) / (g(i - 2) + g(i - 1) + g(i)))
         r  = d(i + 1) + (d(i + 2) - d(i + 1)) * (g(i) / (g(i) + g(i + 1) + g(i + 2)))
         q1 = d(i) + (d(i + 1) - d(i)) * (g(i - 1) * s)
         q2 = d(i) + (d(i + 1) - d(i)) * ((g(i - 1) + g(i)) * s)
         q0 = l + (q1 - l) * (g(i - 1) / (g(i - 1) + g(i)))
         q3 = q2 + (r - q2) * (g(i) / (g(i) + g(i + 1)))
         p(i, 0) = q0
         p(i, 1) = 3.0_real64 * (q1 - q0)
         p(i, 2) = 3.0_real64 * (q2 - 2.0_real64 * q1 + q0)
         p(i, 3) = q3 - q0 - 3.0_real64 * (q2 - q1)
      end do
    end subroutine one
  end subroutine power_basis

  subroutine steps_rational(x, y, w, h, t, tol8, top, r, stride)
    real(real64),   intent(in)    :: x(:, 0:), y(:, 0:), w(:, 0:), h(:), t, tol8, top
    real(real64),   intent(inout) :: r(0:)
    integer(int32), intent(in)    :: stride
    real(real64)   :: v(3, 0:2), p(2), d1(2), d2(2), g
    integer(int32) :: i
    do i = 1, size(h)
       v(:, 0) = [((x(i, 3) * t + x(i, 2)) * t + x(i, 1)) * t + x(i, 0), ((y(i, 3) * t + y(i, 2)) * t + y(i, 1)) * t + y(i, 0), &
            ((w(i, 3) * t + w(i, 2)) * t + w(i, 1)) * t + w(i, 0)]
       v(:, 1) = [(3 * x(i, 3) * t + 2 * x(i, 2)) * t + x(i, 1), (3 * y(i, 3) * t + 2 * y(i, 2)) * t + y(i, 1), &
            (3 * w(i, 3) * t + 2 * w(i, 2)) * t + w(i, 1)]
       v(:, 2) = [6 * x(i, 3) * t + 2 * x(i, 2), 6 * y(i, 3) * t + 2 * y(i, 2), 6 * w(i, 3) * t + 2 * w(i, 2)]
       call project(v, p, d1, d2)
       g = abs(cross(d1, d2))
       r((i - 1) * stride) = min(top, h(i) * sqrt(tol8 * norm2(d1) / max(g, tiny(g))))
    end do
  end subroutine steps_rational

  !> Signed area (dbu^2), counterclockwise positive: exact for non-rational curves, whose integrand
  !> x y' - y x' has degree 4 on a span.
  pure real(real64) function c2_area(c, k) result(area)
    type(C2Set),    intent(in) :: c
    integer(int64), intent(in) :: k
    real(real64), parameter :: X(8) = [0.019855071751231884_real64, 0.10166676129318664_real64, 0.23723379504183550_real64, &
         0.40828267875217510_real64, 0.59171732124782490_real64, 0.76276620495816450_real64, 0.89833323870681336_real64, &
         0.98014492824876812_real64]
    real(real64), parameter :: W(8) = [0.050614268145188130_real64, 0.11119051722668724_real64, 0.15685332293894364_real64, &
         0.18134189168918099_real64, 0.18134189168918099_real64, 0.15685332293894364_real64, 0.11119051722668724_real64, &
         0.050614268145188130_real64]
    real(real64), parameter :: X3(3) = [0.11270166537925831_real64, 0.5_real64, 0.88729833462074169_real64]
    real(real64), parameter :: W3(3) = [5.0_real64, 8.0_real64, 5.0_real64] / 18.0_real64
    real(real64)   :: q(3, 0:3), v(3, 0:2), p(2), d1(2), d2(2), o(2), h
    integer(int64) :: i, n, f
    integer(int32) :: g, m
    integer(int32), parameter :: PARTS = 16            ! of a rational span
    area = 0.0_real64
    f = c%first(k) - 1
    n = c%first(k + 1) - c%first(k)
    if (n == 0) return
    o = c%xy(:, c%first(k)) * c%unit                   ! near the curve: no cancellation
    do i = 1, n
       h = real(c%h(f + i), real64)
       call load_span(c, f, n, i, q)                   ! hoisted once per span (128x fewer calls for rational)
       if (allocated(c%w)) then
          do m = 0, PARTS - 1
             do g = 1, 8
                call bezier_at(q, (m + X(g)) / PARTS, h, v)
                call project(v, p, d1, d2)
                p = p - o
                area = area + 0.5_real64 * h / PARTS * W(g) * cross(p, d1)
             end do
          end do
       else
          do g = 1, 3
             call bezier_at(q, X3(g), h, v)
             call project(v, p, d1, d2)
             p = p - o
             area = area + 0.5_real64 * h * W3(g) * cross(p, d1)
          end do
       end if
    end do
  end function c2_area

  !> Curve k as Bezier spans, for NurbsBoolModule.
  subroutine c2_to_bez(c, k, spans, owner)
    type(C2Set),                intent(in)  :: c
    integer(int64),             intent(in)  :: k
    type(BezSpan), allocatable, intent(out) :: spans(:)
    integer(int64), optional,   intent(in)  :: owner
    real(real64)   :: q(3, 0:3)
    integer(int64) :: i, n
    n = c%first(k + 1) - c%first(k)
    allocate(spans(n))
    do i = 1, n
       call load_span(c, c%first(k) - 1, n, i, q)
       spans(i)%degree = 3
       spans(i)%cw = q(3, :); spans(i)%cx = q(1, :) / q(3, :); spans(i)%cy = q(2, :) / q(3, :)
       if (allocated(c%w)) spans(i)%flags = 1
       if (present(owner)) spans(i)%owner = owner
    end do
  end subroutine c2_to_bez

  ! ---------------------------------------------------------------------------------- DXF
  !> One closed SPLINE entity per curve on layer names(layer(c)), drawing unit 1 um.  The knots are
  !> clamped at the start of span 1, because readers do not support periodic knots (KLayout 0.30.3):
  !> the first and last two points are Bezier points there, and the curve is the same.
  subroutine c2_write_dxf(c, path, names, layer, dbu_um, ok)
    type(C2Set),      intent(in)  :: c
    character(len=*), intent(in)  :: path, names(:)
    integer(int32),   intent(in)  :: layer(:)
    real(real64),     intent(in)  :: dbu_um
    logical,          intent(out) :: ok
    integer(int64) :: k, i, n, f
    integer(int32) :: u, ios, flags
    real(real64), allocatable :: knot(:), g(:,:)
    real(real64) :: q(3, 0:3)
    open(newunit=u, file=path, action='write', status='replace', iostat=ios)
    ok = ios == 0
    if (.not. ok) return
    write(u, '(A)') '0', 'SECTION', '2', 'HEADER', '9', '$ACADVER', '1', 'AC1015', '9', '$INSUNITS', '70', '13', '0', 'ENDSEC', &
         '0', 'SECTION', '2', 'ENTITIES'
    flags = 1 + 8                                      ! closed, planar
    if (allocated(c%w)) flags = flags + 4
    do k = 1, size(c%first, kind=int64) - 1
       f = c%first(k) - 1; n = c%first(k + 1) - c%first(k)
       if (n == 0) cycle
       allocate(knot(-2:n + 4), g(3, 0:n + 2))
       knot(:1) = 0.0_real64
       do i = 2, n + 1
          knot(i) = knot(i - 1) + c%h(f + i - 1)
       end do
       knot(n + 2:) = knot(n + 1)
       g(3, :) = 1.0_real64
       do i = 2, n
          g(1:2, i) = c%xy(:, f + i) * c%unit
          if (allocated(c%w)) g(3, i) = c%w(f + i)
       end do
       call load_span(c, f, n, 1_int64, q)
       q(1, :) = q(1, :) / q(3, :); q(2, :) = q(2, :) / q(3, :); g(:, 0:1) = q(:, 0:1)
       call load_span(c, f, n, n, q)
       q(1, :) = q(1, :) / q(3, :); q(2, :) = q(2, :) / q(3, :); g(:, n + 1:n + 2) = q(:, 2:3)
       write(u, '(A)') '0', 'SPLINE', '100', 'AcDbEntity', '8', trim(names(layer(k))), '100', 'AcDbSpline'
       write(u, '(A,/,I0)') '70', flags, '71', 3, '72', n + 7, '73', n + 3, '74', 0
       write(u, '(A,/,ES24.16E3)') ('40', knot(i), i = -2, n + 4)
       if (allocated(c%w)) write(u, '(A,/,ES24.16E3)') ('41', g(3, i), i = 0, n + 2)
       do i = 0, n + 2
          write(u, '(A,/,ES24.16E3)') '10', g(1, i) * dbu_um, '20', g(2, i) * dbu_um, '30', 0.0_real64
       end do
       deallocate(knot, g)
    end do
    write(u, '(A)') '0', 'ENDSEC', '0', 'EOF'
    close(u, iostat=ios)
    ok = ios == 0
  end subroutine c2_write_dxf
end module C2NurbsModule
