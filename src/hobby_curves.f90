! File   : hobby_curves.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: Knuth and Hobby's interpolating spline, the curve METAFONT draws for `..`, over our BezSpan.
!
! Reference: J. D. Hobby, "Smooth, easy to compute interpolating splines", Discrete & Computational
! Geometry 1 (1986) 123-140; D. E. Knuth, The METAFONTbook, chapter 14 ("Discreteness and Discretion")
! and Metafont: The Program, sections 269-299 (`make_choices`, `solve_choices`, `velocity`).
!
! The problem Hobby solves is ours: a designer gives a handful of points a shape must pass through,
! and the curve between them has to look right -- no cusps, no flat spots, curvature that does not
! jump at the knots. Fitting each gap on its own cannot do it; the directions have to be chosen
! together. Hobby's choice makes "mock curvature", a linearisation of real curvature, continuous at
! every knot, which gives a system that is tridiagonal (cyclic when the path closes) and so costs
! O(n) to solve, and whose answer is invariant under rotation, translation and scaling of the knots.
!
! What this module adds to the curvilinear engine:
!   * hobby_spline   - knots (with per-knot tension, prescribed directions, curl) -> cubic BezSpans
!   * hobby_points   - the common case: a list of points, tension 1, curl 1
!   * hobby_velocity - Hobby's velocity function, which sets how far the control points sit
!
! The spans come out integral (cw = 1) cubics, so every routine in NurbsCurveModule and
! NurbsBoolModule -- offsetting, booleans, trapezoidation -- takes them unchanged.
!
! Mock curvature, in the notation of the paper: a segment of chord length d leaving its first knot at
! angle theta to the chord and arriving at the second at angle phi, with tension 1/alpha leaving and
! 1/beta arriving, has
!     mock curvature at the start = ((3 - beta) theta - beta phi) / (alpha^2 d)
!     mock curvature at the end   = ((3 - alpha) phi - alpha theta) / (beta^2 d)
! Equating the two at each interior knot is the tridiagonal system below; a prescribed `curl` gamma at
! an open end asks instead for start curvature = gamma x end curvature on that one segment.
module HobbyCurveModule
  use, intrinsic :: iso_fortran_env, only: real64, int32, int64
  use NurbsCurveModule, only: BezSpan
  implicit none
  private

  public :: HobbyKnot, hobby_spline, hobby_points, hobby_velocity
  public :: HOBBY_OK, HOBBY_ERR_SIZE, HOBBY_ERR_SINGULAR, HOBBY_ERR_CAPACITY

  integer(int32), parameter :: HOBBY_OK          = 0
  integer(int32), parameter :: HOBBY_ERR_SIZE    = 1   ! fewer than two knots
  integer(int32), parameter :: HOBBY_ERR_SINGULAR = 2  ! the tridiagonal solve lost its pivot
  integer(int32), parameter :: HOBBY_ERR_CAPACITY = 3  ! more spans than the caller's array holds

  real(real64), parameter :: PI = 3.141592653589793238462643_real64
  !> METAFONT keeps the control points inside a bound; past this a near-cusp knot would throw one far away.
  real(real64), parameter :: VELOCITY_MAX = 4.0_real64

  !> One knot of a Hobby path: a point, the tension of the segments on either side of it, and
  !> optionally the direction the curve must take there (METAFONT's `{dir ...}`), which breaks the
  !> path into independent subproblems, or the curl at an open end (METAFONT's `curl`).
  type :: HobbyKnot
     real(real64)  :: x = 0.0_real64, y = 0.0_real64
     real(real64)  :: tension_in  = 1.0_real64    ! of the segment arriving here
     real(real64)  :: tension_out = 1.0_real64    ! of the segment leaving here
     real(real64)  :: curl        = 1.0_real64    ! only at an open end without a direction
     logical       :: dir_given   = .false.
     real(real64)  :: dir_angle   = 0.0_real64    ! radians, absolute
  end type HobbyKnot

contains

  !> Hobby's velocity function `f(theta, phi)`: the control point leaving a knot sits
  !> `f(theta, phi) * d` along the departing tangent, with `d` the chord length (METAFONT's `velocity`,
  !> which carries the 1/3 of the Bezier convention inside it). The constants are the golden-ratio
  !> fractions of Metafont: The Program, section 285.
  pure real(real64) function hobby_velocity(theta, phi) result(rho)
    real(real64), intent(in) :: theta, phi
    real(real64), parameter :: SQRT2 = 1.4142135623730950488_real64
    real(real64), parameter :: A = 0.6180339887498948482_real64   ! (sqrt 5 - 1) / 2
    real(real64), parameter :: B = 0.3819660112501051518_real64   ! (3 - sqrt 5) / 2
    real(real64) :: st, ct, sp, cp, num, den
    st = sin(theta); ct = cos(theta)
    sp = sin(phi);   cp = cos(phi)
    num = 2.0_real64 + SQRT2 * (st - sp / 16.0_real64) * (sp - st / 16.0_real64) * (ct - cp)
    den = 3.0_real64 * (1.0_real64 + A * ct + B * cp)
    if (abs(den) < 1.0e-12_real64) then
       rho = VELOCITY_MAX
    else
       rho = min(num / den, VELOCITY_MAX)
    end if
    if (rho < 0.0_real64) rho = 0.0_real64
  end function hobby_velocity

  !> The common case: a smooth curve through `n` points, unit tension, curl 1 at open ends.
  subroutine hobby_points(x, y, n, closed, spans, nspans, status, max_spans)
    real(real64),   intent(in)  :: x(:), y(:)
    integer(int32), intent(in)  :: n
    logical,        intent(in)  :: closed
    type(BezSpan),  intent(inout) :: spans(:)
    integer(int32), intent(out) :: nspans, status
    integer(int32), intent(in), optional :: max_spans
    type(HobbyKnot), allocatable :: k(:)
    integer(int32) :: i
    allocate(k(max(n, 1)))
    do i = 1, n
       k(i)%x = x(i); k(i)%y = y(i)
    end do
    call hobby_spline(k, n, closed, spans, nspans, status, max_spans)
  end subroutine hobby_points

  !> The cubic Bezier spans of the Hobby path through `knots(1:n)`.
  !>
  !> `closed` joins the last knot back to the first (METAFONT's `..cycle`); the knots are then all
  !> interior and the system is cyclic. A knot with `dir_given` splits the path there, exactly as
  !> METAFONT does: each piece is solved on its own with that direction as a boundary condition, so a
  !> prescribed direction never propagates past its own knot.
  !>
  !> `nspans` comes back as n-1 spans for an open path and n for a closed one.
  subroutine hobby_spline(knots, n, closed, spans, nspans, status, max_spans)
    type(HobbyKnot), intent(in)  :: knots(:)
    integer(int32),  intent(in)  :: n
    logical,         intent(in)  :: closed
    type(BezSpan),   intent(inout) :: spans(:)
    integer(int32),  intent(out) :: nspans, status
    integer(int32),  intent(in), optional :: max_spans
    integer(int32) :: cap, i, i0, i1, nb, first_break
    integer(int32), allocatable :: brk(:)
    logical :: any_dir

    nspans = 0; status = HOBBY_OK
    cap = size(spans); if (present(max_spans)) cap = min(cap, max_spans)
    if (n < 2) then
       status = HOBBY_ERR_SIZE; return
    end if

    any_dir = .false.
    do i = 1, n
       if (knots(i)%dir_given) then
          any_dir = .true.; exit
       end if
    end do

    if (closed .and. .not. any_dir) then
       call solve_closed(knots, n, spans, nspans, cap, status)
       return
    end if

    if (.not. closed) then
       ! open path: pieces run between consecutive knots that fix a direction (the two ends always do,
       ! by their curl condition if nothing else)
       i0 = 1
       do i = 2, n
          if (knots(i)%dir_given .or. i == n) then
             call solve_open(knots, i0, i, spans, nspans, cap, status)
             if (status /= HOBBY_OK) return
             i0 = i
             if (i == n) exit
          end if
       end do
       return
    end if

    ! closed path with at least one prescribed direction: cut it at the first such knot and walk round
    allocate(brk(n + 1)); nb = 0
    do i = 1, n
       if (knots(i)%dir_given) then
          nb = nb + 1; brk(nb) = i
       end if
    end do
    first_break = brk(1)
    do i = 1, nb
       i0 = brk(i)
       i1 = merge(brk(i + 1), first_break + n, i < nb)
       call solve_open_wrapped(knots, n, i0, i1, spans, nspans, cap, status)
       if (status /= HOBBY_OK) return
    end do
  end subroutine hobby_spline

  ! ---------------------------------------------------------------------------------------------
  ! The pieces of the solve. `theta(i)` is the angle the curve leaves knot i at, measured from the
  ! chord to knot i+1; `phi(i)` the angle it arrives at knot i at, from the chord from knot i-1.
  ! ---------------------------------------------------------------------------------------------

  !> Chord lengths and turning angles of a knot list given as an index map into `knots`.
  pure subroutine path_geometry(knots, idx, m, closed, d, omega, psi)
    type(HobbyKnot), intent(in)  :: knots(:)
    integer(int32),  intent(in)  :: idx(:), m
    logical,         intent(in)  :: closed
    real(real64),    intent(out) :: d(:), omega(:), psi(:)
    integer(int32) :: i, nseg
    real(real64) :: dx, dy
    nseg = merge(m, m - 1, closed)
    do i = 1, nseg
       dx = knots(idx(mod(i, m) + 1))%x - knots(idx(i))%x
       dy = knots(idx(mod(i, m) + 1))%y - knots(idx(i))%y
       d(i) = hypot(dx, dy)
       omega(i) = atan2(dy, dx)
    end do
    ! psi(i) is the turn at knot i, between the chord that arrives and the chord that leaves
    do i = 1, m
       psi(i) = 0.0_real64
    end do
    if (closed) then
       do i = 1, m
          psi(i) = reduce_angle(omega(i) - omega(merge(m, i - 1, i == 1)))
       end do
    else
       do i = 2, m - 1
          psi(i) = reduce_angle(omega(i) - omega(i - 1))
       end do
    end if
  end subroutine path_geometry

  !> An angle brought into (-pi, pi].
  pure real(real64) function reduce_angle(a) result(r)
    real(real64), intent(in) :: a
    r = a - 2.0_real64 * PI * nint(a / (2.0_real64 * PI))
    if (r <= -PI) r = r + 2.0_real64 * PI
    if (r > PI)   r = r - 2.0_real64 * PI
  end function reduce_angle

  !> The four mock-curvature coefficients at interior knot `k` of a path, in the paper's notation.
  pure subroutine interior_coeffs(a_prev, b_here, a_here, b_next, d_prev, d_here, A, B, C, D)
    real(real64), intent(in)  :: a_prev, b_here, a_here, b_next, d_prev, d_here
    real(real64), intent(out) :: A, B, C, D
    A = a_prev / (b_here * b_here * d_prev)
    B = (3.0_real64 - a_prev) / (b_here * b_here * d_prev)
    C = (3.0_real64 - b_next) / (a_here * a_here * d_here)
    D = b_next / (a_here * a_here * d_here)
  end subroutine interior_coeffs

  !> Open piece of a path, knots i0..i1 of `knots` (i0 < i1), both ends fixed by a given direction or
  !> by their curl. Appends i1-i0 spans.
  subroutine solve_open(knots, i0, i1, spans, nspans, cap, status)
    type(HobbyKnot), intent(in)    :: knots(:)
    integer(int32),  intent(in)    :: i0, i1
    type(BezSpan),   intent(inout) :: spans(:)
    integer(int32),  intent(inout) :: nspans
    integer(int32),  intent(in)    :: cap
    integer(int32),  intent(out)   :: status
    integer(int32), allocatable :: idx(:)
    integer(int32) :: m, i
    m = i1 - i0 + 1
    allocate(idx(m))
    do i = 1, m
       idx(i) = i0 + i - 1
    end do
    call solve_open_idx(knots, idx, m, spans, nspans, cap, status)
  end subroutine solve_open

  !> The same, for a piece of a closed path that wraps past the last knot (i1 may exceed n).
  subroutine solve_open_wrapped(knots, n, i0, i1, spans, nspans, cap, status)
    type(HobbyKnot), intent(in)    :: knots(:)
    integer(int32),  intent(in)    :: n, i0, i1
    type(BezSpan),   intent(inout) :: spans(:)
    integer(int32),  intent(inout) :: nspans
    integer(int32),  intent(in)    :: cap
    integer(int32),  intent(out)   :: status
    integer(int32), allocatable :: idx(:)
    integer(int32) :: m, i
    m = i1 - i0 + 1
    allocate(idx(m))
    do i = 1, m
       idx(i) = mod(i0 + i - 2, n) + 1
    end do
    call solve_open_idx(knots, idx, m, spans, nspans, cap, status)
  end subroutine solve_open_wrapped

  !> Open subproblem over the knots `idx(1:m)`: build and solve the tridiagonal system, then emit spans.
  subroutine solve_open_idx(knots, idx, m, spans, nspans, cap, status)
    type(HobbyKnot), intent(in)    :: knots(:)
    integer(int32),  intent(in)    :: idx(:), m
    type(BezSpan),   intent(inout) :: spans(:)
    integer(int32),  intent(inout) :: nspans
    integer(int32),  intent(in)    :: cap
    integer(int32),  intent(out)   :: status
    real(real64), allocatable :: d(:), omega(:), psi(:), lo(:), di(:), up(:), rhs(:), xs(:)
    real(real64), allocatable :: theta(:), phi(:)
    real(real64) :: al, be, g, c0, c1
    integer(int32) :: i, nu
    status = HOBBY_OK
    if (m < 2) return
    allocate(d(m), omega(m), psi(m))
    call path_geometry(knots, idx, m, .false., d, omega, psi)
    do i = 1, m - 1
       if (d(i) <= 1.0e-30_real64 .or. knots(idx(i))%tension_out <= 0.0_real64 .or. &
           knots(idx(i + 1))%tension_in <= 0.0_real64) then
          status = HOBBY_ERR_SINGULAR; return
       end if
    end do
    if (m == 2 .and. .not. knots(idx(1))%dir_given .and. .not. knots(idx(2))%dir_given) then
       ! two knots, no direction asked for at either: the curl conditions are the same equation twice,
       ! and the curve METAFONT draws is the straight chord
       allocate(theta(2), phi(2))
       theta = 0.0_real64; phi = 0.0_real64
       call emit_spans(knots, idx, m, .false., d, omega, theta, phi, spans, nspans, cap, status)
       return
    end if
    ! unknowns: theta(1..m-1) and phi(m), m in all
    nu = m
    allocate(lo(nu), di(nu), up(nu), rhs(nu), xs(nu))
    lo = 0.0_real64; di = 0.0_real64; up = 0.0_real64; rhs = 0.0_real64

    ! first row: a prescribed direction, or the curl condition
    if (knots(idx(1))%dir_given) then
       di(1) = 1.0_real64
       rhs(1) = reduce_angle(knots(idx(1))%dir_angle - omega(1))
    else
       al = 1.0_real64 / knots(idx(1))%tension_out
       be = 1.0_real64 / knots(idx(2))%tension_in
       g  = knots(idx(1))%curl
       c0 = be * be * (3.0_real64 - be) + g * al * al * al
       c1 = be * be * be + g * al * al * (3.0_real64 - al)
       di(1) = c0; up(1) = c1; rhs(1) = -c1 * psi(2)
       if (m == 2) then     ! the only other unknown is phi(2), and phi(2) = -theta(2) - psi(2) does not apply
          di(1) = c0; up(1) = -c1; rhs(1) = 0.0_real64
       end if
    end if

    ! interior rows
    do i = 2, m - 1
       call interior_coeffs(1.0_real64 / knots(idx(i - 1))%tension_out, &
                            1.0_real64 / knots(idx(i))%tension_in, &
                            1.0_real64 / knots(idx(i))%tension_out, &
                            1.0_real64 / knots(idx(i + 1))%tension_in, &
                            d(i - 1), d(i), c0, c1, al, be)
       ! c0 = A, c1 = B, al = C, be = D
       lo(i) = c0; di(i) = c1 + al; up(i) = be
       rhs(i) = -c1 * psi(i) - be * psi(i + 1)
       if (i == m - 1) then
          ! theta(m) is not an unknown: D (theta(m) + psi(m)) = -D phi(m)
          up(i) = -be; rhs(i) = -c1 * psi(i)
       end if
    end do

    ! last row: phi(m) from a prescribed direction or the curl condition
    if (knots(idx(m))%dir_given) then
       di(nu) = 1.0_real64
       rhs(nu) = reduce_angle(omega(m - 1) - knots(idx(m))%dir_angle)
    else
       al = 1.0_real64 / knots(idx(m - 1))%tension_out
       be = 1.0_real64 / knots(idx(m))%tension_in
       g  = knots(idx(m))%curl
       c0 = al * al * al + g * be * be * (3.0_real64 - be)
       c1 = al * al * (3.0_real64 - al) + g * be * be * be
       lo(nu) = -c0; di(nu) = c1; rhs(nu) = 0.0_real64
    end if

    call tridiag(lo, di, up, rhs, xs, nu, status)
    if (status /= HOBBY_OK) return

    allocate(theta(m), phi(m))
    do i = 1, m - 1
       theta(i) = xs(i)
    end do
    phi(m) = xs(nu)
    do i = 2, m - 1
       phi(i) = -theta(i) - psi(i)
    end do
    call emit_spans(knots, idx, m, .false., d, omega, theta, phi, spans, nspans, cap, status)
  end subroutine solve_open_idx

  !> Closed path with no prescribed direction: every knot is interior, so the system is cyclic
  !> tridiagonal. Sherman-Morrison keeps it O(n), as in `solve_choices`.
  subroutine solve_closed(knots, n, spans, nspans, cap, status)
    type(HobbyKnot), intent(in)    :: knots(:)
    integer(int32),  intent(in)    :: n
    type(BezSpan),   intent(inout) :: spans(:)
    integer(int32),  intent(inout) :: nspans
    integer(int32),  intent(in)    :: cap
    integer(int32),  intent(out)   :: status
    real(real64), allocatable :: d(:), omega(:), psi(:), lo(:), di(:), up(:), rhs(:)
    real(real64), allocatable :: theta(:), phi(:)
    integer(int32), allocatable :: idx(:)
    real(real64) :: ca, cb, cc, cd
    integer(int32) :: i, ip, im
    status = HOBBY_OK
    if (n < 2) then
       status = HOBBY_ERR_SIZE; return
    end if
    allocate(idx(n))
    do i = 1, n
       idx(i) = i
    end do
    allocate(d(n), omega(n), psi(n), lo(n), di(n), up(n), rhs(n), theta(n), phi(n))
    call path_geometry(knots, idx, n, .true., d, omega, psi)
    do i = 1, n
       if (d(i) <= 1.0e-30_real64 .or. knots(i)%tension_in <= 0.0_real64 .or. &
           knots(i)%tension_out <= 0.0_real64) then
          status = HOBBY_ERR_SINGULAR; return
       end if
    end do
    do i = 1, n
       im = merge(n, i - 1, i == 1)
       ip = mod(i, n) + 1
       call interior_coeffs(1.0_real64 / knots(im)%tension_out, 1.0_real64 / knots(i)%tension_in, &
                            1.0_real64 / knots(i)%tension_out,  1.0_real64 / knots(ip)%tension_in, &
                            d(im), d(i), ca, cb, cc, cd)
       lo(i) = ca; di(i) = cb + cc; up(i) = cd
       rhs(i) = -cb * psi(i) - cd * psi(ip)
    end do
    call cyclic_tridiag(lo, di, up, rhs, theta, n, status)
    if (status /= HOBBY_OK) return
    do i = 1, n
       ip = mod(i, n) + 1
       phi(ip) = -theta(ip) - psi(ip)
    end do
    call emit_spans(knots, idx, n, .true., d, omega, theta, phi, spans, nspans, cap, status)
  end subroutine solve_closed

  !> Turn the solved angles into cubic Bezier spans, one a segment.
  subroutine emit_spans(knots, idx, m, closed, d, omega, theta, phi, spans, nspans, cap, status)
    type(HobbyKnot), intent(in)    :: knots(:)
    integer(int32),  intent(in)    :: idx(:), m
    logical,         intent(in)    :: closed
    real(real64),    intent(in)    :: d(:), omega(:), theta(:), phi(:)
    type(BezSpan),   intent(inout) :: spans(:)
    integer(int32),  intent(inout) :: nspans
    integer(int32),  intent(in)    :: cap
    integer(int32),  intent(out)   :: status
    integer(int32) :: i, j, nseg
    real(real64) :: rho, sigma, th, ph, a0, a1
    type(BezSpan) :: s
    status = HOBBY_OK
    nseg = merge(m, m - 1, closed)
    do i = 1, nseg
       j = merge(mod(i, m) + 1, i + 1, closed)
       th = theta(i); ph = phi(j)
       rho   = hobby_velocity(th, ph) / knots(idx(i))%tension_out
       sigma = hobby_velocity(ph, th) / knots(idx(j))%tension_in
       a0 = omega(i) + th          ! the curve leaves knot i at this absolute angle
       a1 = omega(i) - ph          ! and arrives at knot j along this one
       if (nspans >= cap) then
          status = HOBBY_ERR_CAPACITY; return
       end if
       s%degree = 3
       s%cw = 1.0_real64
       s%flags = 0
       s%owner = 0_int64
       s%band  = 0_int64
       s%cx(1) = knots(idx(i))%x
       s%cy(1) = knots(idx(i))%y
       s%cx(4) = knots(idx(j))%x
       s%cy(4) = knots(idx(j))%y
       s%cx(2) = s%cx(1) + rho * d(i) * cos(a0)
       s%cy(2) = s%cy(1) + rho * d(i) * sin(a0)
       s%cx(3) = s%cx(4) - sigma * d(i) * cos(a1)
       s%cy(3) = s%cy(4) - sigma * d(i) * sin(a1)
       nspans = nspans + 1
       spans(nspans) = s
    end do
  end subroutine emit_spans

  !> Thomas algorithm.
  pure subroutine tridiag(lo, di, up, rhs, x, n, status)
    real(real64),   intent(in)  :: lo(:), di(:), up(:), rhs(:)
    real(real64),   intent(out) :: x(:)
    integer(int32), intent(in)  :: n
    integer(int32), intent(out) :: status
    real(real64), allocatable :: c(:), dd(:)
    real(real64) :: den
    integer(int32) :: i
    status = HOBBY_OK
    allocate(c(n), dd(n))
    if (abs(di(1)) < 1.0e-300_real64) then
       status = HOBBY_ERR_SINGULAR; return
    end if
    c(1) = up(1) / di(1); dd(1) = rhs(1) / di(1)
    do i = 2, n
       den = di(i) - lo(i) * c(i - 1)
       if (abs(den) < 1.0e-300_real64) then
          status = HOBBY_ERR_SINGULAR; return
       end if
       c(i) = up(i) / den
       dd(i) = (rhs(i) - lo(i) * dd(i - 1)) / den
    end do
    x(n) = dd(n)
    do i = n - 1, 1, -1
       x(i) = dd(i) - c(i) * x(i + 1)
    end do
  end subroutine tridiag

  !> Cyclic tridiagonal solve by Sherman-Morrison (two Thomas passes).
  pure subroutine cyclic_tridiag(lo, di, up, rhs, x, n, status)
    real(real64),   intent(in)  :: lo(:), di(:), up(:), rhs(:)
    real(real64),   intent(out) :: x(:)
    integer(int32), intent(in)  :: n
    integer(int32), intent(out) :: status
    real(real64), allocatable :: dm(:), u(:), y(:), z(:)
    real(real64) :: alpha, beta, gamma, fact, denom
    integer(int32) :: i
    status = HOBBY_OK
    if (n == 1) then
       if (abs(di(1) + lo(1) + up(1)) < 1.0e-300_real64) then
          status = HOBBY_ERR_SINGULAR; return
       end if
       x(1) = rhs(1) / (di(1) + lo(1) + up(1)); return
    end if
    if (n == 2) then
       ! both off-diagonals land in the same two cells: solve the 2x2 directly
       block
         real(real64) :: a11, a12, a21, a22, det
         a11 = di(1); a12 = up(1) + lo(1)
         a21 = lo(2) + up(2); a22 = di(2)
         det = a11 * a22 - a12 * a21
         if (abs(det) < 1.0e-300_real64) then
            status = HOBBY_ERR_SINGULAR; return
         end if
         x(1) = (rhs(1) * a22 - a12 * rhs(2)) / det
         x(2) = (a11 * rhs(2) - rhs(1) * a21) / det
       end block
       return
    end if
    alpha = lo(1)          ! corner (1, n)
    beta  = up(n)          ! corner (n, 1)
    allocate(dm(n), u(n), y(n), z(n))
    gamma = -di(1)
    if (abs(gamma) < 1.0e-300_real64) gamma = -1.0_real64
    dm = di
    dm(1) = di(1) - gamma
    dm(n) = di(n) - alpha * beta / gamma
    call tridiag(lo, dm, up, rhs, y, n, status)
    if (status /= HOBBY_OK) return
    ! Rank-1 update u*v^T with u = (gamma, 0, ..., beta)^T, v = (1, 0, ..., alpha/gamma)^T:
    ! gives (1,1)=gamma, (1,n)=alpha, (n,1)=beta, (n,n)=alpha*beta/gamma.
    u = 0.0_real64; u(1) = gamma; u(n) = beta
    call tridiag(lo, dm, up, u, z, n, status)
    if (status /= HOBBY_OK) return
    denom = 1.0_real64 + z(1) + alpha * z(n) / gamma
    if (abs(denom) < 1.0e-300_real64) then
       status = HOBBY_ERR_SINGULAR; return
    end if
    fact = (y(1) + alpha * y(n) / gamma) / denom
    do i = 1, n
       x(i) = y(i) - fact * z(i)
    end do
  end subroutine cyclic_tridiag

end module HobbyCurveModule
