! File   : nurbs_curve.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: Degree <= 3 rational Bezier/NURBS curve primitives for curvilinear MEMS/ILT geometry.
!          Modern idiomatic Fortran: iso_fortran_env, iso_c_binding, pure/elemental, no class(...),
!          zero allocatable components in POD structs (Intel ifx OpenMP-safe).
module NurbsCurveModule
  use, intrinsic :: iso_fortran_env, only: int32, int64, real64
  use, intrinsic :: iso_c_binding,   only: c_int, c_int64_t, c_double, c_ptr
  implicit none
#include "omp_requires.inc"
  private

  public :: BezSpan, CurvedTrap, NURBS_MAX_DEG
  public :: bez_line, bez_line_dev, bez_eval, bez_eval_d1, bez_eval_deriv, bez_curvature
  public :: bez_split, bez_subspan, bez_reverse
  public :: bez_y_extrema, bez_make_y_monotone, bez_x_at_y, bez_aabb
  public :: bez_area2_green, bez_perimeter, bez_area2_gl, bez_perim_gl, curved_trap_area
  public :: bez_intersect, nurbs_to_beziers
  public :: nurbs_circle_bez, nurbs_ellipse_bez, nurbs_arc_bez
  public :: nurbs_json_curve1_outer, nurbs_json_curve1_hole
  public :: nurbs_gpu_available, nurbs_gpu_split_y_monotone, nurbs_gpu_find_overlaps

  integer(int32), parameter :: NURBS_MAX_DEG = 3

  ! 16-point Gauss-Legendre nodes and weights on [0, 1]
  real(real64), parameter :: GL16_X(16) = [ &
       0.005299532504175034_real64, 0.027712488463383712_real64, &
       0.067184398806084126_real64, 0.122297795822498480_real64, &
       0.191061877798678122_real64, 0.270991611171386308_real64, &
       0.359198224610370543_real64, 0.452493745081181279_real64, &
       0.547506254918818721_real64, 0.640801775389629457_real64, &
       0.729008388828613692_real64, 0.808938122201321878_real64, &
       0.877702204177501520_real64, 0.932815601193915874_real64, &
       0.972287511536616288_real64, 0.994700467495824966_real64 ]
  real(real64), parameter :: GL16_W(16) = [ &
       0.013576229705877047_real64, 0.031126761969323946_real64, &
       0.047579255841246392_real64, 0.062314485627766936_real64, &
       0.074797994408288370_real64, 0.084578259697501269_real64, &
       0.091301707522461791_real64, 0.094725305227534250_real64, &
       0.094725305227534250_real64, 0.091301707522461791_real64, &
       0.084578259697501269_real64, 0.074797994408288370_real64, &
       0.062314485627766936_real64, 0.047579255841246392_real64, &
       0.031126761969323946_real64, 0.013576229705877047_real64 ]

  !> Rational Bezier span, degree 1..3. bind(c) POD, matches nurbs_gpu::BezSpan.
  type, bind(c) :: BezSpan
     real(real64) :: cx(4) = 0.0_real64
     real(real64) :: cy(4) = 0.0_real64
     real(real64) :: cw(4) = 1.0_real64
     integer(int32) :: degree = 1
     integer(int32) :: flags  = 0   ! bit0=rational, bit1=y-monotone, bit2=upward
     integer(int64) :: owner  = 0_int64
     integer(int64) :: band   = 0_int64
  end type BezSpan

  !> Curved horizontal slab y1 <= y <= y2 bounded by y-monotone left and right BezSpan curves.
  type, bind(c) :: CurvedTrap
     real(real64) :: y1 = 0.0_real64, y2 = 0.0_real64
     type(BezSpan) :: left, right
     integer(int64) :: winding = 0_int64
  end type CurvedTrap

  interface
     integer(c_int) function nurbs_gpu_available() bind(c, name='nurbs_gpu_available')
       import :: c_int
     end function nurbs_gpu_available

     integer(c_int) function nurbs_gpu_split_y_monotone(in_spans, n, out_spans, max_out) &
          bind(c, name='nurbs_gpu_split_y_monotone')
       import :: c_int, BezSpan
       type(BezSpan), intent(in)  :: in_spans(*)
       integer(c_int), value      :: n, max_out
       type(BezSpan), intent(inout) :: out_spans(*)
     end function nurbs_gpu_split_y_monotone

     integer(c_int) function nurbs_gpu_find_overlaps(spans, n, eps, pair_a, pair_b, max_pairs) &
          bind(c, name='nurbs_gpu_find_overlaps')
       import :: c_int, c_double, BezSpan
       type(BezSpan), intent(in)   :: spans(*)
       integer(c_int), value       :: n, max_pairs
       real(c_double), value       :: eps
       integer(c_int), intent(out) :: pair_a(*), pair_b(*)
     end function nurbs_gpu_find_overlaps
  end interface

contains

  pure function bez_line_dev(x0, y0, x1, y1, owner) result(b)
    !$omp declare target
    real(real64), intent(in) :: x0, y0, x1, y1
    integer(int64), intent(in) :: owner
    type(BezSpan) :: b
    b%degree = 1; b%flags = 0; b%band = 0_int64; b%owner = owner
    b%cx(1) = x0; b%cx(2) = x1; b%cx(3) = 0.0_real64; b%cx(4) = 0.0_real64
    b%cy(1) = y0; b%cy(2) = y1; b%cy(3) = 0.0_real64; b%cy(4) = 0.0_real64
    b%cw(1) = 1.0_real64; b%cw(2) = 1.0_real64; b%cw(3) = 1.0_real64; b%cw(4) = 1.0_real64
  end function bez_line_dev

  pure function bez_line(x0, y0, x1, y1, owner) result(b)
    real(real64), intent(in) :: x0, y0, x1, y1
    integer(int64), intent(in), optional :: owner
    type(BezSpan) :: b
    integer(int64) :: ow
    ow = 0_int64
    if (present(owner)) ow = owner
    b = bez_line_dev(x0, y0, x1, y1, ow)
  end function bez_line

  pure function bez_reverse(b) result(r)
    !$omp declare target
    type(BezSpan), intent(in) :: b
    type(BezSpan) :: r
    integer(int32) :: i, p
    r = b; p = b%degree
    do i = 1, p + 1
       r%cx(i) = b%cx(p + 2 - i)
       r%cy(i) = b%cy(p + 2 - i)
       r%cw(i) = b%cw(p + 2 - i)
    end do
  end function bez_reverse

  pure elemental subroutine bez_eval(b, t, x, y)
    !$omp declare target
    type(BezSpan), intent(in)  :: b
    real(real64),  intent(in)  :: t
    real(real64),  intent(out) :: x, y
    real(real64) :: bx(4), by(4), bw(4), u
    integer(int32) :: p, r, j
    p = b%degree
    if (p <= 0) then
       x = b%cx(1); y = b%cy(1); return
    end if
    do j = 1, p + 1
       bx(j) = b%cx(j) * b%cw(j)
       by(j) = b%cy(j) * b%cw(j)
       bw(j) = b%cw(j)
    end do
    u = 1.0_real64 - t
    do r = 1, p
       do j = 1, p - r + 1
          bx(j) = u * bx(j) + t * bx(j + 1)
          by(j) = u * by(j) + t * by(j + 1)
          bw(j) = u * bw(j) + t * bw(j + 1)
       end do
    end do
    if (abs(bw(1)) > 1.0e-300_real64) then
       x = bx(1) / bw(1)
       y = by(1) / bw(1)
    else
       x = b%cx(1); y = b%cy(1)
    end if
  end subroutine bez_eval

  !> Device-safe first derivative C(t), C'(t) (no optional arguments for OpenMP target ABI).
  pure subroutine bez_eval_d1(b, t, x, y, dx, dy)
    !$omp declare target
    type(BezSpan), intent(in)  :: b
    real(real64),  intent(in)  :: t
    real(real64),  intent(out) :: x, y, dx, dy
    real(real64) :: hx(4), hy(4), hw(4), u
    real(real64) :: xv, yv, wv, hdx, hdy, hdw, invw, invw2
    integer(int32) :: p, j
    p = b%degree; u = 1.0_real64 - t
    do j = 1, p + 1
       hx(j) = b%cx(j) * b%cw(j); hy(j) = b%cy(j) * b%cw(j); hw(j) = b%cw(j)
    end do
    if (p == 1) then
       xv = u*hx(1) + t*hx(2); yv = u*hy(1) + t*hy(2); wv = u*hw(1) + t*hw(2)
       hdx = hx(2) - hx(1); hdy = hy(2) - hy(1); hdw = hw(2) - hw(1)
    else if (p == 2) then
       xv  = u*u*hx(1) + 2.0_real64*u*t*hx(2) + t*t*hx(3)
       yv  = u*u*hy(1) + 2.0_real64*u*t*hy(2) + t*t*hy(3)
       wv  = u*u*hw(1) + 2.0_real64*u*t*hw(2) + t*t*hw(3)
       hdx = 2.0_real64*(u*(hx(2)-hx(1)) + t*(hx(3)-hx(2)))
       hdy = 2.0_real64*(u*(hy(2)-hy(1)) + t*(hy(3)-hy(2)))
       hdw = 2.0_real64*(u*(hw(2)-hw(1)) + t*(hw(3)-hw(2)))
    else
       xv  = u*u*u*hx(1) + 3.0_real64*u*u*t*hx(2) + 3.0_real64*u*t*t*hx(3) + t*t*t*hx(4)
       yv  = u*u*u*hy(1) + 3.0_real64*u*u*t*hy(2) + 3.0_real64*u*t*t*hy(3) + t*t*t*hy(4)
       wv  = u*u*u*hw(1) + 3.0_real64*u*u*t*hw(2) + 3.0_real64*u*t*t*hw(3) + t*t*t*hw(4)
       hdx = 3.0_real64*(u*u*(hx(2)-hx(1)) + 2.0_real64*u*t*(hx(3)-hx(2)) + t*t*(hx(4)-hx(3)))
       hdy = 3.0_real64*(u*u*(hy(2)-hy(1)) + 2.0_real64*u*t*(hy(3)-hy(2)) + t*t*(hy(4)-hy(3)))
       hdw = 3.0_real64*(u*u*(hw(2)-hw(1)) + 2.0_real64*u*t*(hw(3)-hw(2)) + t*t*(hw(4)-hw(3)))
    end if
    invw = 1.0_real64 / wv; invw2 = invw * invw
    x = xv * invw; y = yv * invw
    dx = (hdx * wv - xv * hdw) * invw2
    dy = (hdy * wv - yv * hdw) * invw2
  end subroutine bez_eval_d1

  !> Exact analytical C(t), C'(t), C''(t) for rational Bezier of degree <= 3.
  pure subroutine bez_eval_deriv(b, t, x, y, dx, dy, ddx, ddy)
    type(BezSpan), intent(in)  :: b
    real(real64),  intent(in)  :: t
    real(real64),  intent(out) :: x, y, dx, dy
    real(real64),  intent(out), optional :: ddx, ddy
    real(real64) :: hx(4), hy(4), hw(4), u
    real(real64) :: xv, yv, wv, hdx, hdy, hdw, hddx, hddy, hddw, invw, invw2
    integer(int32) :: p, j
    p = b%degree; u = 1.0_real64 - t
    do j = 1, p + 1
       hx(j) = b%cx(j) * b%cw(j); hy(j) = b%cy(j) * b%cw(j); hw(j) = b%cw(j)
    end do
    if (p == 1) then
       xv = u*hx(1) + t*hx(2); yv = u*hy(1) + t*hy(2); wv = u*hw(1) + t*hw(2)
       hdx = hx(2) - hx(1); hdy = hy(2) - hy(1); hdw = hw(2) - hw(1)
       hddx = 0.0_real64; hddy = 0.0_real64; hddw = 0.0_real64
    else if (p == 2) then
       xv   = u*u*hx(1) + 2.0_real64*u*t*hx(2) + t*t*hx(3)
       yv   = u*u*hy(1) + 2.0_real64*u*t*hy(2) + t*t*hy(3)
       wv   = u*u*hw(1) + 2.0_real64*u*t*hw(2) + t*t*hw(3)
       hdx  = 2.0_real64*(u*(hx(2)-hx(1)) + t*(hx(3)-hx(2)))
       hdy  = 2.0_real64*(u*(hy(2)-hy(1)) + t*(hy(3)-hy(2)))
       hdw  = 2.0_real64*(u*(hw(2)-hw(1)) + t*(hw(3)-hw(2)))
       hddx = 2.0_real64*(hx(3) - 2.0_real64*hx(2) + hx(1))
       hddy = 2.0_real64*(hy(3) - 2.0_real64*hy(2) + hy(1))
       hddw = 2.0_real64*(hw(3) - 2.0_real64*hw(2) + hw(1))
    else
       xv   = u*u*u*hx(1) + 3.0_real64*u*u*t*hx(2) + 3.0_real64*u*t*t*hx(3) + t*t*t*hx(4)
       yv   = u*u*u*hy(1) + 3.0_real64*u*u*t*hy(2) + 3.0_real64*u*t*t*hy(3) + t*t*t*hy(4)
       wv   = u*u*u*hw(1) + 3.0_real64*u*u*t*hw(2) + 3.0_real64*u*t*t*hw(3) + t*t*t*hw(4)
       hdx  = 3.0_real64*(u*u*(hx(2)-hx(1)) + 2.0_real64*u*t*(hx(3)-hx(2)) + t*t*(hx(4)-hx(3)))
       hdy  = 3.0_real64*(u*u*(hy(2)-hy(1)) + 2.0_real64*u*t*(hy(3)-hy(2)) + t*t*(hy(4)-hy(3)))
       hdw  = 3.0_real64*(u*u*(hw(2)-hw(1)) + 2.0_real64*u*t*(hw(3)-hw(2)) + t*t*(hw(4)-hw(3)))
       hddx = 6.0_real64*(u*(hx(3)-2.0_real64*hx(2)+hx(1)) + t*(hx(4)-2.0_real64*hx(3)+hx(2)))
       hddy = 6.0_real64*(u*(hy(3)-2.0_real64*hy(2)+hy(1)) + t*(hy(4)-2.0_real64*hy(3)+hy(2)))
       hddw = 6.0_real64*(u*(hw(3)-2.0_real64*hw(2)+hw(1)) + t*(hw(4)-2.0_real64*hw(3)+hw(2)))
    end if
    invw = 1.0_real64 / wv; invw2 = invw * invw
    x = xv * invw; y = yv * invw
    dx = (hdx * wv - xv * hdw) * invw2
    dy = (hdy * wv - yv * hdw) * invw2
    if (present(ddx)) ddx = (hddx - 2.0_real64*dx*hdw - x*hddw) * invw
    if (present(ddy)) ddy = (hddy - 2.0_real64*dy*hdw - y*hddw) * invw
  end subroutine bez_eval_deriv

  !> Exact signed curvature kappa(t) and radius of curvature rho(t) = 1/|kappa|.
  pure subroutine bez_curvature(b, t, kappa, rho)
    type(BezSpan), intent(in)  :: b
    real(real64),  intent(in)  :: t
    real(real64),  intent(out) :: kappa, rho
    real(real64) :: x, y, dx, dy, ddx, ddy, sp2, sp3
    call bez_eval_deriv(b, t, x, y, dx, dy, ddx, ddy)
    sp2 = dx*dx + dy*dy
    if (sp2 <= 1.0e-30_real64) then
       kappa = 0.0_real64; rho = huge(1.0_real64); return
    end if
    sp3 = sp2 * sqrt(sp2)
    kappa = (dx*ddy - dy*ddx) / sp3
    if (abs(kappa) > 1.0e-18_real64) then
       rho = 1.0_real64 / abs(kappa)
    else
       rho = huge(1.0_real64)
    end if
  end subroutine bez_curvature

  !> Exact homogeneous de Casteljau split at t in (0, 1).
  pure subroutine bez_split(b, t, L, R)
    !$omp declare target
    type(BezSpan), intent(in)  :: b
    real(real64),  intent(in)  :: t
    type(BezSpan), intent(out) :: L, R
    real(real64) :: hx(0:3,0:3), hy(0:3,0:3), hw(0:3,0:3), u, w
    integer(int32) :: p, rr, j, i
    p = b%degree
    hx = 0.0_real64; hy = 0.0_real64; hw = 0.0_real64
    do i = 0, p
       w = b%cw(i+1)
       hx(0,i) = b%cx(i+1)*w; hy(0,i) = b%cy(i+1)*w; hw(0,i) = w
    end do
    u = 1.0_real64 - t
    do rr = 1, p
       do j = 0, p - rr
          hx(rr,j) = u*hx(rr-1,j) + t*hx(rr-1,j+1)
          hy(rr,j) = u*hy(rr-1,j) + t*hy(rr-1,j+1)
          hw(rr,j) = u*hw(rr-1,j) + t*hw(rr-1,j+1)
       end do
    end do
    L = b; R = b
    do i = 0, p
       L%cw(i+1) = hw(i,0);   L%cx(i+1) = hx(i,0)/hw(i,0);   L%cy(i+1) = hy(i,0)/hw(i,0)
       R%cw(i+1) = hw(p-i,i); R%cx(i+1) = hx(p-i,i)/hw(p-i,i); R%cy(i+1) = hy(p-i,i)/hw(p-i,i)
    end do
  end subroutine bez_split

  !> Exact sub-span extraction on [t0, t1] subset [0, 1].
  pure subroutine bez_subspan(b, t0, t1, sub)
    !$omp declare target
    type(BezSpan), intent(in)  :: b
    real(real64),  intent(in)  :: t0, t1
    type(BezSpan), intent(out) :: sub
    type(BezSpan) :: tmp, dummy
    real(real64) :: loc
    if (t0 <= 1.0e-14_real64 .and. t1 >= 1.0_real64 - 1.0e-14_real64) then
       sub = b; return
    end if
    if (t0 > 1.0e-14_real64) then
       call bez_split(b, t0, dummy, tmp)
       loc = (t1 - t0) / max(1.0_real64 - t0, 1.0e-30_real64)
    else
       tmp = b
       loc = t1
    end if
    if (loc < 1.0_real64 - 1.0e-14_real64) then
       call bez_split(tmp, loc, sub, dummy)
    else
       sub = tmp
    end if
  end subroutine bez_subspan

  pure subroutine bez_aabb(b, x0, y0, x1, y1)
    !$omp declare target
    type(BezSpan), intent(in)  :: b
    real(real64),  intent(out) :: x0, y0, x1, y1
    integer(int32) :: i
    x0 = b%cx(1); x1 = b%cx(1); y0 = b%cy(1); y1 = b%cy(1)
    do i = 2, b%degree + 1
       x0 = min(x0, b%cx(i)); x1 = max(x1, b%cx(i))
       y0 = min(y0, b%cy(i)); y1 = max(y1, b%cy(i))
    end do
  end subroutine bez_aabb

  !> Exact analytical y-extrema roots in (0, 1) for degree <= 3 rational/non-rational Bezier.
  pure subroutine bez_y_extrema(b, nroots, roots)
    !$omp declare target
    type(BezSpan), intent(in)  :: b
    integer(int32), intent(out) :: nroots
    real(real64),  intent(out) :: roots(4)
    real(real64) :: d01, d02, d12, a, bv, c, disc, s, t1, t2
    real(real64) :: lo, hi, mid, flo, fm, prev, cur, r, x, y, dx
    integer(int32) :: p, i, it, k
    logical :: dup
    nroots = 0; roots = 0.0_real64
    p = b%degree
    if (p <= 1) return
    if (p == 2) then
       ! Exact closed-form rational quadratic: 1/2 (Y'W - YW') = (1-t)^2 d01 + t(1-t) d02 + t^2 d12 = 0
       d01 = b%cw(1) * b%cw(2) * (b%cy(2) - b%cy(1))
       d02 = b%cw(1) * b%cw(3) * (b%cy(3) - b%cy(1))
       d12 = b%cw(2) * b%cw(3) * (b%cy(3) - b%cy(2))
       a  = d01 - d02 + d12
       bv = d02 - 2.0_real64 * d01
       c  = d01
       if (abs(a) <= 1.0e-18_real64 * (abs(bv) + abs(c) + 1.0_real64)) then
          if (abs(bv) > 1.0e-18_real64) then
             t1 = -c / bv
             if (t1 > 1.0e-12_real64 .and. t1 < 1.0_real64 - 1.0e-12_real64) then
                nroots = 1; roots(1) = t1
             end if
          end if
       else
          disc = bv*bv - 4.0_real64*a*c
          if (disc >= 0.0_real64) then
             s = sqrt(disc)
             call quadratic_roots(a, bv, c, s, t1, t2)
             if (t1 > 1.0e-12_real64 .and. t1 < 1.0_real64 - 1.0e-12_real64) then
                nroots = nroots + 1; roots(nroots) = t1
             end if
             if (t2 > 1.0e-12_real64 .and. t2 < 1.0_real64 - 1.0e-12_real64 .and. abs(t2 - t1) > 1.0e-11_real64) then
                nroots = nroots + 1; roots(nroots) = t2
             end if
          end if
       end if
       if (nroots == 2 .and. roots(2) < roots(1)) then
          r = roots(1); roots(1) = roots(2); roots(2) = r
       end if
       return
    end if
    ! Non-rational degree 3: exact closed-form quadratic for dy/dt = 3[(1-t)^2 d0 + 2t(1-t) d1 + t^2 d2]
    if (abs(b%cw(1) - b%cw(2)) <= 1.0e-15_real64 * max(1.0_real64, abs(b%cw(1))) .and. &
        abs(b%cw(1) - b%cw(3)) <= 1.0e-15_real64 * max(1.0_real64, abs(b%cw(1))) .and. &
        abs(b%cw(1) - b%cw(4)) <= 1.0e-15_real64 * max(1.0_real64, abs(b%cw(1)))) then
       d01 = b%cy(2) - b%cy(1)
       d02 = b%cy(3) - b%cy(2)
       d12 = b%cy(4) - b%cy(3)
       a  = d01 - 2.0_real64 * d02 + d12
       bv = 2.0_real64 * (d02 - d01)
       c  = d01
       if (abs(a) <= 1.0e-18_real64 * (abs(bv) + abs(c) + 1.0_real64)) then
          if (abs(bv) > 1.0e-18_real64 * (abs(c) + 1.0_real64)) then
             t1 = -c / bv
             if (t1 > 1.0e-12_real64 .and. t1 < 1.0_real64 - 1.0e-12_real64) then
                nroots = 1; roots(1) = t1
             end if
          end if
       else
          disc = bv*bv - 4.0_real64*a*c
          if (disc >= 0.0_real64) then
             s = sqrt(disc)
             call quadratic_roots(a, bv, c, s, t1, t2)
             if (t1 > 1.0e-12_real64 .and. t1 < 1.0_real64 - 1.0e-12_real64) then
                nroots = nroots + 1; roots(nroots) = t1
             end if
             if (t2 > 1.0e-12_real64 .and. t2 < 1.0_real64 - 1.0e-12_real64 .and. abs(t2 - t1) > 1.0e-11_real64) then
                nroots = nroots + 1; roots(nroots) = t2
             end if
          end if
       end if
       if (nroots == 2 .and. roots(2) < roots(1)) then
          r = roots(1); roots(1) = roots(2); roots(2) = r
       end if
       return
    end if
    ! Rational degree 3: analytical dy/dt 64-sample isolation + strict-bracket bisection
    call bez_eval_d1(b, 0.0_real64, x, y, dx, prev)
    do i = 1, 64
       call bez_eval_d1(b, real(i, real64) / 64.0_real64, x, y, dx, cur)
       if (cur == 0.0_real64 .and. i < 64) then
          r = real(i, real64) / 64.0_real64
          dup = .false.
          do k = 1, nroots
             if (abs(roots(k) - r) < 1.0e-9_real64) dup = .true.
          end do
          if (.not. dup .and. nroots < 4) then
             nroots = nroots + 1; roots(nroots) = r
          end if
       else if (prev * cur < 0.0_real64) then
          lo = real(i - 1, real64) / 64.0_real64; hi = real(i, real64) / 64.0_real64
          flo = prev
          do it = 1, 56
             mid = 0.5_real64 * (lo + hi)
             call bez_eval_d1(b, mid, x, y, dx, fm)
             if (flo * fm <= 0.0_real64) then
                hi = mid
             else
                lo = mid; flo = fm
             end if
          end do
          r = 0.5_real64 * (lo + hi)
          if (r > 1.0e-11_real64 .and. r < 1.0_real64 - 1.0e-11_real64) then
             dup = .false.
             do k = 1, nroots
                if (abs(roots(k) - r) < 1.0e-9_real64) dup = .true.
             end do
             if (.not. dup .and. nroots < 4) then
                nroots = nroots + 1; roots(nroots) = r
             end if
          end if
       end if
       prev = cur
    end do
  end subroutine bez_y_extrema

  !> Split into y-monotone spans. nout <= 5.
  pure subroutine bez_make_y_monotone(b, nout, out)
    !$omp declare target
    type(BezSpan), intent(in)  :: b
    integer(int32), intent(out) :: nout
    type(BezSpan), intent(out) :: out(8)
    real(real64) :: roots(4), last, local_t, tmp
    integer(int32) :: nroots, i, j
    type(BezSpan) :: rem, L, R
    call bez_y_extrema(b, nroots, roots)
    do i = 1, nroots
       do j = i + 1, nroots
          if (roots(j) < roots(i)) then
             tmp = roots(i); roots(i) = roots(j); roots(j) = tmp
          end if
       end do
    end do
    nout = 0; rem = b; last = 0.0_real64
    do i = 1, nroots
       if (roots(i) - last <= 1.0e-11_real64) cycle
       local_t = (roots(i) - last) / (1.0_real64 - last)
       if (local_t <= 1.0e-11_real64 .or. local_t >= 1.0_real64 - 1.0e-11_real64) cycle
       call bez_split(rem, local_t, L, R)
       L%flags = ior(L%flags, 2_int32)
       nout = nout + 1; out(nout) = L
       rem = R; last = roots(i)
    end do
    rem%flags = ior(rem%flags, 2_int32)
    nout = nout + 1; out(nout) = rem
  end subroutine bez_make_y_monotone

  !> Exact inverse x(y) on a y-monotone BezSpan b. Returns t in [0,1], x, and ok=.true. if y in range.
  pure subroutine bez_x_at_y(b, y, t, x, ok)
    !$omp declare target
    type(BezSpan), intent(in)  :: b
    real(real64),  intent(in)  :: y
    real(real64),  intent(out) :: t, x
    logical,       intent(out) :: ok
    real(real64) :: ya, yb, yscl, c0, c1, c2, A, Bv, C, disc, s, r1, r2, d1, d2
    real(real64) :: lo, hi, mid, ym, xm, dx, dy, ylo
    integer(int32) :: p, it
    p = b%degree
    ya = b%cy(1); yb = b%cy(p + 1)
    yscl = max(1.0_real64, abs(ya), abs(yb))
    if (y < min(ya, yb) - 1.0e-12_real64 * yscl .or. y > max(ya, yb) + 1.0e-12_real64 * yscl) then
       t = 0.0_real64; x = 0.0_real64; ok = .false.; return
    end if
    ok = .true.
    if (abs(yb - ya) <= 1.0e-15_real64 * yscl) then
       t = 0.5_real64; call bez_eval(b, t, x, ym); return
    end if
    if (p == 1) then
       ! Rational/linear: (1-t)*w0*(y0-y) + t*w1*(y1-y) = 0
       c0 = b%cw(1) * (ya - y); c1 = b%cw(2) * (yb - y)
       if (abs(c0 - c1) > 1.0e-300_real64) then
          t = max(0.0_real64, min(1.0_real64, c0 / (c0 - c1)))
       else
          t = 0.5_real64
       end if
       call bez_eval(b, t, x, ym); return
    else if (p == 2) then
       ! Exact closed-form rational quadratic: (1-t)^2 c0 + 2t(1-t) c1 + t^2 c2 = 0
       c0 = b%cw(1) * (b%cy(1) - y)
       c1 = b%cw(2) * (b%cy(2) - y)
       c2 = b%cw(3) * (b%cy(3) - y)
       A  = c0 - 2.0_real64 * c1 + c2
       Bv = 2.0_real64 * (c1 - c0)
       C  = c0
       if (abs(A) <= 1.0e-18_real64 * (abs(Bv) + abs(C) + yscl)) then
          if (abs(Bv) > 1.0e-18_real64 * yscl) then
             t = max(0.0_real64, min(1.0_real64, -C / Bv))
          else
             t = max(0.0_real64, min(1.0_real64, (y - ya) / (yb - ya)))
          end if
       else
          disc = max(0.0_real64, Bv*Bv - 4.0_real64*A*C)
          s = sqrt(disc)
          call quadratic_roots(A, Bv, C, s, r1, r2)
          d1 = max(0.0_real64, -r1, r1 - 1.0_real64)
          d2 = max(0.0_real64, -r2, r2 - 1.0_real64)
          if (d1 <= d2) then
             t = max(0.0_real64, min(1.0_real64, r1))
          else
             t = max(0.0_real64, min(1.0_real64, r2))
          end if
       end if
       call bez_eval(b, t, x, ym); return
    end if
    ! Degree 3: bracketed Newton-Raphson with bisection safeguard
    lo = 0.0_real64; hi = 1.0_real64; ylo = ya - y
    t = max(0.0_real64, min(1.0_real64, (y - ya) / (yb - ya)))
    do it = 1, 48
       call bez_eval_d1(b, t, xm, ym, dx, dy)
       if (abs(ym - y) <= 1.0e-13_real64 * (abs(y) + 1.0_real64)) exit
       if (ylo * (ym - y) <= 0.0_real64) then
          hi = t
       else
          lo = t; ylo = ym - y
       end if
       if (abs(dy) > 1.0e-15_real64) then
          mid = t - (ym - y) / dy
          if (mid > lo .and. mid < hi) then
             t = mid
          else
             t = 0.5_real64 * (lo + hi)
          end if
       else
          t = 0.5_real64 * (lo + hi)
       end if
    end do
    call bez_eval(b, t, x, ym)
  end subroutine bez_x_at_y

  !> 16-point Gauss-Legendre node & weight on [0, 1] (pure + declare target without static array symbol).
  pure subroutine gl16_node(i, gx, gw)
    !$omp declare target
    integer(int32), intent(in)  :: i
    real(real64),   intent(out) :: gx, gw
    integer(int32) :: k
    k = merge(i, 17_int32 - i, i <= 8_int32)
    select case (k)
    case (1); gx = 0.005299532504175034_real64; gw = 0.013576229705877047_real64
    case (2); gx = 0.027712488463383712_real64; gw = 0.031126761969323946_real64
    case (3); gx = 0.067184398806084126_real64; gw = 0.047579255841246392_real64
    case (4); gx = 0.122297795822498480_real64; gw = 0.062314485627766936_real64
    case (5); gx = 0.191061877798678122_real64; gw = 0.074797994408288370_real64
    case (6); gx = 0.270991611171386308_real64; gw = 0.084578259697501269_real64
    case (7); gx = 0.359198224610370543_real64; gw = 0.091301707522461791_real64
    case default; gx = 0.452493745081181279_real64; gw = 0.094725305227534250_real64
    end select
    if (i > 8_int32) gx = 1.0_real64 - gx
  end subroutine gl16_node

  !> 16-point Gauss-Legendre Green's theorem 2*area contribution (machine precision ~1e-14).
  pure real(real64) function bez_area2_gl(b) result(a2)
    !$omp declare target
    type(BezSpan), intent(in) :: b
    real(real64) :: x, y, dx, dy, gx, gw
    integer(int32) :: i
    if (b%degree == 1 .and. abs(b%cw(1) - b%cw(2)) < 1.0e-15_real64) then
       a2 = b%cx(1)*b%cy(2) - b%cx(2)*b%cy(1)
       return
    end if
    a2 = 0.0_real64
    do i = 1, 16
       call gl16_node(i, gx, gw)
       call bez_eval_d1(b, gx, x, y, dx, dy)
       a2 = a2 + gw * (x*dy - y*dx)
    end do
  end function bez_area2_gl

  !> 16-point Gauss-Legendre arc length.
  pure real(real64) function bez_perim_gl(b) result(per)
    !$omp declare target
    type(BezSpan), intent(in) :: b
    real(real64) :: x, y, dx, dy, gx, gw
    integer(int32) :: i
    if (b%degree == 1) then
       per = hypot(b%cx(2) - b%cx(1), b%cy(2) - b%cy(1))
       return
    end if
    per = 0.0_real64
    do i = 1, 16
       call gl16_node(i, gx, gw)
       call bez_eval_d1(b, gx, x, y, dx, dy)
       per = per + gw * hypot(dx, dy)
    end do
  end function bez_perim_gl

  !> Exact area of one CurvedTrap (left & right oriented upward y1 -> y2).
  !> Origin-shifted to (xL1, y1) to prevent catastrophic cancellation at large coordinates.
  pure real(real64) function curved_trap_area(ct) result(area)
    !$omp declare target
    type(CurvedTrap), intent(in) :: ct
    type(BezSpan) :: sl, sr
    real(real64) :: xL1, yL1, xL2, yL2, xR1, yR1, xR2, yR2, a2, y2s
    integer(int32) :: j
    call bez_eval(ct%left, 0.0_real64, xL1, yL1)
    sl = ct%left; sr = ct%right
    do j = 1, sl%degree + 1
       sl%cx(j) = sl%cx(j) - xL1; sl%cy(j) = sl%cy(j) - ct%y1
    end do
    do j = 1, sr%degree + 1
       sr%cx(j) = sr%cx(j) - xL1; sr%cy(j) = sr%cy(j) - ct%y1
    end do
    call bez_eval(sl, 1.0_real64, xL2, yL2)
    call bez_eval(sr, 0.0_real64, xR1, yR1)
    call bez_eval(sr, 1.0_real64, xR2, yR2)
    y2s = ct%y2 - ct%y1
    ! Shifted CCW loop: bottom at y=0 gives 0, right up, top at y=y2s, left down (-bez_area2_gl)
    a2 = bez_area2_gl(sr) + (xR2 - xL2) * y2s - bez_area2_gl(sl)
    area = 0.5_real64 * a2
  end function curved_trap_area

  !> Legacy sampled Green's theorem 2*area (kept for backward compatibility).
  pure real(real64) function bez_area2_green(b, ns) result(a2)
    type(BezSpan), intent(in) :: b
    integer(int32), intent(in) :: ns
    real(real64) :: x0, y0, x1, y1, t0, t1
    integer(int32) :: i
    a2 = 0.0_real64
    do i = 0, ns - 1
       t0 = real(i, real64) / real(ns, real64)
       t1 = real(i + 1, real64) / real(ns, real64)
       call bez_eval(b, t0, x0, y0)
       call bez_eval(b, t1, x1, y1)
       a2 = a2 + (x0*y1 - x1*y0)
    end do
  end function bez_area2_green

  pure real(real64) function bez_perimeter(b, ns) result(p)
    type(BezSpan), intent(in) :: b
    integer(int32), intent(in) :: ns
    real(real64) :: x0, y0, x1, y1, t0, t1
    integer(int32) :: i
    p = 0.0_real64
    do i = 0, ns - 1
       t0 = real(i, real64) / real(ns, real64)
       t1 = real(i + 1, real64) / real(ns, real64)
       call bez_eval(b, t0, x0, y0)
       call bez_eval(b, t1, x1, y1)
       p = p + hypot(x1 - x0, y1 - y0)
    end do
  end function bez_perimeter

  !> Exact convex-hull separating-axis test between two positive-weight rational Bezier spans.
  pure logical function bez_sep_axis_disjoint(sa, sb, nx_in, ny_in, scl, pad) result(disj)
    !$omp declare target
    type(BezSpan), intent(in) :: sa, sb
    real(real64),  intent(in) :: nx_in, ny_in, scl, pad
    real(real64) :: nl, invl, nx, ny, amin, amax, bmin, bmax, v
    integer(int32) :: j
    disj = .false.
    nl = hypot(nx_in, ny_in)
    if (nl <= 1.0e-15_real64 * scl) return
    invl = 1.0_real64 / nl
    nx = nx_in * invl; ny = ny_in * invl
    amin = sa%cx(1)*nx + sa%cy(1)*ny; amax = amin
    do j = 2, sa%degree + 1
       v = sa%cx(j)*nx + sa%cy(j)*ny
       if (v < amin) amin = v
       if (v > amax) amax = v
    end do
    bmin = sb%cx(1)*nx + sb%cy(1)*ny; bmax = bmin
    do j = 2, sb%degree + 1
       v = sb%cx(j)*nx + sb%cy(j)*ny
       if (v < bmin) bmin = v
       if (v > bmax) bmax = v
    end do
    disj = (amax + pad < bmin) .or. (bmax + pad < amin)
  end function bez_sep_axis_disjoint

  !> Iterative stack-based exact curve-curve intersection for degree <= 3 rational Beziers
  !> with convex-hull shared-endpoint & separating-axis pruning + 2D Newton-Raphson polish.
  !> Pure & declare target: identical code runs on CPU and OpenMP GPU!
  pure subroutine bez_intersect(a, b, nint, ta, tb, ix, iy)
    !$omp declare target
    type(BezSpan), intent(in)  :: a, b
    integer(int32), intent(out) :: nint
    real(real64),  intent(out) :: ta(16), tb(16), ix(16), iy(16)
    real(real64) :: ax0, ay0, ax1, ay1, bx0, by0, bx1, by1, det, s, u, scl, den, pad, leaf_tol
    real(real64) :: st_a0(64), st_a1(64), st_b0(64), st_b1(64)
    integer(int32) :: st_dep(64), top, dep, it, k, j, ia, ib, ea, eb, a_adj, b_adj, cc
    real(real64) :: ca0, ca1, cb0, cb1, x0a, y0a, x1a, y1a, x0b, y0b, x1b, y1b, da, db
    real(real64) :: u0, v0, xa, ya, dxa, dya, xb, yb, dxb, dyb, fx, fy, du, dv, am, bm
    real(real64) :: px, py, dep_ep, adx, ady, bdx, bdy, cxn(6), cyn(6), nl, nx, ny, amin, amax, bmin, bmax, v, gap
    type(BezSpan) :: sa, sb
    logical :: pos_w, diverged, dup

    nint = 0; ta = 0.0_real64; tb = 0.0_real64; ix = 0.0_real64; iy = 0.0_real64
    call bez_aabb(a, ax0, ay0, ax1, ay1)
    call bez_aabb(b, bx0, by0, bx1, by1)
    scl = max(1.0_real64, abs(ax0), abs(ax1), abs(ay0), abs(ay1), abs(bx0), abs(bx1), abs(by0), abs(by1))
    ! Fast path: line-line exact intersection (converting linear parameter to rational Bezier parameter)
    if (a%degree == 1 .and. b%degree == 1) then
       ax0 = a%cx(2) - a%cx(1); ay0 = a%cy(2) - a%cy(1)
       bx0 = b%cx(2) - b%cx(1); by0 = b%cy(2) - b%cy(1)
       det = ax0*by0 - ay0*bx0
       if (abs(det) > 1.0e-18_real64 * scl * scl) then
          s = ((b%cx(1) - a%cx(1))*by0 - (b%cy(1) - a%cy(1))*bx0) / det
          u = ((b%cx(1) - a%cx(1))*ay0 - (b%cy(1) - a%cy(1))*ax0) / det
          if (s >= -1.0e-10_real64 .and. s <= 1.0_real64 + 1.0e-10_real64 .and. &
              u >= -1.0e-10_real64 .and. u <= 1.0_real64 + 1.0e-10_real64) then
             s = max(0.0_real64, min(1.0_real64, s))
             u = max(0.0_real64, min(1.0_real64, u))
             nint = 1
             den = (1.0_real64 - s) * a%cw(2) + s * a%cw(1)
             ta(1) = merge((s * a%cw(1)) / den, s, abs(den) > 1.0e-300_real64)
             den = (1.0_real64 - u) * b%cw(2) + u * b%cw(1)
             tb(1) = merge((u * b%cw(1)) / den, u, abs(den) > 1.0e-300_real64)
             call bez_eval(a, ta(1), ix(1), iy(1))
          end if
       end if
       return
    end if
    pad = 1.0e-11_real64 * scl
    if (ax1 + pad < bx0 .or. bx1 + pad < ax0) return
    if (ay1 + pad < by0 .or. by1 + pad < ay0) return

    ! Fast exact coincident-curve check for y-monotone spans (e.g., offset collar inner wall
    ! lying on the original spline): avoids 26-level subdivision along overlapping segments and
    ! emits ONLY the overlap boundary split parameters!
    if (iand(a%flags, 2_int32) /= 0_int32 .and. iand(b%flags, 2_int32) /= 0_int32) then
       block
         real(real64) :: ylo_c, yhi_c, yc, ta_c, xa_c, tb_c, xb_c, t0a, t1a, t0b, t1b, x0c, x1c
         real(real64) :: dxa_c, dya_c, dxb_c, dyb_c, xac, yac, xbc, ybc, la_c, lb_c
         logical :: oka, okb, all_eq
         integer(int32) :: kc
         ylo_c = max(min(a%cy(1), a%cy(a%degree+1)), min(b%cy(1), b%cy(b%degree+1)))
         yhi_c = min(max(a%cy(1), a%cy(a%degree+1)), max(b%cy(1), b%cy(b%degree+1)))
         if (yhi_c - ylo_c > 1.0e-9_real64 * scl) then
            all_eq = .true.
            t0a = 0.0_real64; t1a = 1.0_real64; t0b = 0.0_real64; t1b = 1.0_real64
            x0c = 0.0_real64; x1c = 0.0_real64
            do kc = 0, 4
               yc = ylo_c + (yhi_c - ylo_c) * (0.25_real64 * real(kc, real64))
               call bez_x_at_y(a, yc, ta_c, xa_c, oka)
               call bez_x_at_y(b, yc, tb_c, xb_c, okb)
               if (.not. oka .or. .not. okb .or. abs(xa_c - xb_c) > 1.0e-9_real64 * scl) then
                  all_eq = .false.; exit
               end if
               if (kc == 0) then
                  t0a = ta_c; t0b = tb_c; x0c = 0.5_real64 * (xa_c + xb_c)
               else if (kc == 2) then
                  call bez_eval_d1(a, ta_c, xac, yac, dxa_c, dya_c)
                  call bez_eval_d1(b, tb_c, xbc, ybc, dxb_c, dyb_c)
                  la_c = hypot(dxa_c, dya_c); lb_c = hypot(dxb_c, dyb_c)
                  if (la_c > 1.0e-15_real64 .and. lb_c > 1.0e-15_real64) then
                     if (abs(dxa_c*dyb_c - dya_c*dxb_c) > 1.0e-6_real64 * la_c * lb_c) then
                        all_eq = .false.; exit
                     end if
                  end if
               else if (kc == 4) then
                  t1a = ta_c; t1b = tb_c; x1c = 0.5_real64 * (xa_c + xb_c)
               end if
            end do
            if (all_eq) then
               nint = 2
               ta(1) = t0a; tb(1) = t0b; ix(1) = x0c; iy(1) = ylo_c
               ta(2) = t1a; tb(2) = t1b; ix(2) = x1c; iy(2) = yhi_c
               return
            end if
         end if
       end block
    end if

    pos_w = .true.
    do j = 1, a%degree + 1
       if (a%cw(j) <= 0.0_real64) pos_w = .false.
    end do
    do j = 1, b%degree + 1
       if (b%cw(j) <= 0.0_real64) pos_w = .false.
    end do

    if (pos_w) then
       if (bez_sep_axis_disjoint(a, b, -(a%cy(a%degree+1) - a%cy(1)), a%cx(a%degree+1) - a%cx(1), scl, pad)) return
       if (bez_sep_axis_disjoint(a, b, -(b%cy(b%degree+1) - b%cy(1)), b%cx(b%degree+1) - b%cx(1), scl, pad)) return

       ! Shared-endpoint convex-hull separation theorem (eliminates 26-level subdivision on smooth spline joints)
       do ia = 1, 2
          ea = merge(1_int32, a%degree + 1_int32, ia == 1)
          px = a%cx(ea); py = a%cy(ea)
          do ib = 1, 2
             eb = merge(1_int32, b%degree + 1_int32, ib == 1)
             dep_ep = hypot(px - b%cx(eb), py - b%cy(eb))
             if (dep_ep > 1.0e-11_real64 * scl) cycle
             a_adj = merge(2_int32, a%degree, ea == 1)
             b_adj = merge(2_int32, b%degree, eb == 1)
             adx = a%cx(a_adj) - px; ady = a%cy(a_adj) - py
             bdx = b%cx(b_adj) - px; bdy = b%cy(b_adj) - py
             cxn(1) = bdx - adx; cyn(1) = bdy - ady
             cxn(2) = bdx;       cyn(2) = bdy
             cxn(3) = -adx;      cyn(3) = -ady
             cxn(4) = -(a%cy(a%degree+1) - a%cy(1)); cyn(4) = a%cx(a%degree+1) - a%cx(1)
             cxn(5) = 1.0_real64; cyn(5) = 0.0_real64
             cxn(6) = 0.0_real64; cyn(6) = 1.0_real64
             do cc = 1, 6
                nl = hypot(cxn(cc), cyn(cc))
                if (nl <= 1.0e-15_real64 * scl) cycle
                nx = cxn(cc) / nl; ny = cyn(cc) / nl
                amin = 1.0e300_real64; amax = -1.0e300_real64
                do j = 1, a%degree + 1
                   if (j == ea) cycle
                   v = (a%cx(j) - px)*nx + (a%cy(j) - py)*ny
                   if (v < amin) amin = v
                   if (v > amax) amax = v
                end do
                bmin = 1.0e300_real64; bmax = -1.0e300_real64
                do j = 1, b%degree + 1
                   if (j == eb) cycle
                   v = (b%cx(j) - px)*nx + (b%cy(j) - py)*ny
                   if (v < bmin) bmin = v
                   if (v > bmax) bmax = v
                end do
                gap = 0.0_real64
                if (amax < 0.0_real64 .and. bmin > 0.0_real64) then
                   gap = min(-amax, bmin)
                else if (bmax < 0.0_real64 .and. amin > 0.0_real64) then
                   gap = min(-bmax, amin)
                end if
                if (gap > 0.0_real64 .and. dep_ep <= 1.0e-10_real64 * gap) then
                   nint = 1
                   ta(1) = merge(0.0_real64, 1.0_real64, ea == 1)
                   tb(1) = merge(0.0_real64, 1.0_real64, eb == 1)
                   ix(1) = 0.5_real64 * (px + b%cx(eb))
                   iy(1) = 0.5_real64 * (py + b%cy(eb))
                   return
                end if
             end do
          end do
       end do
    end if

    leaf_tol = 1.0e-6_real64 * max(1.0_real64, min(ax1 - ax0 + ay1 - ay0, bx1 - bx0 + by1 - by0))
    top = 1
    st_a0(1) = 0.0_real64; st_a1(1) = 1.0_real64
    st_b0(1) = 0.0_real64; st_b1(1) = 1.0_real64
    st_dep(1) = 0

    do while (top > 0 .and. nint < 16)
       ca0 = st_a0(top); ca1 = st_a1(top)
       cb0 = st_b0(top); cb1 = st_b1(top)
       dep = st_dep(top)
       top = top - 1
       call bez_subspan(a, ca0, ca1, sa)
       call bez_subspan(b, cb0, cb1, sb)
       call bez_aabb(sa, x0a, y0a, x1a, y1a)
       call bez_aabb(sb, x0b, y0b, x1b, y1b)
       if (x1a + pad < x0b .or. x1b + pad < x0a) cycle
       if (y1a + pad < y0b .or. y1b + pad < y0a) cycle
       if (pos_w .and. dep >= 1) then
          if (bez_sep_axis_disjoint(sa, sb, -(sa%cy(sa%degree+1) - sa%cy(1)), sa%cx(sa%degree+1) - sa%cx(1), scl, pad)) cycle
          if (bez_sep_axis_disjoint(sa, sb, -(sb%cy(sb%degree+1) - sb%cy(1)), sb%cx(sb%degree+1) - sb%cx(1), scl, pad)) cycle
       end if
       da = max(x1a - x0a, y1a - y0a)
       db = max(x1b - x0b, y1b - y0b)
       if (max(da, db) < leaf_tol .or. dep >= 26 .or. top >= 62) then
          u0 = 0.5_real64 * (ca0 + ca1); v0 = 0.5_real64 * (cb0 + cb1)
          diverged = .false.
          do it = 1, 14
             call bez_eval_d1(a, u0, xa, ya, dxa, dya)
             call bez_eval_d1(b, v0, xb, yb, dxb, dyb)
             fx = xa - xb; fy = ya - yb
             if (hypot(fx, fy) < 1.0e-12_real64 * scl) exit
             det = -dxa*dyb + dya*dxb
             if (abs(det) < 1.0e-22_real64 * scl * scl) exit
             du = (-dyb*fx + dxb*fy) / det
             dv = (-dya*fx + dxa*fy) / det
             u0 = u0 - du; v0 = v0 - dv
             if (u0 < -0.05_real64 .or. u0 > 1.05_real64 .or. v0 < -0.05_real64 .or. v0 > 1.05_real64) then
                diverged = .true.; exit
             end if
          end do
          if (diverged) cycle
          u0 = max(0.0_real64, min(1.0_real64, u0))
          v0 = max(0.0_real64, min(1.0_real64, v0))
          call bez_eval(a, u0, xa, ya); call bez_eval(b, v0, xb, yb)
          if (hypot(xa - xb, ya - yb) > 1.0e-7_real64 * scl) cycle
          dup = .false.
          do k = 1, nint
             if (abs(ta(k) - u0) < 1.0e-6_real64 .and. abs(tb(k) - v0) < 1.0e-6_real64) dup = .true.
             if (hypot(ix(k) - xa, iy(k) - ya) < 1.0e-6_real64 * scl) dup = .true.
          end do
          if (.not. dup .and. nint < 16) then
             nint = nint + 1
             ta(nint) = u0; tb(nint) = v0
             ix(nint) = 0.5_real64*(xa + xb); iy(nint) = 0.5_real64*(ya + yb)
          end if
       else if (da >= db) then
          am = 0.5_real64 * (ca0 + ca1)
          top = top + 1; st_a0(top) = am;  st_a1(top) = ca1; st_b0(top) = cb0; st_b1(top) = cb1; st_dep(top) = dep + 1
          top = top + 1; st_a0(top) = ca0; st_a1(top) = am;  st_b0(top) = cb0; st_b1(top) = cb1; st_dep(top) = dep + 1
       else
          bm = 0.5_real64 * (cb0 + cb1)
          top = top + 1; st_a0(top) = ca0; st_a1(top) = ca1; st_b0(top) = bm;  st_b1(top) = cb1; st_dep(top) = dep + 1
          top = top + 1; st_a0(top) = ca0; st_a1(top) = ca1; st_b0(top) = cb0; st_b1(top) = bm;  st_dep(top) = dep + 1
       end if
    end do
  end subroutine bez_intersect

  !> Exact Bohm knot insertion: decompose a clamped degree-p (p <= 3) rational NURBS curve
  !> into exact rational Bezier spans. Handles multi-span curves (e.g. mems1.json hub circle).
  subroutine nurbs_to_beziers(p, nctrl, knots, cx, cy, cw, owner, spans, nspans)
    integer(int32), intent(in) :: p, nctrl
    real(real64),   intent(in) :: knots(:), cx(:), cy(:), cw(:)
    integer(int64), intent(in) :: owner
    type(BezSpan), allocatable, intent(out) :: spans(:)
    integer(int32), intent(out) :: nspans
    real(real64), allocatable :: U(:), hx(:), hy(:), hw(:), nU(:), nhx(:), nhy(:), nhw(:)
    integer(int32) :: m, nc, i, j, k, mult, r, s, ins
    real(real64) :: uval, alpha, denom
    logical :: is_rat

    if (p < 1 .or. p > 3 .or. nctrl < p + 1) then
       allocate(spans(0)); nspans = 0; return
    end if
    m = nctrl + p + 1
    allocate(U(m), hx(nctrl), hy(nctrl), hw(nctrl))
    U(1:m) = knots(1:m)
    do i = 1, nctrl
       hx(i) = cx(i) * cw(i); hy(i) = cy(i) * cw(i); hw(i) = cw(i)
    end do
    nc = nctrl
    is_rat = any(abs(cw(1:nctrl) - 1.0_real64) > 1.0e-12_real64)

    ! Insert each interior knot until its multiplicity equals p
    i = p + 2
    do while (i <= nc)
       uval = U(i)
       mult = 1
       do while (i + mult <= nc .and. abs(U(i + mult) - uval) <= 1.0e-14_real64)
          mult = mult + 1
       end do
       k = i + mult - 1
       ins = max(0_int32, p - mult)
       do r = 1, ins
          allocate(nU(nc + p + 2), nhx(nc + 1), nhy(nc + 1), nhw(nc + 1))
          nU(1:k) = U(1:k); nU(k + 1) = uval; nU(k + 2:nc + p + 2) = U(k + 1:nc + p + 1)
          do j = 1, k - p
             nhx(j) = hx(j); nhy(j) = hy(j); nhw(j) = hw(j)
          end do
          do j = k - p + 1, k
             denom = U(j + p) - U(j)
             if (abs(denom) > 1.0e-18_real64) then
                alpha = (uval - U(j)) / denom
             else
                alpha = 0.0_real64
             end if
             nhx(j) = alpha * hx(j) + (1.0_real64 - alpha) * hx(j - 1)
             nhy(j) = alpha * hy(j) + (1.0_real64 - alpha) * hy(j - 1)
             nhw(j) = alpha * hw(j) + (1.0_real64 - alpha) * hw(j - 1)
          end do
          do j = k + 1, nc + 1
             nhx(j) = hx(j - 1); nhy(j) = hy(j - 1); nhw(j) = hw(j - 1)
          end do
          call move_alloc(nU, U); call move_alloc(nhx, hx); call move_alloc(nhy, hy); call move_alloc(nhw, hw)
          nc = nc + 1; k = k + 1
       end do
       i = k + 1
    end do

    nspans = (nc - 1) / p
    allocate(spans(nspans))
    do s = 1, nspans
       spans(s)%degree = p
       spans(s)%flags  = merge(1_int32, 0_int32, is_rat)
       spans(s)%owner  = owner
       spans(s)%band   = 0_int64
       spans(s)%cx = 0.0_real64; spans(s)%cy = 0.0_real64; spans(s)%cw = 1.0_real64
       do j = 0, p
          k = (s - 1) * p + j + 1
          if (k > nc) exit
          spans(s)%cw(j + 1) = hw(k)
          if (abs(hw(k)) > 1.0e-300_real64) then
             spans(s)%cx(j + 1) = hx(k) / hw(k)
             spans(s)%cy(j + 1) = hy(k) / hw(k)
          end if
       end do
    end do
  end subroutine nurbs_to_beziers

  !> Exact degree-2 rational circular arc from angle a0 to a1 (|a1-a0| < pi).
  pure function nurbs_arc_bez(cx0, cy0, r, a0, a1, owner) result(b)
    real(real64), intent(in) :: cx0, cy0, r, a0, a1
    integer(int64), intent(in), optional :: owner
    type(BezSpan) :: b
    real(real64) :: dm, am, rm, cdm
    dm = 0.5_real64 * (a1 - a0)
    am = 0.5_real64 * (a0 + a1)
    cdm = cos(dm)
    if (abs(cdm) < 1.0e-12_real64) cdm = sign(1.0e-12_real64, cdm)
    rm = r / cdm
    b%degree = 2; b%flags = 1; b%band = 0_int64
    b%owner = 0_int64; if (present(owner)) b%owner = owner
    b%cx = [cx0 + r*cos(a0), cx0 + rm*cos(am), cx0 + r*cos(a1), 0.0_real64]
    b%cy = [cy0 + r*sin(a0), cy0 + rm*sin(am), cy0 + r*sin(a1), 0.0_real64]
    b%cw = [1.0_real64, cdm, 1.0_real64, 1.0_real64]
  end function nurbs_arc_bez

  !> Build 4 quarter-ellipse rational quadratic Bezier spans (CCW if rx,ry > 0).
  pure subroutine nurbs_ellipse_bez(cx0, cy0, rx, ry, spans, owner)
    real(real64), intent(in) :: cx0, cy0, rx, ry
    type(BezSpan), intent(out) :: spans(4)
    integer(int64), intent(in), optional :: owner
    real(real64), parameter :: wq = 0.70710678118654752440_real64
    integer(int32) :: k
    integer(int64) :: ow
    ow = 0_int64; if (present(owner)) ow = owner
    do k = 1, 4
       spans(k)%degree = 2; spans(k)%flags = 1; spans(k)%owner = ow; spans(k)%band = 0_int64
       spans(k)%cw = [1.0_real64, wq, 1.0_real64, 1.0_real64]
       spans(k)%cx = 0.0_real64; spans(k)%cy = 0.0_real64
    end do
    spans(1)%cx(1:3) = [cx0+rx, cx0+rx, cx0];    spans(1)%cy(1:3) = [cy0,    cy0+ry, cy0+ry]
    spans(2)%cx(1:3) = [cx0,    cx0-rx, cx0-rx]; spans(2)%cy(1:3) = [cy0+ry, cy0+ry, cy0]
    spans(3)%cx(1:3) = [cx0-rx, cx0-rx, cx0];    spans(3)%cy(1:3) = [cy0,    cy0-ry, cy0-ry]
    spans(4)%cx(1:3) = [cx0,    cx0+rx, cx0+rx]; spans(4)%cy(1:3) = [cy0-ry, cy0-ry, cy0]
  end subroutine nurbs_ellipse_bez

  !> Build 4 quarter-circle rational quadratic Bezier spans (CCW). Device-safe.
  pure subroutine nurbs_circle_bez(cx0, cy0, r, spans)
    !$omp declare target
    real(real64), intent(in) :: cx0, cy0, r
    type(BezSpan), intent(out) :: spans(4)
    real(real64), parameter :: wq = 0.70710678118654752440_real64
    integer(int32) :: k
    do k = 1, 4
       spans(k)%degree = 2; spans(k)%flags = 1; spans(k)%owner = 0_int64; spans(k)%band = 0_int64
       spans(k)%cw(1) = 1.0_real64; spans(k)%cw(2) = wq; spans(k)%cw(3) = 1.0_real64; spans(k)%cw(4) = 1.0_real64
       spans(k)%cx(4) = 0.0_real64; spans(k)%cy(4) = 0.0_real64
    end do
    spans(1)%cx(1) = cx0+r; spans(1)%cx(2) = cx0+r; spans(1)%cx(3) = cx0
    spans(1)%cy(1) = cy0;   spans(1)%cy(2) = cy0+r; spans(1)%cy(3) = cy0+r
    spans(2)%cx(1) = cx0;   spans(2)%cx(2) = cx0-r; spans(2)%cx(3) = cx0-r
    spans(2)%cy(1) = cy0+r; spans(2)%cy(2) = cy0+r; spans(2)%cy(3) = cy0
    spans(3)%cx(1) = cx0-r; spans(3)%cx(2) = cx0-r; spans(3)%cx(3) = cx0
    spans(3)%cy(1) = cy0;   spans(3)%cy(2) = cy0-r; spans(3)%cy(3) = cy0-r
    spans(4)%cx(1) = cx0;   spans(4)%cx(2) = cx0+r; spans(4)%cx(3) = cx0+r
    spans(4)%cy(1) = cy0-r; spans(4)%cy(2) = cy0-r; spans(4)%cy(3) = cy0
  end subroutine nurbs_circle_bez

  !> curve1.json outer wire (5 curves) as Bezier spans.
  subroutine nurbs_json_curve1_outer(spans)
    type(BezSpan), intent(out) :: spans(5)
    integer(int32) :: k
    do k = 1, 5
       spans(k)%degree = 2; spans(k)%flags = 1; spans(k)%owner = 0_int64; spans(k)%band = 0_int64
       spans(k)%cw = [1.0_real64, 1.0_real64, 1.0_real64, 1.0_real64]
       spans(k)%cx = 0.0_real64; spans(k)%cy = 0.0_real64
    end do
    spans(1)%cx(1:3) = [42.0_real64, 56.0_real64, 34.0_real64]; spans(1)%cy(1:3) = [62.0_real64, 32.0_real64,  3.0_real64]; spans(1)%cw(2) = 0.85_real64
    spans(2)%degree  = 1; spans(2)%flags = 0; spans(2)%cx(1:2) = [34.0_real64, 89.0_real64]; spans(2)%cy(1:2) = [3.0_real64, 9.0_real64]
    spans(3)%cx(1:3) = [89.0_real64, 64.0_real64, 96.0_real64]; spans(3)%cy(1:3) = [ 9.0_real64, 56.0_real64, 90.0_real64]; spans(3)%cw(2) = 0.82_real64
    spans(4)%cx(1:3) = [96.0_real64, 48.0_real64,  5.0_real64]; spans(4)%cy(1:3) = [90.0_real64,106.0_real64, 63.0_real64]; spans(4)%cw(2) = 0.88_real64
    spans(5)%cx(1:3) = [ 5.0_real64, 21.0_real64, 42.0_real64]; spans(5)%cy(1:3) = [63.0_real64, 31.0_real64, 62.0_real64]; spans(5)%cw(2) = 0.78_real64
  end subroutine nurbs_json_curve1_outer

  subroutine nurbs_json_curve1_hole(spans)
    type(BezSpan), intent(out) :: spans(2)
    integer(int32) :: k
    do k = 1, 2
       spans(k)%degree = 1; spans(k)%flags = 0; spans(k)%owner = 0_int64; spans(k)%band = 0_int64
       spans(k)%cw = [1.0_real64, 1.0_real64, 1.0_real64, 1.0_real64]
       spans(k)%cx = 0.0_real64; spans(k)%cy = 0.0_real64
    end do
    spans(1)%degree = 2; spans(1)%flags = 1; spans(1)%cx(1:3) = [59.0_real64, 72.0_real64, 57.0_real64]; spans(1)%cy(1:3) = [87.0_real64, 76.0_real64, 65.0_real64]; spans(1)%cw(2) = 0.80_real64
    spans(2)%cx(1:2) = [57.0_real64, 59.0_real64]; spans(2)%cy(1:2) = [65.0_real64, 87.0_real64]
  end subroutine nurbs_json_curve1_hole


  !> Roots of a t^2 + b t + c with s = sqrt(b^2 - 4 a c), a /= 0: t1 = (-b-s)/2a, t2 = (-b+s)/2a,
  !> without the cancellation of the textbook formula when |b| ~ s.
  pure subroutine quadratic_roots(a, b, c, s, t1, t2)
    !$omp declare target
    real(real64), intent(in)  :: a, b, c, s
    real(real64), intent(out) :: t1, t2
    real(real64) :: q
    q = -0.5_real64 * (b + sign(s, b))
    if (q == 0.0_real64) then
       t1 = 0.0_real64; t2 = 0.0_real64
    else if (b >= 0.0_real64) then
       t1 = q / a; t2 = c / q
    else
       t1 = c / q; t2 = q / a
    end if
  end subroutine quadratic_roots
end module NurbsCurveModule
