! File   : test_ps_offset.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: PostScript path I/O regression, and the curve-offset check it exists for. Each case
!          is written as EPS, read back as C2 Bezier spans, checked against the shape it came
!          from, then offset with NurbsBool%nurbs_offset and checked against the analytic area
!          of the offset region (round joins). Results are written as EPS overlays so the same
!          geometry can be looked at, which is what the DXF route could not carry: it flattens
!          every curve to chords before it reaches a file.
!
!   ./test_ps_offset.exe [outdir]          outdir defaults to the current directory
program test_ps_offset
  use, intrinsic :: iso_fortran_env, only: int32, int64, real64, output_unit
  use NurbsCurveModule, only: BezSpan, CurvedTrap, bez_eval, bez_area2_gl, bez_aabb
  use NurbsBoolModule,  only: nurbs_offset, nurbs_curved_area, NurbsBoolStats
  use PsCurvesModule,   only: ps_read_spans, ps_write_spans, ps_write_curved_traps, &
                              ps_flatten_span, PsReadStats
  implicit none

  real(real64), parameter :: PI = acos(-1.0_real64)
  !> Control-point offset of a cubic quarter circle: 4/3 (sqrt(2) - 1).
  real(real64), parameter :: KAPPA = 0.552284749830793_real64

  character(len=512) :: outdir, fps, fout
  integer(int32) :: nfail, status, i32
  integer(int64) :: n
  type(BezSpan), allocatable :: sp(:), rd(:)
  type(PsReadStats) :: rst
  integer(int64) :: nrd

  outdir = '.'
  if (command_argument_count() >= 1) call get_command_argument(1, outdir)
  nfail = 0

  write(output_unit,'(A)') '== PostScript path I/O and curve offsetting =='

  ! ------------------------------------------------------------------ circle
  call make_circle(0.0_real64, 0.0_real64, 10.0_real64, sp, n)
  fps = trim(outdir) // '/ps_circle.eps'
  call ps_write_spans(trim(fps), sp, n, 'circle r=10', [0.0_real64, 0.0_real64, 0.8_real64], &
                      .false., 0.05_real64, status)
  call check_i('circle: write', status, 0, nfail)
  call ps_read_spans(trim(fps), 1.0_real64, rd, nrd, rst, status)
  call check_i('circle: read status', status, 0, nfail)
  call check_i64('circle: spans read', nrd, n, nfail)
  call check_i64('circle: subpaths', rst%nsubpaths, 1_int64, nfail)
  call check_i64('circle: curves', rst%ncurves, 4_int64, nfail)
  call check_r('circle: control points round trip', max_ctrl_diff(sp, rd, n), 0.0_real64, 1.0e-4_real64, nfail)
  ! the four-cubic circle is 1.00028 times the true one, an approximation error, not a read error
  call check_r('circle: area from the read spans', loop_area(rd, nrd), PI * 100.0_real64, 0.1_real64, nfail)

  call offset_case('circle +2', rd, nrd, 2.0_real64, PI * 144.0_real64 * 1.00028_real64, &
                   trim(outdir) // '/ps_circle_grow.eps', nfail)
  call offset_case('circle -2', rd, nrd, -2.0_real64, PI * 64.0_real64 * 1.00028_real64, &
                   trim(outdir) // '/ps_circle_shrink.eps', nfail)

  ! ------------------------------------------------------------------ square
  call make_square(0.0_real64, 0.0_real64, 20.0_real64, sp, n)
  fps = trim(outdir) // '/ps_square.eps'
  call ps_write_spans(trim(fps), sp, n, 'square 20', [0.0_real64, 0.0_real64, 0.8_real64], &
                      .false., 0.05_real64, status)
  call ps_read_spans(trim(fps), 1.0_real64, rd, nrd, rst, status)
  call check_i('square: read status', status, 0, nfail)
  call check_i64('square: lines', rst%nlines, 4_int64, nfail)
  call check_r('square: area', loop_area(rd, nrd), 400.0_real64, 1.0e-6_real64, nfail)
  ! round joins: s^2 + 4 s d + pi d^2
  call offset_case('square +3', rd, nrd, 3.0_real64, 400.0_real64 + 4.0_real64 * 20.0_real64 * 3.0_real64 &
                   + PI * 9.0_real64, trim(outdir) // '/ps_square_grow.eps', nfail)
  call offset_case('square -3', rd, nrd, -3.0_real64, 14.0_real64 * 14.0_real64, &
                   trim(outdir) // '/ps_square_shrink.eps', nfail)

  ! --------------------------------------------------------- rounded rectangle
  call make_rounded_rect(0.0_real64, 0.0_real64, 30.0_real64, 16.0_real64, 4.0_real64, sp, n)
  fps = trim(outdir) // '/ps_rrect.eps'
  call ps_write_spans(trim(fps), sp, n, 'rounded rect 30x16 r=4', [0.0_real64, 0.0_real64, 0.8_real64], &
                      .false., 0.05_real64, status)
  call ps_read_spans(trim(fps), 1.0_real64, rd, nrd, rst, status)
  call check_i('rrect: read status', status, 0, nfail)
  call check_i64('rrect: spans', nrd, 8_int64, nfail)
  call check_r('rrect: area', loop_area(rd, nrd), &
               30.0_real64 * 16.0_real64 - (4.0_real64 - PI) * 16.0_real64, 0.05_real64, nfail)
  ! a convex shape grown by d: A + P d + pi d^2 (the corner arcs already sum to one full circle)
  call offset_case('rrect +2', rd, nrd, 2.0_real64, &
                   (30.0_real64 * 16.0_real64 - (4.0_real64 - PI) * 16.0_real64) &
                   + (2.0_real64 * (30.0_real64 - 8.0_real64) + 2.0_real64 * (16.0_real64 - 8.0_real64) &
                      + 2.0_real64 * PI * 4.0_real64) * 2.0_real64 + PI * 4.0_real64, &
                   trim(outdir) // '/ps_rrect_grow.eps', nfail)

  ! --------------------------------------------------- reading what PostScript writes
  call relative_and_ctm_case(trim(outdir), nfail)
  call reflected_ctm_case(trim(outdir), nfail)

  write(output_unit,'(A)') ''
  if (nfail == 0) then
     write(output_unit,'(A)') 'PS_OFFSET_RESULT PASS'
  else
     write(output_unit,'(A,I0)') 'PS_OFFSET_RESULT FAIL failures=', nfail
  end if
  if (nfail /= 0) stop 1

contains

  !> A circle as four cubic quarter spans, counter-clockwise, as PostScript writes one.
  subroutine make_circle(cx, cy, r, sp, n)
    real(real64), intent(in) :: cx, cy, r
    type(BezSpan), allocatable, intent(out) :: sp(:)
    integer(int64), intent(out) :: n
    real(real64) :: k
    k = KAPPA * r
    allocate(sp(4))
    n = 4
    sp(1) = cubic(cx + r, cy, cx + r, cy + k, cx + k, cy + r, cx, cy + r)
    sp(2) = cubic(cx, cy + r, cx - k, cy + r, cx - r, cy + k, cx - r, cy)
    sp(3) = cubic(cx - r, cy, cx - r, cy - k, cx - k, cy - r, cx, cy - r)
    sp(4) = cubic(cx, cy - r, cx + k, cy - r, cx + r, cy - k, cx + r, cy)
  end subroutine make_circle

  !> An axis-aligned square of side `s` with its lower-left corner at (x0,y0), counter-clockwise.
  subroutine make_square(x0, y0, s, sp, n)
    real(real64), intent(in) :: x0, y0, s
    type(BezSpan), allocatable, intent(out) :: sp(:)
    integer(int64), intent(out) :: n
    allocate(sp(4))
    n = 4
    sp(1) = line(x0, y0, x0 + s, y0)
    sp(2) = line(x0 + s, y0, x0 + s, y0 + s)
    sp(3) = line(x0 + s, y0 + s, x0, y0 + s)
    sp(4) = line(x0, y0 + s, x0, y0)
  end subroutine make_square

  !> A w x h rectangle with corner radius r: four lines and four cubic quarter arcs, CCW.
  subroutine make_rounded_rect(x0, y0, w, h, r, sp, n)
    real(real64), intent(in) :: x0, y0, w, h, r
    type(BezSpan), allocatable, intent(out) :: sp(:)
    integer(int64), intent(out) :: n
    real(real64) :: k, xa, xb, ya, yb
    k = KAPPA * r
    xa = x0 + r; xb = x0 + w - r
    ya = y0 + r; yb = y0 + h - r
    allocate(sp(8))
    n = 8
    sp(1) = line(xa, y0, xb, y0)
    sp(2) = cubic(xb, y0, xb + k, y0, x0 + w, ya - k, x0 + w, ya)
    sp(3) = line(x0 + w, ya, x0 + w, yb)
    sp(4) = cubic(x0 + w, yb, x0 + w, yb + k, xb + k, y0 + h, xb, y0 + h)
    sp(5) = line(xb, y0 + h, xa, y0 + h)
    sp(6) = cubic(xa, y0 + h, xa - k, y0 + h, x0, yb + k, x0, yb)
    sp(7) = line(x0, yb, x0, ya)
    sp(8) = cubic(x0, ya, x0, ya - k, xa - k, y0, xa, y0)
  end subroutine make_rounded_rect

  pure type(BezSpan) function line(x0, y0, x1, y1) result(s)
    real(real64), intent(in) :: x0, y0, x1, y1
    s%cx = [x0, x1, 0.0_real64, 0.0_real64]
    s%cy = [y0, y1, 0.0_real64, 0.0_real64]
    s%cw = 1.0_real64
    s%degree = 1
    s%owner = 1_int64
  end function line

  pure type(BezSpan) function cubic(x0, y0, x1, y1, x2, y2, x3, y3) result(s)
    real(real64), intent(in) :: x0, y0, x1, y1, x2, y2, x3, y3
    s%cx = [x0, x1, x2, x3]
    s%cy = [y0, y1, y2, y3]
    s%cw = 1.0_real64
    s%degree = 3
    s%owner = 1_int64
  end function cubic

  !> Signed area of a closed loop of spans (Green's theorem, exact for polynomial spans).
  pure real(real64) function loop_area(sp, n) result(a)
    type(BezSpan),  intent(in) :: sp(:)
    integer(int64), intent(in) :: n
    integer(int64) :: i
    a = 0.0_real64
    do i = 1, n
       a = a + bez_area2_gl(sp(i))
    end do
    a = 0.5_real64 * abs(a)
  end function loop_area

  !> Largest control-point difference between two span arrays.
  pure real(real64) function max_ctrl_diff(a, b, n) result(d)
    type(BezSpan),  intent(in) :: a(:), b(:)
    integer(int64), intent(in) :: n
    integer(int64) :: i
    integer(int32) :: j
    d = 0.0_real64
    do i = 1, n
       if (a(i)%degree /= b(i)%degree) then
          d = huge(0.0_real64)
          return
       end if
       do j = 1, a(i)%degree + 1
          d = max(d, abs(a(i)%cx(j) - b(i)%cx(j)), abs(a(i)%cy(j) - b(i)%cy(j)))
       end do
    end do
  end function max_ctrl_diff

  !> Offset a closed loop and check the area of the result against `want`.
  subroutine offset_case(name, sp, n, d, want, epsfile, nfail)
    character(len=*), intent(in) :: name
    type(BezSpan),  intent(in) :: sp(:)
    integer(int64), intent(in) :: n
    real(real64),   intent(in) :: d, want
    character(len=*), intent(in) :: epsfile
    integer(int32), intent(inout) :: nfail
    type(CurvedTrap), allocatable :: tr(:)
    integer(int64) :: nt
    type(NurbsBoolStats) :: st
    integer(int32) :: status
    real(real64) :: got, bx0, by0, bx1, by1, sx0, sy0, sx1, sy1, ux0, uy0, ux1, uy1
    integer(int64) :: ti
    call nurbs_offset(sp, n, d, tr, nt, st, .false.)
    got = abs(nurbs_curved_area(tr, nt))
    call check_r(name // ': offset area', got, want, 0.005_real64 * abs(want), nfail)
    if (d < 0.0_real64 .and. nt > 0) then
       sx0 = huge(0.0_real64); sy0 = huge(0.0_real64); sx1 = -huge(0.0_real64); sy1 = -huge(0.0_real64)
       do ti = 1, n
          call bez_aabb(sp(ti), ux0, uy0, ux1, uy1)
          sx0 = min(sx0, ux0); sy0 = min(sy0, uy0); sx1 = max(sx1, ux1); sy1 = max(sy1, uy1)
       end do
       bx0 = huge(0.0_real64); by0 = huge(0.0_real64); bx1 = -huge(0.0_real64); by1 = -huge(0.0_real64)
       do ti = 1, nt
          call bez_aabb(tr(ti)%left,  ux0, uy0, ux1, uy1)
          bx0 = min(bx0, ux0); by0 = min(by0, uy0); bx1 = max(bx1, ux1); by1 = max(by1, uy1)
          call bez_aabb(tr(ti)%right, ux0, uy0, ux1, uy1)
          bx0 = min(bx0, ux0); by0 = min(by0, uy0); bx1 = max(bx1, ux1); by1 = max(by1, uy1)
       end do
       if (bx0 < sx0 + abs(d) - 0.1_real64 .or. bx1 > sx1 - abs(d) + 0.1_real64 .or. &
           by0 < sy0 + abs(d) - 0.1_real64 .or. by1 > sy1 - abs(d) + 0.1_real64) then
          write(output_unit,'(A,A,4(1X,F10.4))') '  FAIL ', name // ': shrink bbox slivers: ', bx0, by0, bx1, by1
          nfail = nfail + 1
       end if
    end if
    write(output_unit,'(4X,A,I0,A,F12.4,A,F12.4)') 'traps=', nt, '  area=', got, '  want=', want
    call ps_write_curved_traps(epsfile, tr, nt, name, [0.9_real64, 0.4_real64, 0.1_real64], status)
    call check_i(name // ': eps written', status, 0, nfail)
  end subroutine offset_case

  !> A file written the way a plotting tool writes one: relative operators, a CTM, comments,
  !> procedure bodies, strings and operators the reader does not know.
  subroutine relative_and_ctm_case(outdir, nfail)
    character(len=*), intent(in) :: outdir
    integer(int32), intent(inout) :: nfail
    character(len=512) :: f
    integer(int32) :: u, status
    type(BezSpan), allocatable :: rd(:)
    type(PsReadStats) :: rst
    integer(int64) :: nrd
    f = trim(outdir) // '/ps_mixed.eps'
    open(newunit=u, file=trim(f), status='replace', action='write')
    write(u,'(A)') '%!PS-Adobe-3.0 EPSF-3.0'
    write(u,'(A)') '%%BoundingBox: 0 0 100 100'
    write(u,'(A)') '%%EndComments'
    write(u,'(A)') '/Helvetica findfont 12 scalefont setfont'
    write(u,'(A)') '/box { newpath 0 0 m } bind def       % a procedure body, not path data'
    write(u,'(A)') '(a string with 100 200 moveto inside) pop'
    write(u,'(A)') '0.5 setgray 2 setlinewidth'
    write(u,'(A)') 'gsave'
    write(u,'(A)') '10 20 translate 2 2 scale'
    write(u,'(A)') 'newpath'
    write(u,'(A)') '0 0 moveto'
    write(u,'(A)') '10 0 rlineto'
    write(u,'(A)') '0 10 rlineto'
    write(u,'(A)') '-10 0 rlineto'
    write(u,'(A)') 'closepath fill'
    write(u,'(A)') 'grestore'
    write(u,'(A)') 'newpath 0 0 moveto 10 0 lineto stroke'
    write(u,'(A)') 'showpage'
    close(u)
    call ps_read_spans(trim(f), 1.0_real64, rd, nrd, rst, status)
    call check_i('mixed: read status', status, 0, nfail)
    call check_i64('mixed: subpaths', rst%nsubpaths, 2_int64, nfail)
    call check_i64('mixed: spans', nrd, 5_int64, nfail)
    call check_i64('mixed: closed', rst%nclosed, 1_int64, nfail)
    call check_l('mixed: bbox read', rst%have_bbox, .true., nfail)
    ! the scaled square: (10,20) to (30,40), area 400
    if (nrd >= 4) then
       call check_r('mixed: first point x', rd(1)%cx(1), 10.0_real64, 1.0e-6_real64, nfail)
       call check_r('mixed: first point y', rd(1)%cy(1), 20.0_real64, 1.0e-6_real64, nfail)
       call check_r('mixed: scaled square area', loop_area(rd, 4_int64), 400.0_real64, 1.0e-6_real64, nfail)
    end if
    ! the trailing open path is outside the CTM again
    if (nrd >= 5) then
       call check_r('mixed: after grestore', rd(5)%cx(2), 10.0_real64, 1.0e-6_real64, nfail)
    end if
  end subroutine relative_and_ctm_case

  !> Reflecting CTM (-1 1 scale) must preserve closed-loop orientation (outer CCW, inner CW)
  !> so nurbs_offset grows outward and shrinks inward identically to the unreflected shape,
  !> while leaving open strokes in their original pen direction.
  subroutine reflected_ctm_case(outdir, nfail)
    character(len=*), intent(in) :: outdir
    integer(int32), intent(inout) :: nfail
    character(len=512) :: f
    integer(int32) :: u, status
    type(BezSpan), allocatable :: rd(:)
    type(PsReadStats) :: rst
    integer(int64) :: nrd
    real(real64) :: k10, k20

    k10 = KAPPA * 10.0_real64
    k20 = KAPPA * 20.0_real64

    ! 1. Mirrored rcurveto circle (r=10, -1 1 scale): grow +2 -> 452.52, shrink -2 -> 201.12
    f = trim(outdir) // '/ps_reflect_circle.eps'
    open(newunit=u, file=trim(f), status='replace', action='write')
    write(u,'(A)') '%!PS-Adobe-3.0 EPSF-3.0'
    write(u,'(A)') '%%BoundingBox: -20 -20 20 20'
    write(u,'(A)') 'gsave -1 1 scale newpath'
    write(u,'(A)') '10 0 moveto'
    write(u,'(6(F12.6,1X),A)') 0.0_real64, k10, k10 - 10.0_real64, 10.0_real64, -10.0_real64, 10.0_real64, 'rcurveto'
    write(u,'(6(F12.6,1X),A)') -k10, 0.0_real64, -10.0_real64, k10 - 10.0_real64, -10.0_real64, -10.0_real64, 'rcurveto'
    write(u,'(6(F12.6,1X),A)') 0.0_real64, -k10, 10.0_real64 - k10, -10.0_real64, 10.0_real64, -10.0_real64, 'rcurveto'
    write(u,'(6(F12.6,1X),A)') k10, 0.0_real64, 10.0_real64, 10.0_real64 - k10, 10.0_real64, 10.0_real64, 'rcurveto'
    write(u,'(A)') 'closepath fill grestore showpage'
    close(u)
    call ps_read_spans(trim(f), 1.0_real64, rd, nrd, rst, status)
    call check_i('reflect circle: read status', status, 0, nfail)
    call check_i64('reflect circle: spans', nrd, 4_int64, nfail)
    call offset_case('reflect circle +2', rd, nrd, 2.0_real64, PI * 144.0_real64 * 1.00028_real64, &
                     trim(outdir) // '/ps_reflect_circle_grow.eps', nfail)
    call offset_case('reflect circle -2', rd, nrd, -2.0_real64, PI * 64.0_real64 * 1.00028_real64, &
                     trim(outdir) // '/ps_reflect_circle_shrink.eps', nfail)

    ! 2. Mirrored concentric annulus (R=20 CCW outer, r=10 CW hole, -1 1 scale) + open stroke
    f = trim(outdir) // '/ps_reflect_annulus.eps'
    open(newunit=u, file=trim(f), status='replace', action='write')
    write(u,'(A)') '%!PS-Adobe-3.0 EPSF-3.0'
    write(u,'(A)') '%%BoundingBox: -30 -30 30 30'
    write(u,'(A)') 'gsave -1 1 scale newpath'
    write(u,'(A)') '20 0 moveto'
    write(u,'(6(F12.6,1X),A)') 20.0_real64, k20, k20, 20.0_real64, 0.0_real64, 20.0_real64, 'curveto'
    write(u,'(6(F12.6,1X),A)') -k20, 20.0_real64, -20.0_real64, k20, -20.0_real64, 0.0_real64, 'curveto'
    write(u,'(6(F12.6,1X),A)') -20.0_real64, -k20, -k20, -20.0_real64, 0.0_real64, -20.0_real64, 'curveto'
    write(u,'(6(F12.6,1X),A)') k20, -20.0_real64, 20.0_real64, -k20, 20.0_real64, 0.0_real64, 'curveto'
    write(u,'(A)') 'closepath'
    write(u,'(A)') '10 0 moveto'
    write(u,'(6(F12.6,1X),A)') 10.0_real64, -k10, k10, -10.0_real64, 0.0_real64, -10.0_real64, 'curveto'
    write(u,'(6(F12.6,1X),A)') -k10, -10.0_real64, -10.0_real64, -k10, -10.0_real64, 0.0_real64, 'curveto'
    write(u,'(6(F12.6,1X),A)') -10.0_real64, k10, -k10, 10.0_real64, 0.0_real64, 10.0_real64, 'curveto'
    write(u,'(6(F12.6,1X),A)') k10, 10.0_real64, 10.0_real64, k10, 10.0_real64, 0.0_real64, 'curveto'
    write(u,'(A)') 'closepath eofill grestore showpage'
    close(u)
    call ps_read_spans(trim(f), 1.0_real64, rd, nrd, rst, status)
    call check_i('reflect annulus: read status', status, 0, nfail)
    call offset_case('reflect annulus +2', rd, nrd, 2.0_real64, PI * (484.0_real64 - 64.0_real64) * 1.00028_real64, &
                     trim(outdir) // '/ps_reflect_annulus_grow.eps', nfail)

    ! 3. Open reflected stroke keeps pen direction (0,0) -> (-10,0)
    f = trim(outdir) // '/ps_reflect_open.eps'
    open(newunit=u, file=trim(f), status='replace', action='write')
    write(u,'(A)') '%!PS-Adobe-3.0 EPSF-3.0'
    write(u,'(A)') 'gsave -1 1 scale newpath 0 0 moveto 10 0 lineto stroke grestore'
    close(u)
    call ps_read_spans(trim(f), 1.0_real64, rd, nrd, rst, status)
    call check_i('reflect open: read status', status, 0, nfail)
    call check_i64('reflect open: spans', nrd, 1_int64, nfail)
    if (nrd >= 1) then
       call check_r('reflect open: start x', rd(1)%cx(1), 0.0_real64, 1.0e-6_real64, nfail)
       call check_r('reflect open: end x',   rd(1)%cx(2), -10.0_real64, 1.0e-6_real64, nfail)
    end if
  end subroutine reflected_ctm_case

  subroutine check_i(name, got, want, nfail)
    character(len=*), intent(in) :: name
    integer(int32), intent(in) :: got, want
    integer(int32), intent(inout) :: nfail
    if (got == want) then
       write(output_unit,'(A,A)') 'ok   ', name
    else
       write(output_unit,'(A,A,A,I0,A,I0)') 'FAIL ', name, ': got ', got, ' want ', want
       nfail = nfail + 1
    end if
  end subroutine check_i

  subroutine check_i64(name, got, want, nfail)
    character(len=*), intent(in) :: name
    integer(int64), intent(in) :: got, want
    integer(int32), intent(inout) :: nfail
    if (got == want) then
       write(output_unit,'(A,A)') 'ok   ', name
    else
       write(output_unit,'(A,A,A,I0,A,I0)') 'FAIL ', name, ': got ', got, ' want ', want
       nfail = nfail + 1
    end if
  end subroutine check_i64

  subroutine check_l(name, got, want, nfail)
    character(len=*), intent(in) :: name
    logical, intent(in) :: got, want
    integer(int32), intent(inout) :: nfail
    if (got .eqv. want) then
       write(output_unit,'(A,A)') 'ok   ', name
    else
       write(output_unit,'(A,A,A,L1,A,L1)') 'FAIL ', name, ': got ', got, ' want ', want
       nfail = nfail + 1
    end if
  end subroutine check_l

  subroutine check_r(name, got, want, tol, nfail)
    character(len=*), intent(in) :: name
    real(real64), intent(in) :: got, want, tol
    integer(int32), intent(inout) :: nfail
    if (abs(got - want) <= tol) then
       write(output_unit,'(A,A)') 'ok   ', name
    else
       write(output_unit,'(A,A,A,ES14.6,A,ES14.6,A,ES10.2,A)') 'FAIL ', name, ': got ', got, &
            ' want ', want, ' (tol ', tol, ')'
       nfail = nfail + 1
    end if
  end subroutine check_r

end program test_ps_offset
