! File   : test_hobby.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: Check HobbyCurveModule against METAFONT itself.
!
! The expected control points below are what MetaPost prints for the same paths (`show p`), to the
! five decimals it reports: this is Knuth and Hobby's own answer, not a restatement of our arithmetic.
!   path p = (0,0)..(100,100)..(200,0)..(150,-80)..cycle;
!   path q = (0,0)..(100,100)..(200,0)..(150,-80);
!   path r = (0,0)..tension 1.5..(100,100)..(200,0);
!   path s = (0,0){dir 60}..(100,100)..{dir -60}(200,0);
! The run then puts the spline through the rest of the curvilinear engine -- area, offsetting,
! PostScript -- so a regression anywhere along that path shows up here as well.
program test_hobby
  use, intrinsic :: iso_fortran_env, only: real64, int32, int64
  use NurbsCurveModule
  use NurbsBoolModule
  use HobbyCurveModule
  use PsCurvesModule
  implicit none

  integer(int32), parameter :: MAXS = 4096
  type(BezSpan) :: sp(MAXS)
  integer(int32) :: n, st, nfail
  character(len=512) :: outdir

  nfail = 0
  call get_command_argument(1, outdir)
  if (len_trim(outdir) == 0) outdir = '.'

  call case_closed()
  call case_open_curl()
  call case_tension()
  call case_directions()
  call case_circle()
  call case_offset()

  print *, ''
  if (nfail == 0) then
     print '(A)', 'HOBBY_RESULT PASS'
  else
     print '(A,I0)', 'HOBBY_RESULT FAIL failures=', nfail
     stop 1
  end if

contains

  subroutine chk(name, got, want, tol)
    character(len=*), intent(in) :: name
    real(real64),     intent(in) :: got, want, tol
    if (abs(got - want) <= tol) then
       print '(A,A)', 'ok   ', name
    else
       print '(A,A,A,F14.5,A,F14.5)', 'FAIL ', name, '  got ', got, ' want ', want
       nfail = nfail + 1
    end if
  end subroutine chk

  !> Both control points of span `i`, against what MetaPost printed.
  !> The two control points of span `i`, against what MetaPost printed. The span comes in as an
  !> argument rather than through host association: ifx served the internal procedure a stale `sp`.
  subroutine chk_span(name, b, x2, y2, x3, y3)
    character(len=*), intent(in) :: name
    type(BezSpan),    intent(in) :: b
    real(real64),     intent(in) :: x2, y2, x3, y3
    real(real64), parameter :: TOL = 2.0e-3_real64
    call chk(name // ' c1.x', b%cx(2), x2, TOL)
    call chk(name // ' c1.y', b%cy(2), y2, TOL)
    call chk(name // ' c2.x', b%cx(3), x3, TOL)
    call chk(name // ' c2.y', b%cy(3), y3, TOL)
  end subroutine chk_span

  subroutine four_knots(k)
    type(HobbyKnot), intent(out) :: k(4)
    k(1)%x =   0.0_real64; k(1)%y =   0.0_real64
    k(2)%x = 100.0_real64; k(2)%y = 100.0_real64
    k(3)%x = 200.0_real64; k(3)%y =   0.0_real64
    k(4)%x = 150.0_real64; k(4)%y = -80.0_real64
  end subroutine four_knots

  subroutine case_closed()
    type(HobbyKnot) :: k(4)
    print '(A)', '-- closed cycle through four points (MetaPost ..cycle)'
    call four_knots(k)
    call hobby_spline(k, 4, .true., sp, n, st)
    call chk('closed: status', real(st, real64), 0.0_real64, 0.5_real64)
    call chk('closed: spans',  real(n, real64),  4.0_real64, 0.5_real64)
    if (n /= 4) return
    call chk_span('closed s1',  sp(1),   -3.21260_real64,  55.43040_real64,  43.45569_real64, 100.56787_real64)
    call chk_span('closed s2',  sp(2),  155.58138_real64,  99.44180_real64, 200.97560_real64,  55.04411_real64)
    call chk_span('closed s3',  sp(3),  199.40140_real64, -33.77362_real64, 179.92772_real64, -64.23961_real64)
    call chk_span('closed s4',  sp(4),   83.97853_real64,-114.76791_real64,   4.19215_real64, -72.33185_real64)
    call write_eps('hobby_closed.eps', n)
  end subroutine case_closed

  subroutine case_open_curl()
    type(HobbyKnot) :: k(4)
    print '(A)', '-- open path, curl 1 at both ends'
    call four_knots(k)
    call hobby_spline(k, 4, .false., sp, n, st)
    print '(A,4F12.5)', 'DBG knots x: ', k(1)%x, k(2)%x, k(3)%x, k(4)%x
    call chk('open: status', real(st, real64), 0.0_real64, 0.5_real64)
    call chk('open: spans',  real(n, real64),  3.0_real64, 0.5_real64)
    if (n /= 3) return
    call chk_span('open s1', sp(1),   0.30157_real64,  55.10307_real64,  44.89693_real64,  99.69843_real64)
    call chk_span('open s2', sp(2), 155.58853_real64, 100.30423_real64, 200.90913_real64,  55.36653_real64)
    call chk_span('open s3', sp(3), 199.44382_real64, -33.87117_real64, 180.20229_real64, -64.65764_real64)
    call write_eps('hobby_open.eps', n)
  end subroutine case_open_curl

  subroutine case_tension()
    type(HobbyKnot) :: k(3)
    print '(A)', '-- open path with tension 1.5 on the first segment'
    k(1)%x =   0.0_real64; k(1)%y =   0.0_real64
    k(2)%x = 100.0_real64; k(2)%y = 100.0_real64
    k(3)%x = 200.0_real64; k(3)%y =   0.0_real64
    k(1)%tension_out = 1.5_real64        ! ..tension 1.5.. is both ends of that one segment
    k(2)%tension_in  = 1.5_real64
    call hobby_spline(k, 3, .false., sp, n, st)
    call chk('tension: status', real(st, real64), 0.0_real64, 0.5_real64)
    call chk('tension: spans',  real(n, real64),  2.0_real64, 0.5_real64)
    if (n /= 2) return
    call chk_span('tension s1', sp(1),  14.18709_real64,  29.01982_real64,  70.98013_real64,  85.81302_real64)
    call chk_span('tension s2', sp(2), 163.93988_real64, 131.25839_real64, 231.25839_real64,  63.93988_real64)
  end subroutine case_tension

  subroutine case_directions()
    type(HobbyKnot) :: k(3)
    real(real64), parameter :: D2R = 3.141592653589793_real64 / 180.0_real64
    print '(A)', '-- open path with prescribed directions at the ends'
    k(1)%x =   0.0_real64; k(1)%y =   0.0_real64
    k(2)%x = 100.0_real64; k(2)%y = 100.0_real64
    k(3)%x = 200.0_real64; k(3)%y =   0.0_real64
    k(1)%dir_given = .true.; k(1)%dir_angle =  60.0_real64 * D2R
    k(3)%dir_given = .true.; k(3)%dir_angle = -60.0_real64 * D2R
    call hobby_spline(k, 3, .false., sp, n, st)
    call chk('dirs: status', real(st, real64), 0.0_real64, 0.5_real64)
    call chk('dirs: spans',  real(n, real64),  2.0_real64, 0.5_real64)
    if (n /= 2) return
    call chk_span('dirs s1', sp(1),  25.93358_real64,  44.91841_real64,  49.21158_real64, 100.00000_real64)
    call chk_span('dirs s2', sp(2), 150.78842_real64, 100.00000_real64, 174.06642_real64,  44.91841_real64)
  end subroutine case_directions

  !> Eight points on a circle: Hobby's spline should reproduce it to well under a part in 10^4, and
  !> the result should be a usable closed curve for the rest of the engine.
  subroutine case_circle()
    type(HobbyKnot) :: k(8)
    real(real64), parameter :: PI = 3.141592653589793_real64
    real(real64) :: a, area, r
    integer(int32) :: i
    print '(A)', '-- eight points on a circle of radius 10'
    r = 10.0_real64
    do i = 1, 8
       a = 2.0_real64 * PI * real(i - 1, real64) / 8.0_real64
       k(i)%x = r * cos(a); k(i)%y = r * sin(a)
    end do
    call hobby_spline(k, 8, .true., sp, n, st)
    call chk('circle: status', real(st, real64), 0.0_real64, 0.5_real64)
    call chk('circle: spans',  real(n, real64),  8.0_real64, 0.5_real64)
    if (n /= 8) return
    area = loop_area(n)
    call chk('circle: area', area, PI * r * r, 0.02_real64)
    call write_eps('hobby_circle.eps', n)
  end subroutine case_circle

  !> The spline is an ordinary BezSpan loop, so nurbs_offset grows it like any other curve.
  subroutine case_offset()
    type(HobbyKnot) :: k(8)
    type(BezSpan) :: in(MAXS)
    type(CurvedTrap), allocatable :: tr(:)
    type(NurbsBoolStats) :: bst
    integer(int64) :: ntr64
    real(real64), parameter :: PI = 3.141592653589793_real64
    real(real64) :: a, r, grown, want
    integer(int32) :: i, nin
    print '(A)', '-- offsetting a Hobby spline'
    r = 10.0_real64
    do i = 1, 8
       a = 2.0_real64 * PI * real(i - 1, real64) / 8.0_real64
       k(i)%x = r * cos(a); k(i)%y = r * sin(a)
    end do
    call hobby_spline(k, 8, .true., in, nin, st)
    if (st /= 0 .or. nin /= 8) then
       call chk('offset: spline', 1.0_real64, 0.0_real64, 0.5_real64); return
    end if
    call nurbs_offset(in, int(nin, int64), 2.0_real64, tr, ntr64, bst)
    grown = 0.0_real64
    do i = 1, int(ntr64, int32)
       grown = grown + curved_trap_area(tr(i))
    end do
    want = PI * 144.0_real64
    print '(A,I0,A,F12.4,A,F12.4)', '     traps=', ntr64, '  area=', grown, '  want=', want
    call chk('offset: area', grown, want, 0.5_real64)
  end subroutine case_offset

  real(real64) function loop_area(m) result(a)
    integer(int32), intent(in) :: m
    integer(int32) :: i
    a = 0.0_real64
    do i = 1, m
       a = a + bez_area2_green(sp(i), 256_int32)
    end do
    a = 0.5_real64 * abs(a)
  end function loop_area

  subroutine write_eps(name, m)
    character(len=*), intent(in) :: name
    integer(int32),   intent(in) :: m
    integer(int32) :: s2
    call ps_write_spans(trim(outdir) // '/' // name, sp, int(m, int64), name, &
                        [0.1_real64, 0.1_real64, 0.6_real64], .false., 0.4_real64, s2)
    if (s2 /= 0) then
       print '(A,A)', 'FAIL eps write ', name
       nfail = nfail + 1
    end if
  end subroutine write_eps

end program test_hobby
