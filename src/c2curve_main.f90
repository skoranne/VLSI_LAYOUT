! File   : c2curve_main.f90
! Purpose: C2CURVE.exe: curves of a DXF as C2 NURBS, and the comparison with PostScript paths.
!   db_dxf2oas IN.dxf X.oas --curvi IN.curvi
!   C2CURVE.exe IN.curvi [-tol dbu] [-round dbu] [-flat dbu] [-dxf OUT.dxf] [-dbu um] [-compare]
!          -tol     distance of the C2 curves from the shapes (default 0.25)
!          -round   radius for the corners (default 100; 0: refuse shapes with corners)
!          -flat    chord error of polygons (default 1)
!          -dxf     write one periodic SPLINE per loop
!          -compare size, accuracy, continuity and time against PostScript and Inkscape methods
program c2curve
  use, intrinsic :: iso_fortran_env, only: int32, int64, real32, real64
  use omp_lib, only: omp_get_wtime, omp_set_num_threads
  use NurbsCurveModule
  use C2NurbsModule
  use CurveReferenceModule
  implicit none
  type :: Chain
     type(BezSpan), allocatable :: q(:)
  end type Chain
  type(BezSpan), allocatable :: src(:)
  integer(int64), allocatable :: lfirst(:), pfirst(:)
  integer(int32), allocatable :: layer(:), poly(:,:)
  character(len=64), allocatable :: names(:)
  character(len=1024) :: arg, fin, dxf
  type(C2Set) :: c
  type(C2FitStat) :: st
  real(real64) :: tol, rounding, flat, dbu, t0, t1
  integer(int32) :: i
  integer(int64) :: k
  logical :: compare, ok
  tol = 0.25_real64; rounding = 100.0_real64; flat = 1.0_real64; dbu = 0.001_real64; compare = .false.; dxf = ''; fin = ''
  i = 1
  do while (i <= command_argument_count())
     call get_command_argument(i, arg)
     select case (arg)
     case ('-tol');     call value(tol)
     case ('-round');   call value(rounding)
     case ('-flat');    call value(flat)
     case ('-dbu');     call value(dbu)
     case ('-dxf');     i = i + 1; call get_command_argument(i, dxf)
     case ('-compare'); compare = .true.
     case default
        if (arg(1:1) == '-') call fail('unknown option '//trim(arg))
        fin = arg
     end select
     i = i + 1
  end do
  if (fin == '') call fail('usage: C2CURVE.exe IN.curvi [-tol t] [-round r] [-flat f] [-dbu um] [-dxf OUT] [-compare]')
  if (tol <= 0 .or. flat <= 0 .or. rounding < 0) call fail('-tol and -flat must be positive, -round not negative')
  call read_curvi(trim(fin))
  t0 = omp_get_wtime()
  call c2_fit(src, lfirst, tol, rounding, c, st)
  t1 = omp_get_wtime()
  if (st%status /= C2_OK) then
     write(arg, '(A,I0,A)') 'loop ', st%curve, ' (layer '//trim(names(layer(st%curve)))//'): '//c2_status_text(st%status)
     call fail(trim(arg))
  end if
  write(*, '(A,I0,A,I0,A,I0,A,I0,A,F8.4,A,F9.3,A)') 'C2 loops=', size(lfirst) - 1, ' spans=', c2_spans(c), ' bytes=', c2_bytes(c), &
       ' corners=', st%corners, ' max_error=', st%max_error, ' dbu  fit ', 1.0e3_real64 * (t1 - t0), ' ms'
  t0 = omp_get_wtime()
  call c2_flatten(c, flat, pfirst, poly)
  t1 = omp_get_wtime()
  write(*, '(A,I0,A,F9.3,A)') 'C2 polygon vertices=', size(poly, 2, kind=int64), '  flatten ', 1.0e3_real64 * (t1 - t0), ' ms'
  do i = 1, size(names)
     t0 = 0
     do k = 1, size(layer, kind=int64)
        if (layer(k) == i) t0 = t0 + c2_area(c, k)
     end do
     write(*, '(A,A,A,F24.3)') 'C2 layer ', trim(names(i)), ' area ', t0
  end do
  if (dxf /= '') then
     call c2_write_dxf(c, trim(dxf), names, layer, dbu, ok)
     if (.not. ok) call fail('cannot write '//trim(dxf))
  end if
  if (compare) call comparison()

contains

  subroutine fail(msg)
    character(len=*), intent(in) :: msg
    write(*, '(A)') 'ERROR: '//msg
    stop 1
  end subroutine fail

  subroutine value(x)
    real(real64), intent(out) :: x
    integer(int32) :: ios
    i = i + 1; call get_command_argument(i, arg); read(arg, *, iostat=ios) x
    if (ios /= 0) call fail('bad number '//trim(arg))
  end subroutine value

  !> The exact pieces written by db_dxf2oas --curvi.
  subroutine read_curvi(path)
    character(len=*), intent(in) :: path
    integer(int32) :: u, ios, p, nc, m, j, ns
    integer(int64) :: n, nl
    character(len=256) :: line
    character(len=8)   :: tag
    character(len=64), allocatable :: nm(:)
    real(real64), allocatable :: kn(:), x(:), y(:), w(:)
    type(BezSpan), allocatable :: sp(:), t(:)
    integer(int64), allocatable :: lf(:)
    integer(int32), allocatable :: la(:)
    open(newunit=u, file=path, action='read', status='old', iostat=ios)
    if (ios /= 0) call fail('cannot read '//path)
    allocate(src(1024), lfirst(1024), layer(1024), names(0)); n = 0; nl = 0
    read(u, '(A)', iostat=ios) line
    if (line /= 'CURVI v1') call fail(path//' is not a CURVI v1 file')
    do
       read(u, '(A)', iostat=ios) line
       if (ios /= 0) exit
       select case (line(1:2))
       case ('LA')
          allocate(nm(size(names) + 1))
          if (size(names) > 0) nm(1:size(names)) = names
          nm(size(names) + 1) = line(7:)
          call move_alloc(nm, names)
       case ('LO')
          if (nl + 1 == size(lfirst)) then
             lf = [lfirst, lfirst]; call move_alloc(lf, lfirst); la = [layer, layer]; call move_alloc(la, layer)
          end if
          nl = nl + 1; lfirst(nl) = n + 1; layer(nl) = size(names)
       case ('N ')
          read(line, *, iostat=ios) tag, p, nc
          if (ios /= 0) call fail('bad record '//trim(line))
          allocate(kn(p + nc + 1), x(nc), y(nc), w(nc))
          read(u, *, iostat=ios) tag, kn
          do j = 1, nc
             if (ios == 0) read(u, *, iostat=ios) tag, x(j), y(j), w(j)
          end do
          if (ios /= 0) call fail('bad knots or control points after '//trim(line))
          if (p > 3) call fail('degree above 3')
          call nurbs_to_beziers(p, nc, kn, x, y, w, nl, sp, ns)
          do while (n + ns > size(src))
             m = size(src); allocate(t(2 * m)); t(1:m) = src; call move_alloc(t, src)
          end do
          src(n + 1:n + ns) = sp(1:ns); n = n + ns
          deallocate(kn, x, y, w)
       end select
    end do
    close(u)
    lfirst = [lfirst(1:nl), n + 1]; layer = layer(1:nl)
    if (nl == 0) call fail('no loops in '//path)
  end subroutine read_curvi

  !> One thread for every method.
  subroutine comparison()
    integer(int32), parameter :: PS = 1, PSR = 2, SCH = 3, C2 = 4, NM = 4
    character(len=30), parameter :: LABEL(NM) = [character(len=30) :: 'PostScript arc segments', 'PostScript, arcs to tolerance', &
         'Schneider fit (Inkscape)', 'C2 NURBS']
    type(Chain), allocatable :: s(:), q(:,:), dense(:), dq(:)
    type(BezSpan), allocatable :: buf(:)
    real(real64), allocatable :: d(:,:), xy(:,:), pts(:,:)
    real(real64) :: e, r, tu, dk, a, b, tm(NM), ta(3), err(3)
    type(C2FitStat) :: fs
    type(C2Set) :: c1
    integer(int64) :: l, nl, n, nv(3), seg, v, bytes
    integer(int32) :: m, rep, reps, nc, sts
    nl = size(lfirst, kind=int64) - 1
    allocate(s(nl), q(nl, NM), dense(0), dq(0))
    do l = 1, nl
       call c2_round_corners(src(lfirst(l):lfirst(l + 1) - 1), rounding, s(l)%q, nc, sts)
    end do
    tm = 0
    call omp_set_num_threads(1)
    reps = 20
    t0 = omp_get_wtime()
    do rep = 1, reps
       do l = 1, nl
          call ps_path(s(l)%q, q(l, PS)%q)
       end do
    end do
    tm(PS) = (omp_get_wtime() - t0) / reps
    t0 = omp_get_wtime()
    do rep = 1, reps
       do l = 1, nl
          call ps_path_refined(s(l)%q, tol, q(l, PSR)%q)
       end do
    end do
    tm(PSR) = (omp_get_wtime() - t0) / reps
    do l = 1, nl
       call dense_loop(s(l)%q, tol / 8, d)
       t0 = omp_get_wtime()
       call schneider_fit(d, tol, buf, n)
       tm(SCH) = tm(SCH) + omp_get_wtime() - t0
       q(l, SCH)%q = buf(1:n)
    end do
    t0 = omp_get_wtime()
    do rep = 1, 5
       call c2_fit(src, lfirst, tol, rounding, c1, fs)
    end do
    tm(C2) = (omp_get_wtime() - t0) / 5
    do l = 1, nl
       call c2_to_bez(c1, l, q(l, C2)%q)
    end do
    ! every representation with its coordinates in the fixed point of the C2 set
    write(*, '(/,A,F6.3,A,F8.1,A)') 'curves within ', tol, ' dbu of the shapes with corners rounded to ', rounding, ' dbu; one thread'
    write(*, '(A30,6A14)') 'method', 'segments', 'bytes', 'max dev dbu', 'max kink rad', 'max dk 1/um', 'time ms'
    do m = 1, NM
       seg = 0; bytes = 0; e = 0; a = 0; b = 0
       do l = 1, nl
          if (m /= C2) call quantize(q(l, m)%q, c1%unit)
          call dense_loop(s(l)%q, min(tol / 50, 0.01_real64), d)
          e = max(e, chain_deviation(d, q(l, m)%q))
          call chain_jumps(q(l, m)%q, tu, dk); a = max(a, tu); b = max(b, dk)
          seg = seg + size(q(l, m)%q)
          bytes = bytes + 24 * count(q(l, m)%q%degree == 3) + 8 * count(q(l, m)%q%degree == 1)
       end do
       if (m == C2) bytes = c2_bytes(c1)
       write(*, '(A30,2I14,F14.4,2ES14.2,F14.4)') LABEL(m), seg, bytes, e, a, b / dbu, tm(m) * 1.0e3_real64
    end do
    ! polygons: PostScript methods on the refined path, which is as accurate as the C2 curves
    write(*, '(/,A,F6.3,A)') 'polygons, chord error ', flat, ' dbu (distance from the shapes, vertices not rounded); one thread'
    write(*, '(A30,4A14)') 'method', 'vertices', 'max dev dbu', 'time ms', 'Mvert/s'
    nv = 0; ta = 0; err = 0
    do m = 1, 2
       t0 = omp_get_wtime()
       do rep = 1, reps
          nv(m) = 0
          do l = 1, nl
             if (m == 1) call ps_flatten(q(l, PSR)%q, flat, xy, n)
             if (m == 2) call cairo_flatten(q(l, PSR)%q, flat, xy, n)
             nv(m) = nv(m) + n
          end do
       end do
       ta(m) = (omp_get_wtime() - t0) / reps
       do l = 1, nl
          if (m == 1) call ps_flatten(q(l, PSR)%q, flat, xy, n)
          if (m == 2) call cairo_flatten(q(l, PSR)%q, flat, xy, n)
          call dense_loop(s(l)%q, 0.01_real64, d); err(m) = max(err(m), polygon_deviation(d, xy(:, 1:n)))
       end do
    end do
    t0 = omp_get_wtime()
    do rep = 1, reps
       call c2_flatten(c1, flat, pfirst, poly)
    end do
    ta(3) = (omp_get_wtime() - t0) / reps
    call c2_flatten(c1, flat, pfirst, poly, sub=6)
    nv(3) = size(poly, 2, kind=int64)
    do l = 1, nl
       pts = poly(:, pfirst(l):pfirst(l + 1) - 1) / 64.0_real64
       call dense_loop(s(l)%q, 0.01_real64, d); err(3) = max(err(3), polygon_deviation(d, pts))
    end do
    do m = 1, 3
       write(*, '(A30,I14,F14.4,2F14.4)') trim(merge('Ghostscript steps   ', merge('cairo halving       ', 'C2 even density     ', m == 2), m == 1)), &
            nv(m), err(m), ta(m) * 1.0e3_real64, nv(m) / ta(m) / 1.0e6_real64
    end do
  end subroutine comparison
end program c2curve
