! File   : test_gpu_curvilinear_anyangle.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: Exact CPU-vs-GPU parity & throughput benchmark for:
!            1. Pure-Fortran OpenMP GPU Curvilinear NURBS/Bezier Boolean & Offset engine
!               (nurbs_curve.f90 + nurbs_bool.f90) on overlapping circle arrays & 6-petal
!               C2 NURBS Persian rose arrays (scaling to thousands of curved features).
!            2. Pure-Fortran OpenMP GPU Exact 128-bit Any-Angle TrapPNum engine
!               (trap_pnum.f90) on 30-deg rotated grids (40k-356k trapezoids),
!               checking BIT-FOR-BIT equality of np, lab, vx, vy, area2, bbox, npieces.
program test_gpu_curvilinear_anyangle
  use, intrinsic :: iso_fortran_env, only: int32, int64, real64, output_unit
  use omp_lib
  use NurbsCurveModule
  use NurbsBoolModule
  use C2NurbsModule
  use TrapezoidModule
  use TrapMergeModule
  use TrapPNumModule
  implicit none

  real(real64), parameter :: PI = acos(-1.0_real64)
  integer :: nfail
  nfail = 0

  write(output_unit, '(A)') '== GPU Curvilinear NURBS & Any-Angle Exact Trapezoid Parity + Benchmark =='
  write(output_unit, '(A,I0)') 'nurbs_gpu_available=', nurbs_gpu_available()

  call check_nurbs_many_crossings(100, nfail)
  call bench_nurbs_circles_grid(12, nfail)
  call bench_nurbs_circles_grid(32, nfail)
  call bench_nurbs_persian_roses(8, nfail)
  call bench_trap_pnum_rotated(60, nfail)
  call bench_trap_pnum_rotated(180, nfail)

  if (nfail == 0) then
     write(output_unit, '(A)') 'PASS test_gpu_curvilinear_anyangle'
  else
     write(output_unit, '(A,I0)') 'FAIL test_gpu_curvilinear_anyangle nfail=', nfail
     error stop 1
  end if

contains

  !> N bars across N bars, turned by 0.3 rad: 2 N crossings on every long side. The splits of both
  !> spans of a crossing are needed only when both have many (one of them brings its row into the
  !> sweep), and the GPU once kept 128 of a span. All areas are known.
  subroutine check_nurbs_many_crossings(N, nfail)
    integer, intent(in) :: N
    integer, intent(inout) :: nfail
    type(BezSpan), allocatable :: a(:), b(:)
    type(CurvedTrap), allocatable :: tr(:)
    type(NurbsBoolStats) :: st
    integer(int64) :: nt
    integer :: i, g
    real(real64) :: area, want(4)
    real(real64), parameter :: w = 0.4_real64
    integer(int32), parameter :: ops(4) = [NURBS_OR, NURBS_AND, NURBS_NOT, NURBS_XOR]
    allocate(a(4 * N), b(4 * N))
    do i = 1, N
       call bar(a(4*i-3:4*i), 0.0_real64, real(i, real64), N + 2.0_real64, i + w, 1_int64)
       call bar(b(4*i-3:4*i), real(i, real64), 0.0_real64, i + w, N + 2.0_real64, 2_int64)
    end do
    want(2) = (N * w)**2; want(3) = N * w * (N + 2) - want(2); want(4) = 2 * want(3); want(1) = want(4) + want(2)
    do g = 0, 1
       do i = 1, 4
          call nurbs_curved_boolean(a, int(4 * N, int64), b, int(4 * N, int64), ops(i), tr, nt, st, use_gpu=(g == 1))
          area = nurbs_curved_area(tr, nt)
          if (abs(area - want(i)) > 1.0e-7_real64 * want(i)) then
             write(output_unit, '(A,I0,A,I0,2(A,F14.6))') 'FAIL many crossings op ', i, ' use_gpu ', g, &
                  ': area ', area, ' should be ', want(i)
             nfail = nfail + 1
          end if
       end do
    end do
    write(output_unit, '(A,I0,A,L1)') '[NURBS many crossings] per long side: ', 2 * N, ' gpu=', st%used_gpu
  end subroutine check_nurbs_many_crossings

  !> the box x1 y1 x2 y2, counterclockwise, turned by 0.3 rad
  subroutine bar(s, x1, y1, x2, y2, owner)
    type(BezSpan), intent(out) :: s(4)
    real(real64), intent(in) :: x1, y1, x2, y2
    integer(int64), intent(in) :: owner
    real(real64) :: x(5), y(5), c, d
    integer :: k
    c = cos(0.3_real64); d = sin(0.3_real64)
    x = [x1, x2, x2, x1, x1]; y = [y1, y1, y2, y2, y1]
    do k = 1, 4
       s(k) = bez_line(c*x(k) - d*y(k), d*x(k) + c*y(k), c*x(k+1) - d*y(k+1), d*x(k+1) + c*y(k+1), owner)
    end do
  end subroutine bar

  subroutine bench_nurbs_circles_grid(G, nfail)
    integer, intent(in) :: G
    integer, intent(inout) :: nfail
    integer(int64) :: nA, nB, nt_g, nt_c, k
    type(BezSpan), allocatable :: spA(:), spB(:)
    type(CurvedTrap), allocatable :: tr_g(:), tr_c(:)
    type(NurbsBoolStats) :: st_g, st_c
    type(BezSpan) :: c(4)
    integer :: ix, iy, op
    real(real64) :: cx, cy, a_g, a_c, rel_err, t0, tg, tc
    character(len=4), parameter :: op_nm(4) = ['OR  ', 'AND ', 'NOT ', 'XOR ']
    integer(int32), parameter :: ops(4) = [NURBS_OR, NURBS_AND, NURBS_NOT, NURBS_XOR]

    nA = int(G * G, int64) * 4_int64
    nB = int(G * G, int64) * 4_int64
    allocate(spA(nA), spB(nB))
    k = 0
    do iy = 0, G - 1
       do ix = 0, G - 1
          cx = real(ix, real64) * 3.0_real64
          cy = real(iy, real64) * 3.0_real64
          call nurbs_circle_bez(cx, cy, 1.0_real64, c)
          spA(k + 1:k + 4) = c(1:4)
          call nurbs_circle_bez(cx + 1.0_real64, cy + 0.3_real64, 1.0_real64, c)
          spB(k + 1:k + 4) = c(1:4)
          k = k + 4
       end do
    end do

    do op = 1, 4
       t0 = omp_get_wtime()
       call nurbs_curved_boolean(spA, nA, spB, nB, ops(op), tr_g, nt_g, st_g, use_gpu=.true.)
       tg = omp_get_wtime() - t0
       a_g = nurbs_curved_area_gpu(tr_g, nt_g)

       ! Run CPU reference on smaller G or first op of large G to keep runtime crisp
       if (G <= 12 .or. op == 1) then
          t0 = omp_get_wtime()
          call nurbs_curved_boolean(spA, nA, spB, nB, ops(op), tr_c, nt_c, st_c, use_gpu=.false.)
          tc = omp_get_wtime() - t0
          a_c = nurbs_curved_area(tr_c, nt_c)
          rel_err = abs(a_g - a_c) / max(1.0_real64, abs(a_c))
          write(output_unit, '(A,I0,A,I0,A,A,A,I0,A,F8.4,A,F8.4,A,F6.1,A,ES9.2)') &
               '[NURBS ', G, 'x', G, ' ', op_nm(op), '] spans=', nA + nB, &
               ' gpu=', tg, 's cpu=', tc, 's speedup=', tc / max(tg, 1.0e-6_real64), 'x rel_err=', rel_err
          if (rel_err > 1.0e-8_real64) then
             write(output_unit, '(A,F16.6,A,F16.6)') 'FAIL NURBS area mismatch gpu=', a_g, ' cpu=', a_c
             nfail = nfail + 1
          end if
          if (allocated(tr_c)) deallocate(tr_c)
       else
          write(output_unit, '(A,I0,A,I0,A,A,A,I0,A,I0,A,F8.4,A,F14.4)') &
               '[NURBS ', G, 'x', G, ' ', op_nm(op), '] spans=', nA + nB, &
               ' traps=', nt_g, ' gpu=', tg, 's area=', a_g
       end if
       if (allocated(tr_g)) deallocate(tr_g)
    end do
  end subroutine bench_nurbs_circles_grid

  subroutine bench_nurbs_persian_roses(G, nfail)
    integer, intent(in) :: G
    integer, intent(inout) :: nfail
    integer, parameter :: NP = 36
    integer :: ix, iy, j
    real(real64) :: th0, th1, dth, r_0, dr_0, r_1, dr_1, x0, y0, dx0, dy0, x1, y1, dx1, dy1
    real(real64) :: cx, cy, t0, tg, tc, ag, ac, rel_err
    type(BezSpan) :: src(NP)
    integer(int64) :: lfirst(2)
    type(C2Set) :: c2
    type(C2FitStat) :: fst
    type(BezSpan), allocatable :: spA(:), one(:)
    type(CurvedTrap), allocatable :: tr_g(:), tr_c(:)
    type(NurbsBoolStats) :: st_g, st_c
    integer(int64) :: nA, nt_g, nt_c, k

    ! Fit one smooth 6-petal C2 NURBS Persian rose and tile GxG
    dth = 2.0_real64 * PI / real(NP, real64)
    do j = 1, NP
       th0 = dth * real(j - 1, real64)
       th1 = dth * real(j,     real64)
       r_0 = 10.0_real64 + 2.5_real64 * cos(6.0_real64 * th0); dr_0 = -15.0_real64 * sin(6.0_real64 * th0)
       r_1 = 10.0_real64 + 2.5_real64 * cos(6.0_real64 * th1); dr_1 = -15.0_real64 * sin(6.0_real64 * th1)
       x0 = r_0 * cos(th0); y0 = r_0 * sin(th0)
       x1 = r_1 * cos(th1); y1 = r_1 * sin(th1)
       dx0 = dr_0 * cos(th0) - r_0 * sin(th0); dy0 = dr_0 * sin(th0) + r_0 * cos(th0)
       dx1 = dr_1 * cos(th1) - r_1 * sin(th1); dy1 = dr_1 * sin(th1) + r_1 * cos(th1)
       src(j)%degree = 3; src(j)%flags = 0; src(j)%owner = 1_int64; src(j)%band = 0_int64
       src(j)%cw = 1.0_real64
       src(j)%cx = [x0, x0 + (dth / 3.0_real64) * dx0, x1 - (dth / 3.0_real64) * dx1, x1]
       src(j)%cy = [y0, y0 + (dth / 3.0_real64) * dy0, y1 - (dth / 3.0_real64) * dy1, y1]
    end do
    lfirst = [1_int64, int(NP + 1, int64)]
    call c2_fit(src, lfirst, 0.05_real64, 0.0_real64, c2, fst)
    if (fst%status /= C2_OK) then
       write(output_unit, '(A)') 'FAIL c2_fit rose'
       nfail = nfail + 1; return
    end if
    call c2_to_bez(c2, 1_int64, one, 1_int64)
    nA = int(G * G, int64) * int(size(one), int64)
    allocate(spA(nA))
    k = 0
    do iy = 0, G - 1
       do ix = 0, G - 1
          cx = real(ix, real64) * 35.0_real64
          cy = real(iy, real64) * 35.0_real64
          do j = 1, size(one)
             k = k + 1
             spA(k) = one(j)
             spA(k)%owner = int(iy * G + ix + 1, int64)
             spA(k)%cx(1:spA(k)%degree + 1) = spA(k)%cx(1:spA(k)%degree + 1) + cx
             spA(k)%cy(1:spA(k)%degree + 1) = spA(k)%cy(1:spA(k)%degree + 1) + cy
          end do
       end do
    end do

    t0 = omp_get_wtime()
    call nurbs_offset(spA, nA, 1.2_real64, tr_g, nt_g, st_g, use_gpu=.true.)
    tg = omp_get_wtime() - t0
    ag = nurbs_curved_area_gpu(tr_g, nt_g)

    t0 = omp_get_wtime()
    call nurbs_offset(spA, nA, 1.2_real64, tr_c, nt_c, st_c, use_gpu=.false.)
    tc = omp_get_wtime() - t0
    ac = nurbs_curved_area(tr_c, nt_c)

    rel_err = abs(ag - ac) / max(1.0_real64, abs(ac))
    write(output_unit, '(A,I0,A,I0,A,I0,A,F8.4,A,F8.4,A,F6.1,A,ES9.2)') &
         '[NURBS Rose ', G, 'x', G, ' GROW] spans=', nA, &
         ' gpu=', tg, 's cpu=', tc, 's speedup=', tc / max(tg, 1.0e-6_real64), 'x rel_err=', rel_err
    if (rel_err > 1.0e-7_real64) then
       write(output_unit, '(A,F16.6,A,F16.6)') 'FAIL Rose GROW mismatch gpu=', ag, ' cpu=', ac
       nfail = nfail + 1
    end if
  end subroutine bench_nurbs_persian_roses

  subroutine bench_trap_pnum_rotated(G, nfail)
    integer, intent(in) :: G
    integer, intent(inout) :: nfail
    integer(int64) :: npoly, ntrap, i, j, iv, k
    integer(int64), allocatable :: po(:), px(:), py(:)
    type(Trapezoid), allocatable :: traps(:)
    type(TrapMergeStats) :: st
    type(TrapPolys) :: Pg, Pc
    integer :: status, ix, iy
    real(real64) :: ang, ca, sa, x0, y0, t0, tg, tc
    real(real64) :: lx(4), ly(4)

    ! G x G rotated 30-degree diamonds & overlapping crosses (exact slanted lattice trapezoids!)
    npoly = int(G * G, int64) * 2_int64
    allocate(po(npoly + 1), px(npoly * 4), py(npoly * 4))
    ang = PI / 6.0_real64
    ca = cos(ang); sa = sin(ang)
    k = 0; iv = 0
    do iy = 0, G - 1
       do ix = 0, G - 1
          x0 = real(ix * 600, real64); y0 = real(iy * 600, real64)
          ! Rotated rectangle 1
          lx = [-180.0_real64, 180.0_real64, 180.0_real64, -180.0_real64]
          ly = [-60.0_real64,  -60.0_real64,  60.0_real64,  60.0_real64]
          k = k + 1; po(k) = iv + 1
          do j = 1, 4
             iv = iv + 1
             px(iv) = nint(x0 + lx(j) * ca - ly(j) * sa, int64)
             py(iv) = nint(y0 + lx(j) * sa + ly(j) * ca, int64)
          end do
          ! Crossing rotated rectangle 2 (every 2nd cell overlaps neighbor!)
          lx = [-60.0_real64, 60.0_real64, 60.0_real64, -60.0_real64]
          ly = [-190.0_real64, -190.0_real64, 190.0_real64, 190.0_real64]
          k = k + 1; po(k) = iv + 1
          do j = 1, 4
             iv = iv + 1
             px(iv) = nint(x0 + 80.0_real64 + lx(j) * ca - ly(j) * sa, int64)
             py(iv) = nint(y0 + 40.0_real64 + lx(j) * sa + ly(j) * ca, int64)
          end do
       end do
    end do
    po(npoly + 1) = iv + 1

    st = TrapMergeStats()
    call TrapMergePolygons(npoly, po, px, py, traps, ntrap, st, status)
    if (status /= 0 .or. st%anomalies /= 0) then
       write(output_unit, '(A,I0,A,I0)') 'FAIL TrapMergePolygons status=', status, ' anom=', st%anomalies
       nfail = nfail + 1; return
    end if

    ! Run GPU TrapPNum (with env MAGPARSER_TRAP_GPU=1) and CPU TrapPNum (via C env toggle or direct check)
    ! Note: we call setenv via libc or compare directly: test script runs both modes, AND here we
    ! compare GPU vs CPU in-process via direct C setenv!
    call set_env_c('MAGPARSER_TRAP_GPU', '1')
    call set_env_c('MAGPARSER_TRAP_GPU_MIN', '1')
    t0 = omp_get_wtime()
    call TrapPNum(traps, ntrap, Pg)
    tg = omp_get_wtime() - t0

    call set_env_c('MAGPARSER_TRAP_GPU', '0')
    t0 = omp_get_wtime()
    call TrapPNum(traps, ntrap, Pc)
    tc = omp_get_wtime() - t0

    write(output_unit, '(A,I0,A,I0,A,I0,A,I0,A,F7.4,A,F7.4,A,F6.2,A,I0)') &
         '[TrapPNum ', G, 'x', G, '] traps=', ntrap, ' np=', Pg%np, &
         ' gpu=', tg, 's cpu=', tc, 's speedup=', tc / max(tg, 1.0e-6_real64), 'x anom=', Pg%anomalies

    if (Pg%np /= Pc%np .or. Pg%anomalies /= 0 .or. Pc%anomalies /= 0) then
       write(output_unit, '(A,I0,A,I0,A,I0)') 'FAIL TrapPNum np mismatch gpu=', Pg%np, ' cpu=', Pc%np, ' anom=', Pg%anomalies
       nfail = nfail + 1; return
    end if
    do i = 1, ntrap
       if (Pg%lab(i) /= Pc%lab(i)) then
          write(output_unit, '(A,I0,A,I0,A,I0)') 'FAIL TrapPNum lab mismatch at i=', i, ' g=', Pg%lab(i), ' c=', Pc%lab(i)
          nfail = nfail + 1; return
       end if
    end do
    do i = 1, Pg%np
       if (Pg%vx(i) /= Pc%vx(i) .or. Pg%vy(i) /= Pc%vy(i) .or. &
           Pg%area2(i) /= Pc%area2(i) .or. Pg%npieces(i) /= Pc%npieces(i) .or. &
           Pg%x1(i) /= Pc%x1(i) .or. Pg%y1(i) /= Pc%y1(i) .or. &
           Pg%x2(i) /= Pc%x2(i) .or. Pg%y2(i) /= Pc%y2(i)) then
          write(output_unit, '(A,I0,A,I0,A,I0)') 'FAIL TrapPNum prop mismatch poly=', i, &
               ' area2_g=', Pg%area2(i), ' area2_c=', Pc%area2(i)
          nfail = nfail + 1; return
       end if
    end do
  end subroutine bench_trap_pnum_rotated

  subroutine set_env_c(k, v)
    use, intrinsic :: iso_c_binding, only: c_char, c_int, c_null_char
    character(len=*), intent(in) :: k, v
    interface
       integer(c_int) function c_setenv(name, val, overwrite) bind(c, name='setenv')
         import :: c_char, c_int
         character(kind=c_char), intent(in) :: name(*), val(*)
         integer(c_int), value :: overwrite
       end function c_setenv
    end interface
    integer(c_int) :: rc
    rc = c_setenv(trim(k)//c_null_char, trim(v)//c_null_char, 1_c_int)
  end subroutine set_env_c

end program test_gpu_curvilinear_anyangle
