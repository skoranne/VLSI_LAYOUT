! File   : test_morph_band_xor.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: Self-checking morphology / XOR / render-band identity regression:
!            ((GROW X BY a) - (SHRINK X BY a)) XOR RENDER_BAND(dX, a) == 0
!          where RENDER_BAND(dX, a) sweeps a pen of halfwidth `a` independently around
!          the closed boundary loop(s) of X (outer CCW and inner CW hole loops).
!
!          Tests:
!            1-4. Rectilinear shapes (square, L-shape, ring with hole, narrow-tooth comb
!                 whose teeth vanish under SHRINK) with exact square pen [-a, a]^2:
!                 exact XOR area2 == 0 and 0 trapezoids.
!            5.   30-degree rotated square with circular pen of radius a (MORPH_ROUND).
!            6.   5-petal Persian rose r(theta) = R0 + A*cos(5*theta) (smooth concavities).
!            7.   8-petal deep Persian rose r(theta) = R0 + A*cos(8*theta) with valleys
!                 narrower than 2*a (GROW bridges valleys) and tight petals (SHRINK pinches).
!            8.   Curvilinear C2 NURBS Persian rose (c2_fit -> C2Set): verified both in
!                 TrapMorph (c2_flatten -> GROW/SHRINK/NOT/XOR vs round-pen band) AND in
!                 NurbsBoolModule (nurbs_offset(+a)/(-a) vs independent stroked Bezier ribbon).
program test_morph_band_xor
  use, intrinsic :: iso_fortran_env, only: int32, int64, real64, output_unit
  use, intrinsic :: iso_c_binding, only: c_int64_t, c_ptr
  use TrapezoidModule
  use TrapMergeModule
  use TrapPNumModule
  use TrapMorphModule
  use TrapOutCapiModule
  use NurbsCurveModule
  use NurbsBoolModule
  use C2NurbsModule
  implicit none

  real(real64), parameter :: PI = acos(-1.0_real64)
  integer :: nfail
  nfail = 0

  write(output_unit, '(A)') '== Morphology / Band-Render / XOR Identity Suite =='
  write(output_unit, '(A)') '   Identity: ((GROW X BY a) - (SHRINK X BY a)) XOR RENDER_BAND(dX, a) == 0'

  ! 1-4: Rectilinear exact square-pen tests (must be bit-exact zero XOR)
  call TrapMorphSetCorner(2, 64)
  call case_rect_square(nfail)
  call case_rect_lshape(nfail)
  call case_rect_ring_with_hole(nfail)
  call case_rect_narrow_comb(nfail)

  ! 5-8: All-angle & Persian rose round-pen tests (MORPH_ROUND)
  call TrapMorphSetCorner(MORPH_ROUND, 64)
  call case_rotated_square_round(nfail)
  call case_persian_rose_5(nfail)
  call case_persian_rose_8_deep(nfail)
  call case_persian_rose_with_hole(nfail)

  ! 9: Curvilinear C2 NURBS Persian rose (TrapMorph + native NurbsBoolModule)
  call case_c2_nurbs_persian_rose(nfail)

  if (nfail == 0) then
     write(output_unit, '(A)') 'test_morph_band_xor: PASS'
  else
     write(output_unit, '(A,I0)') 'test_morph_band_xor: FAIL nfail=', nfail
     error stop 1
  end if

contains

  integer(int64) function area2_of(t, n) result(a2)
    type(Trapezoid), intent(in) :: t(:)
    integer(int64),  intent(in) :: n
    type(TrapPolys) :: P
    if (n <= 0) then
       a2 = 0; return
    end if
    call TrapPNum(t, n, P)
    a2 = sum(P%area2(1:P%np))
  end function area2_of

  !> Extract exact polygon vertices of canonical trapezoid set `t(1:n)` for feeding into
  !> TrapBooleanPolygons.
  subroutine traps_to_polys(t, n, np, po, px, py)
    type(Trapezoid), intent(in) :: t(:)
    integer(int64),  intent(in) :: n
    integer(int64),  intent(out) :: np
    integer(int64), allocatable, intent(out) :: po(:), px(:), py(:)
    integer(c_int64_t) :: cstat(8)
    type(c_ptr) :: h
    integer(int64) :: nv
    if (n <= 0) then
       np = 0; allocate(po(1), px(1), py(1)); po(1) = 1; px(1) = 0; py(1) = 0
       return
    end if
    cstat = 0
    h = ldb_trapset_polys(n, t, cstat)
    np = ldb_trapset_polys_count(h, nv)
    allocate(po(np + 1), px(max(nv, 1_int64)), py(max(nv, 1_int64)))
    call ldb_trapset_polys_get(h, po, px, py)
    call ldb_trapset_polys_free(h)
  end subroutine traps_to_polys

  !> Exact Boolean (TOP_NOT, TOP_XOR, ...) between two canonical trapezoid sets.
  subroutine trap_bool_op(tA, nA, tB, nB, op, out_t, out_n, status)
    type(Trapezoid), intent(in) :: tA(:), tB(:)
    integer(int64),  intent(in) :: nA, nB
    integer(int32),  intent(in) :: op
    type(Trapezoid), allocatable, intent(out) :: out_t(:)
    integer(int64),  intent(out) :: out_n
    integer,         intent(out) :: status
    integer(int64) :: npA, npB
    integer(int64), allocatable :: poA(:), xA(:), yA(:), poB(:), xB(:), yB(:)
    type(TrapList) :: res(1)
    type(TrapMergeStats) :: st
    call traps_to_polys(tA, nA, npA, poA, xA, yA)
    call traps_to_polys(tB, nB, npB, poB, xB, yB)
    st = TrapMergeStats()
    call TrapBooleanPolygons(npA, poA, xA, yA, npB, poB, xB, yB, 1, [op], res, st, status)
    out_n = res(1)%n
    if (out_n > 0) then
       call move_alloc(res(1)%t, out_t)
    else
       allocate(out_t(0))
    end if
  end subroutine trap_bool_op

  !> Render boundary band with an exact square pen [-a, a]^2 around oriented loops
  !> (valid for rectilinear loops: every segment expands to [min-a, max+a] x [min-a, max+a]).
  subroutine render_square_pen_band(nloop, loff, lx, ly, a, band, nband, status)
    integer(int64), intent(in) :: nloop, loff(:), lx(:), ly(:), a
    type(Trapezoid), allocatable, intent(out) :: band(:)
    integer(int64), intent(out) :: nband
    integer, intent(out) :: status
    integer(int64) :: l, j, jp, m, a0, np, ip, iv, x1, y1, x2, y2
    integer(int64), allocatable :: po(:), px(:), py(:)
    type(TrapMergeStats) :: st
    np = 0
    do l = 1, nloop
       np = np + (loff(l + 1) - loff(l))
    end do
    allocate(po(np + 1), px(max(4_int64 * np, 1_int64)), py(max(4_int64 * np, 1_int64)))
    ip = 0; iv = 0
    do l = 1, nloop
       a0 = loff(l); m = loff(l + 1) - a0
       do j = 0, m - 1
          jp = mod(j + 1, m)
          x1 = min(lx(a0 + j), lx(a0 + jp)) - a
          x2 = max(lx(a0 + j), lx(a0 + jp)) + a
          y1 = min(ly(a0 + j), ly(a0 + jp)) - a
          y2 = max(ly(a0 + j), ly(a0 + jp)) + a
          ip = ip + 1; po(ip) = iv + 1
          px(iv + 1:iv + 4) = [x1, x2, x2, x1]
          py(iv + 1:iv + 4) = [y1, y1, y2, y2]
          iv = iv + 4
       end do
    end do
    po(ip + 1) = iv + 1
    st = TrapMergeStats()
    call TrapMergePolygons(ip, po, px, py, band, nband, st, status)
    if (st%anomalies /= 0) status = max(status, 1)
  end subroutine render_square_pen_band

  !> Independent boundary band rendered by sweeping a circular pen of radius `a` (discretized as
  !> a regular `npen`-gon) along every edge of every closed boundary loop (stroke quad + vertex disk).
  subroutine render_round_pen_band(nloop, loff, lx, ly, a, npen, band, nband, status)
    integer(int64), intent(in) :: nloop, loff(:), lx(:), ly(:), a
    integer,        intent(in) :: npen
    type(Trapezoid), allocatable, intent(out) :: band(:)
    integer(int64), intent(out) :: nband
    integer,        intent(out) :: status
    integer(int64) :: l, j, jp, m, a0, nseg_tot, np, nv, ip, iv, k
    integer(int64) :: x0, y0, x1, y1, ox, oy
    real(real64) :: dx, dy, elen, nx, ny, ang
    integer(int64), allocatable :: po(:), px(:), py(:), dkx(:), dky(:)
    type(TrapMergeStats) :: st

    nseg_tot = 0
    do l = 1, nloop
       nseg_tot = nseg_tot + (loff(l + 1) - loff(l))
    end do
    np = 2_int64 * nseg_tot
    nv = nseg_tot * (4_int64 + int(npen, int64))
    allocate(po(np + 1), px(max(nv, 1_int64)), py(max(nv, 1_int64)))
    allocate(dkx(npen), dky(npen))
    do k = 1, npen
       ang = 2.0_real64 * PI * real(k - 1, real64) / real(npen, real64)
       dkx(k) = nint(real(a, real64) * cos(ang), int64)
       dky(k) = nint(real(a, real64) * sin(ang), int64)
    end do

    ip = 0; iv = 0
    do l = 1, nloop
       a0 = loff(l); m = loff(l + 1) - a0
       do j = 0, m - 1
          jp = mod(j + 1, m)
          x0 = lx(a0 + j);  y0 = ly(a0 + j)
          x1 = lx(a0 + jp); y1 = ly(a0 + jp)
          dx = real(x1 - x0, real64); dy = real(y1 - y0, real64)
          elen = hypot(dx, dy)
          if (elen > 0.0_real64) then
             nx = dy / elen; ny = -dx / elen
             ox = nint(real(a, real64) * nx, int64)
             oy = nint(real(a, real64) * ny, int64)
             ip = ip + 1; po(ip) = iv + 1
             px(iv + 1:iv + 4) = [x0 - ox, x1 - ox, x1 + ox, x0 + ox]
             py(iv + 1:iv + 4) = [y0 - oy, y1 - oy, y1 + oy, y0 + oy]
             iv = iv + 4
          end if
          ip = ip + 1; po(ip) = iv + 1
          do k = 1, npen
             px(iv + k) = x0 + dkx(k)
             py(iv + k) = y0 + dky(k)
          end do
          iv = iv + int(npen, int64)
       end do
    end do
    po(ip + 1) = iv + 1
    st = TrapMergeStats()
    call TrapMergePolygons(ip, po, px, py, band, nband, st, status)
    if (st%anomalies /= 0) status = max(status, 1)
  end subroutine render_round_pen_band

  !> Core verification driver for ((GROW X BY a) - (SHRINK X BY a)) XOR RENDER_BAND(dX, a).
  subroutine check_morph_band_identity(name, X, nX, a, round_pen, exact_zero, thin_k, max_rel, nfail)
    character(len=*), intent(in) :: name
    type(Trapezoid),  intent(in) :: X(:)
    integer(int64),   intent(in) :: nX, a, thin_k
    logical,          intent(in) :: round_pen, exact_zero
    real(real64),     intent(in) :: max_rel
    integer,          intent(inout) :: nfail

    type(Trapezoid), allocatable :: G(:), S(:), Shell(:), Band(:), Diff(:), Thin(:)
    integer(int64) :: nG, nS, nShell, nBand, nDiff, nThin, nloop
    integer(int64), allocatable :: loff(:), lx(:), ly(:)
    type(TrapMorphStats) :: msG, msS, msT
    integer :: stG, stS, stSh, stB, stX, stT
    integer(int64) :: aX, aG, aS, aSh, aB, aD
    real(real64) :: rel

    call TrapMorph(X, nX, a, a, a, a, .false., G, nG, msG, stG)
    call TrapMorph(X, nX, a, a, a, a, .true.,  S, nS, msS, stS)
    call trap_bool_op(G, nG, S, nS, TOP_NOT, Shell, nShell, stSh)

    call TrapBoundaryLoops(X, nX, nloop, loff, lx, ly)
    if (round_pen) then
       call render_round_pen_band(nloop, loff, lx, ly, a, 64, Band, nBand, stB)
    else
       call render_square_pen_band(nloop, loff, lx, ly, a, Band, nBand, stB)
    end if

    call trap_bool_op(Shell, nShell, Band, nBand, TOP_XOR, Diff, nDiff, stX)

    aX  = area2_of(X, nX)
    aG  = area2_of(G, nG)
    aS  = area2_of(S, nS)
    aSh = area2_of(Shell, nShell)
    aB  = area2_of(Band, nBand)
    aD  = area2_of(Diff, nDiff)
    rel = real(aD, real64) / max(real(aB, real64), 1.0_real64)

    ! Check ASSERT_THIN (shrinking XOR residual by thin_k vanishes -> no feature >= 2*thin_k)
    nThin = 0; stT = 0
    if (.not. exact_zero .and. nDiff > 0) then
       call TrapMorph(Diff, nDiff, thin_k, thin_k, thin_k, thin_k, .true., Thin, nThin, msT, stT)
    end if

    write(output_unit, '(A,A26,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,ES9.2,A,I0)') &
         '  ', name, ' a=', a, ' area2(X/G/S/Sh/Band/XOR)=', aX, '/', aG, '/', aS, '/', aSh, '/', aB, '/', aD, &
         ' rel=', rel, ' thin_rem=', nThin

    if (stG /= 0 .or. stS /= 0 .or. stSh /= 0 .or. stB /= 0 .or. stX /= 0 .or. stT /= 0) then
       write(output_unit, '(A,A,6(1X,I0))') 'FAIL status ', trim(name), stG, stS, stSh, stB, stX, stT
       nfail = nfail + 1
       return
    end if
    if (aG < aX .or. aS > aX) then
       write(output_unit, '(A,A)') 'FAIL monotonicity ', trim(name)
       nfail = nfail + 1
    end if
    if (exact_zero) then
       if (aSh /= aG - aS .or. aD /= 0_int64 .or. nDiff /= 0_int64) then
          write(output_unit, '(A,A,A,I0,A,I0,A,I0)') 'FAIL exact XOR /= 0: ', trim(name), &
               ' aSh-(aG-aS)=', aSh - (aG - aS), ' aD=', aD, ' nDiff=', nDiff
          nfail = nfail + 1
       end if
    else
       ! Check S subset G (aSh == aG - aS up to tiny snap rounding) and XOR vs rendered band
       if (abs(real(aSh - (aG - aS), real64)) / max(real(aB, real64), 1.0_real64) > 1.0e-4_real64) then
          write(output_unit, '(A,A,A,I0)') 'FAIL S-not-in-G gap: ', trim(name), ' aSh-(aG-aS)=', aSh - (aG - aS)
          nfail = nfail + 1
       end if
       if (rel > max_rel .or. nThin /= 0_int64) then
          write(output_unit, '(A,A,A,ES10.3,A,ES10.3,A,I0)') 'FAIL curved XOR bound: ', trim(name), &
               ' rel=', rel, ' max_rel=', max_rel, ' thin_rem=', nThin
          nfail = nfail + 1
       end if
    end if
  end subroutine check_morph_band_identity

  ! ------------------------------------------------------------------ Cases 1-4: Rectilinear
  subroutine case_rect_square(nfail)
    integer, intent(inout) :: nfail
    type(Trapezoid), allocatable :: X(:)
    integer(int64) :: nX, po(2), px(4), py(4)
    type(TrapMergeStats) :: st
    integer :: status
    po = [1_int64, 5_int64]
    px = [0_int64, 2000_int64, 2000_int64, 0_int64]
    py = [0_int64, 0_int64, 2000_int64, 2000_int64]
    call TrapMergePolygons(1_int64, po, px, py, X, nX, st, status)
    call check_morph_band_identity('rect_square', X, nX, 250_int64, .false., .true., 1_int64, 0.0_real64, nfail)
  end subroutine case_rect_square

  subroutine case_rect_lshape(nfail)
    integer, intent(inout) :: nfail
    type(Trapezoid), allocatable :: X(:)
    integer(int64) :: nX, po(2), px(6), py(6)
    type(TrapMergeStats) :: st
    integer :: status
    po = [1_int64, 7_int64]
    px = [0_int64, 3000_int64, 3000_int64, 1200_int64, 1200_int64, 0_int64]
    py = [0_int64, 0_int64, 1200_int64, 1200_int64, 3000_int64, 3000_int64]
    call TrapMergePolygons(1_int64, po, px, py, X, nX, st, status)
    call check_morph_band_identity('rect_lshape', X, nX, 200_int64, .false., .true., 1_int64, 0.0_real64, nfail)
  end subroutine case_rect_lshape

  subroutine case_rect_ring_with_hole(nfail)
    integer, intent(inout) :: nfail
    type(Trapezoid), allocatable :: A(:), B(:), X(:)
    integer(int64) :: nA, nB, nX, po(2), px(4), py(4)
    type(TrapMergeStats) :: st
    integer :: status
    po = [1_int64, 5_int64]
    px = [0_int64, 4000_int64, 4000_int64, 0_int64]
    py = [0_int64, 0_int64, 4000_int64, 4000_int64]
    call TrapMergePolygons(1_int64, po, px, py, A, nA, st, status)
    px = [1200_int64, 2800_int64, 2800_int64, 1200_int64]
    py = [1200_int64, 1200_int64, 2800_int64, 2800_int64]
    call TrapMergePolygons(1_int64, po, px, py, B, nB, st, status)
    call trap_bool_op(A, nA, B, nB, TOP_NOT, X, nX, status)
    call check_morph_band_identity('rect_ring_hole', X, nX, 150_int64, .false., .true., 1_int64, 0.0_real64, nfail)
  end subroutine case_rect_ring_with_hole

  subroutine case_rect_narrow_comb(nfail)
    integer, intent(inout) :: nfail
    ! Spine height 1000 + 3 narrow teeth of width 200 separated by gaps of 200; a = 150 > 200/2
    ! so SHRINK completely annihilates all teeth AND GROW completely bridges all gaps!
    type(Trapezoid), allocatable :: X(:)
    integer(int64) :: nX, po(5), px(16), py(16)
    type(TrapMergeStats) :: st
    integer :: status
    po = [1_int64, 5_int64, 9_int64, 13_int64, 17_int64]
    ! spine [0, 1400] x [0, 1000]
    px(1:4)   = [0_int64, 1400_int64, 1400_int64, 0_int64]
    py(1:4)   = [0_int64, 0_int64, 1000_int64, 1000_int64]
    ! 3 teeth of width 200, gap 200, height 800
    px(5:8)   = [200_int64, 400_int64, 400_int64, 200_int64]
    py(5:8)   = [1000_int64, 1000_int64, 1800_int64, 1800_int64]
    px(9:12)  = [600_int64, 800_int64, 800_int64, 600_int64]
    py(9:12)  = [1000_int64, 1000_int64, 1800_int64, 1800_int64]
    px(13:16) = [1000_int64, 1200_int64, 1200_int64, 1000_int64]
    py(13:16) = [1000_int64, 1000_int64, 1800_int64, 1800_int64]
    call TrapMergePolygons(4_int64, po, px, py, X, nX, st, status)
    call check_morph_band_identity('rect_narrow_comb_pinch', X, nX, 150_int64, .false., .true., 1_int64, 0.0_real64, nfail)
  end subroutine case_rect_narrow_comb

  ! ------------------------------------------------------------------ Cases 5-7: All-angle / Persian Rose
  subroutine case_rotated_square_round(nfail)
    integer, intent(inout) :: nfail
    type(Trapezoid), allocatable :: X(:)
    integer(int64) :: nX, po(2), px(4), py(4), k
    real(real64) :: c, s, rx(4), ry(4), th
    type(TrapMergeStats) :: st
    integer :: status
    th = 30.0_real64 * PI / 180.0_real64
    c = cos(th); s = sin(th)
    rx = [-10000.0_real64, 10000.0_real64, 10000.0_real64, -10000.0_real64]
    ry = [-10000.0_real64, -10000.0_real64, 10000.0_real64, 10000.0_real64]
    do k = 1, 4
       px(k) = nint(c * rx(k) - s * ry(k), int64)
       py(k) = nint(s * rx(k) + c * ry(k), int64)
    end do
    po = [1_int64, 5_int64]
    call TrapMergePolygons(1_int64, po, px, py, X, nX, st, status)
    call check_morph_band_identity('rot30_square_round', X, nX, 1500_int64, .true., .false., 10_int64, 5.0e-4_real64, nfail)
  end subroutine case_rotated_square_round

  subroutine make_persian_rose(r0, amp, n_petals, n_verts, X, nX)
    real(real64),   intent(in) :: r0, amp
    integer,        intent(in) :: n_petals, n_verts
    type(Trapezoid), allocatable, intent(out) :: X(:)
    integer(int64), intent(out) :: nX
    integer(int64), allocatable :: po(:), px(:), py(:)
    integer :: k
    real(real64) :: th, rad
    type(TrapMergeStats) :: st
    integer :: status
    allocate(po(2), px(n_verts), py(n_verts))
    po = [1_int64, int(n_verts + 1, int64)]
    do k = 1, n_verts
       th = 2.0_real64 * PI * real(k - 1, real64) / real(n_verts, real64)
       rad = r0 + amp * cos(real(n_petals, real64) * th)
       px(k) = nint(rad * cos(th), int64)
       py(k) = nint(rad * sin(th), int64)
    end do
    call TrapMergePolygons(1_int64, po, px, py, X, nX, st, status)
    if (status /= 0 .or. st%anomalies /= 0) error stop 'make_persian_rose failed'
  end subroutine make_persian_rose

  subroutine case_persian_rose_5(nfail)
    integer, intent(inout) :: nfail
    type(Trapezoid), allocatable :: X(:)
    integer(int64) :: nX
    call make_persian_rose(50000.0_real64, 18000.0_real64, 5, 360, X, nX)
    call check_morph_band_identity('persian_rose_5petal', X, nX, 3000_int64, .true., .false., 15_int64, 5.0e-4_real64, nfail)
  end subroutine case_persian_rose_5

  subroutine case_persian_rose_8_deep(nfail)
    integer, intent(inout) :: nfail
    ! Deep 8-petal Persian rose: minimum valley radius = 25000, maximum tip radius = 75000.
    ! Test a = 6000 (valley curvature exceeded), a = 12000 (opposite petals bridge across
    ! concave valleys in GROW while SHRINK pinches petals), and a = 26000 (SHRINK vanishes!).
    type(Trapezoid), allocatable :: X(:)
    integer(int64) :: nX
    call make_persian_rose(50000.0_real64, 25000.0_real64, 8, 480, X, nX)
    call check_morph_band_identity('persian_rose_8_deep_a6k', X, nX, 6000_int64, .true., .false., 25_int64, 5.0e-4_real64, nfail)
    call check_morph_band_identity('persian_rose_8_bridge_12k', X, nX, 12000_int64, .true., .false., 40_int64, 5.0e-4_real64, nfail)
    call check_morph_band_identity('persian_rose_8_vanish_26k', X, nX, 26000_int64, .true., .false., 60_int64, 5.0e-4_real64, nfail)
  end subroutine case_persian_rose_8_deep

  subroutine case_persian_rose_with_hole(nfail)
    integer, intent(inout) :: nfail
    ! 6-petal Persian rose minus concentric circular hole (exercises both outer CCW and inner CW
    ! curved boundaries simultaneously).
    type(Trapezoid), allocatable :: Outer(:), Hole(:), X(:)
    integer(int64) :: nO, nH, nX
    integer :: status
    call make_persian_rose(55000.0_real64, 16000.0_real64, 6, 360, Outer, nO)
    call make_persian_rose(20000.0_real64, 0.0_real64, 1, 180, Hole, nH)
    call trap_bool_op(Outer, nO, Hole, nH, TOP_NOT, X, nX, status)
    if (status /= 0) error stop 'case_persian_rose_with_hole build failed'
    call check_morph_band_identity('persian_rose_6_with_hole', X, nX, 2500_int64, .true., .false., 15_int64, 5.0e-4_real64, nfail)
  end subroutine case_persian_rose_with_hole

  ! ------------------------------------------------------------------ Case 8: Curvilinear C2 NURBS Persian Rose
  subroutine case_c2_nurbs_persian_rose(nfail)
    integer, intent(inout) :: nfail
    integer, parameter :: NP = 48
    real(real64), parameter :: R0 = 50.0_real64, AMP = 14.0_real64, A_UM = 2.5_real64
    type(BezSpan) :: src(NP)
    type(BezSpan), allocatable :: sp(:), band_sp(:), emptyB(:)
    type(C2Set) :: c2
    type(C2FitStat) :: fst
    integer(int64) :: lfirst(2), nsp, nG, nS, nB, nb_sp, i, nv
    integer(int64), allocatable :: pfirst(:), po(:), px(:), py(:)
    integer(int32), allocatable :: xy(:,:)
    type(CurvedTrap), allocatable :: tG(:), tS(:), tB(:)
    type(NurbsBoolStats) :: bsG, bsS, bsB
    type(Trapezoid), allocatable :: X(:)
    integer(int64) :: nX
    type(TrapMergeStats) :: mst
    integer :: k, status
    real(real64) :: th0, th1, dth, r_0, dr_0, r_1, dr_1
    real(real64) :: x0, y0, dx0, dy0, x1, y1, dx1, dy1
    real(real64) :: aG, aS, aSh, aB, rel

    ! Build G1/C1 Hermite cubic Bezier loop of smooth 6-petal Persian rose r(th)=R0+AMP*cos(6*th)
    dth = 2.0_real64 * PI / real(NP, real64)
    do k = 1, NP
       th0 = dth * real(k - 1, real64)
       th1 = dth * real(k,     real64)
       r_0 = R0 + AMP * cos(6.0_real64 * th0); dr_0 = -6.0_real64 * AMP * sin(6.0_real64 * th0)
       r_1 = R0 + AMP * cos(6.0_real64 * th1); dr_1 = -6.0_real64 * AMP * sin(6.0_real64 * th1)
       x0 = r_0 * cos(th0); y0 = r_0 * sin(th0)
       x1 = r_1 * cos(th1); y1 = r_1 * sin(th1)
       dx0 = dr_0 * cos(th0) - r_0 * sin(th0); dy0 = dr_0 * sin(th0) + r_0 * cos(th0)
       dx1 = dr_1 * cos(th1) - r_1 * sin(th1); dy1 = dr_1 * sin(th1) + r_1 * cos(th1)
       src(k)%degree = 3; src(k)%flags = 0; src(k)%owner = 1_int64; src(k)%band = 0_int64
       src(k)%cw = 1.0_real64
       src(k)%cx = [x0, x0 + (dth / 3.0_real64) * dx0, x1 - (dth / 3.0_real64) * dx1, x1]
       src(k)%cy = [y0, y0 + (dth / 3.0_real64) * dy0, y1 - (dth / 3.0_real64) * dy1, y1]
    end do
    lfirst = [1_int64, int(NP + 1, int64)]
    call c2_fit(src, lfirst, 0.05_real64, 0.0_real64, c2, fst)
    if (fst%status /= C2_OK) then
       write(output_unit, '(A,A)') 'FAIL c2_fit persian rose: ', c2_status_text(fst%status)
       nfail = nfail + 1
       return
    end if

    ! 8a. Native curvilinear NurbsBoolModule: Area(GROW(X,a)) - Area(SHRINK(X,a)) == Area(RENDER_BAND(dX,a))
    call c2_to_bez(c2, 1_int64, sp, 1_int64)
    nsp = size(sp, kind=int64)
    call nurbs_offset(sp, nsp, +A_UM, tG, nG, bsG, use_gpu=.false.)
    call nurbs_offset(sp, nsp, -A_UM, tS, nS, bsS, use_gpu=.false.)
    call build_nurbs_pen_band(sp, nsp, A_UM, band_sp, nb_sp)
    allocate(emptyB(0))
    call nurbs_curved_boolean(band_sp, nb_sp, emptyB, 0_int64, NURBS_NONZERO, tB, nB, bsB, use_gpu=.false.)
    aG  = nurbs_curved_area(tG, nG)
    aS  = nurbs_curved_area(tS, nS)
    aSh = aG - aS
    aB  = nurbs_curved_area(tB, nB)
    rel = abs(aSh - aB) / max(aB, 1.0_real64)
    write(output_unit, '(A,I0,A,F10.2,A,F10.2,A,F10.2,A,F10.2,A,ES9.2)') &
         '  c2_nurbs_6petal_native spans=', nsp, ' A(G/S/G-S/Band)=', aG, '/', aS, '/', aSh, '/', aB, ' rel=', rel
    if (rel > 1.0e-5_real64) then
       write(output_unit, '(A,ES10.3)') 'FAIL c2_nurbs_6petal_native area mismatch rel=', rel
       nfail = nfail + 1
    end if

    ! 8b. Flatten exact C2 NURBS Persian rose at 1000 dbu/um -> full TrapMorph + XOR vs round-pen band!
    call c2_flatten(c2, 0.01_real64, pfirst, xy)
    nv = pfirst(2) - pfirst(1)
    allocate(po(2), px(nv), py(nv))
    po = [1_int64, nv + 1]
    do i = 1, nv
       px(i) = nint(real(xy(1, i), real64) * 1000.0_real64, int64)
       py(i) = nint(real(xy(2, i), real64) * 1000.0_real64, int64)
    end do
    mst = TrapMergeStats()
    call TrapMergePolygons(1_int64, po, px, py, X, nX, mst, status)
    call check_morph_band_identity('c2_nurbs_6petal_flat_xor', X, nX, 2500_int64, .true., .false., 15_int64, 5.0e-4_real64, nfail)
  end subroutine case_c2_nurbs_persian_rose

  !> Build independent circular-pen stroked ribbon band (outer +a and inner -a quadratic offsets
  !> joined at endpoints, plus circular pen disks at span joints) directly from Bezier spans.
  subroutine build_nurbs_pen_band(sp, nsp, a, band_sp, nb_sp)
    type(BezSpan), intent(in) :: sp(:)
    integer(int64), intent(in) :: nsp
    real(real64),   intent(in) :: a
    type(BezSpan), allocatable, intent(out) :: band_sp(:)
    integer(int64), intent(out) :: nb_sp
    integer(int64) :: i, s, nsub, cap
    type(BezSpan) :: sub, off_p, off_m, c1, c2, rev_m, circ(4)
    real(real64) :: t0, t1, x0, y0, px0, py0, px1, py1, mx0, my0, mx1, my1, a2
    cap = nsp * 24_int64 + 16_int64
    allocate(band_sp(cap))
    nb_sp = 0
    do i = 1, nsp
       nsub = merge(1_int64, 4_int64, sp(i)%degree == 1)
       do s = 1, nsub
          t0 = real(s - 1, real64) / real(nsub, real64)
          t1 = real(s,     real64) / real(nsub, real64)
          call bez_subspan(sp(i), t0, t1, sub)
          call offset_bez_hermite(sub, +a, off_p)
          call offset_bez_hermite(sub, -a, off_m)
          call bez_eval(off_p, 0.0_real64, px0, py0); call bez_eval(off_p, 1.0_real64, px1, py1)
          call bez_eval(off_m, 0.0_real64, mx0, my0); call bez_eval(off_m, 1.0_real64, mx1, my1)
          c1 = bez_line(px1, py1, mx1, my1)
          rev_m = bez_reverse(off_m)
          c2 = bez_line(mx0, my0, px0, py0)
          a2 = bez_area2_gl(off_p) + bez_area2_gl(c1) + bez_area2_gl(rev_m) + bez_area2_gl(c2)
          if (a2 < 0.0_real64) then
             band_sp(nb_sp + 1) = bez_reverse(off_p)
             band_sp(nb_sp + 2) = bez_reverse(c2)
             band_sp(nb_sp + 3) = off_m
             band_sp(nb_sp + 4) = bez_reverse(c1)
          else
             band_sp(nb_sp + 1) = off_p
             band_sp(nb_sp + 2) = c1
             band_sp(nb_sp + 3) = rev_m
             band_sp(nb_sp + 4) = c2
          end if
          nb_sp = nb_sp + 4
       end do
       call bez_eval(sp(i), 0.0_real64, x0, y0)
       call nurbs_circle_bez(x0, y0, a, circ)
       band_sp(nb_sp + 1:nb_sp + 4) = circ(1:4)
       nb_sp = nb_sp + 4
    end do
  end subroutine build_nurbs_pen_band

  pure subroutine offset_bez_hermite(b, d, off)
    type(BezSpan), intent(in)  :: b
    real(real64),  intent(in)  :: d
    type(BezSpan), intent(out) :: off
    real(real64) :: x0, y0, dx0, dy0, l0, nx0, ny0
    real(real64) :: x1, y1, dx1, dy1, l1, nx1, ny1
    real(real64) :: xm, ym, dxm, dym, lm, nxm, nym
    real(real64) :: p0x, p0y, pmx, pmy, p2x, p2y
    off = b
    call bez_eval_deriv(b, 0.0_real64, x0, y0, dx0, dy0)
    call bez_eval_deriv(b, 1.0_real64, x1, y1, dx1, dy1)
    l0 = max(hypot(dx0, dy0), 1.0e-30_real64)
    l1 = max(hypot(dx1, dy1), 1.0e-30_real64)
    nx0 = dy0 / l0; ny0 = -dx0 / l0
    nx1 = dy1 / l1; ny1 = -dx1 / l1
    p0x = x0 + d * nx0; p0y = y0 + d * ny0
    p2x = x1 + d * nx1; p2y = y1 + d * ny1
    if (b%degree == 1) then
       off%cx(1:2) = [p0x, p2x]; off%cy(1:2) = [p0y, p2y]
       return
    end if
    call bez_eval_deriv(b, 0.5_real64, xm, ym, dxm, dym)
    lm = max(hypot(dxm, dym), 1.0e-30_real64)
    nxm = dym / lm; nym = -dxm / lm
    pmx = xm + d * nxm; pmy = ym + d * nym
    off%degree = 2; off%flags = 0; off%cw = 1.0_real64
    off%cx(1:3) = [p0x, 2.0_real64 * pmx - 0.5_real64 * (p0x + p2x), p2x]
    off%cy(1:3) = [p0y, 2.0_real64 * pmy - 0.5_real64 * (p0y + p2y), p2y]
  end subroutine offset_bez_hermite

end program test_morph_band_xor
