! File   : trap_morph.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: Exact any-angle morphological operations (GROW / SHRINK / SIZE) on canonical
!          trapezoid sets (TrapezoidModule).
!
! Algorithm (Minkowski collar duality):
!   1. Extract unbridged oriented boundary loops of A (outer CCW, holes CW) via TrapPNum +
!      ldb_trapset_loops (db/trap_out.cpp). Every vertex lies on the integer lattice.
!   2. Build the boundary collar C in parallel over loops:
!      - Every boundary edge e = (p -> q) emits its offset quad (p, q, q', p') where
!        o = nint(d * n_out) (GROW) or nint(d * n_in) (SHRINK) and p' = p+o, q' = q+o except
!        at diverging corners, where p' / q' is the corner point shared with the next edge.
!      - At a diverging corner (convex for GROW, reflex for SHRINK) the two adjacent offset
!        quads end/start at one shared rounded point: the miter point m when the turning angle
!        is <= 90 deg; for sharper corners both offset edges are extended by d to p1, p2 and the
!        triangle (v, p1, p2) closes the cut (KLayout Region.sized(d) mode=2, the default).
!      - Anisotropic 4-directional (E, N, W, S) uses the exact support function of [-W,E]x[-S,N].
!   3. Resolve exact topology via TrapBooleanPolygons:
!      - GROW(A, d)   = A OR  C   (guarantees A <= GROW(A, d), zero self-intersection artifacts)
!      - SHRINK(A, d) = A NOT C   (guarantees SHRINK(A, d) <= A, pinches/disappearances exact)
!
! Non-polymorphic POD/SoA throughout (no class(...), no allocatable components in hot loops).
module TrapMorphModule
  use, intrinsic :: iso_fortran_env, only: int32, int64, real64
  use, intrinsic :: iso_c_binding
  use omp_lib
  use TrapezoidModule
  use TrapOutCapiModule
  use TrapMergeModule
  use TrapPNumModule
  implicit none
  private

  public :: TrapMorph, TrapMorphStats, TrapBoundaryLoops, TrapMorphPair, TrapMorphPairScale
  public :: TrapMorphSetCorner, TrapMorphGetCorner, TrapMorphCollar, morph_contour

  !> Corner policy of isotropic GROW/SHRINK at diverging corners (PIC extension):
  !>   0..5  KLayout Region.sized modes (see mode_f): miter up to the mode's threshold turn
  !>         (45/45/90/135/168.6/178.9 degrees), beyond it the corner is cut at f*d along each
  !>         offset edge (f = 0, 0.414, 1, 2.414, 10, 100); 2 is the default
  !>   6     round: circular join, morph_nseg segments per full circle
  integer, parameter, public :: MORPH_ROUND = 6
  integer, save :: morph_mode = 2
  integer, save :: morph_nseg = 64

  type :: TrapMorphStats
     integer(int64) :: loops = 0, collar_polys = 0, out_traps = 0, anomalies = 0
     real(real64) :: t_loops = 0.0_real64, t_collar = 0.0_real64, t_bool = 0.0_real64, t_total = 0.0_real64
  end type TrapMorphStats


contains

  subroutine TrapMorphSetCorner(mode, nseg)
    integer, intent(in) :: mode, nseg
    morph_mode = max(0, min(MORPH_ROUND, mode))
    morph_nseg = max(8, nseg)
  end subroutine TrapMorphSetCorner

  subroutine TrapMorphGetCorner(mode, nseg)
    integer, intent(out) :: mode, nseg
    mode = morph_mode; nseg = morph_nseg
  end subroutine TrapMorphGetCorner

  !> KLayout Region.sized corner modes (measured black-box against KLayout 0.28): a convex corner
  !> turning by more than the mode's threshold is cut; the cut runs between the points at
  !> f*d along each offset edge beyond its offset vertex (f = 0, tan 22.5, 1, tan 67.5, 10, 100
  !> for modes 0..5); the threshold is 2*atan(f) (mode 0: 45 degrees, a plain bevel).
  pure real(real64) function mode_f(m) result(f)
    integer, intent(in) :: m
    select case (m)
    case (0);     f = 0.0_real64
    case (1);     f = 0.41421356237309503_real64
    case (2);     f = 1.0_real64
    case (3);     f = 2.4142135623730949_real64
    case (4);     f = 10.0_real64
    case default; f = 100.0_real64
    end select
  end function mode_f

  !> cos of the bevel threshold turn angle of corner mode m (0..5)
  pure real(real64) function mode_cos(m) result(c)
    integer, intent(in) :: m
    if (m == 0) then
       c = cos(0.25_real64 * 3.14159265358979323846_real64)
    else
       c = cos(2.0_real64 * atan(mode_f(m)))
    end if
  end function mode_cos

  !> number of arc segments of a round join turning by acos(dot)
  pure integer(int64) function round_segs(dot, nseg) result(k)
    real(real64), intent(in) :: dot
    integer, intent(in) :: nseg
    real(real64) :: phi
    phi = acos(max(-1.0_real64, min(1.0_real64, dot)))
    k = max(1_int64, int(ceiling(phi * real(nseg, real64) / (2.0_real64 * 3.14159265358979323846_real64) - 1.0e-9_real64), int64))
  end function round_segs

  !> scale (optional, default 1): the input is first magnified by `scale` (exactly: loop and
  !> polygon vertices are multiplied after the micro-ear filter, which works on the input grid),
  !> and the result is on the `scale`-times finer grid. dE..dS are in units of that finer grid.
  !> drop_kinks (optional, default .false.): also drop snap kinks (see drop_micro_ears). Used only on the
  !> fused ops' own finer-grid intermediate, never on a layer as given: there KLayout (and the exact sizing of
  !> that lattice polygon) builds the cut from the kink too, and the single steps must agree with it.
  subroutine TrapMorph(traps, ntrap, dE, dN, dW, dS, is_shrink, out_traps, out_n, st, status, scale, drop_kinks)
    type(Trapezoid), intent(in) :: traps(:)
    integer(int64), intent(in) :: ntrap, dE, dN, dW, dS
    logical, intent(in) :: is_shrink
    type(Trapezoid), allocatable, intent(out) :: out_traps(:)
    integer(int64), intent(out) :: out_n
    type(TrapMorphStats), intent(out) :: st
    integer, intent(out) :: status
    integer(int64), intent(in), optional :: scale
    logical, intent(in), optional :: drop_kinks
    logical :: kinks
    logical :: contour
    integer(int64) :: ks

    type(TrapPolys) :: P
    integer(c_int64_t) :: cstat(8)
    type(c_ptr) :: hloops, hpolys
    integer(int64) :: nloop, nlvert, npA, nvA, npC
    integer(int64), allocatable :: loff(:), lx(:), ly(:), poA(:), xA(:), yA(:)
    integer(int64), allocatable :: poC(:), xC(:), yC(:)
    integer(int32) :: ops(1)
    type(TrapList) :: res(1)
    type(TrapMergeStats) :: bst
    real(real64) :: t0, t1, t2

    st = TrapMorphStats()
    status = 0
    out_n = 0
    t0 = omp_get_wtime()
    ks = 1
    if (present(scale)) ks = max(scale, 1_int64)
    kinks = .false.
    if (present(drop_kinks)) kinks = drop_kinks
    if (ks > 1 .and. dE == 0 .and. dN == 0 .and. dW == 0 .and. dS == 0) then
       status = 2                                  ! a pure magnification is not a morph
       allocate(out_traps(0))
       return
    end if

    if (ntrap <= 0) then
       allocate(out_traps(0))
       st%t_total = omp_get_wtime() - t0
       return
    end if
    if (dE == 0 .and. dN == 0 .and. dW == 0 .and. dS == 0) then
       allocate(out_traps(ntrap))
       out_traps(1:ntrap) = traps(1:ntrap)
       out_n = ntrap
       st%out_traps = ntrap
       st%t_total = omp_get_wtime() - t0
       return
    end if
    if (dE < 0 .or. dN < 0 .or. dW < 0 .or. dS < 0) then
       status = 2
       allocate(out_traps(0))
       return
    end if

    ! 1. Canonical PNUM + unbridged oriented boundary loops + exact polygons of A (zero-copy Trapezoid)
    call TrapPNum(traps, ntrap, P)
    st%anomalies = st%anomalies + P%anomalies
    cstat = 0
    hloops = ldb_trapset_loops(ntrap, traps, P%lab, P%np, cstat)
    st%anomalies = st%anomalies + cstat(1)
    nloop = ldb_trapset_polys_count(hloops, nlvert)
    allocate(loff(nloop + 1), lx(max(nlvert, 1_int64)), ly(max(nlvert, 1_int64)))
    call ldb_trapset_polys_get(hloops, loff, lx, ly)
    call ldb_trapset_polys_free(hloops)
    contour = morph_contour(dE, dN, dW, dS)
    if (.not. contour) then
       cstat = 0
       hpolys = ldb_trapset_polys(ntrap, traps, cstat)
       st%anomalies = st%anomalies + cstat(7)
       npA = ldb_trapset_polys_count(hpolys, nvA)
       allocate(poA(npA + 1), xA(max(nvA, 1_int64)), yA(max(nvA, 1_int64)))
       call ldb_trapset_polys_get(hpolys, poA, xA, yA)
       call ldb_trapset_polys_free(hpolys)
       xA = xA * ks; yA = yA * ks                  ! exact magnification onto the finer grid
    end if
    t1 = omp_get_wtime()
    st%t_loops = t1 - t0
    st%loops = nloop

    ! 2. Collar polygons (or offset contours)
    call TrapMorphCollar(nloop, loff, lx, ly, dE, dN, dW, dS, is_shrink, ks, kinks, npC, poC, xC, yC)
    t2 = omp_get_wtime()
    st%t_collar = t2 - t1
    st%collar_polys = npC
    if (contour) then
       bst = TrapMergeStats()
       call TrapMergePolygons(npC, poC, xC, yC, res(1)%t, res(1)%n, bst, status, oriented=.true., op=TOP_POSITIVE)
       deallocate(poC, xC, yC)
       st%anomalies = st%anomalies + bst%anomalies
       st%t_bool = omp_get_wtime() - t2
       st%t_total = omp_get_wtime() - t0
       if (status /= 0) then
          allocate(out_traps(0)); out_n = 0
          return
       end if
       out_n = res(1)%n
       st%out_traps = out_n
       if (out_n > 0) then
          call move_alloc(res(1)%t, out_traps)
       else
          allocate(out_traps(0))
       end if
       return
    end if

    ! 3. Exact Boolean: GROW = A OR C, SHRINK = A NOT C
    if (is_shrink) then
       ops(1) = TOP_NOT
    else
       ops(1) = TOP_OR
    end if
    bst = TrapMergeStats()
    call TrapBooleanPolygons(npA, poA, xA, yA, npC, poC, xC, yC, 1, ops, res, bst, status)
    deallocate(poA, xA, yA, poC, xC, yC)
    st%anomalies = st%anomalies + bst%anomalies
    st%t_bool = omp_get_wtime() - t2
    st%t_total = omp_get_wtime() - t0

    if (status /= 0) then
       allocate(out_traps(0))
       out_n = 0
       return
    end if
    out_n = res(1)%n
    st%out_traps = out_n
    if (out_n > 0) then
       call move_alloc(res(1)%t, out_traps)
    else
       allocate(out_traps(0))
    end if
  end subroutine TrapMorph

  !> Does this morph use offset contours (TrapMorphCollar)? Corner modes other than the default (KLayout
  !> mode 2), and mode 2 with MAGPARSER_MORPH_CONTOUR=1, use the oriented offset-contour path (PIC
  !> extension); mode 2 keeps the validated collar path.
  logical function morph_contour(dE, dN, dW, dS)
    integer(int64), intent(in) :: dE, dN, dW, dS
    morph_contour = dE == dN .and. dN == dW .and. dW == dS
    if (morph_contour) morph_contour = morph_mode /= 2 .or. use_contour()
  end function morph_contour

  !> The polygons C of GROW(A) = A OR C, SHRINK(A) = A NOT C, from the boundary loops of A (or of some of
  !> its polygons: the collar of A is the collar of its polygons together). With morph_contour the polygons
  !> are oriented offset contours, and the result is their region of positive winding, without A.
  !> The loops are simplified (drop_micro_ears) and magnified by ks first, and are freed.
  subroutine TrapMorphCollar(nloop, loff, lx, ly, dE, dN, dW, dS, is_shrink, ks, kinks, npC, poC, xC, yC)
    integer(int64), intent(in) :: nloop, dE, dN, dW, dS, ks
    integer(int64), allocatable, intent(inout) :: loff(:), lx(:), ly(:)
    logical, intent(in) :: is_shrink, kinks
    integer(int64), intent(out) :: npC
    integer(int64), allocatable, intent(out) :: poC(:), xC(:), yC(:)
    integer(int64), allocatable :: cnt_p(:), cnt_v(:), off_p(:), off_v(:), ktx(:), kty(:)
    integer(int64) :: l, nvC, nkt, it
    integer :: cmode, cnseg
    logical :: iso
    cmode = morph_mode; cnseg = morph_nseg
    call drop_micro_ears(nloop, loff, lx, ly, kinks, nkt, ktx, kty)
    if (ks > 1) then                               ! exact magnification onto the finer grid
       lx = lx * ks; ly = ly * ks
       ktx(1:3 * nkt) = ktx(1:3 * nkt) * ks; kty(1:3 * nkt) = kty(1:3 * nkt) * ks
    end if
    iso = (dE == dN .and. dN == dW .and. dW == dS)
    if (morph_contour(dE, dN, dW, dS)) then
       ! 2'. Isotropic offset as oriented offset contours (one per loop, joins per corner mode)
       !     resolved with the positive winding rule (KLayout-style sizing): no union of
       !     per-edge quads, so the offset edges carry no rounding zig-zags.
       ! (the micro-ear / kink triangles of drop_micro_ears are within 1 unit; the contour path
       !  offsets the simplified loops only)
       allocate(cnt_v(max(nloop, 1_int64)), xC(1), yC(1))
       cnt_v = 0
       !$omp parallel do schedule(dynamic, 256)
       do l = 1, nloop
          call loop_contour(lx, ly, loff(l), loff(l + 1) - 1, dE, is_shrink, cmode, cnseg, cnt_v(l), &
               xC, yC, 0_int64, .false.)
       end do
       !$omp end parallel do
       allocate(off_v(nloop + 1))
       off_v(1) = 0
       do l = 1, nloop
          off_v(l + 1) = off_v(l) + cnt_v(l)
       end do
       nvC = off_v(nloop + 1)
       deallocate(xC, yC)
       allocate(poC(nloop + 1), xC(max(nvC, 1_int64)), yC(max(nvC, 1_int64)))
       !$omp parallel do schedule(dynamic, 256)
       do l = 1, nloop
          call loop_contour(lx, ly, loff(l), loff(l + 1) - 1, dE, is_shrink, cmode, cnseg, cnt_v(l), &
               xC, yC, off_v(l), .true.)
       end do
       !$omp end parallel do
       ! loops that degenerate to < 3 points are dropped
       npC = 0
       block
         integer(int64) :: w, k
         w = 0
         do l = 1, nloop
            if (cnt_v(l) >= 3) then
               npC = npC + 1
               poC(npC) = w + 1
               do k = 1, cnt_v(l)
                  xC(w + k) = xC(off_v(l) + k); yC(w + k) = yC(off_v(l) + k)
               end do
               w = w + cnt_v(l)
            end if
         end do
         poC(npC + 1) = w + 1
       end block
       deallocate(loff, lx, ly, cnt_v, off_v)
       return
    end if

    allocate(cnt_p(max(nloop, 1_int64)), cnt_v(max(nloop, 1_int64)))
    cnt_p = 0; cnt_v = 0
    !$omp parallel do schedule(dynamic, 256)
    do l = 1, nloop
       call loop_collar_count(lx, ly, loff(l), loff(l + 1) - 1, dE, dN, dW, dS, iso, is_shrink, &
            cnt_p(l), cnt_v(l))
    end do
    !$omp end parallel do

    allocate(off_p(nloop + 1), off_v(nloop + 1))
    off_p(1) = 0; off_v(1) = 0
    do l = 1, nloop
       off_p(l + 1) = off_p(l) + cnt_p(l)
       off_v(l + 1) = off_v(l) + cnt_v(l)
    end do
    npC = off_p(nloop + 1)
    nvC = off_v(nloop + 1)
    allocate(poC(npC + nkt + 1), xC(max(nvC + 3 * nkt, 1_int64)), yC(max(nvC + 3 * nkt, 1_int64)))
    if (npC > 0) then
       !$omp parallel do schedule(dynamic, 256)
       do l = 1, nloop
          if (cnt_p(l) > 0) call loop_collar_fill(lx, ly, loff(l), loff(l + 1) - 1, dE, dN, dW, dS, &
               iso, is_shrink, off_p(l), off_v(l), poC, xC, yC)
       end do
       !$omp end parallel do
    end if
    do it = 1, nkt                                 ! the triangles of the dropped snap kinks
       poC(npC + it) = nvC + 3 * (it - 1) + 1
       xC(nvC + 3 * (it - 1) + 1:nvC + 3 * it) = ktx(3 * it - 2:3 * it)
       yC(nvC + 3 * (it - 1) + 1:nvC + 3 * it) = kty(3 * it - 2:3 * it)
    end do
    npC = npC + nkt; nvC = nvC + 3 * nkt
    poC(npC + 1) = nvC + 1
    deallocate(loff, lx, ly, cnt_p, cnt_v, off_p, off_v)
  end subroutine TrapMorphCollar

  !> Remove "micro ears" from the boundary loops used to build the collar: a vertex whose two
  !> edges are both at most 2 dbu long, turn by more than 90 deg (a spike: e1.e2 < 0) and whose
  !> ear triangle is a minimal lattice triangle (|cross| <= 1, area 1/2 dbu^2). Gentle turns of a
  !> 1-dbu staircase (rounded tips) are real geometry and are kept. Trapezoid snap rounding leaves such 1-dbu jogs where a
  !> slanted edge crosses a horizontal trapezoid cut; their edge directions are meaningless, but a
  !> miter or mode-2 cut built from them reaches up to 1.4 d (KLayout's merge does not keep them).
  !> Only the collar is built from the simplified loops; A itself stays exact.
  !> With kinks = .true. (only the fused ops' finer-grid intermediate) snap kinks are dropped as well.
  subroutine drop_micro_ears(nloop, loff, lx, ly, kinks, nkt, ktx, kty)
    integer(int64), intent(in) :: nloop
    logical, intent(in) :: kinks
    integer(int64), intent(inout) :: loff(:), lx(:), ly(:)
    integer(int64), intent(out) :: nkt
    integer(int64), allocatable, intent(inout) :: ktx(:), kty(:)
    integer(int64) :: l, a, m, i, k, w, ax, ay, bx, by, cx, cy, e1x, e1y, e2x, e2y, s1, s2
    integer(int64), allocatable :: tx(:), ty(:)
    logical :: changed, ear, kink
    w = 0
    nkt = 0
    if (.not. allocated(ktx)) allocate(ktx(48), kty(48))
    do l = 1, nloop
       a = loff(l); m = loff(l + 1) - a
       allocate(tx(m), ty(m))
       tx(1:m) = lx(a:a + m - 1); ty(1:m) = ly(a:a + m - 1)
       changed = .true.
       do while (changed .and. m > 3)
          changed = .false.
          k = 0
          do i = 1, m
             ! candidate tx(i) with neighbours: previous kept vertex and next original one
             if (k > 0) then
                ax = tx(k); ay = ty(k)
             else
                ax = tx(m); ay = ty(m)
             end if
             bx = tx(i); by = ty(i)
             cx = tx(mod(i, m) + 1); cy = ty(mod(i, m) + 1)
             e1x = bx - ax; e1y = by - ay; e2x = cx - bx; e2y = cy - by
             block
               real(real64) :: rs1, rs2, rdot, rcr
               rs1 = real(e1x, real64)**2 + real(e1y, real64)**2
               rs2 = real(e2x, real64)**2 + real(e2y, real64)**2
               rdot = real(e1x, real64) * real(e2x, real64) + real(e1y, real64) * real(e2y, real64)
               rcr  = real(e1x, real64) * real(e2y, real64) - real(e1y, real64) * real(e2x, real64)
               ear = (abs(e1x) <= 2_int64 .and. abs(e1y) <= 2_int64 .and. &
                      abs(e2x) <= 2_int64 .and. abs(e2y) <= 2_int64)
               if (ear) then
                  s1 = e1x * e1x + e1y * e1y; s2 = e2x * e2x + e2y * e2y
                  ear = s1 <= 4 .and. s2 <= 4 .and. abs(e1x * e2y - e1y * e2x) <= 1 .and. e1x * e2x + e1y * e2y < 0
               end if
               kink = kinks .and. ((rs1 <= rs2 / 16.0_real64 .and. rs2 >= 100.0_real64) .or. &
                      (rs2 <= rs1 / 16.0_real64 .and. rs1 >= 100.0_real64)) .and. rdot > 0.0_real64
               if (kink) then
                  kink = 2.0_real64 * abs(rcr) <= sqrt(rs1 * rs2) .and. &
                         rcr**2 <= real(cx - ax, real64)**2 + real(cy - ay, real64)**2
               end if
             end block
             if (m - (i - 1 - k) > 3 .and. (ear .or. kink)) then
                changed = .true.          ! drop tx(i); the dropped triangle goes into the collar
                if (3 * (nkt + 1) > size(ktx)) call grow_i64(ktx, kty, 6 * (nkt + 1))
                ktx(3 * nkt + 1) = ax; kty(3 * nkt + 1) = ay
                ktx(3 * nkt + 2) = bx; kty(3 * nkt + 2) = by
                ktx(3 * nkt + 3) = cx; kty(3 * nkt + 3) = cy
                nkt = nkt + 1
             else
                k = k + 1; tx(k) = bx; ty(k) = by
             end if
          end do
          m = k
       end do
       loff(l) = w + 1
       lx(w + 1:w + m) = tx(1:m); ly(w + 1:w + m) = ty(1:m)
       w = w + m
       deallocate(tx, ty)
    end do
    loff(nloop + 1) = w + 1
  end subroutine drop_micro_ears

  subroutine grow_i64(x, y, n)
    integer(int64), allocatable, intent(inout) :: x(:), y(:)
    integer(int64), intent(in) :: n
    integer(int64), allocatable :: t(:)
    allocate(t(n)); t(1:size(x)) = x; call move_alloc(t, x)
    allocate(t(n)); t(1:size(y)) = y; call move_alloc(t, y)
  end subroutine grow_i64

  !> Exact oriented boundary loops of a canonical trapezoid set (outer CCW, holes CW), unbridged,
  !> CSR with 1-based offsets: loop l is (lx(i), ly(i)), i = loff(l) .. loff(l+1)-1. Used by the
  !> MAGPARSER_OAS_LOOPS test export, so a reference tool sees the exact union without having to
  !> merge the trapezoids itself (KLayout's merge moves sub-dbu ears and gaps by up to 1 dbu).
  subroutine TrapBoundaryLoops(traps, ntrap, nloop, loff, lx, ly)
    type(Trapezoid), intent(in) :: traps(:)
    integer(int64), intent(in) :: ntrap
    integer(int64), intent(out) :: nloop
    integer(int64), allocatable, intent(out) :: loff(:), lx(:), ly(:)
    type(TrapPolys) :: P
    integer(c_int64_t) :: cstat(8)
    type(c_ptr) :: h
    integer(int64) :: nlvert
    nloop = 0
    if (ntrap <= 0) then
       allocate(loff(1), lx(1), ly(1)); loff(1) = 1
       return
    end if
    call TrapPNum(traps, ntrap, P)
    cstat = 0
    h = ldb_trapset_loops(ntrap, traps, P%lab, P%np, cstat)
    nloop = ldb_trapset_polys_count(h, nlvert)
    allocate(loff(nloop + 1), lx(max(nlvert, 1_int64)), ly(max(nlvert, 1_int64)))
    call ldb_trapset_polys_get(h, loff, lx, ly)
    call ldb_trapset_polys_free(h)
  end subroutine TrapBoundaryLoops

  !> Grid refinement of a fused OVERUNDER / UNDEROVER: the largest power of two <= kmax such that
  !> the magnified input plus the intermediate's reach (<= 2d) stays inside K_SAFE_COORD.
  function TrapMorphPairScale(traps, ntrap, d, kmax) result(k)
    use ExactPredicatesModule, only: K_SAFE_COORD
    type(Trapezoid), intent(in) :: traps(:)
    integer(int64), intent(in) :: ntrap, d, kmax
    integer(int64) :: k, i, x1, y1, x2, y2, m
    m = 0
    do i = 1, ntrap
       call trap_mbr(traps(i), x1, y1, x2, y2)
       m = max(m, abs(x1), abs(y1), abs(x2), abs(y2))
    end do
    m = m + 2 * abs(d) + 4
    k = 1
    do while (2 * k <= kmax .and. 2 * k * m <= K_SAFE_COORD)
       k = 2 * k
    end do
  end function TrapMorphPairScale

  !> Fused two-step morphology with a k-times finer intermediate (isotropic, d >= 0):
  !>   shrink_first = .false.: OVERUNDER  (closing) = SHRINK(GROW(A, d), d)
  !>   shrink_first = .true. : UNDEROVER  (opening) = GROW(SHRINK(A, d), d)
  !> The plain chain snap-rounds the intermediate to the dbu grid, and the second step amplifies
  !> that rounding: a sub-dbu gap closed by the rounded GROW becomes a bridge 2d wide after the
  !> SHRINK, and the rounded direction of a short intermediate edge is offset by d. Here A is
  !> magnified exactly by k, both steps run on the fine grid (distance k*d), and only the final
  !> result is rounded back (vertices to the nearest dbu, then one snap-rounded union), so the
  !> intermediate's rounding error shrinks k-fold. k = 1 is the plain chain.
  subroutine TrapMorphPair(traps, ntrap, d, shrink_first, k, out_traps, out_n, st, status)
    type(Trapezoid), intent(in) :: traps(:)
    integer(int64), intent(in) :: ntrap, d, k
    logical, intent(in) :: shrink_first
    type(Trapezoid), allocatable, intent(out) :: out_traps(:)
    integer(int64), intent(out) :: out_n
    type(TrapMorphStats), intent(out) :: st
    integer, intent(out) :: status
    type(Trapezoid), allocatable :: t1(:), t2(:)
    type(TrapMorphStats) :: s1, s2
    integer(int64) :: n1, n2, dk, np, nv, h2, i
    integer(int64), allocatable :: po(:), px(:), py(:)
    integer(int64) :: poB(1), xB(1), yB(1)
    integer(c_int64_t) :: cstat(8)
    type(c_ptr) :: hp
    integer(int32) :: ops(1)
    type(TrapList) :: res(1)
    type(TrapMergeStats) :: bst
    real(real64) :: t0, tb

    st = TrapMorphStats(); status = 0; out_n = 0
    t0 = omp_get_wtime()
    if (d < 0 .or. k < 1) then
       status = 2; allocate(out_traps(0)); return
    end if
    if (ntrap <= 0 .or. d == 0) then
       allocate(out_traps(max(ntrap, 0_int64)))
       if (ntrap > 0) out_traps(1:ntrap) = traps(1:ntrap)
       out_n = max(ntrap, 0_int64); st%out_traps = out_n
       return
    end if
    dk = d * k
    call TrapMorph(traps, ntrap, dk, dk, dk, dk, shrink_first, t1, n1, s1, status, scale=k)
    if (status /= 0) then
       allocate(out_traps(0)); return
    end if
    call TrapMorph(t1, n1, dk, dk, dk, dk, .not. shrink_first, t2, n2, s2, status, drop_kinks = .true.)
    deallocate(t1)
    st%loops = s1%loops + s2%loops
    st%collar_polys = s1%collar_polys + s2%collar_polys
    st%anomalies = s1%anomalies + s2%anomalies
    st%t_loops = s1%t_loops + s2%t_loops
    st%t_collar = s1%t_collar + s2%t_collar
    st%t_bool = s1%t_bool + s2%t_bool
    if (status /= 0) then
       allocate(out_traps(0)); return
    end if
    if (k == 1 .or. n2 == 0) then
       call move_alloc(t2, out_traps); out_n = n2
       st%out_traps = out_n; st%t_total = omp_get_wtime() - t0
       return
    end if

    ! back to the dbu grid: exact polygons of the fine result, every vertex rounded to the nearest
    ! multiple of k (halves up), then one snap-rounded union (collapsed and folded parts vanish)
    tb = omp_get_wtime()
    cstat = 0
    hp = ldb_trapset_polys(n2, t2, cstat)
    st%anomalies = st%anomalies + cstat(7)
    np = ldb_trapset_polys_count(hp, nv)
    allocate(po(np + 1), px(max(nv, 1_int64)), py(max(nv, 1_int64)))
    call ldb_trapset_polys_get(hp, po, px, py)
    call ldb_trapset_polys_free(hp)
    deallocate(t2)
    h2 = k / 2
    !$omp parallel do schedule(static)
    do i = 1, nv
       px(i) = (px(i) + h2 - modulo(px(i) + h2, k)) / k
       py(i) = (py(i) + h2 - modulo(py(i) + h2, k)) / k
    end do
    !$omp end parallel do
    poB(1) = 1; xB(1) = 0; yB(1) = 0
    ops(1) = TOP_OR
    bst = TrapMergeStats()
    call TrapBooleanPolygons(np, po, px, py, 0_int64, poB, xB, yB, 1, ops, res, bst, status)
    deallocate(po, px, py)
    st%anomalies = st%anomalies + bst%anomalies
    st%t_bool = st%t_bool + (omp_get_wtime() - tb)
    st%t_total = omp_get_wtime() - t0
    if (status /= 0) then
       allocate(out_traps(0)); return
    end if
    out_n = res(1)%n
    st%out_traps = out_n
    if (out_n > 0) then
       call move_alloc(res(1)%t, out_traps)
    else
       allocate(out_traps(0))
    end if
  end subroutine TrapMorphPair

  !> Mode-2 isotropic GROW/SHRINK by offset contours instead of the edge-quad collar
  !> (MAGPARSER_MORPH_CONTOUR=1; other corner modes always use the contours).
  logical function use_contour()
    character(len=8) :: v
    integer :: ln, ist, s
    integer, save :: state = -1   ! -1 uninit, 0 off, 1 on
    !$omp atomic read
    s = state
    if (s < 0) then
       !$omp critical (trap_morph_use_contour_init)
       !$omp atomic read
       s = state
       if (s < 0) then
          call get_environment_variable('MAGPARSER_MORPH_CONTOUR', v, ln, ist)
          s = merge(1, 0, ist == 0 .and. ln > 0 .and. v(1:1) /= '0')
          !$omp atomic write
          state = s
       end if
       !$omp end critical (trap_morph_use_contour_init)
    end if
    use_contour = (s == 1)
  end function use_contour

  !> Offset contour of one oriented loop lx/ly(a:b) (material on the left): every edge moves
  !> by d along its outward (GROW) / inward (SHRINK) normal (rounded offset vector, exact slope).
  !> Corners where the offset edges diverge get the corner-mode join (miter point, cut, round);
  !> where they converge, the miter point when both edges are long enough, else q1 -> v -> q2
  !> (the small reversed loop cancels under the positive winding rule).
  !> fill = .false.: only count points into n; fill = .true.: write them at xC/yC(base+1:).
  !> Not PURE: the internal procedures put / put_miter advance the host's cnt and xC / yC, which a
  !> pure internal procedure may not do (F2018 C1594; ifx rejects it, nvfortran does not check).
  subroutine loop_contour(lx, ly, a, b, d, is_shrink, cmode, cnseg, n, xC, yC, base, fill)
    integer(int64), intent(in) :: lx(:), ly(:), a, b, d, base
    logical, intent(in) :: is_shrink, fill
    integer, intent(in) :: cmode, cnseg
    integer(int64), intent(inout) :: n
    integer(int64), intent(inout) :: xC(:), yC(:)
    integer(int64) :: m, j, jp, jm, vx, vy, dx1, dy1, dx2, dy2, ox1, oy1, ox2, oy2, icross, k, kseg
    integer(int64) :: q1x, q1y, q2x, q2y
    real(real64) :: nx1, ny1, l1, nx2, ny2, l2, dot, phi, tl, t, a1, a2, dphi, ang, f
    real(real64), parameter :: pi = 3.14159265358979323846_real64
    integer(int64) :: cnt
    cnt = 0
    m = b - a + 1
    if (m < 3) then
       n = 0
       return
    end if
    do j = 0, m - 1
       jp = mod(j + 1, m)
       jm = mod(j + m - 1, m)
       vx = lx(a + j); vy = ly(a + j)
       dx1 = vx - lx(a + jm); dy1 = vy - ly(a + jm)
       dx2 = lx(a + jp) - vx; dy2 = ly(a + jp) - vy
       call edge_offset(dx1, dy1, d, d, d, d, .true., is_shrink, ox1, oy1, nx1, ny1, l1)
       call edge_offset(dx2, dy2, d, d, d, d, .true., is_shrink, ox2, oy2, nx2, ny2, l2)
       if (l1 <= 0.0_real64 .or. l2 <= 0.0_real64) cycle
       q1x = vx + ox1; q1y = vy + oy1
       q2x = vx + ox2; q2y = vy + oy2
       icross = dx1 * dy2 - dy1 * dx2
       dot = nx1 * nx2 + ny1 * ny2
       phi = acos(max(-1.0_real64, min(1.0_real64, dot)))
       if (icross == 0 .and. dot > 0.0_real64) then
          call put(q1x, q1y)
          if (q2x /= q1x .or. q2y /= q1y) call put(q2x, q2y)
       else if (merge(-icross, icross, is_shrink) > 0_int64 .or. (icross == 0 .and. dot <= 0.0_real64)) then
          ! diverging corner: join
          if (cmode == MORPH_ROUND) then
             kseg = round_segs(dot, cnseg)
             a1 = atan2(ny1, nx1); a2 = atan2(ny2, nx2)
             dphi = a2 - a1
             ! Diverging turns are always CCW (+dphi in (0, pi]) for GROW and CW (-dphi in [-pi, 0))
             ! for SHRINK; enforcing turn sign fixes exact 180-deg hairpins (dphi == +-pi).
             if (.not. is_shrink) then
                do while (dphi <= 0.0_real64)
                   dphi = dphi + 2.0_real64 * pi
                end do
                do while (dphi > 2.0_real64 * pi)
                   dphi = dphi - 2.0_real64 * pi
                end do
             else
                do while (dphi >= 0.0_real64)
                   dphi = dphi - 2.0_real64 * pi
                end do
                do while (dphi < -2.0_real64 * pi)
                   dphi = dphi + 2.0_real64 * pi
                end do
             end if
             call put(q1x, q1y)
             do k = 1, kseg - 1
                ang = a1 + dphi * real(k, real64) / real(kseg, real64)
                call put(vx + nint(real(d, real64) * cos(ang), int64), vy + nint(real(d, real64) * sin(ang), int64))
             end do
             call put(q2x, q2y)
          else if (dot >= mode_cos(cmode) - 1.0e-12_real64 .and. icross /= 0) then
             call put_miter()
          else
             f = mode_f(cmode) * real(d, real64)
             call put(nint(real(q1x, real64) + f * real(dx1, real64) / l1, int64), &
                      nint(real(q1y, real64) + f * real(dy1, real64) / l1, int64))
             call put(nint(real(q2x, real64) - f * real(dx2, real64) / l2, int64), &
                      nint(real(q2y, real64) - f * real(dy2, real64) / l2, int64))
          end if
       else
          ! converging corner
          tl = real(d, real64) * tan(0.5_real64 * phi)
          if (tl <= 0.5_real64 * min(l1, l2)) then   ! both neighbours may consume half an edge
             call put_miter()
          else
             call put(q1x, q1y)
             call put(vx, vy)
             call put(q2x, q2y)
          end if
       end if
    end do
    n = cnt
  contains
    subroutine put(x, y)
      integer(int64), intent(in) :: x, y
      if (fill) then
         if (cnt > 0) then
            if (xC(base + cnt) == x .and. yC(base + cnt) == y) return
         end if
         xC(base + cnt + 1) = x; yC(base + cnt + 1) = y
      end if
      cnt = cnt + 1
    end subroutine put
    !> miter point of the exact (unrounded) offset lines, v + d (n1 + n2) / (1 + n1.n2): the
    !> intersection of the rounded offset lines would move by (rounding / sin(turn)) along
    !> nearly parallel edges (spikes on finely discretised arcs)
    subroutine put_miter()
      t = real(d, real64) / (1.0_real64 + dot)
      call put(vx + nint(t * (nx1 + nx2), int64), vy + nint(t * (ny1 + ny2), int64))
    end subroutine put_miter
  end subroutine loop_contour


  pure subroutine edge_offset(dx, dy, dE, dN, dW, dS, iso, is_shrink, ox, oy, nx, ny, elen)
    integer(int64), intent(in) :: dx, dy, dE, dN, dW, dS
    logical, intent(in) :: iso, is_shrink
    integer(int64), intent(out) :: ox, oy
    real(real64), intent(out) :: nx, ny, elen
    real(real64) :: sgn, d
    elen = hypot(real(dx, real64), real(dy, real64))
    if (elen <= 0.0_real64) then
       ox = 0; oy = 0; nx = 0.0_real64; ny = 0.0_real64
       return
    end if
    sgn = merge(-1.0_real64, 1.0_real64, is_shrink)
    nx = sgn * real(dy, real64) / elen
    ny = sgn * real(-dx, real64) / elen
    if (iso) then
       d = real(dE, real64)
       ox = nint(d * nx, int64)
       oy = nint(d * ny, int64)
    else if (.not. is_shrink) then
       if (dy > 0) then
          ox = dE
       else if (dy < 0) then
          ox = -dW
       else
          ox = 0
       end if
       if (dx < 0) then
          oy = dN
       else if (dx > 0) then
          oy = -dS
       else
          oy = 0
       end if
    else
       if (dy > 0) then
          ox = -dE
       else if (dy < 0) then
          ox = dW
       else
          ox = 0
       end if
       if (dx < 0) then
          oy = -dN
       else if (dx > 0) then
          oy = dS
       else
          oy = 0
       end if
    end if
  end subroutine edge_offset

  !> Corner of loop vertex j (incoming edge jm->j, outgoing edge j->jp), isotropic case.
  !> kind 0: not diverging (the edge offsets end/start at v+o1 / v+o2);
  !> kind 1: diverging, turn <= 90 deg: miter point m (one rounded vertex shared by both edges);
  !> kind 2: diverging, turn > 90 deg: KLayout mode-2 cut, both offset edges extended by d to
  !>         p1 / p2.
  !> kind 3: diverging near-reversal (|sin turn| < 0.01): no extension and no corner piece. pin is where the incoming edge's offset ends, pout where the outgoing starts.
  !> Sharing one rounded point between the adjacent offset edges keeps the collar boundary free
  !> of the 1-dbu kinks that independent rounding of q1, q2 and m produced (each kink is a sharp
  !> corner to a following SHRINK, which cut a d x d miter notch there).
  pure subroutine corner_pts(lx, ly, a, m, j, d, is_shrink, kind, pinx, piny, poutx, pouty, &
                             o1x, o1y, o2x, o2y)
    integer(int64), intent(in) :: lx(:), ly(:), a, m, j, d
    logical, intent(in) :: is_shrink
    integer, intent(out) :: kind
    integer(int64), intent(out) :: pinx, piny, poutx, pouty, o1x, o1y, o2x, o2y
    integer(int64) :: jp, jm, vx, vy, dx1, dy1, dx2, dy2, icross, q1x, q1y, q2x, q2y
    real(real64) :: nx1, ny1, l1, nx2, ny2, l2, dot, t, tx1, ty1, tx2, ty2
    jp = mod(j + 1, m); jm = mod(j + m - 1, m)
    vx = lx(a + j); vy = ly(a + j)
    dx1 = vx - lx(a + jm); dy1 = vy - ly(a + jm)
    dx2 = lx(a + jp) - vx; dy2 = ly(a + jp) - vy
    call edge_offset(dx1, dy1, d, d, d, d, .true., is_shrink, o1x, o1y, nx1, ny1, l1)
    call edge_offset(dx2, dy2, d, d, d, d, .true., is_shrink, o2x, o2y, nx2, ny2, l2)
    q1x = vx + o1x; q1y = vy + o1y; q2x = vx + o2x; q2y = vy + o2y
    pinx = q1x; piny = q1y; poutx = q2x; pouty = q2y; kind = 0
    ! exact corner classification (|d| < 2**31 under K_SAFE_COORD: no int64 overflow)
    icross = dx1 * dy2 - dy1 * dx2
    if (merge(-icross, icross, is_shrink) <= 0_int64) return
    dot = nx1 * nx2 + ny1 * ny2
    ! Near-reversal (spike / slit tip, |sin turn| < 0.01, i.e. tip angle < ~0.57 deg): KLayout
    ! Region.sized does not extend the offset edges there, it joins q1 and q2 straight (measured:
    ! spikes of half angle 0.29 deg reach 0, 0.30 deg reach d). Follow it, so slits 1-2 dbu wide
    ! left by a GROW of rotated geometry are not cut d further by the following SHRINK.
    ! KLayout then runs the boundary q1 -> v -> q2 (a notch at v), so no corner piece at all.
    if (dot < 0.0_real64 .and. abs(real(icross, real64)) < 0.01_real64 * l1 * l2) then
       kind = 3
       return
    end if
    ! The shared points come from the exact unit normals (not the rounded offsets): a miter of
    ! two nearly parallel edges built from rounded offsets can land arbitrarily far away.
    if (dot >= -1.0e-12_real64) then
       kind = 1                                   ! m = v + d (n1 + n2) / (1 + n1.n2), |m - v| <= sqrt(2) d
       t = real(d, real64) / (1.0_real64 + dot)
       pinx = vx + nint(t * (nx1 + nx2), int64)
       piny = vy + nint(t * (ny1 + ny2), int64)
       poutx = pinx; pouty = piny
    else
       kind = 2                                   ! p1 = v + d (n1 + t1), p2 = v + d (n2 - t2)
       tx1 = real(dx1, real64) / l1; ty1 = real(dy1, real64) / l1
       tx2 = real(dx2, real64) / l2; ty2 = real(dy2, real64) / l2
       pinx = vx + nint(real(d, real64) * (nx1 + tx1), int64)
       piny = vy + nint(real(d, real64) * (ny1 + ty1), int64)
       poutx = vx + nint(real(d, real64) * (nx2 - tx2), int64)
       pouty = vy + nint(real(d, real64) * (ny2 - ty2), int64)
    end if
  end subroutine corner_pts

  pure subroutine loop_collar_count(lx, ly, a, b, dE, dN, dW, dS, iso, is_shrink, np, nv)
    integer(int64), intent(in) :: lx(:), ly(:), a, b, dE, dN, dW, dS
    logical, intent(in) :: iso, is_shrink
    integer(int64), intent(out) :: np, nv
    integer(int64) :: m, j, jp, jm, dx1, dy1, dx2, dy2, ox1, oy1, ox2, oy2, icross
    integer(int64) :: pinx, piny, poutx, pouty
    real(real64) :: nx1, ny1, l1, nx2, ny2, l2
    integer :: kind
    np = 0; nv = 0
    m = b - a + 1
    if (m < 3) return
    do j = 0, m - 1
       jp = mod(j + 1, m)
       jm = mod(j + m - 1, m)
       if (iso) then
          call corner_pts(lx, ly, a, m, j, dE, is_shrink, kind, pinx, piny, poutx, pouty, ox1, oy1, ox2, oy2)
          if (ox2 /= 0 .or. oy2 /= 0) then
             np = np + 1; nv = nv + 4                    ! offset quad of edge j -> jp
          end if
          if (kind == 2) then
             np = np + 1; nv = nv + 3                    ! cut triangle (v, p1, p2)
          else if (kind == 0 .and. (ox1 /= ox2 .or. oy1 /= oy2)) then
             np = np + 1; nv = nv + 3                    ! (v, v+o1, v+o2)
          end if
          cycle
       end if
       dx2 = lx(a + jp) - lx(a + j); dy2 = ly(a + jp) - ly(a + j)
       call edge_offset(dx2, dy2, dE, dN, dW, dS, iso, is_shrink, ox2, oy2, nx2, ny2, l2)
       if (ox2 /= 0 .or. oy2 /= 0) then
          np = np + 1; nv = nv + 4
       end if
       dx1 = lx(a + j) - lx(a + jm); dy1 = ly(a + j) - ly(a + jm)
       icross = dx1 * dy2 - dy1 * dx2
       if (merge(-icross, icross, is_shrink) > 0_int64) then
          if ((dE + dW > 0) .and. (dN + dS > 0)) then
             np = np + 1; nv = nv + 4
          end if
       end if
    end do
  end subroutine loop_collar_count

  pure subroutine loop_collar_fill(lx, ly, a, b, dE, dN, dW, dS, iso, is_shrink, &
                                   pbase, vbase, poC, xC, yC)
    integer(int64), intent(in) :: lx(:), ly(:), a, b, dE, dN, dW, dS, pbase, vbase
    logical, intent(in) :: iso, is_shrink
    integer(int64), intent(inout) :: poC(:), xC(:), yC(:)
    integer(int64) :: m, j, jp, jm, ip, iv, vx, vy, qx, qy
    integer(int64) :: dx1, dy1, dx2, dy2, ox1, oy1, ox2, oy2, icross
    integer(int64) :: bx1, bx2, by1, by2
    integer(int64) :: pinx, piny, poutx, pouty, ex, ey, fx, fy, t1x, t1y, t2x, t2y
    integer(int64) :: f_pinx, f_piny, f_poutx, f_pouty, f_ox1, f_oy1, f_ox2, f_oy2
    real(real64) :: nx2, ny2, l2
    integer :: kind, kind_q, f_kind

    m = b - a + 1
    if (m < 3) return
    ip = pbase
    iv = vbase
    if (iso) then
       ! Compute corner 0 once, then advance corner jp -> corner j around the loop (1 call/vertex).
       call corner_pts(lx, ly, a, m, 0_int64, dE, is_shrink, f_kind, f_pinx, f_piny, f_poutx, f_pouty, &
                       f_ox1, f_oy1, f_ox2, f_oy2)
       kind = f_kind; pinx = f_pinx; piny = f_piny; poutx = f_poutx; pouty = f_pouty
       ox1 = f_ox1; oy1 = f_oy1; ox2 = f_ox2; oy2 = f_oy2
    end if
    do j = 0, m - 1
       jp = mod(j + 1, m)
       jm = mod(j + m - 1, m)
       vx = lx(a + j);  vy = ly(a + j)
       qx = lx(a + jp); qy = ly(a + jp)
       if (iso) then
          if (jp == 0_int64) then
             kind_q = f_kind; ex = f_pinx; ey = f_piny; fx = f_poutx; fy = f_pouty
             t1x = f_ox1; t1y = f_oy1; t2x = f_ox2; t2y = f_oy2
          else
             call corner_pts(lx, ly, a, m, jp, dE, is_shrink, kind_q, ex, ey, fx, fy, t1x, t1y, t2x, t2y)
          end if
          if (ox2 /= 0 .or. oy2 /= 0) then
             ip = ip + 1; poC(ip) = iv + 1
             xC(iv + 1) = vx;    yC(iv + 1) = vy
             xC(iv + 2) = qx;    yC(iv + 2) = qy
             xC(iv + 3) = ex;    yC(iv + 3) = ey          ! pin of corner jp
             xC(iv + 4) = poutx; yC(iv + 4) = pouty       ! pout of corner j
             iv = iv + 4
          end if
          if (kind == 2) then
             ip = ip + 1; poC(ip) = iv + 1
             xC(iv + 1) = vx;    yC(iv + 1) = vy
             xC(iv + 2) = pinx;  yC(iv + 2) = piny
             xC(iv + 3) = poutx; yC(iv + 3) = pouty
             iv = iv + 3
          else if (kind == 0 .and. (ox1 /= ox2 .or. oy1 /= oy2)) then
             ip = ip + 1; poC(ip) = iv + 1
             xC(iv + 1) = vx;       yC(iv + 1) = vy
             xC(iv + 2) = vx + ox1; yC(iv + 2) = vy + oy1
             xC(iv + 3) = vx + ox2; yC(iv + 3) = vy + oy2
             iv = iv + 3
          end if
          kind = kind_q; pinx = ex; piny = ey; poutx = fx; pouty = fy
          ox1 = t1x; oy1 = t1y; ox2 = t2x; oy2 = t2y
          cycle
       end if
       ! anisotropic [-W,E]x[-S,N]: exact support-function offsets plus a box at diverging corners
       dx2 = qx - vx; dy2 = qy - vy
       call edge_offset(dx2, dy2, dE, dN, dW, dS, iso, is_shrink, ox2, oy2, nx2, ny2, l2)
       if (ox2 /= 0 .or. oy2 /= 0) then
          ip = ip + 1; poC(ip) = iv + 1
          xC(iv + 1) = vx;       yC(iv + 1) = vy
          xC(iv + 2) = qx;       yC(iv + 2) = qy
          xC(iv + 3) = qx + ox2; yC(iv + 3) = qy + oy2
          xC(iv + 4) = vx + ox2; yC(iv + 4) = vy + oy2
          iv = iv + 4
       end if
       dx1 = vx - lx(a + jm); dy1 = vy - ly(a + jm)
       icross = dx1 * dy2 - dy1 * dx2
       if (merge(-icross, icross, is_shrink) > 0_int64) then
          if ((dE + dW > 0) .and. (dN + dS > 0)) then
             if (.not. is_shrink) then
                bx1 = vx - dW; bx2 = vx + dE; by1 = vy - dS; by2 = vy + dN
             else
                bx1 = vx - dE; bx2 = vx + dW; by1 = vy - dN; by2 = vy + dS
             end if
             ip = ip + 1; poC(ip) = iv + 1
             xC(iv + 1) = bx1; yC(iv + 1) = by1
             xC(iv + 2) = bx2; yC(iv + 2) = by1
             xC(iv + 3) = bx2; yC(iv + 3) = by2
             xC(iv + 4) = bx1; yC(iv + 4) = by2
             iv = iv + 4
          end if
       end if
    end do
  end subroutine loop_collar_fill

end module TrapMorphModule
