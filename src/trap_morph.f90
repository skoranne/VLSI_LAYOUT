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
  use TrapMergeModule
  use TrapPNumModule
  implicit none
  private

  public :: TrapMorph, TrapMorphStats, TrapBoundaryLoops

  type :: TrapMorphStats
     integer(int64) :: loops = 0, collar_polys = 0, out_traps = 0, anomalies = 0
     real(real64) :: t_loops = 0.0_real64, t_collar = 0.0_real64, t_bool = 0.0_real64, t_total = 0.0_real64
  end type TrapMorphStats

  interface
     function ldb_trapset_loops(n, rec, lab, np, stats) result(h) bind(c, name='ldb_trapset_loops')
       import :: c_ptr, c_int64_t, Trapezoid
       integer(c_int64_t), value :: n, np
       type(Trapezoid), intent(in) :: rec(*)
       integer(c_int64_t), intent(in) :: lab(*)
       integer(c_int64_t), intent(out) :: stats(*)
       type(c_ptr) :: h
     end function ldb_trapset_loops
     function ldb_trapset_polys(n, rec, stats) result(h) bind(c, name='ldb_trapset_polys')
       import :: c_ptr, c_int64_t, Trapezoid
       integer(c_int64_t), value :: n
       type(Trapezoid), intent(in) :: rec(*)
       integer(c_int64_t), intent(out) :: stats(*)
       type(c_ptr) :: h
     end function ldb_trapset_polys
     function ldb_trapset_polys_count(h, nvert) result(n) bind(c, name='ldb_trapset_polys_count')
       import :: c_ptr, c_int64_t
       type(c_ptr), value :: h
       integer(c_int64_t), intent(out) :: nvert
       integer(c_int64_t) :: n
     end function ldb_trapset_polys_count
     subroutine ldb_trapset_polys_get(h, poff, xs, ys) bind(c, name='ldb_trapset_polys_get')
       import :: c_ptr, c_int64_t
       type(c_ptr), value :: h
       integer(c_int64_t), intent(out) :: poff(*), xs(*), ys(*)
     end subroutine ldb_trapset_polys_get
     subroutine ldb_trapset_polys_free(h) bind(c, name='ldb_trapset_polys_free')
       import :: c_ptr
       type(c_ptr), value :: h
     end subroutine ldb_trapset_polys_free
  end interface

contains

  subroutine TrapMorph(traps, ntrap, dE, dN, dW, dS, is_shrink, out_traps, out_n, st, status)
    type(Trapezoid), intent(in) :: traps(:)
    integer(int64), intent(in) :: ntrap, dE, dN, dW, dS
    logical, intent(in) :: is_shrink
    type(Trapezoid), allocatable, intent(out) :: out_traps(:)
    integer(int64), intent(out) :: out_n
    type(TrapMorphStats), intent(out) :: st
    integer, intent(out) :: status

    type(TrapPolys) :: P
    integer(c_int64_t) :: cstat(8)
    type(c_ptr) :: hloops, hpolys
    integer(int64) :: nloop, nlvert, npA, nvA, npC, nvC, l
    integer(int64), allocatable :: loff(:), lx(:), ly(:), poA(:), xA(:), yA(:)
    integer(int64), allocatable :: cnt_p(:), cnt_v(:), off_p(:), off_v(:)
    integer(int64), allocatable :: poC(:), xC(:), yC(:)
    logical :: iso
    integer(int32) :: ops(1)
    type(TrapList) :: res(1)
    type(TrapMergeStats) :: bst
    real(real64) :: t0, t1, t2

    st = TrapMorphStats()
    status = 0
    out_n = 0
    t0 = omp_get_wtime()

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
    call drop_micro_ears(nloop, loff, lx, ly)

    cstat = 0
    hpolys = ldb_trapset_polys(ntrap, traps, cstat)
    st%anomalies = st%anomalies + cstat(7)
    npA = ldb_trapset_polys_count(hpolys, nvA)
    allocate(poA(npA + 1), xA(max(nvA, 1_int64)), yA(max(nvA, 1_int64)))
    call ldb_trapset_polys_get(hpolys, poA, xA, yA)
    call ldb_trapset_polys_free(hpolys)
    t1 = omp_get_wtime()
    st%t_loops = t1 - t0
    st%loops = nloop

    ! 2. Build boundary collar polygons (2-pass count + parallel fill)
    iso = (dE == dN .and. dN == dW .and. dW == dS)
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
    allocate(poC(npC + 1), xC(max(nvC, 1_int64)), yC(max(nvC, 1_int64)))
    if (npC > 0) then
       !$omp parallel do schedule(dynamic, 256)
       do l = 1, nloop
          if (cnt_p(l) > 0) call loop_collar_fill(lx, ly, loff(l), loff(l + 1) - 1, dE, dN, dW, dS, &
               iso, is_shrink, off_p(l), off_v(l), poC, xC, yC)
       end do
       !$omp end parallel do
    end if
    poC(npC + 1) = nvC + 1
    deallocate(loff, lx, ly, cnt_p, cnt_v, off_p, off_v)
    t2 = omp_get_wtime()
    st%t_collar = t2 - t1
    st%collar_polys = npC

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

  !> Remove "micro ears" from the boundary loops used to build the collar: a vertex whose two
  !> edges are both at most 2 dbu long, turn by more than 90 deg (a spike: e1.e2 < 0) and whose
  !> ear triangle is a minimal lattice triangle (|cross| <= 1, area 1/2 dbu^2). Gentle turns of a
  !> 1-dbu staircase (rounded tips) are real geometry and are kept. Trapezoid snap rounding leaves such 1-dbu jogs where a
  !> slanted edge crosses a horizontal trapezoid cut; their edge directions are meaningless, but a
  !> miter or mode-2 cut built from them reaches up to 1.4 d (KLayout's merge does not keep them).
  !> Only the collar is built from the simplified loops; A itself stays exact.
  subroutine drop_micro_ears(nloop, loff, lx, ly)
    integer(int64), intent(in) :: nloop
    integer(int64), intent(inout) :: loff(:), lx(:), ly(:)
    integer(int64) :: l, a, m, i, k, w, ax, ay, bx, by, cx, cy, e1x, e1y, e2x, e2y
    integer(int64), allocatable :: tx(:), ty(:)
    logical :: changed
    w = 0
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
             if (m - (i - 1 - k) > 3 .and. e1x * e1x + e1y * e1y <= 4 .and. e2x * e2x + e2y * e2y <= 4 .and. &
                 abs(e1x * e2y - e1y * e2x) <= 1 .and. e1x * e2x + e1y * e2y < 0) then
                changed = .true.          ! drop tx(i)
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
    real(real64) :: nx2, ny2, l2
    integer :: kind, kind_q

    m = b - a + 1
    if (m < 3) return
    ip = pbase
    iv = vbase
    do j = 0, m - 1
       jp = mod(j + 1, m)
       jm = mod(j + m - 1, m)
       vx = lx(a + j);  vy = ly(a + j)
       qx = lx(a + jp); qy = ly(a + jp)
       if (iso) then
          ! start of edge j's offset at v (corner j), end at q (corner jp)
          call corner_pts(lx, ly, a, m, j, dE, is_shrink, kind, pinx, piny, poutx, pouty, ox1, oy1, ox2, oy2)
          call corner_pts(lx, ly, a, m, jp, dE, is_shrink, kind_q, ex, ey, fx, fy, t1x, t1y, t2x, t2y)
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
