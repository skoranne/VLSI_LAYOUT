! File   : band_boolean.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: any-angle Booleans in bounded memory: the exact one-pass result, computed band by band from
!          compressed operands into a compressed result.
!
! One pass over all edges needs 300 to 400 B per edge at its peak (grid registrations, hits, fragments,
! sweep, canonical sort). Here the rows are cut into bands of about `target` edges, every thread works
! on one band at a time, and what is alive is: the compressed operands (OutlineStoreModule), one band
! per thread, and the compressed trapezoids of the finished bands.
!
! Why the result is the one-pass result, record for record
!   Snap rounding replaces an edge by the path through the hot pixels it meets, in order. Inside the
!   rows [lo, hi] of a band the path depends on the nearest hot pixels outside the band too, and those
!   can be anywhere along the edge. So for each band:
!     W = the edges that meet the rows [lo, hi];
!     K = W and every edge that comes within 1 dbu of an edge of W, anywhere.
!   A hot pixel on an edge e of W is an end point of an edge, or the rounded crossing of two edges, and
!   those edges pass within 1 dbu of e: they are in K. All other edges of K only add pixels that are hot
!   in the one-pass rounding as well. Hence rounding K gives every edge of W its one-pass path. Paths stay
!   within the rows of their edges, so all fragments in [lo, hi] come from W, and all of them are there.
!   K is found with a grid over W: the cells along the edges of W are marked, and an edge is taken when
!   its bounding box touches a marked cell (a superset, which changes nothing, see above).
!   The sweep runs over the rows [lo, hi] only. A trapezoid that ends on a cut row is kept aside and
!   joined with its continuation (TrapStitchSeams); all others are maximal already. The canonical order
!   sorts by the first row, so the bands' lists one after the other are the canonical list.
!
! Self-touching polygons are resolved alone (TrapBuildEdges), so they are always taken whole.
module BandBooleanModule
  use, intrinsic :: iso_fortran_env, only: int32, int64, real64
  use omp_lib
  use TrapezoidModule
  use TrapMergeModule
  use TrapCompactModule
  use CompactTrapModule, only: CompactTrapCanonSort
  use OutlineStoreModule
  implicit none
  private

  public :: BandBoolean, BandPlanCount, BandBooleanStats

  integer(int64), parameter :: K32 = 4294967296_int64      ! winding weight of the second operand
  integer(int64), parameter :: K_BINS = 8192_int64

  type :: BandBooleanStats
     integer(int64) :: bands = 0, edges = 0, max_band_edges = 0, sum_band_edges = 0
     integer(int64) :: traps = 0, boxes = 0, stitched = 0, anomalies = 0, crossings = 0, inexact = 0
     real(real64) :: t_select = 0, t_snap = 0, t_sweep = 0, t_join = 0      !< thread seconds, t_join wall
  end type BandBooleanStats

  !> Polygons gathered for one band.
  type :: PolyBuf
     integer(int64) :: np = 0, nv = 0
     integer(int64), allocatable :: po(:), x(:), y(:)
  end type PolyBuf

  !> Result of one band: finished trapezoids (packed) and those that touch a cut row.
  type :: BandOut
     type(TrapPack) :: z
     integer(int64) :: nc = 0
     type(Trapezoid), allocatable :: c(:)
  end type BandOut

  !> Marked cells of a grid as a summed area table: sat(i, j) = marks in the cells (0:i-1, 0:j-1).
  type :: MarkGrid
     type(CellGrid) :: g
     integer(int64) :: x1 = 0, y1 = 0, x2 = -1, y2 = -1    !< bounding box of the marking edges
     integer(int32), allocatable :: sat(:, :)
  end type MarkGrid

contains

  !> Number of bands for A op B at about `target` edges per band; 1 when bands do not pay, because
  !> most edges are so tall that they would be in most of the bands.
  integer(int64) function BandPlanCount(A, B, target) result(nb)
    type(OutlineSet), intent(in) :: A, B
    integer(int64), intent(in) :: target
    integer(int64), allocatable :: cut(:)
    integer(int64) :: tot, n
    tot = A%nv + B%nv
    nb = max(1_int64, tot/max(1_int64, target))
    do while (nb > 1)
       call band_cuts(A, B, nb, cut, n)
       nb = n
       if (nb <= 1) exit
       if (overlap_load(A, cut, nb) + overlap_load(B, cut, nb) <= 2.0_real64*real(tot, real64)) exit
       nb = nb/2
    end do
    nb = max(nb, 1_int64)
  end function BandPlanCount

  !> Expected number of edges over all bands, from the boxes and mean polygon heights of the chunks.
  real(real64) function overlap_load(S, cut, nb) result(w)
    type(OutlineSet), intent(in) :: S
    integer(int64), intent(in) :: cut(0:), nb
    integer(int64) :: c, k
    real(real64) :: ov, hc
    w = 0
    do c = 1, S%nch
       hc = real(max(1_int64, S%ch(c)%y2 - S%ch(c)%y1), real64)
       k = band_at(cut, nb, S%ch(c)%y1)
       do while (k < nb)
          if (cut(k) > S%ch(c)%y2) exit
          ov = real(min(cut(k + 1), S%ch(c)%y2) - max(cut(k), S%ch(c)%y1), real64)
          w = w + real(S%ch(c)%nv, real64)*min(1.0_real64, (ov + real(S%ch(c)%h, real64))/hc)
          k = k + 1
       end do
    end do
  end function overlap_load

  !> cut(0:n): n <= nb bands with about equally many edges. No edge reaches cut(0) or cut(n).
  subroutine band_cuts(A, B, nb, cut, n)
    type(OutlineSet), intent(in) :: A, B
    integer(int64), intent(in) :: nb
    integer(int64), allocatable, intent(out) :: cut(:)
    integer(int64), intent(out) :: n
    real(real64) :: w(0:K_BINS - 1), acc, tot
    integer(int64) :: ymin, ymax, c, j, y
    ymin = huge(ymin); ymax = -huge(ymax)
    do c = 1, A%nch
       ymin = min(ymin, A%ch(c)%y1); ymax = max(ymax, A%ch(c)%y2)
    end do
    do c = 1, B%nch
       ymin = min(ymin, B%ch(c)%y1); ymax = max(ymax, B%ch(c)%y2)
    end do
    allocate(cut(0:nb))
    n = 0
    if (ymin > ymax) then
       ymin = 0; ymax = 0
    end if
    cut(0) = ymin - 1
    w = 0
    call spread_edges(A); call spread_edges(B)
    tot = sum(w); acc = 0
    do j = 0, K_BINS - 2
       acc = acc + w(j)
       if (n + 1 >= nb) exit
       if (acc*real(nb, real64) < real(n + 1, real64)*tot) cycle
       y = ymin + ((j + 1)*(ymax - ymin + 1))/K_BINS
       if (y > cut(n) + 1 .and. y < ymax) then
          n = n + 1; cut(n) = y
       end if
    end do
    n = n + 1; cut(n) = ymax + 1
  contains
    subroutine spread_edges(S)
      type(OutlineSet), intent(in) :: S
      integer(int64) :: k, j0, j1
      do k = 1, S%nch
         j0 = ((S%ch(k)%y1 - ymin)*K_BINS)/(ymax - ymin + 1)
         j1 = ((S%ch(k)%y2 - ymin)*K_BINS)/(ymax - ymin + 1)
         w(j0:j1) = w(j0:j1) + real(S%ch(k)%nv, real64)/real(j1 - j0 + 1, real64)
      end do
    end subroutine spread_edges
  end subroutine band_cuts

  !> k with cut(k) <= y < cut(k + 1), limited to 0 .. nb - 1.
  pure integer(int64) function band_at(cut, nb, y) result(k)
    integer(int64), intent(in) :: cut(0:), nb, y
    integer(int64) :: l, h, m
    l = 0; h = nb - 1
    do while (l < h)
       m = (l + h + 1)/2
       if (cut(m) <= y) then
          l = m
       else
          h = m - 1
       end if
    end do
    k = l
  end function band_at

  !> R = A op B, canonical, in packed form. nbands from BandPlanCount; kpar bands at a time.
  !> st%boxes counts the axis-parallel boxes. status: 0 ok, else R is empty.
  !> oriented (optional): keep the orientation of the polygons (TrapBuildEdges).
  subroutine BandBoolean(A, B, op, nbands, kpar, R, st, status, oriented)
    type(OutlineSet), intent(in) :: A, B
    integer(int32), intent(in) :: op
    integer(int64), intent(in) :: nbands
    integer, intent(in) :: kpar
    type(TrapCold), intent(inout) :: R
    type(BandBooleanStats), intent(out) :: st
    integer, intent(out) :: status
    logical, intent(in), optional :: oriented
    logical :: ori
    type(BandOut), allocatable :: out(:)
    type(TrapPack), allocatable :: pk(:)
    type(Trapezoid), allocatable :: cv(:)
    integer(int64), allocatable :: cut(:), c0(:)
    integer(int64) :: nb, k, ncv, m, nbox
    integer :: s1
    real(real64) :: t0
    st = BandBooleanStats()
    status = 0
    ori = .false.
    if (present(oriented)) ori = oriented
    call TrapColdRelease(R)
    st%edges = A%nv + B%nv
    if (st%edges == 0) return
    call band_cuts(A, B, max(1_int64, nbands), cut, nb)
    st%bands = nb
    allocate(out(0:nb - 1), pk(nb))
    !$omp parallel do num_threads(kpar) schedule(dynamic, 1) private(s1) reduction(max:status)
    do k = 0, nb - 1
       call one_band(A, B, op, ori, cut(k), cut(k + 1), out(k), st, s1)
       status = max(status, s1)
    end do
    !$omp end parallel do
    if (status /= 0 .or. st%anomalies /= 0) then
       status = max(status, 3); return
    end if
    ! ---- join the trapezoids that touch a cut row, hand each to the band of its first row
    t0 = omp_get_wtime()
    ncv = 0
    do k = 0, nb - 1
       ncv = ncv + out(k)%nc
    end do
    allocate(cv(max(1_int64, ncv)), c0(0:nb))
    m = 0
    do k = 0, nb - 1
       if (out(k)%nc > 0) cv(m + 1:m + out(k)%nc) = out(k)%c(1:out(k)%nc)
       m = m + out(k)%nc
       if (allocated(out(k)%c)) deallocate(out(k)%c)
    end do
    call TrapStitchSeams(cv, ncv, 1_int64)
    st%stitched = m - ncv
    call CompactTrapCanonSort(cv, ncv)
    m = 0
    do k = 0, nb - 1
       c0(k) = m
       do while (m < ncv)
          if (int(cv(m + 1)%y1, int64) >= cut(k + 1)) exit
          m = m + 1
       end do
    end do
    c0(nb) = m
    nbox = 0
    !$omp parallel do num_threads(kpar) schedule(dynamic, 1) private(m, s1) reduction(max:status) reduction(+:nbox)
    do k = 0, nb - 1
       call finish_band(out(k)%z, c0(k + 1) - c0(k), cv(c0(k) + 1:c0(k + 1)), pk(k + 1), m, s1)
       nbox = nbox + m
       status = max(status, s1)
    end do
    !$omp end parallel do
    if (status /= 0) return
    call TrapColdJoin(pk, nb, R)
    st%traps = R%n; st%boxes = nbox
    st%t_join = omp_get_wtime() - t0
  end subroutine BandBoolean

  !> p = the trapezoids of z and c(1:nc) in canonical order; nbox of them are boxes. z is released.
  !> (A procedure, not the body of the loop: ifx does not free private allocatables of a derived type
  !> at the end of a parallel region.)
  subroutine finish_band(z, nc, c, p, nbox, status)
    type(TrapPack), intent(inout) :: z, p
    integer(int64), intent(in) :: nc
    type(Trapezoid), intent(in) :: c(:)
    integer(int64), intent(out) :: nbox
    integer, intent(out) :: status
    type(Trapezoid), allocatable :: t(:), u(:)
    integer(int64) :: i, n
    integer :: s1
    call TrapPackDecode(z, t, status)
    n = z%n
    if (nc > 0) then
       allocate(u(n + nc))
       u(1:n) = t(1:n); u(n + 1:n + nc) = c(1:nc)
       n = n + nc
       call move_alloc(u, t)
       call CompactTrapCanonSort(t, n)
       call TrapPackEncode(t, n, p, s1)
       status = max(status, s1)
       if (allocated(z%b)) deallocate(z%b)
    else
       p%n = n
       if (n > 0) call move_alloc(z%b, p%b)
    end if
    nbox = 0
    do i = 1, n
       if (trap_is_box(t(i))) nbox = nbox + 1
    end do
  end subroutine finish_band

  !> The trapezoids of A op B in the rows [lo, hi].
  subroutine one_band(A, B, op, ori, lo, hi, out, st, status)
    type(OutlineSet), intent(in) :: A, B
    logical, intent(in) :: ori
    integer(int32), intent(in) :: op
    integer(int64), intent(in) :: lo, hi
    type(BandOut), intent(inout) :: out
    type(BandBooleanStats), intent(inout) :: st            !< shared by the bands
    integer, intent(out) :: status
    type(FragSet) :: EA, EB, NA, NB, E, F
    type(MarkGrid) :: M
    type(TrapMergeStats) :: sk
    type(TrapList) :: res(1)
    type(Trapezoid), allocatable :: keep(:)
    integer(int32) :: ops(1)
    integer(int64) :: i, n, ne
    real(real64) :: t0, t1, t2, t3
    integer :: s1
    t0 = omp_get_wtime()
    status = 0
    ! ---- W: the polygons that meet the rows, and the cells along their edges in the rows
    call window_edges(A, ori, lo, hi, EA, s1); status = max(status, s1)
    call window_edges(B, ori, lo, hi, EB, s1); status = max(status, s1)
    if (status /= 0 .or. EA%n + EB%n == 0) return
    call mark_edges(EA, EB, lo, hi, M)
    if (.not. allocated(M%sat)) return
    ! ---- the other polygons near W
    call near_edges(A, ori, lo, hi, M, NA, s1); status = max(status, s1)
    call near_edges(B, ori, lo, hi, M, NB, s1); status = max(status, s1)
    if (status /= 0) return
    n = count_kept(EA, lo, hi, M) + count_kept(NA, lo, hi, M) + count_kept(EB, lo, hi, M) + count_kept(NB, lo, hi, M)
    allocate(E%x1(max(1_int64, n)), E%y1(max(1_int64, n)), E%x2(max(1_int64, n)), E%y2(max(1_int64, n)), &
             E%w(max(1_int64, n)))
    E%n = 0
    call take_kept(EA, lo, hi, M, 1_int64, E); call take_kept(NA, lo, hi, M, 1_int64, E)
    call take_kept(EB, lo, hi, M, K32, E); call take_kept(NB, lo, hi, M, K32, E)
    call free_set(EA); call free_set(EB); call free_set(NA); call free_set(NB)
    deallocate(M%sat)
    t1 = omp_get_wtime()
    ! ---- one snap rounding, then the sweep of the rows
    sk = TrapMergeStats()
    ne = E%n
    call TrapSnapRound(E, F, sk)
    call free_set(E)
    t2 = omp_get_wtime()
    ops(1) = op
    call TrapSweepMulti(F, 1, 1, ops, res, sk, rows=[lo, hi])
    call free_set(F)
    ! ---- trapezoids on a cut row wait for their neighbours
    n = 0; out%nc = 0
    do i = 1, res(1)%n
       if (int(res(1)%t(i)%y1, int64) == lo .or. int(res(1)%t(i)%y2, int64) == hi) out%nc = out%nc + 1
    end do
    allocate(out%c(max(1_int64, out%nc)))
    out%nc = 0
    do i = 1, res(1)%n
       if (int(res(1)%t(i)%y1, int64) == lo .or. int(res(1)%t(i)%y2, int64) == hi) then
          out%nc = out%nc + 1; out%c(out%nc) = res(1)%t(i)
       else
          n = n + 1
          if (n /= i) res(1)%t(n) = res(1)%t(i)
       end if
    end do
    call move_alloc(res(1)%t, keep)
    call TrapPackEncode(keep, n, out%z, s1); status = max(status, s1)
    t3 = omp_get_wtime()
    !$omp critical (band_boolean_stats)
    st%max_band_edges = max(st%max_band_edges, ne); st%sum_band_edges = st%sum_band_edges + ne
    st%anomalies = st%anomalies + sk%anomalies
    st%crossings = st%crossings + sk%crossings; st%inexact = st%inexact + sk%crossings_inexact
    st%t_select = st%t_select + (t1 - t0); st%t_snap = st%t_snap + (t2 - t1); st%t_sweep = st%t_sweep + (t3 - t2)
    !$omp end critical (band_boolean_stats)
  end subroutine one_band

  !> Edges of the polygons of S that meet the rows [lo, hi].
  subroutine window_edges(S, ori, lo, hi, E, status)
    type(OutlineSet), intent(in) :: S
    logical, intent(in) :: ori
    integer(int64), intent(in) :: lo, hi
    type(FragSet), intent(inout) :: E
    integer, intent(out) :: status
    type(PolyBuf) :: P
    integer(int64), allocatable :: po(:), x(:), y(:)
    integer(int64) :: c, k
    integer :: s1
    status = 0
    do c = 1, S%nch
       if (S%ch(c)%y2 < lo .or. S%ch(c)%y1 > hi) cycle
       call OutlineChunkDecode(S%ch(c), po, x, y, s1)
       status = max(status, s1)
       if (s1 /= 0) return
       do k = 1, S%ch(c)%np
          if (meets_rows(y, po(k), po(k + 1) - 1, lo, hi)) call put_poly(P, x, y, po(k), po(k + 1) - 1)
       end do
    end do
    call build(P, ori, E, status)
  end subroutine window_edges

  !> Edges of the polygons of S outside the rows [lo, hi] whose box touches a marked cell.
  subroutine near_edges(S, ori, lo, hi, M, E, status)
    type(OutlineSet), intent(in) :: S
    logical, intent(in) :: ori
    integer(int64), intent(in) :: lo, hi
    type(MarkGrid), intent(in) :: M
    type(FragSet), intent(inout) :: E
    integer, intent(out) :: status
    type(PolyBuf) :: P
    integer(int64), allocatable :: po(:), x(:), y(:)
    integer(int64) :: c, k, a, b
    integer :: s1
    status = 0
    do c = 1, S%nch
       if (S%ch(c)%y1 >= lo .and. S%ch(c)%y2 <= hi) cycle                 ! all in window_edges
       if (.not. near(M, S%ch(c)%x1, S%ch(c)%y1, S%ch(c)%x2, S%ch(c)%y2)) cycle
       call OutlineChunkDecode(S%ch(c), po, x, y, s1)
       status = max(status, s1)
       if (s1 /= 0) return
       do k = 1, S%ch(c)%np
          a = po(k); b = po(k + 1) - 1
          if (b < a) cycle
          if (meets_rows(y, a, b, lo, hi)) cycle
          if (near(M, minval(x(a:b)), minval(y(a:b)), maxval(x(a:b)), maxval(y(a:b)))) call put_poly(P, x, y, a, b)
       end do
    end do
    call build(P, ori, E, status)
  end subroutine near_edges

  subroutine build(P, ori, E, status)
    type(PolyBuf), intent(inout) :: P
    logical, intent(in) :: ori
    type(FragSet), intent(inout) :: E
    integer, intent(out) :: status
    status = 0
    if (P%np > 0) call TrapBuildEdges(P%np, P%po, P%x, P%y, E, status, ori)
  end subroutine build

  pure logical function meets_rows(y, a, b, lo, hi) result(r)
    integer(int64), intent(in) :: y(:), a, b, lo, hi
    integer(int64) :: j, y1, y2
    y1 = huge(y1); y2 = -huge(y2)
    do j = a, b
       y1 = min(y1, y(j)); y2 = max(y2, y(j))
    end do
    r = y1 <= hi .and. y2 >= lo
  end function meets_rows

  subroutine put_poly(P, x, y, a, b)
    type(PolyBuf), intent(inout) :: P
    integer(int64), intent(in) :: x(:), y(:), a, b
    integer(int64), allocatable :: g(:)
    integer(int64) :: m
    m = b - a + 1
    if (.not. allocated(P%po)) then
       allocate(P%po(1025), P%x(8192), P%y(8192)); P%po(1) = 1
    end if
    if (P%np + 2 > size(P%po, kind=int64)) then
       allocate(g(2*size(P%po, kind=int64))); g(1:P%np + 1) = P%po(1:P%np + 1); call move_alloc(g, P%po)
    end if
    if (P%nv + m > size(P%x, kind=int64)) then
       allocate(g(2*(P%nv + m))); g(1:P%nv) = P%x(1:P%nv); call move_alloc(g, P%x)
       allocate(g(2*(P%nv + m))); g(1:P%nv) = P%y(1:P%nv); call move_alloc(g, P%y)
    end if
    P%x(P%nv + 1:P%nv + m) = x(a:b); P%y(P%nv + 1:P%nv + m) = y(a:b)
    P%nv = P%nv + m; P%np = P%np + 1; P%po(P%np + 1) = P%nv + 1
  end subroutine put_poly

  pure logical function in_rows(E, i, lo, hi) result(r)
    type(FragSet), intent(in) :: E
    integer(int64), intent(in) :: i, lo, hi
    r = E%y1(i) <= hi .and. E%y2(i) >= lo
  end function in_rows

  !> Mark the cells along the edges of A and B that meet the rows [lo, hi] (with the margin of
  !> edge_cells: every point within 1 dbu of an edge lies in one of its cells).
  subroutine mark_edges(A, B, lo, hi, M)
    type(FragSet), intent(in) :: A, B
    integer(int64), intent(in) :: lo, hi
    type(MarkGrid), intent(inout) :: M
    integer(int64), allocatable :: cells(:)
    integer(int64) :: n, i, j, wx, wy, cx, cy
    integer(int32) :: row
    M%x1 = huge(M%x1); M%y1 = huge(M%y1); M%x2 = -huge(M%x2); M%y2 = -huge(M%y2)
    n = 0
    call hull(A); call hull(B)
    if (n == 0) return
    wx = M%x2 - M%x1 + 9; wy = M%y2 - M%y1 + 9
    M%g%s = max(16_int64, ceiling(sqrt(real(wx, real64)*real(wy, real64)/real(min(4*n, 1048576_int64), real64)), int64))
    do
       M%g%ncx = wx/M%g%s + 1; M%g%ncy = wy/M%g%s + 1
       if (M%g%ncx*M%g%ncy <= 4194304_int64) exit
       M%g%s = 2*M%g%s
    end do
    M%g%gx0 = M%x1 - 4; M%g%gy0 = M%y1 - 4
    allocate(M%sat(0:M%g%ncx, 0:M%g%ncy), cells(1024))
    M%sat = 0
    call mark(A); call mark(B)
    do cy = 1, M%g%ncy
       row = 0
       do cx = 1, M%g%ncx
          row = row + M%sat(cx, cy)
          M%sat(cx, cy) = M%sat(cx, cy - 1) + row
       end do
    end do
  contains
    subroutine hull(E)
      type(FragSet), intent(in) :: E
      do i = 1, E%n
         if (.not. in_rows(E, i, lo, hi)) cycle
         n = n + 1
         M%x1 = min(M%x1, E%x1(i), E%x2(i)); M%x2 = max(M%x2, E%x1(i), E%x2(i))
         M%y1 = min(M%y1, E%y1(i)); M%y2 = max(M%y2, E%y2(i))
      end do
    end subroutine hull
    subroutine mark(E)
      type(FragSet), intent(in) :: E
      integer(int64) :: k
      do i = 1, E%n
         if (.not. in_rows(E, i, lo, hi)) cycle
         call edge_cells(M%g, E%x1(i), E%y1(i), E%x2(i), E%y2(i), k, .false., cells, 0_int64)
         if (k > size(cells, kind=int64)) then
            deallocate(cells); allocate(cells(2*k))
         end if
         call edge_cells(M%g, E%x1(i), E%y1(i), E%x2(i), E%y2(i), k, .true., cells, 0_int64)
         do j = 1, k
            M%sat(mod(cells(j), M%g%ncx) + 1, cells(j)/M%g%ncx + 1) = 1
         end do
      end do
    end subroutine mark
  end subroutine mark_edges

  !> Does the box touch a marked cell (or lie within 2 dbu of one)?
  pure logical function near(M, x1, y1, x2, y2) result(r)
    type(MarkGrid), intent(in) :: M
    integer(int64), intent(in) :: x1, y1, x2, y2
    integer(int64) :: a, b, c, d
    r = .false.
    if (x1 > M%x2 + 2 .or. x2 < M%x1 - 2 .or. y1 > M%y2 + 2 .or. y2 < M%y1 - 2) return
    a = min(max((x1 - 2 - M%g%gx0)/M%g%s, 0_int64), M%g%ncx - 1)
    b = min(max((x2 + 2 - M%g%gx0)/M%g%s, 0_int64), M%g%ncx - 1) + 1
    c = min(max((y1 - 2 - M%g%gy0)/M%g%s, 0_int64), M%g%ncy - 1)
    d = min(max((y2 + 2 - M%g%gy0)/M%g%s, 0_int64), M%g%ncy - 1) + 1
    r = M%sat(b, d) - M%sat(a, d) - M%sat(b, c) + M%sat(a, c) > 0
  end function near

  pure logical function kept(E, i, lo, hi, M) result(r)
    type(FragSet), intent(in) :: E
    integer(int64), intent(in) :: i, lo, hi
    type(MarkGrid), intent(in) :: M
    r = in_rows(E, i, lo, hi)
    if (.not. r) r = near(M, min(E%x1(i), E%x2(i)), E%y1(i), max(E%x1(i), E%x2(i)), E%y2(i))
  end function kept

  pure integer(int64) function count_kept(E, lo, hi, M) result(n)
    type(FragSet), intent(in) :: E
    integer(int64), intent(in) :: lo, hi
    type(MarkGrid), intent(in) :: M
    integer(int64) :: i
    n = 0
    do i = 1, E%n
       if (kept(E, i, lo, hi, M)) n = n + 1
    end do
  end function count_kept

  !> Append the kept edges of E to T, windings times w.
  subroutine take_kept(E, lo, hi, M, w, T)
    type(FragSet), intent(in) :: E
    integer(int64), intent(in) :: lo, hi, w
    type(MarkGrid), intent(in) :: M
    type(FragSet), intent(inout) :: T
    integer(int64) :: i, n
    n = T%n
    do i = 1, E%n
       if (.not. kept(E, i, lo, hi, M)) cycle
       n = n + 1
       T%x1(n) = E%x1(i); T%y1(n) = E%y1(i); T%x2(n) = E%x2(i); T%y2(n) = E%y2(i); T%w(n) = w*E%w(i)
    end do
    T%n = n
  end subroutine take_kept

end module BandBooleanModule
