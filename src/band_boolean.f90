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
!   K is found with the profile of W: for each column of some dbu, the lowest and the highest row of W in it.
!   An edge is taken when its bounding box touches the profile (a superset, which changes nothing, see above).
!   The sweep runs over the rows [lo, hi] only. A trapezoid that ends on a cut row is kept aside and
!   joined with its continuation (TrapStitchSeams); all others are maximal already. The canonical order
!   sorts by the first row, so the bands' lists one after the other are the canonical list.
!
! Consecutive bands need mostly the same polygons, the more so on a wide layout, where the bands are thinner than
! the polygons. So the threads take a group of bands together: every chunk that meets the rows of the group is
! decoded once and the edges near these rows are kept; each band then picks its own. Only when an edge
! of W reaches far beyond the group, the chunks that its profile touches out there are read as well.
!
! The trapezoids on the cut rows are packed too and joined from the first band to the last, so that only
! those that reach the current cut are expanded.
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
  use ColdFileModule, only: ColdFreeMemory
  use CompactLayerModule, only: CompactSortPairs
  implicit none
  private

  public :: BandBoolean, BandPlanCount, BandBooleanStats, BandPrepare

  integer(int64), parameter :: K32 = 4294967296_int64      ! winding weight of the second operand
  integer(int64), parameter :: K_BINS = 8192_int64          ! rows of the edge histogram, at least
  integer(int64), parameter :: K_BAND_MOST = 524288_int64   ! edges in a band before memory counts more than time
  integer(int64), parameter :: K_EDGE_BYTES = 400_int64     ! memory of a band at work, per edge

  type :: BandBooleanStats
     integer(int64) :: bands = 0, edges = 0, max_band_edges = 0, sum_band_edges = 0
     integer(int64) :: traps = 0, boxes = 0, stitched = 0, anomalies = 0, crossings = 0, inexact = 0
     real(real64) :: t_select = 0, t_snap = 0, t_sweep = 0, t_join = 0      !< thread seconds, t_join wall
  end type BandBooleanStats

  !> Polygons gathered for one band.
  type :: PolyBuf
     integer(int64) :: np = 0, nv = 0
     integer(int64), allocatable :: po(:), x(:), y(:)
     logical, allocatable :: plain(:)
  end type PolyBuf

  !> Result of one band: finished trapezoids (packed) and those that touch a cut row.
  type :: BandOut
     type(TrapPack) :: z, c
  end type BandOut

  type :: TrapBuf
     integer(int64) :: n = 0
     type(Trapezoid), allocatable :: t(:)
  end type TrapBuf

  !> Edges kept from one chunk of operand side (1, 2).
  type :: EdgeList
     integer(int64) :: n = 0
     integer :: side = 1
     integer(int32) :: ylo = 0, yhi = -1                   !< rows of the edges
     integer(int32), allocatable :: v(:, :)                !< x1, y1, x2, y2, winding
  end type EdgeList

  !> Profile of a set of edges: lo(c):hi(c), the rows they take in column c (s dbu wide); lc, hc: of 64 columns.
  type :: Profile
     integer(int64) :: x0 = 0, s = 1, n = 0, y1 = 0, y2 = -1
     integer(int32), allocatable :: lo(:), hi(:), lc(:), hc(:)
  end type Profile

  !> The chunks of an OutlineSet by their first row; top(i): the last row of the first i of them.
  type :: ChunkRows
     integer(int32), allocatable :: c(:)
     integer(int64), allocatable :: top(:)
  end type ChunkRows

contains

  subroutine chunk_rows(S, R)
    type(OutlineSet), intent(in) :: S
    type(ChunkRows), intent(out) :: R
    integer(int64), allocatable :: key(:)
    integer(int64) :: i, last
    allocate(key(S%nch), R%c(S%nch), R%top(S%nch))
    do i = 1, S%nch
       key(i) = S%ch(i)%y1 + K32; R%c(i) = int(i, int32)
    end do
    if (S%nch > 1) call CompactSortPairs(key, R%c, S%nch)
    last = -huge(last)
    do i = 1, S%nch
       last = max(last, S%ch(R%c(i))%y2); R%top(i) = last
    end do
  end subroutine chunk_rows

  !> Threads for bands of about `edges` edges, so that they stay within half of the free memory.
  integer function band_threads(kpar, edges) result(k)
    integer, intent(in) :: kpar
    integer(int64), intent(in) :: edges
    k = int(max(1_int64, min(int(kpar, int64), ColdFreeMemory()/2/(K_EDGE_BYTES*max(1_int64, edges)))))
  end function band_threads

  !> i1:i2, the places in R of all chunks that can meet the rows [lo, hi].
  pure subroutine rows_range(S, R, lo, hi, i1, i2)
    type(OutlineSet), intent(in) :: S
    type(ChunkRows), intent(in) :: R
    integer(int64), intent(in) :: lo, hi
    integer(int64), intent(out) :: i1, i2
    integer(int64) :: l, h, m
    l = 0; h = S%nch                                     ! the last one that begins at or before hi
    do while (l < h)
       m = (l + h + 1)/2
       if (S%ch(R%c(m))%y1 <= hi) then
          l = m
       else
          h = m - 1
       end if
    end do
    i2 = l
    l = 1; h = S%nch + 1                                 ! the first with top >= lo
    do while (l < h)
       m = (l + h)/2
       if (R%top(m) >= lo) then
          h = m
       else
          l = m + 1
       end if
    end do
    i1 = l
  end subroutine rows_range

  !> Number of bands for A op B at about `target` edges per band; 1 when bands do not pay, because
  !> most edges are so tall that they would be in most of the bands. The bands go over the whole width, so
  !> with a larger mask they hold more edges: above K_BAND_MOST the bands may cost more work.
  integer(int64) function BandPlanCount(A, B, target) result(nb)
    type(OutlineSet), intent(in) :: A, B
    integer(int64), intent(in) :: target
    integer(int64), allocatable :: cut(:)
    integer(int64) :: tot, n
    real(real64) :: most
    tot = A%nv + B%nv
    nb = max(1_int64, tot/max(1_int64, target))
    do while (nb > 1)
       call band_cuts(A, B, nb, cut, n)
       nb = n
       if (nb <= 1) exit
       most = 2
       if (tot/(nb/2) > K_BAND_MOST) most = 4
       if (overlap_load(A, cut, nb) + overlap_load(B, cut, nb) <= most*real(tot, real64)) exit
       nb = nb/2
    end do
    nb = max(nb, 1_int64)
  end function BandPlanCount

  !> Expected work over all bands in edges, from the boxes and mean polygon heights of the chunks: the edges
  !> in a band, and a share for each chunk that is decoded to find them. The polygons of an ILT mask are tall
  !> and their edges short, so far more bands pay there than the height of the polygons suggests.
  real(real64) function overlap_load(S, cut, nb) result(w)
    type(OutlineSet), intent(in) :: S
    integer(int64), intent(in) :: cut(0:), nb
    integer(int64) :: c, k
    real(real64), parameter :: K_DECODE = 0.02_real64         ! decoding, shared by a group of bands, against sweeping
    real(real64) :: ov, hc, he
    w = 0
    do c = 1, S%nch
       hc = real(max(1_int64, S%ch(c)%y2 - S%ch(c)%y1), real64)
       he = edge_height(S%ch(c))
       k = band_at(cut, nb, S%ch(c)%y1)
       do while (k < nb)
          if (cut(k) > S%ch(c)%y2) exit
          ov = real(min(cut(k + 1), S%ch(c)%y2) - max(cut(k), S%ch(c)%y1), real64)
          w = w + real(S%ch(c)%nv, real64)*(K_DECODE + min(1.0_real64, (ov + he)/hc))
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
    real(real64), allocatable :: w(:)
    real(real64) :: acc, tot
    integer(int64) :: ymin, ymax, c, j, y, nbin
    ymin = huge(ymin); ymax = -huge(ymax)
    do c = 1, A%nch
       ymin = min(ymin, A%ch(c)%y1); ymax = max(ymax, A%ch(c)%y2)
    end do
    do c = 1, B%nch
       ymin = min(ymin, B%ch(c)%y1); ymax = max(ymax, B%ch(c)%y2)
    end do
    nbin = max(K_BINS, 4*nb)
    allocate(cut(0:nb), w(0:nbin - 1))
    n = 0
    if (ymin > ymax) then
       ymin = 0; ymax = 0
    end if
    cut(0) = ymin - 1
    w = 0
    call spread_edges(A); call spread_edges(B)
    tot = sum(w); acc = 0
    do j = 0, nbin - 2
       acc = acc + w(j)
       if (n + 1 >= nb) exit
       if (acc*real(nb, real64) < real(n + 1, real64)*tot) cycle
       y = ymin + ((j + 1)*(ymax - ymin + 1))/nbin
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
         j0 = ((S%ch(k)%y1 - ymin)*nbin)/(ymax - ymin + 1)
         j1 = ((S%ch(k)%y2 - ymin)*nbin)/(ymax - ymin + 1)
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
    type(ChunkRows) :: RA, RB
    type(TrapPack), allocatable :: pk(:)
    type(TrapBuf), allocatable :: row(:), wait(:)
    type(TrapBuf) :: open
    integer(int64), allocatable :: cut(:)
    integer(int64) :: nb, k, k0, k1, kf, kl, m, nbox, margin
    integer :: s1, kt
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
    call chunk_rows(A, RA); call chunk_rows(B, RB)
    kt = band_threads(kpar, st%edges/nb)
    margin = 8*int(mean_edge(A, B), int64)
    do k0 = 0, nb - 1, 2*kt
       call band_group(A, B, RA, RB, op, ori, kt, margin, cut(k0:min(nb, k0 + 2*kt)), out(k0:min(nb, k0 + 2*kt) - 1), st, status)
       if (status /= 0) exit
    end do
    if (status /= 0 .or. st%anomalies /= 0) then
       status = max(status, 3); return
    end if
    ! ---- join the trapezoids that touch a cut row, hand each to the band of its first row. A band is
    ! finished when no open trapezoid (one that reaches the last cut) begins in it.
    t0 = omp_get_wtime()
    allocate(row(0:4*kt - 1), wait(0:nb - 1))
    nbox = 0; kf = 0
    do k0 = 0, nb - 1, 4*kt
       k1 = min(nb, k0 + 4*kt) - 1
       !$omp parallel do num_threads(kt) schedule(dynamic, 1) private(s1) reduction(max:status)
       do k = k0, k1
          row(k - k0)%n = out(k)%c%n
          call TrapPackDecode(out(k)%c, row(k - k0)%t, s1)
          call TrapPackRelease(out(k)%c)
          status = max(status, s1)
       end do
       !$omp end parallel do
       if (status /= 0) exit
       do k = k0, k1
          call join_cut(open, row(k - k0), k, nb, cut, wait, st%stitched)
       end do
       kl = k1
       if (open%n > 0) kl = min(kl, band_at(cut, nb, int(minval(open%t(1:open%n)%y1), int64)) - 1)
       !$omp parallel do num_threads(kt) schedule(dynamic, 1) private(m, s1) reduction(max:status) reduction(+:nbox)
       do k = kf, kl
          call finish_band(out(k)%z, wait(k), pk(k + 1), m, s1)
          nbox = nbox + m
          status = max(status, s1)
       end do
       !$omp end parallel do
       kf = max(kf, kl + 1)
    end do
    if (status /= 0) return
    call TrapColdJoin(pk, nb, R)
    st%traps = R%n; st%boxes = nbox
    st%t_join = omp_get_wtime() - t0
  end subroutine BandBoolean

  !> open: the trapezoids that reach row cut(k), from the bands before k; c: those of band k that touch one of its
  !> cuts. Afterwards open holds those that reach cut(k + 1); the others are in wait, at the band they begin in.
  subroutine join_cut(open, c, k, nb, cut, wait, stitched)
    type(TrapBuf), intent(inout) :: open, c, wait(0:)
    integer(int64), intent(in) :: k, nb, cut(0:)
    integer(int64), intent(inout) :: stitched
    type(TrapBuf) :: u
    integer(int64) :: i, m
    allocate(u%t(max(1_int64, open%n + c%n)))
    if (open%n > 0) u%t(1:open%n) = open%t(1:open%n)
    u%n = open%n; open%n = 0
    do i = 1, c%n
       if (u%n > 0 .and. int(c%t(i)%y1, int64) == cut(k)) then
          u%n = u%n + 1; u%t(u%n) = c%t(i)
       else
          call hand(c%t(i))
       end if
    end do
    m = u%n
    if (m > 1) call TrapStitchSeams(u%t, u%n, 1_int64)
    stitched = stitched + m - u%n
    do i = 1, u%n
       call hand(u%t(i))
    end do
    c%n = 0
  contains
    subroutine hand(t)
      type(Trapezoid), intent(in) :: t
      if (k < nb - 1 .and. int(t%y2, int64) == cut(k + 1)) then
         call put(open, t)
      else
         call put(wait(band_at(cut, nb, int(t%y1, int64))), t)
      end if
    end subroutine hand
    subroutine put(b, t)
      type(TrapBuf), intent(inout) :: b
      type(Trapezoid), intent(in) :: t
      type(Trapezoid), allocatable :: g(:)
      if (.not. allocated(b%t)) allocate(b%t(64))
      if (b%n == size(b%t, kind=int64)) then
         allocate(g(2*b%n)); g(1:b%n) = b%t(1:b%n); call move_alloc(g, b%t)
      end if
      b%n = b%n + 1; b%t(b%n) = t
    end subroutine put
  end subroutine join_cut

  !> p = the trapezoids of z and c in canonical order; nbox of them are boxes. z and c are released.
  !> (A procedure, not the body of the loop: ifx does not free private allocatables of a derived type
  !> at the end of a parallel region.)
  subroutine finish_band(z, c, p, nbox, status)
    type(TrapPack), intent(inout) :: z, p
    type(TrapBuf), intent(inout) :: c
    integer(int64), intent(out) :: nbox
    integer, intent(out) :: status
    type(Trapezoid), allocatable :: t(:), u(:)
    integer(int64) :: i, n
    integer :: s1
    call TrapPackDecode(z, t, status)
    n = z%n
    if (c%n > 0) then
       allocate(u(n + c%n))
       u(1:n) = t(1:n); u(n + 1:n + c%n) = c%t(1:c%n)
       n = n + c%n
       call move_alloc(u, t)
       call CompactTrapCanonSort(t, n)
       call TrapPackEncode(t, n, p, s1, disk=.true.)
       status = max(status, s1)
       call TrapPackRelease(z)
    else
       call TrapPackMove(z, p)
    end if
    if (allocated(c%t)) deallocate(c%t)
    c%n = 0
    nbox = 0
    do i = 1, n
       if (trap_is_box(t(i))) nbox = nbox + 1
    end do
  end subroutine finish_band

  !> The bands [cut(k), cut(k + 1)], k = 0 .. size(out) - 1. margin: rows beyond the group that are read with it.
  subroutine band_group(A, B, RA, RB, op, ori, kt, margin, cut, out, st, status)
    type(OutlineSet), intent(in) :: A, B
    type(ChunkRows), intent(in) :: RA, RB
    integer(int32), intent(in) :: op
    logical, intent(in) :: ori
    integer, intent(in) :: kt
    integer(int64), intent(in) :: margin, cut(0:)
    type(BandOut), intent(inout) :: out(0:)
    type(BandBooleanStats), intent(inout) :: st
    integer, intent(inout) :: status
    type(EdgeList), allocatable :: L(:), T(:)
    type(Profile), allocatable :: P(:)
    integer(int64), allocatable :: who(:)                  ! chunk of A, or minus the chunk of B
    logical, allocatable :: far(:)
    integer(int64) :: n, m, k, i, lo, hi, reach, y1, y2, rows(2)
    integer :: s1
    real(real64) :: t0
    n = size(out, kind=int64)
    t0 = omp_get_wtime()
    ! ---- the edges in the rows of the group and a margin, in which most edges of its bands end
    reach = min((cut(n) - cut(0))/2, margin) + 4
    lo = cut(0) - reach; hi = cut(n) + reach
    allocate(P(0:n - 1), far(0:n - 1))
    call list_chunks(lo, hi)
    allocate(L(m))
    !$omp parallel num_threads(kt) private(s1) reduction(max:status)
    !$omp do schedule(dynamic, 1)
    do i = 1, m
       if (who(i) > 0) then
          call read_chunk(A%ch(who(i)), 1, ori, lo, hi, L(i), s1)
       else
          call read_chunk(B%ch(-who(i)), 2, ori, lo, hi, L(i), s1)
       end if
       status = max(status, s1)
    end do
    !$omp end do
    !$omp do schedule(dynamic, 1)
    do k = 0, n - 1
       call make_profile(L(1:m), cut(k), cut(k + 1), P(k))
       far(k) = P(k)%n > 0 .and. (P(k)%y1 - 2 < lo .or. P(k)%y2 + 2 > hi)
    end do
    !$omp end do
    !$omp end parallel
    if (status /= 0) return
    ! ---- and beyond them, near the edges that go on
    if (any(far)) then
       y1 = minval(P%y1, mask=far) - 2; y2 = maxval(P%y2, mask=far) + 2
       k = m
       call list_chunks(y1, y2)
       allocate(T(k + m))
       do i = 1, k
          T(i)%n = L(i)%n; T(i)%side = L(i)%side; T(i)%ylo = L(i)%ylo; T(i)%yhi = L(i)%yhi
          call move_alloc(L(i)%v, T(i)%v)
       end do
       call move_alloc(T, L)
       !$omp parallel do num_threads(kt) schedule(dynamic, 1) private(s1) reduction(max:status)
       do i = 1, m
          if (who(i) > 0) then
             call read_far(A%ch(who(i)), 1, ori, lo, hi, P, far, L(k + i), s1)
          else
             call read_far(B%ch(-who(i)), 2, ori, lo, hi, P, far, L(k + i), s1)
          end if
          status = max(status, s1)
       end do
       !$omp end parallel do
       m = k + m
       if (status /= 0) return
    end if
    st%t_select = st%t_select + (omp_get_wtime() - t0)*kt
    !$omp parallel do num_threads(kt) schedule(dynamic, 1) private(s1) reduction(max:status)
    do k = 0, n - 1
       call one_band(L(1:m), P(k), op, cut(k), cut(k + 1), out(k), st, s1)
       status = max(status, s1)
    end do
    !$omp end parallel do
  contains
    !> who(1:m): the chunks that meet the rows [r1, r2]
    subroutine list_chunks(r1, r2)
      integer(int64), intent(in) :: r1, r2
      integer(int64) :: i1, i2, j1, j2
      call rows_range(A, RA, r1, r2, i1, i2); call rows_range(B, RB, r1, r2, j1, j2)
      if (allocated(who)) deallocate(who)
      allocate(who(max(0_int64, i2 - i1 + 1) + max(0_int64, j2 - j1 + 1)))
      m = 0; rows = [r1, r2]
      call add(A, RA, i1, i2, 1_int64); call add(B, RB, j1, j2, -1_int64)
    end subroutine list_chunks
    subroutine add(S, R, i1, i2, sgn)
      type(OutlineSet), intent(in) :: S
      type(ChunkRows), intent(in) :: R
      integer(int64), intent(in) :: i1, i2, sgn
      integer(int64) :: q
      do q = i1, i2
         if (S%ch(R%c(q))%y2 < rows(1) .or. S%ch(R%c(q))%y1 > rows(2) .or. S%ch(R%c(q))%nv == 0) cycle
         m = m + 1; who(m) = sgn*R%c(q)
      end do
    end subroutine add
  end subroutine band_group

  !> Mean height of an edge, about: a polygon of n edges goes up and down once or twice.
  pure real(real64) function mean_edge(A, B) result(h)
    type(OutlineSet), intent(in) :: A, B
    integer(int64) :: c
    h = 0
    do c = 1, A%nch
       h = h + edge_height(A%ch(c))*real(A%ch(c)%nv, real64)
    end do
    do c = 1, B%nch
       h = h + edge_height(B%ch(c))*real(B%ch(c)%nv, real64)
    end do
    h = h/real(max(1_int64, A%nv + B%nv), real64)
  end function mean_edge

  pure real(real64) function edge_height(C) result(h)
    type(OutlineChunk), intent(in) :: C
    h = real(C%h, real64)*min(1.0_real64, 4.0_real64*real(C%np, real64)/real(max(1_int64, C%nv), real64))
  end function edge_height

  !> L: the edges of chunk C that meet the rows [lo, hi].
  subroutine read_chunk(C, side, ori, lo, hi, L, status)
    type(OutlineChunk), intent(in) :: C
    integer, intent(in) :: side
    logical, intent(in) :: ori
    integer(int64), intent(in) :: lo, hi
    type(EdgeList), intent(inout) :: L
    integer, intent(out) :: status
    type(PolyBuf) :: P
    type(FragSet) :: E
    integer(int64), allocatable :: po(:), x(:), y(:)
    logical, allocatable :: take(:)
    integer(int64) :: k, i
    call OutlineChunkDecode(C, po, x, y, status)
    if (status /= 0) return
    do k = 1, C%np
       if (meets_rows(y, po(k), po(k + 1) - 1, lo, hi)) call put_poly(P, x, y, po(k), po(k + 1) - 1, is_plain(C, k))
    end do
    call build(P, ori, E, status)
    if (status /= 0) return
    allocate(take(E%n))
    do i = 1, E%n
       take(i) = E%y1(i) <= hi .and. E%y2(i) >= lo
    end do
    call keep_edges(E, take, side, L)
  end subroutine read_chunk

  !> L: the edges of chunk C outside the rows [lo, hi] whose box touches a profile P(k) with far(k).
  subroutine read_far(C, side, ori, lo, hi, P, far, L, status)
    type(OutlineChunk), intent(in) :: C
    integer, intent(in) :: side
    logical, intent(in) :: ori, far(0:)
    integer(int64), intent(in) :: lo, hi
    type(Profile), intent(in) :: P(0:)
    type(EdgeList), intent(inout) :: L
    integer, intent(out) :: status
    type(PolyBuf) :: Q
    type(FragSet) :: E
    integer(int64), allocatable :: po(:), x(:), y(:)
    logical, allocatable :: take(:)
    integer(int64) :: k, i, a, b
    status = 0
    if (C%y1 >= lo .and. C%y2 <= hi) return
    if (.not. near_far(C%x1, C%y1, C%x2, C%y2)) return
    call OutlineChunkDecode(C, po, x, y, status)
    if (status /= 0) return
    do k = 1, C%np
       a = po(k); b = po(k + 1) - 1
       if (b < a) cycle
       if (near_far(minval(x(a:b)), minval(y(a:b)), maxval(x(a:b)), maxval(y(a:b)))) &
            call put_poly(Q, x, y, a, b, is_plain(C, k))
    end do
    call build(Q, ori, E, status)
    if (status /= 0) return
    allocate(take(E%n))
    do i = 1, E%n
       take(i) = E%y1(i) > hi .or. E%y2(i) < lo
       if (take(i)) take(i) = near_far(min(E%x1(i), E%x2(i)), E%y1(i), max(E%x1(i), E%x2(i)), E%y2(i))
    end do
    call keep_edges(E, take, side, L)
  contains
    pure logical function near_far(x1, y1, x2, y2) result(r)
      integer(int64), intent(in) :: x1, y1, x2, y2
      integer(int64) :: q
      r = .false.
      do q = 0, size(far) - 1
         if (.not. far(q)) cycle
         r = touches(P(q), x1, y1, x2, y2)
         if (r) return
      end do
    end function near_far
  end subroutine read_far

  subroutine keep_edges(E, take, side, L)
    type(FragSet), intent(in) :: E
    logical, intent(in) :: take(:)
    integer, intent(in) :: side
    type(EdgeList), intent(inout) :: L
    integer(int64) :: i, n
    n = count(take(1:E%n), kind=int64)
    L%n = n; L%side = side
    if (n == 0) return
    allocate(L%v(5, n))
    n = 0
    do i = 1, E%n
       if (.not. take(i)) cycle
       n = n + 1
       L%v(:, n) = int([E%x1(i), E%y1(i), E%x2(i), E%y2(i), E%w(i)], int32)
    end do
    L%ylo = minval(L%v(2, :)); L%yhi = maxval(L%v(4, :))
  end subroutine keep_edges

  !> Profile of the edges in L that meet the rows [lo, hi]. Every point within 1 dbu of such an edge lies within
  !> 1 dbu of the rows of a column it is in, or next to.
  subroutine make_profile(L, lo, hi, P)
    type(EdgeList), intent(in) :: L(:)
    integer(int64), intent(in) :: lo, hi
    type(Profile), intent(inout) :: P
    integer(int64), parameter :: K_COLS = 2097152_int64
    integer(int64) :: i, j, n, x1, x2, a, b, c, q
    integer(int32) :: yl, yh
    real(real64) :: g, ya, yb
    n = 0; x1 = huge(x1); x2 = -huge(x2)
    P%y1 = huge(P%y1); P%y2 = -huge(P%y2)
    do j = 1, size(L, kind=int64)
       if (L(j)%n == 0 .or. L(j)%ylo > hi .or. L(j)%yhi < lo) cycle
       do i = 1, L(j)%n
          associate (v => L(j)%v(:, i))
            if (v(2) > hi .or. v(4) < lo) cycle
            n = n + 1
            x1 = min(x1, int(min(v(1), v(3)), int64)); x2 = max(x2, int(max(v(1), v(3)), int64))
            P%y1 = min(P%y1, int(v(2), int64)); P%y2 = max(P%y2, int(v(4), int64))
          end associate
       end do
    end do
    P%n = 0
    if (n == 0) return
    P%x0 = x1 - 1
    P%s = max(8_int64, (x2 - x1 + 3)/min(4*n, K_COLS) + 1)
    P%n = (x2 + 1 - P%x0)/P%s + 1
    allocate(P%lo(0:P%n - 1), P%hi(0:P%n - 1), P%lc(0:(P%n - 1)/64), P%hc(0:(P%n - 1)/64))
    P%lo = huge(yl); P%hi = -huge(yh)
    do j = 1, size(L, kind=int64)
       if (L(j)%n == 0 .or. L(j)%ylo > hi .or. L(j)%yhi < lo) cycle
       do i = 1, L(j)%n
          associate (v => L(j)%v(:, i))
            if (v(2) > hi .or. v(4) < lo) cycle
            x1 = min(v(1), v(3)); x2 = max(v(1), v(3))
            a = (x1 - 1 - P%x0)/P%s; b = (x2 + 1 - P%x0)/P%s
            if (b <= a + 1) then
               P%lo(a:b) = min(P%lo(a:b), v(2)); P%hi(a:b) = max(P%hi(a:b), v(4))
            else
               g = real(int(v(4), int64) - v(2), real64)/real(int(v(3), int64) - v(1), real64)
               do c = a, b                                      ! the part of the edge over column c
                  ya = v(2) + g*real(min(max(P%x0 + c*P%s - 1, x1), x2) - v(1), real64)
                  yb = v(2) + g*real(min(max(P%x0 + (c + 1)*P%s + 1, x1), x2) - v(1), real64)
                  yl = int(max(int(v(2), int64), floor(min(ya, yb), int64) - 1), int32)
                  yh = int(min(int(v(4), int64), ceiling(max(ya, yb), int64) + 1), int32)
                  P%lo(c) = min(P%lo(c), yl); P%hi(c) = max(P%hi(c), yh)
               end do
            end if
          end associate
       end do
    end do
    do q = 0, (P%n - 1)/64
       P%lc(q) = minval(P%lo(64*q:min(P%n, 64*q + 64) - 1)); P%hc(q) = maxval(P%hi(64*q:min(P%n, 64*q + 64) - 1))
    end do
  end subroutine make_profile

  !> Does the box come within 2 dbu of the profile?
  pure logical function touches(P, x1, y1, x2, y2) result(r)
    type(Profile), intent(in) :: P
    integer(int64), intent(in) :: x1, y1, x2, y2
    integer(int64) :: a, b, c
    r = .false.
    if (P%n == 0) return
    if (y1 > P%y2 + 2 .or. y2 < P%y1 - 2 .or. x2 + 2 < P%x0 .or. x1 - 2 > P%x0 + P%n*P%s) return
    a = max(0_int64, x1 - 2 - P%x0)/P%s; b = min(P%n - 1, max(0_int64, x2 + 2 - P%x0)/P%s)
    c = a
    do while (c <= b)
       if (P%lc(c/64) > y2 + 2 .or. P%hc(c/64) < y1 - 2) then
          c = 64*(c/64) + 64; cycle
       end if
       if (P%lo(c) <= y2 + 2 .and. P%hi(c) >= y1 - 2) then
          r = .true.; return
       end if
       c = c + 1
    end do
  end function touches

  !> The trapezoids in the rows [lo, hi]. L: all edges that meet them, and all near those (profile P).
  subroutine one_band(L, P, op, lo, hi, out, st, status)
    type(EdgeList), intent(in) :: L(:)
    type(Profile), intent(inout) :: P
    integer(int32), intent(in) :: op
    integer(int64), intent(in) :: lo, hi
    type(BandOut), intent(inout) :: out
    type(BandBooleanStats), intent(inout) :: st            !< shared by the bands
    integer, intent(out) :: status
    type(FragSet) :: E, F
    type(TrapMergeStats) :: sk
    type(TrapList) :: res(1)
    type(Trapezoid), allocatable :: keep(:), c(:)
    integer(int32) :: ops(1)
    integer(int64) :: i, j, n, nc, ne, x1, y1, x2, y2
    integer :: pass, s1
    real(real64) :: t0, t1, t2, t3
    status = 0
    if (P%n == 0) return
    t0 = omp_get_wtime()
    do pass = 1, 2
       n = 0
       do j = 1, size(L, kind=int64)
          if (L(j)%n == 0 .or. L(j)%ylo > P%y2 + 2 .or. L(j)%yhi < P%y1 - 2) cycle
          do i = 1, L(j)%n
             x1 = L(j)%v(1, i); y1 = L(j)%v(2, i); x2 = L(j)%v(3, i); y2 = L(j)%v(4, i)
             if (y1 > hi .or. y2 < lo) then
                if (.not. touches(P, min(x1, x2), y1, max(x1, x2), y2)) cycle
             end if
             n = n + 1
             if (pass == 1) cycle
             E%x1(n) = x1; E%y1(n) = y1; E%x2(n) = x2; E%y2(n) = y2
             E%w(n) = L(j)%v(5, i)*merge(1_int64, K32, L(j)%side == 1)
          end do
       end do
       if (pass == 1) allocate(E%x1(n), E%y1(n), E%x2(n), E%y2(n), E%w(n))
    end do
    E%n = n
    deallocate(P%lo, P%hi, P%lc, P%hc)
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
    n = 0; nc = 0
    do i = 1, res(1)%n
       if (int(res(1)%t(i)%y1, int64) == lo .or. int(res(1)%t(i)%y2, int64) == hi) nc = nc + 1
    end do
    allocate(c(max(1_int64, nc)))
    nc = 0
    do i = 1, res(1)%n
       if (int(res(1)%t(i)%y1, int64) == lo .or. int(res(1)%t(i)%y2, int64) == hi) then
          nc = nc + 1; c(nc) = res(1)%t(i)
       else
          n = n + 1
          if (n /= i) res(1)%t(n) = res(1)%t(i)
       end if
    end do
    call move_alloc(res(1)%t, keep)
    call TrapPackEncode(keep, n, out%z, s1, disk=.true.); status = max(status, s1)
    call TrapPackEncode(c, nc, out%c, s1, disk=.true.); status = max(status, s1)
    t3 = omp_get_wtime()
    !$omp critical (band_boolean_stats)
    st%max_band_edges = max(st%max_band_edges, ne); st%sum_band_edges = st%sum_band_edges + ne
    st%anomalies = st%anomalies + sk%anomalies
    st%crossings = st%crossings + sk%crossings; st%inexact = st%inexact + sk%crossings_inexact
    st%t_select = st%t_select + (t1 - t0); st%t_snap = st%t_snap + (t2 - t1); st%t_sweep = st%t_sweep + (t3 - t2)
    !$omp end critical (band_boolean_stats)
  end subroutine one_band

  subroutine build(P, ori, E, status)
    type(PolyBuf), intent(inout) :: P
    logical, intent(in) :: ori
    type(FragSet), intent(inout) :: E
    integer, intent(out) :: status
    status = 0
    if (P%np > 0) call TrapBuildEdges(P%np, P%po, P%x, P%y, E, status, ori, P%plain)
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

  subroutine put_poly(P, x, y, a, b, plain)
    type(PolyBuf), intent(inout) :: P
    integer(int64), intent(in) :: x(:), y(:), a, b
    logical, intent(in) :: plain
    integer(int64), allocatable :: g(:)
    logical, allocatable :: q(:)
    integer(int64) :: m
    m = b - a + 1
    if (.not. allocated(P%po)) then
       allocate(P%po(1025), P%plain(1025), P%x(8192), P%y(8192)); P%po(1) = 1
    end if
    if (P%np + 2 > size(P%po, kind=int64)) then
       allocate(g(2*size(P%po, kind=int64))); g(1:P%np + 1) = P%po(1:P%np + 1); call move_alloc(g, P%po)
       allocate(q(size(P%po, kind=int64))); q(1:P%np) = P%plain(1:P%np); call move_alloc(q, P%plain)
    end if
    if (P%nv + m > size(P%x, kind=int64)) then
       allocate(g(2*(P%nv + m))); g(1:P%nv) = P%x(1:P%nv); call move_alloc(g, P%x)
       allocate(g(2*(P%nv + m))); g(1:P%nv) = P%y(1:P%nv); call move_alloc(g, P%y)
    end if
    P%x(P%nv + 1:P%nv + m) = x(a:b); P%y(P%nv + 1:P%nv + m) = y(a:b)
    P%nv = P%nv + m; P%np = P%np + 1; P%po(P%np + 1) = P%nv + 1
    P%plain(P%np) = plain
  end subroutine put_poly

  pure logical function is_plain(C, k) result(r)
    type(OutlineChunk), intent(in) :: C
    integer(int64), intent(in) :: k
    r = allocated(C%rough)
    if (r) r = .not. any(C%rough == k)
  end function is_plain

  !> Note which polygons of S touch themselves in a way that has to be resolved (few, as a rule). A band sees
  !> all of a polygon, and without this every band of every operation finds out again.
  subroutine BandPrepare(S, status)
    type(OutlineSet), intent(inout) :: S
    integer, intent(out) :: status
    integer(int64) :: c
    integer :: s1
    status = 0
    !$omp parallel do schedule(dynamic, 1) private(s1) reduction(max:status)
    do c = 1, S%nch
       if (allocated(S%ch(c)%rough)) cycle
       call prepare_chunk(S%ch(c), s1)
       status = max(status, s1)
    end do
    !$omp end parallel do
  end subroutine BandPrepare

  subroutine prepare_chunk(C, status)
    type(OutlineChunk), intent(inout) :: C
    integer, intent(out) :: status
    integer(int64), allocatable :: po(:), x(:), y(:)
    integer(int64) :: k
    logical, allocatable :: bad(:)
    call OutlineChunkDecode(C, po, x, y, status)
    if (status /= 0) return
    allocate(bad(C%np))
    do k = 1, C%np
       bad(k) = .not. TrapPolygonPlain(x, y, po(k), po(k + 1) - 1)
    end do
    allocate(C%rough(count(bad)))
    C%rough = pack([(int(k, int32), k = 1, C%np)], bad)
  end subroutine prepare_chunk

end module BandBooleanModule
