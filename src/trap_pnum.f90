! File   : trap_pnum.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: Polygon numbering (PNUM) of a canonical trapezoid set (TrapMergeModule output: interior-
!          disjoint maximal horizontal trapezoids with lattice-line sides, all region vertices on
!          lattice points). The PNUM polygons are the connected components of the closed region:
!          pieces that share an edge or only a corner belong to the same polygon (the box-PNUM rule,
!          and KLayout's merged() with min_coherence off).
!
! Contacts. Two distinct canonical trapezoids never share a side segment (the sweep would have made
! them one interval), and if they meet at a point strictly inside both y-ranges their two sides
! through it would have to be one line, i.e. a shared segment. So every contact lies on a row that
! is the bottom or top row of one of the two pieces. For every piece and each of its two rows y, the
! pieces whose closed x-extent at y meets the closed edge are found in a uniform cell grid and
! tested exactly (rationals with denominators dy < 2**31, compared in i128). Union-find over the
! contacts gives the components.
!
! Canonical numbering. A polygon's key is its lowest, then leftmost, vertex (a lattice point: the
! left end of a bottom edge on its lowest row). Distinct components cannot share it, so ordinals
! 1..np in key order do not depend on how the region was cut into pieces, the band count or threads.
!
! Per polygon: key vertex, exact 2A (integer; exact per-slope accumulation), bounding box (exact:
! extremes are attained at lattice vertices), piece count.
module TrapPNumModule
  use, intrinsic :: iso_fortran_env, only: int32, int64, real64
  use omp_lib
  use, intrinsic :: iso_c_binding, only: c_int, c_int32_t, c_int64_t, c_double
  use WideIntModule
  use TrapezoidModule
  use TrapOutCapiModule
  use CompactLayerModule, only: CompactSortPairs
  use SlabPairsModule, only: sort_by_key
  implicit none
  private

  integer(int64), parameter :: KB = 1073741824_int64        ! 2**30
  integer(int64), parameter :: K31 = 2147483648_int64       ! 2**31
  integer(int64), parameter :: K_CROWDED = 256              !< pieces in a grid cell: refine it

  !> PNUM result. lab(i) = ordinal (1..np) of piece i.
  type, public :: TrapPolys
     integer(int64) :: np = 0, contacts = 0, anomalies = 0
     integer(int64), allocatable :: lab(:)
     integer(int64), allocatable :: vx(:), vy(:)            !> lowest-leftmost vertex
     integer(int64), allocatable :: area2(:)                !> exact 2A
     integer(int64), allocatable :: x1(:), y1(:), x2(:), y2(:)
     integer(int64), allocatable :: npieces(:)
     !> outline measures (TrapPolyOutline): vertices per boundary visit, holes, perimeter (dbu)
     logical :: have_outline = .false.
     integer(int64), allocatable :: nvert(:), holes(:)
     real(real64), allocatable :: perim(:)
     integer(int64) :: outline_anomalies = 0
     real(real64) :: t_grid = 0, t_contacts = 0, t_union = 0, t_props = 0, t_outline = 0
  end type TrapPolys

  type :: PairBuf
     integer(int64) :: n = 0
     integer(int64), allocatable :: a(:), b(:)
  end type PairBuf

  public :: TrapPNum, traps_touch, TrapPolyOutline, TrapRecords


contains

  pure logical function traps_touch(a, b, y) result(touch)
    ! closed x-extents of a and b at row y intersect: la <= rb and lb <= ra
    type(Trapezoid), intent(in) :: a, b
    integer(int64), intent(in) :: y
    integer(int64) :: ya, yb
    ya = a%y1; yb = b%y1
    touch = side_x_cmp(a%l, ya, b%r, yb, y) <= 0 .and. side_x_cmp(b%l, yb, a%r, ya, y) <= 0
  end function traps_touch

  subroutine TrapPNum(t, n, P)
    type(Trapezoid), intent(in) :: t(:)
    integer(int64), intent(in) :: n
    type(TrapPolys), intent(inout) :: P
    integer(int64), allocatable :: bx1(:), bx2(:), nreg(:), roff(:), rkey(:), par(:), ckey(:)
    integer(int64), allocatable :: ord_of_root(:), roots(:), cstart(:), ukey(:)
    integer(int32), allocatable :: rval(:), ridx(:)
    integer(int64) :: i, j, s, gx0, gy0, ncx, ncy, cx1, cx2, cy1, cy2, cx, cy, m, tot, nu
    integer(int64) :: xmin, xmax, ymin, ymax, npairs, r
    real(real64) :: sumarea, t0
    integer :: nt, tid
    type(PairBuf), allocatable :: pb(:)

    t0 = omp_get_wtime()
    call free_polys(P)
    allocate(P%lab(max(n, 1_int64)))
    if (n == 0) then
       call alloc_props(P, 0_int64); return
    end if
    ! ---- piece bounding boxes (exact integers: floor / ceil of the four corners)
    allocate(bx1(n), bx2(n))
    xmin = huge(xmin); xmax = -huge(xmax); ymin = huge(ymin); ymax = -huge(ymax); sumarea = 0
    !$omp parallel do reduction(min:xmin,ymin) reduction(max:xmax,ymax) reduction(+:sumarea)
    do i = 1, n
       bx1(i) = min(side_x_floor(t(i)%l, int(t(i)%y1, int64), int(t(i)%y1, int64)), &
                    side_x_floor(t(i)%l, int(t(i)%y1, int64), int(t(i)%y2, int64)))
       bx2(i) = max(side_x_ceil(t(i)%r, int(t(i)%y1, int64), int(t(i)%y1, int64)), &
                    side_x_ceil(t(i)%r, int(t(i)%y1, int64), int(t(i)%y2, int64)))
       xmin = min(xmin, bx1(i)); xmax = max(xmax, bx2(i))
       ymin = min(ymin, int(t(i)%y1, int64)); ymax = max(ymax, int(t(i)%y2, int64))
       sumarea = sumarea + real(bx2(i) - bx1(i) + 1, real64)*real(t(i)%y2 - t(i)%y1 + 1, real64)
    end do
    !$omp end parallel do
    ! cell side: about one piece per cell (pieces are interior-disjoint, so the registrations are
    ! bounded by area / s**2 + perimeter / s + 4 n)
    s = max(1_int64, int(sqrt(sumarea / real(n, real64)), int64))
    gx0 = xmin; gy0 = ymin
    ncx = (xmax - xmin) / s + 1; ncy = (ymax - ymin) / s + 1
    do while (ncx > 0 .and. ncy > huge(1_int64) / max(ncx, 1_int64) / 4)
       s = 2*s; ncx = (xmax - xmin) / s + 1; ncy = (ymax - ymin) / s + 1
    end do
    ! ---- register every piece in the cells of its bounding box
    if (n >= int(huge(1_int32), int64)) error stop 'TrapPNum: trapezoid count exceeds int32 index limit'
    allocate(nreg(n), roff(n + 1))
    !$omp parallel do
    do i = 1, n
       nreg(i) = ((bx2(i) - gx0) / s - (bx1(i) - gx0) / s + 1) * &
                 ((int(t(i)%y2, int64) - gy0) / s - (int(t(i)%y1, int64) - gy0) / s + 1)
    end do
    !$omp end parallel do
    roff(1) = 0
    do i = 1, n
       roff(i + 1) = roff(i) + nreg(i)
    end do
    tot = roff(n + 1)
    allocate(rkey(tot), rval(tot))
    !$omp parallel do private(cx1, cx2, cy1, cy2, cx, cy, m)
    do i = 1, n
       cx1 = (bx1(i) - gx0) / s; cx2 = (bx2(i) - gx0) / s
       cy1 = (int(t(i)%y1, int64) - gy0) / s; cy2 = (int(t(i)%y2, int64) - gy0) / s
       m = roff(i)
       do cy = cy1, cy2
          do cx = cx1, cx2
             m = m + 1; rkey(m) = cy*ncx + cx; rval(m) = int(i, int32)
          end do
       end do
    end do
    !$omp end parallel do
    deallocate(nreg)
    call CompactSortPairs(rkey, rval, tot)
    call run_starts(rkey, tot, ukey, cstart, nu)
    P%t_grid = omp_get_wtime() - t0; t0 = omp_get_wtime()

    ! ---- contacts: for every piece row (bottom and top), pieces spanning that row whose closed
    !      extent meets the closed edge
    nt = omp_get_max_threads()
    allocate(pb(0:nt - 1))
    !$omp parallel default(shared)
    call contacts_worker(t, n, s, gx0, gy0, ncx, bx1, ukey, nu, cstart, rval, pb)
    !$omp barrier
    call crowded_worker(t, s, gy0, ncx, ukey, nu, cstart, rval, pb)
    !$omp end parallel
    deallocate(rkey, rval, ukey, cstart, bx1, bx2)
    P%t_contacts = omp_get_wtime() - t0; t0 = omp_get_wtime()

    ! ---- union-find (union by smaller index root, path halving): deterministic roots
    allocate(par(n))
    do i = 1, n
       par(i) = i
    end do
    npairs = 0
    do tid = 0, nt - 1
       do m = 1, pb(tid)%n
          call uf_union(par, pb(tid)%a(m), pb(tid)%b(m))
       end do
       npairs = npairs + pb(tid)%n
    end do
    deallocate(pb)
    P%contacts = npairs
    do i = 1, n
       par(i) = uf_find(par, i)
    end do
    ! ---- canonical ordinals: lowest-leftmost vertex per component
    allocate(ckey(n))
    ckey = huge(1_int64)
    do i = 1, n
       r = par(i)
       ckey(r) = min(ckey(r), (int(t(i)%y1, int64) + KB)*K31 + &
                 (side_x_floor(t(i)%l, int(t(i)%y1, int64), int(t(i)%y1, int64)) + KB))
    end do
    m = 0
    do i = 1, n
       if (par(i) == i) m = m + 1
    end do
    P%np = m
    allocate(roots(m), ridx(m), ord_of_root(n))
    m = 0
    do i = 1, n
       if (par(i) == i) then
          m = m + 1; roots(m) = ckey(i); ridx(m) = int(i, int32)
       end if
    end do
    if (m > 1) call CompactSortPairs(roots, ridx, m)
    do j = 1, m
       ord_of_root(ridx(j)) = j
    end do
    !$omp parallel do
    do i = 1, n
       P%lab(i) = ord_of_root(par(i))
    end do
    !$omp end parallel do
    call alloc_props(P, m)
    do j = 1, m
       P%vy(j) = roots(j) / K31 - KB; P%vx(j) = mod(roots(j), K31) - KB
    end do
    deallocate(par, ckey, roots, ridx, ord_of_root)
    P%t_union = omp_get_wtime() - t0; t0 = omp_get_wtime()
    call poly_props(t, n, P)
    P%t_props = omp_get_wtime() - t0
  end subroutine TrapPNum

  !> Exact 2A, bounding box and piece count per polygon. Pieces are grouped by label; each
  !> polygon is done by one thread with that thread's slope table (exact per-slope sums).
  subroutine poly_props(t, n, P)
    type(Trapezoid), intent(in) :: t(:)
    integer(int64), intent(in) :: n
    type(TrapPolys), intent(inout) :: P
    integer(int64), allocatable :: key(:), cstart(:)
    integer(int32), allocatable :: pid(:)
    integer(int64) :: i, c
    allocate(key(n), pid(n), cstart(P%np + 1))
    !$omp parallel do
    do i = 1, n
       key(i) = P%lab(i); pid(i) = int(i, int32)
    end do
    !$omp end parallel do
    call CompactSortPairs(key, pid, n)
    cstart = 0
    do i = 1, n
       cstart(key(i) + 1) = cstart(key(i) + 1) + 1
    end do
    cstart(1) = 1
    do c = 1, P%np
       cstart(c + 1) = cstart(c) + cstart(c + 1)
    end do
    deallocate(key)
    !$omp parallel default(shared)
    call poly_props_worker(t, P, pid, cstart)
    !$omp end parallel
    deallocate(pid, cstart)
  end subroutine poly_props

  !> Per-polygon loop of poly_props (body of its parallel region, run by every thread): the slope
  !> table is a local of this call, i.e. private to the thread (it used to be TT(tid) of a shared
  !> array, whose counters and descriptors sit next to the other threads' tables).
  subroutine poly_props_worker(t, P, pid, cstart)
    type(Trapezoid), intent(in) :: t(:)
    type(TrapPolys), intent(inout) :: P
    integer(int32), intent(in) :: pid(:)
    integer(int64), intent(in) :: cstart(:)
    type(SlopeTab) :: TT
    integer(int64) :: i, j, c, h, q, rr, ya
    real(real64) :: frac
    integer(int64) :: fi, fn, fd
    logical :: fex, is_int
    type(i128) :: v, ip128, q128
    call stab_init(TT, 64_int64)
    !$omp do schedule(dynamic, 256)
    do c = 1, P%np
       call stab_clear(TT)                          ! O(slopes of the previous polygon)
       ip128 = i128_from_int64(0_int64)
       P%x1(c) = huge(1_int64); P%y1(c) = huge(1_int64); P%x2(c) = -huge(1_int64); P%y2(c) = -huge(1_int64)
       P%npieces(c) = cstart(c + 1) - cstart(c)
       do j = cstart(c), cstart(c + 1) - 1
          i = pid(j)
          ya = t(i)%y1
          h = int(t(i)%y2, int64) - ya
          ip128 = i128_add(ip128, i128_mul64(2_int64*h, int(t(i)%r%ax, int64) - t(i)%l%ax))
          P%y1(c) = min(P%y1(c), ya); P%y2(c) = max(P%y2(c), int(t(i)%y2, int64))
          P%x1(c) = min(P%x1(c), side_x_floor(t(i)%l, ya, ya), side_x_floor(t(i)%l, ya, int(t(i)%y2, int64)))
          P%x2(c) = max(P%x2(c), side_x_ceil(t(i)%r, ya, ya), side_x_ceil(t(i)%r, ya, int(t(i)%y2, int64)))
          if (t(i)%r%dx /= 0) then
             v = i128_mul_i64(i128_mul64(h, 2_int64*t(i)%r%k + h), int(t(i)%r%dx, int64))
             call stab_add(TT, slope_key(t(i)%r), int(t(i)%r%dy, int64), v)
          end if
          if (t(i)%l%dx /= 0) then
             v = i128_neg(i128_mul_i64(i128_mul64(h, 2_int64*t(i)%l%k + h), int(t(i)%l%dx, int64)))
             call stab_add(TT, slope_key(t(i)%l), int(t(i)%l%dy, int64), v)
          end if
       end do
       frac = 0; fi = 0; fn = 0; fd = 1; fex = .true.
       do h = 1, TT%n                          ! occupied slots only (exact sums: order-free)
          j = TT%slot(h)
          if (TT%dy(j) == 1_int64) then
             ip128 = i128_add(ip128, TT%acc(j))
          else
             call i128_divmod_i128(TT%acc(j), TT%dy(j), q128, rr)
             ip128 = i128_add(ip128, q128)
             call frac_acc_add(rr, TT%dy(j), fi, fn, fd, frac, fex)
          end if
       end do
       call frac_acc_final(fi, fn, fd, frac, fex, q, is_int)
       if (.not. is_int) then
          !$omp atomic
          P%anomalies = P%anomalies + 1
       end if
       ip128 = i128_add(ip128, i128_from_int64(q))
       ! Final polygon 2A fits int64 (<= 8*K_SAFE_COORD**2 < 2**63); combine canonical limbs.
       P%area2(c) = ip128%hi * 4611686018427387904_int64 + ip128%lo
    end do
    !$omp end do
  end subroutine poly_props_worker

  subroutine alloc_props(P, m)
    type(TrapPolys), intent(inout) :: P
    integer(int64), intent(in) :: m
    allocate(P%vx(max(m, 1_int64)), P%vy(max(m, 1_int64)), P%area2(max(m, 1_int64)), &
             P%x1(max(m, 1_int64)), P%y1(max(m, 1_int64)), P%x2(max(m, 1_int64)), &
             P%y2(max(m, 1_int64)), P%npieces(max(m, 1_int64)))
  end subroutine alloc_props

  subroutine free_polys(P)
    type(TrapPolys), intent(inout) :: P
    if (allocated(P%lab)) deallocate(P%lab)
    if (allocated(P%vx)) deallocate(P%vx, P%vy, P%area2, P%x1, P%y1, P%x2, P%y2, P%npieces)
    if (allocated(P%nvert)) deallocate(P%nvert, P%holes, P%perim)
    P%have_outline = .false.
    P%np = 0; P%contacts = 0; P%anomalies = 0
  end subroutine free_polys

  !> 10 int32 per trapezoid (y1, y2, l.ax, l.k, l.dx, l.dy, r.ax, r.k, r.dx, r.dy): the record
  !> layout of the C side (db/trap_out.cpp).
  subroutine TrapRecords(t, n, rec)
    type(Trapezoid), intent(in) :: t(:)
    integer(int64), intent(in) :: n
    integer(int32), allocatable, intent(out) :: rec(:, :)
    integer(int64) :: j
    allocate(rec(10, max(n, 1_int64)))
    !$omp parallel do
    do j = 1, n
       rec(1, j) = t(j)%y1;   rec(2, j) = t(j)%y2
       rec(3, j) = t(j)%l%ax; rec(4, j) = t(j)%l%k
       rec(5, j) = t(j)%l%dx; rec(6, j) = t(j)%l%dy
       rec(7, j) = t(j)%r%ax; rec(8, j) = t(j)%r%k
       rec(9, j) = t(j)%r%dx; rec(10, j) = t(j)%r%dy
    end do
    !$omp end parallel do
  end subroutine TrapRecords

  !> Vertices, holes and perimeter of every polygon (P from TrapPNum on the same t): the boundary
  !> of each polygon traced exactly (db/trap_out.cpp, ldb_trapset_measure), polygons in parallel.
  subroutine TrapPolyOutline(t, n, P)
    type(Trapezoid), intent(in) :: t(:)
    integer(int64), intent(in) :: n
    type(TrapPolys), intent(inout) :: P
    integer(int64) :: st(4)
    integer :: rc
    real(real64) :: t0
    t0 = omp_get_wtime()
    if (allocated(P%nvert)) deallocate(P%nvert, P%holes, P%perim)
    allocate(P%nvert(max(P%np, 1_int64)), P%holes(max(P%np, 1_int64)), P%perim(max(P%np, 1_int64)))
    P%outline_anomalies = 0
    if (P%np > 0) then
       st = 0
       rc = ldb_trapset_measure(n, t, P%lab, P%np, P%nvert, P%holes, P%perim, st)
       P%outline_anomalies = st(1)
       if (rc /= 0) P%outline_anomalies = max(1_int64, P%outline_anomalies)
       !> a polygon whose hole count failed comes back as -1: count it, never sum it as -1 holes
       P%outline_anomalies = P%outline_anomalies + count(P%holes(1:P%np) < 0)
       where (P%holes(1:P%np) < 0) P%holes(1:P%np) = 0
    end if
    P%have_outline = .true.
    P%t_outline = omp_get_wtime() - t0
  end subroutine TrapPolyOutline

  ! ---------------------------------------------------------------- helpers

  !> Contact search of TrapPNum (body of its parallel region, run by every thread). The pairs go
  !> to a PairBuf local to this call (private to the thread) and are handed to pb(tid) once at the
  !> end: pushing into the shared pb(tid) per pair wrote pb(tid)%n next to the neighbouring
  !> threads' descriptors (false sharing).
  subroutine contacts_worker(t, n, s, gx0, gy0, ncx, bx1, ukey, nu, cstart, rval, pb)
    type(Trapezoid), intent(in) :: t(:)
    integer(int64), intent(in) :: n, s, gx0, gy0, ncx, nu
    integer(int64), intent(in) :: bx1(:), ukey(:), cstart(:)
    integer(int32), intent(in) :: rval(:)
    type(PairBuf), intent(inout) :: pb(0:)
    type(PairBuf) :: lb
    integer(int64) :: i, j, k, cy, cx1, cx2, cx, a, b, r
    integer :: tid
    logical :: skipped
    tid = omp_get_thread_num()
    allocate(lb%a(4096), lb%b(4096)); lb%n = 0
    !$omp do schedule(dynamic, 4096)
    do i = 1, n
       do k = 1, 2
          if (k == 1) then
             r = t(i)%y1
          else
             r = t(i)%y2
          end if
          cy = (r - gy0) / s
          cx1 = (side_x_floor(t(i)%l, int(t(i)%y1, int64), r) - gx0) / s
          cx2 = (side_x_ceil(t(i)%r, int(t(i)%y1, int64), r) - gx0) / s
          skipped = .false.
          do cx = cx1, cx2
             a = find_cell(ukey, nu, cy*ncx + cx)
             if (a == 0) cycle
             if (cstart(a + 1) - cstart(a) > K_CROWDED) then        ! left to crowded_worker
                skipped = .true.; cycle
             end if
             do b = cstart(a), cstart(a + 1) - 1
                j = rval(b)
                if (j == i) cycle
                if (r < t(j)%y1 .or. r > t(j)%y2) cycle
                ! report each contact once: in the first query cell holding j, and from the
                ! lower-indexed piece when the row is a bottom/top row of both
                if (max(cx1, (bx1(j) - gx0) / s) /= cx .and. .not. skipped) cycle
                if ((r == t(j)%y1 .or. r == t(j)%y2) .and. j < i) cycle
                if (traps_touch(t(i), t(j), r)) call pb_push(lb, i, j)
             end do
          end do
       end do
    end do
    !$omp end do nowait
    pb(tid)%n = lb%n
    call move_alloc(lb%a, pb(tid)%a)
    call move_alloc(lb%b, pb(tid)%b)
  end subroutine contacts_worker

  !> The contacts in the cells contacts_worker leaves out: cells with many pieces (a cluster in a
  !> large layout). A contact may be listed twice, and a chain of contacts on one row by its links.
  subroutine crowded_worker(t, s, gy0, ncx, ukey, nu, cstart, rval, pb)
    type(Trapezoid), intent(in) :: t(:)
    integer(int64), intent(in) :: s, gy0, ncx, nu, ukey(:), cstart(:)
    integer(int32), intent(in) :: rval(:)
    type(PairBuf), intent(inout) :: pb(0:)
    integer(int64), allocatable :: list(:)
    integer(int64) :: u, k, n, y0
    integer :: tid
    type(PairBuf) :: lb
    tid = omp_get_thread_num()
    lb%n = pb(tid)%n
    if (allocated(pb(tid)%a)) call move_alloc(pb(tid)%a, lb%a)
    if (allocated(pb(tid)%b)) call move_alloc(pb(tid)%b, lb%b)
    !$omp do schedule(dynamic, 1)
    do u = 1, nu
       n = cstart(u + 1) - cstart(u)
       if (n <= K_CROWDED) cycle
       allocate(list(n))
       do k = 1, n
          list(k) = rval(cstart(u) + k - 1)
       end do
       y0 = gy0 + (ukey(u)/ncx)*s
       call contacts_slab(t, list, n, y0 - 1, y0 + s - 1, lb)
       deallocate(list)
    end do
    !$omp end do
    pb(tid)%n = lb%n
    if (allocated(lb%a)) call move_alloc(lb%a, pb(tid)%a)
    if (allocated(lb%b)) call move_alloc(lb%b, pb(tid)%b)
  end subroutine crowded_worker

  !> Contacts on the rows a+1 .. b between the pieces list(1:n). O(n log**2 n): the pieces that span
  !> all these rows are ordered left to right (pieces are interior-disjoint) and only the others end
  !> here, so their contacts with the spanning ones are found by binary search on their end rows. The
  !> others go on to the two halves of the slab (compare SlabPairsModule).
  recursive subroutine contacts_slab(t, list, n, a, b, pb)
    type(Trapezoid), intent(in) :: t(:)
    integer(int64), intent(in) :: list(:), n, a, b
    type(PairBuf), intent(inout) :: pb
    integer(int64), allocatable :: span(:), rest(:), sub(:), ends(:), dum(:)
    integer(int64) :: ns, nr, ne, m, p, q, i, j, k, y, top
    integer :: e
    if (n < 2 .or. b <= a) return
    if (n <= 24) then
       do p = 1, n - 1
          i = list(p)
          do q = p + 1, n
             j = list(q)
             ya: do e = 1, 2                      ! a contact is on the top or the bottom common row
                y = merge(max(t(i)%y1, t(j)%y1), min(t(i)%y2, t(j)%y2), e == 1)
                if (y < max(t(i)%y1, t(j)%y1) .or. y > min(t(i)%y2, t(j)%y2)) cycle
                if (traps_touch(t(i), t(j), y)) then
                   call pb_push(pb, i, j); exit ya
                end if
             end do ya
          end do
       end do
       return
    end if
    allocate(span(n), rest(n))
    ns = 0; nr = 0
    do k = 1, n
       i = list(k)
       if (t(i)%y1 <= a .and. t(i)%y2 > b) then
          ns = ns + 1; span(ns) = i
       else if (t(i)%y1 <= b .and. t(i)%y2 > a) then
          nr = nr + 1; rest(nr) = i
       end if
    end do
    call sort_pieces(t, span, ns, a + 1)
    allocate(ends(2*nr), dum(2*nr))
    ne = 0
    do k = 1, nr
       i = rest(k)
       do e = 1, 2
          y = merge(t(i)%y1, t(i)%y2, e == 1)
          if (y <= a .or. y > b) cycle
          ne = ne + 1; ends(ne) = y + KB; dum(ne) = 0
          p = 0; q = ns                           ! span(1:p): right side left of i
          do while (p < q)
             m = (p + q + 1)/2
             if (side_x_cmp(t(span(m))%r, int(t(span(m))%y1, int64), t(i)%l, int(t(i)%y1, int64), y) < 0) then
                p = m
             else
                q = m - 1
             end if
          end do
          do j = p + 1, ns
             if (.not. traps_touch(t(i), t(span(j)), y)) exit
             call pb_push(pb, i, span(j))
          end do
       end do
    end do
    deallocate(span)
    if (nr < 2) return
    if (b - a > 1) then
       call sort_by_key(ends, dum, ne)
       m = min(max(ends((ne + 1)/2) - KB, a + 1), b - 1)
       allocate(sub(nr))
       p = 0
       do k = 1, nr
          if (t(rest(k))%y1 <= m) then
             p = p + 1; sub(p) = rest(k)
          end if
       end do
       call contacts_slab(t, sub, p, a, m, pb)
       p = 0
       do k = 1, nr
          if (t(rest(k))%y2 > m) then
             p = p + 1; sub(p) = rest(k)
          end if
       end do
       call contacts_slab(t, sub, p, m, b, pb)
    else                                          ! one row, on which every piece has an end
       call sort_pieces(t, rest, nr, b)
       top = rest(1)                              ! the piece that reaches furthest right so far
       do k = 2, nr
          i = rest(k)
          if (traps_touch(t(top), t(i), b)) call pb_push(pb, top, i)
          if (side_x_cmp(t(i)%r, int(t(i)%y1, int64), t(top)%r, int(t(top)%y1, int64), b) > 0) top = i
       end do
    end if
  end subroutine contacts_slab

  !> Merge sort of the pieces s(1:n) by their left end on row y.
  subroutine sort_pieces(t, s, n, y)
    type(Trapezoid), intent(in) :: t(:)
    integer(int64), intent(inout) :: s(:)
    integer(int64), intent(in) :: n, y
    integer(int64), allocatable :: w(:)
    integer(int64) :: width, lo, mid, hi, i, j, k
    logical :: right
    if (n < 2) return
    allocate(w(n))
    width = 1
    do while (width < n)
       do lo = 1, n, 2*width
          mid = min(lo + width - 1, n); hi = min(lo + 2*width - 1, n)
          i = lo; j = mid + 1
          do k = lo, hi
             if (i > mid) then
                right = .true.
             else if (j > hi) then
                right = .false.
             else
                right = side_x_cmp(t(s(i))%l, int(t(s(i))%y1, int64), t(s(j))%l, int(t(s(j))%y1, int64), y) > 0
             end if
             if (right) then
                w(k) = s(j); j = j + 1
             else
                w(k) = s(i); i = i + 1
             end if
          end do
       end do
       s(1:n) = w(1:n)
       width = 2*width
    end do
  end subroutine sort_pieces

  subroutine pb_push(p, a, b)
    type(PairBuf), intent(inout) :: p
    integer(int64), intent(in) :: a, b
    integer(int64), allocatable :: t(:)
    if (p%n >= size(p%a, kind=int64)) then
       allocate(t(2*p%n)); t(1:p%n) = p%a(1:p%n); call move_alloc(t, p%a)
       allocate(t(2*p%n)); t(1:p%n) = p%b(1:p%n); call move_alloc(t, p%b)
    end if
    p%n = p%n + 1; p%a(p%n) = a; p%b(p%n) = b
  end subroutine pb_push

  integer(int64) function uf_find(par, x0) result(x)
    integer(int64), intent(inout) :: par(:)
    integer(int64), intent(in) :: x0
    x = x0
    do while (par(x) /= x)
       par(x) = par(par(x)); x = par(x)
    end do
  end function uf_find

  subroutine uf_union(par, a, b)
    integer(int64), intent(inout) :: par(:)
    integer(int64), intent(in) :: a, b
    integer(int64) :: ra, rb
    ra = uf_find(par, a); rb = uf_find(par, b)
    if (ra == rb) return
    if (ra < rb) then
       par(rb) = ra
    else
       par(ra) = rb
    end if
  end subroutine uf_union

  !> Start of every run of equal keys in a sorted array: ukey(1:nu), start(1:nu+1).
  subroutine run_starts(key, n, ukey, start, nu)
    integer(int64), intent(in) :: key(:), n
    integer(int64), allocatable, intent(out) :: ukey(:), start(:)
    integer(int64), intent(out) :: nu
    integer(int64) :: i
    nu = 0
    do i = 1, n
       if (i == 1) then
          nu = 1
       else if (key(i) /= key(i - 1)) then
          nu = nu + 1
       end if
    end do
    allocate(ukey(max(nu, 1_int64)), start(nu + 1))
    nu = 0
    do i = 1, n
       if (i == 1) then
          nu = 1; ukey(1) = key(1); start(1) = 1
       else if (key(i) /= key(i - 1)) then
          nu = nu + 1; ukey(nu) = key(i); start(nu) = i
       end if
    end do
    start(nu + 1) = n + 1
  end subroutine run_starts

  !> Index of key k in the sorted unique keys (0 if absent).
  pure integer(int64) function find_cell(ukey, nu, k) result(p)
    integer(int64), intent(in) :: ukey(:), nu, k
    integer(int64) :: lo, hi, mid
    p = 0; lo = 1; hi = nu
    do while (lo <= hi)
       mid = (lo + hi) / 2
       if (ukey(mid) == k) then
          p = mid; return
       else if (ukey(mid) < k) then
          lo = mid + 1
       else
          hi = mid - 1
       end if
    end do
  end function find_cell

end module TrapPNumModule
