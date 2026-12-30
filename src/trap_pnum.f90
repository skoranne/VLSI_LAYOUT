! File   : trap_pnum.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: Polygon numbering (PNUM) of a canonical trapezoid set (TrapMergeModule output: interior-
!          disjoint maximal horizontal trapezoids with lattice-line sides, all region vertices on
!          lattice points). The PNUM polygons are the components of the pieces under "share a segment
!          of positive length": pieces that meet only in a point are different polygons (the box-PNUM
!          rule, and KLayout's merged() with min_coherence on).
!
! Contacts. Two distinct canonical trapezoids never share a side segment (the sweep would have made
! them one interval), and if they meet at a point strictly inside both y-ranges their two sides
! through it would have to be one line, i.e. a shared segment. So every contact lies on a row that
! is the bottom or top row of one of the two pieces. For every piece and each of its two rows y, the
! pieces whose closed x-extent at y meets the closed edge are found in a uniform cell grid and
! tested exactly (rationals with denominators dy < 2**31, compared in i128). Union-find over the
! contacts gives the components.
!
! Two polygons that meet only in a point can share that vertex as their key (two wedges that open
! upwards from one point): such polygons are ordered by the left side of their piece that starts at
! the key vertex, the leftmost first (order_shared_keys), which again does not depend on the cut.
! Canonical numbering. A polygon's key is its lowest, then leftmost, vertex (a lattice point: the
! left end of a bottom edge on its lowest row). Distinct components cannot share it, so ordinals
! 1..np in key order do not depend on how the region was cut into pieces, the band count or threads.
!
! Per polygon: key vertex, exact 2A (integer; exact per-slope accumulation), bounding box (exact:
! extremes are attained at lattice vertices), piece count.
module TrapPNumModule
  use, intrinsic :: iso_fortran_env, only: int32, int64, real64
  use omp_lib
  use, intrinsic :: iso_c_binding, only: c_int, c_int32_t, c_int64_t, c_size_t, c_ptr, c_loc
  use WideIntModule
  use TrapezoidModule
  use TrapOutCapiModule
  use CompactLayerModule, only: CompactSortPairs
  use SlabPairsModule, only: sort_by_key
#if defined(MAGPARSER_OFFLOAD)
  use DeviceRegistryModule, only: DevicePrepare
#endif
  implicit none
#include "omp_requires.inc"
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

#if defined(MAGPARSER_OFFLOAD)
  !> Existing CUB device-wide sort/scan/runs primitives (gpu_morton.cu), invoked on
  !> OpenMP-mapped Fortran arrays via use_device_addr (same architecture as trap_merge.f90).
  interface
     integer(c_int32_t) function trap_gpu_sort_u64_i32(k, v, n, endbit) bind(c, name='trap_gpu_sort_u64_i32')
       import :: c_ptr, c_int64_t, c_int32_t
       type(c_ptr), value :: k, v
       integer(c_int64_t), value :: n
       integer(c_int32_t), value :: endbit
     end function trap_gpu_sort_u64_i32

     integer(c_int32_t) function trap_gpu_scan_i64(din, dout, n, total) bind(c, name='trap_gpu_scan_i64')
       import :: c_ptr, c_int64_t, c_int32_t
       type(c_ptr), value :: din, dout
       integer(c_int64_t), value :: n
       integer(c_int64_t), intent(out) :: total
     end function trap_gpu_scan_i64

     integer(c_int32_t) function trap_gpu_runs(k, n, ukey, ustart, nu, maxrun) bind(c, name='trap_gpu_runs')
       import :: c_ptr, c_int64_t, c_int32_t
       type(c_ptr), value :: k, ukey, ustart
       integer(c_int64_t), value :: n
       integer(c_int64_t), intent(out) :: nu, maxrun
     end function trap_gpu_runs

     integer(c_int) function trap_pnum_gpu_mem_info(free_b, total_b) bind(c, name='magparser_gpu_mem_info')
       import :: c_int, c_size_t
       integer(c_size_t), intent(out) :: free_b, total_b
     end function trap_pnum_gpu_mem_info
  end interface
#endif


contains

  pure logical function traps_touch(a, b, y) result(touch)
    !$omp declare target
    ! the x-extents of a and b at row y share a segment of positive length: max(la, lb) < min(ra, rb).
    ! A common point only (two ends, or an apex on an edge) is no contact. Interior-disjoint pieces
    ! share such a segment only on a row that is the bottom of one and the top of the other.
    type(Trapezoid), intent(in) :: a, b
    integer(int64), intent(in) :: y
    integer(int64) :: ya, yb
    integer(int64) :: lo, hi
    ya = a%y1; yb = b%y1
    touch = side_x_cmp(a%l, ya, b%r, yb, y) < 0 .and. side_x_cmp(b%l, yb, a%r, ya, y) < 0 .and. &
            side_x_cmp(a%l, ya, a%r, ya, y) < 0 .and. side_x_cmp(b%l, yb, b%r, yb, y) < 0
    if (touch) return
    ! input that is not canonical (boxes side by side): a side of a on a side of b over rows lo < hi
    lo = max(a%y1, b%y1); hi = min(a%y2, b%y2)
    if (lo >= hi) return
    touch = (side_x_cmp(a%r, ya, b%l, yb, lo) == 0 .and. side_x_cmp(a%r, ya, b%l, yb, hi) == 0) .or. &
            (side_x_cmp(b%r, yb, a%l, ya, lo) == 0 .and. side_x_cmp(b%r, yb, a%l, ya, hi) == 0)
  end function traps_touch

  pure logical function traps_meet(a, b, y) result(meet)
    !$omp declare target
    ! closed x-extents of a and b at row y intersect (la <= rb and lb <= ra): the candidates of traps_touch
    type(Trapezoid), intent(in) :: a, b
    integer(int64), intent(in) :: y
    integer(int64) :: ya, yb
    ya = a%y1; yb = b%y1
    meet = side_x_cmp(a%l, ya, b%r, yb, y) <= 0 .and. side_x_cmp(b%l, yb, a%r, ya, y) <= 0
  end function traps_meet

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

#if defined(MAGPARSER_OFFLOAD)
    ! Pure-Fortran OpenMP GPU offload path (reuses WideIntModule + TrapezoidModule + CUB scan/sort/runs)
    block
      logical :: use_gpu
      integer(int64) :: min_n
      integer :: rc_g, estat, ios
      character(len=32) :: ev
      use_gpu = (omp_get_num_devices() > 0)
      if (use_gpu) then
         call get_environment_variable('MAGPARSER_TRAP_GPU', ev, status=estat)
         if (estat == 0) then
            if (trim(ev) == '0' .or. trim(ev) == 'false' .or. trim(ev) == 'no') use_gpu = .false.
         end if
         call get_environment_variable('OMP_TARGET_OFFLOAD', ev, status=estat)
         if (estat == 0) then
            if (trim(ev) == 'DISABLED' .or. trim(ev) == 'disabled') use_gpu = .false.
         end if
      end if
      min_n = 2048_int64
      if (use_gpu) then
         call get_environment_variable('MAGPARSER_TRAP_GPU_MIN', ev, status=estat)
         if (estat == 0 .and. len_trim(ev) > 0) then
            read(ev, *, iostat=ios) min_n
            if (ios /= 0) min_n = 2048_int64
         end if
      end if
      if (use_gpu .and. n >= min_n .and. n < int(huge(1_int32), int64)) then
         call trap_pnum_gpu(t(1:n), n, P, rc_g)
         if (rc_g == 0) return
      end if
    end block
#endif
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
    if (m > 1) call order_shared_keys(t, n, par, ckey, roots, ridx, m)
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
    integer(int64) :: ns, nr, ne, m, p, q, i, j, k, y, top, tops(2)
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
             if (.not. traps_meet(t(i), t(span(j)), y)) exit
             if (traps_touch(t(i), t(span(j)), y)) call pb_push(pb, i, span(j))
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
       ! A shared segment on row b is between a piece that ends on it and one that begins on it; such
       ! a partner among the earlier pieces is the one that reaches furthest right (top). A shared side
       ! (input that is not canonical) is with the earlier piece on the same side of the row that
       ! reaches furthest right (tops(1): pieces that begin on b, tops(2): the others).
       top = rest(1); tops = 0
       tops(merge(1, 2, t(top)%y1 == b)) = top
       do k = 2, nr
          i = rest(k)
          e = merge(1, 2, t(i)%y1 == b)
          if (traps_touch(t(top), t(i), b)) call pb_push(pb, top, i)
          if (tops(e) /= 0 .and. tops(e) /= top) then
             if (traps_touch(t(tops(e)), t(i), b)) call pb_push(pb, tops(e), i)
          end if
          if (side_x_cmp(t(i)%r, int(t(i)%y1, int64), t(top)%r, int(t(top)%y1, int64), b) > 0) top = i
          if (tops(e) == 0) then
             tops(e) = i
          else if (side_x_cmp(t(i)%r, int(t(i)%y1, int64), t(tops(e))%r, int(t(tops(e))%y1, int64), b) > 0) then
             tops(e) = i
          end if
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

  !> Polygons with the same key vertex (roots(1:m) sorted, ridx = their root pieces): every run of
  !> equal keys is put in the order of the left sides, one row above the key vertex, of the pieces
  !> that start at it (of several such pieces of one polygon, the leftmost). Runs are rare and short.
  subroutine order_shared_keys(t, n, par, ckey, roots, ridx, m)
    type(Trapezoid), intent(in) :: t(:)
    integer(int64), intent(in) :: n, par(:), ckey(:), roots(:), m
    integer(int32), intent(inout) :: ridx(:)
    integer(int64), allocatable :: kp(:)
    integer(int64) :: i, j, k, r, y, a, b
    integer(int32) :: tmp
    logical :: any_tie
    any_tie = .false.
    do j = 2, m
       if (roots(j) == roots(j - 1)) then
          any_tie = .true.; exit
       end if
    end do
    if (.not. any_tie) return
    allocate(kp(n))                                   ! per root in a run: its piece at the key vertex
    kp = -1
    do j = 1, m
       any_tie = .false.
       if (j > 1) any_tie = roots(j) == roots(j - 1)
       if (j < m) any_tie = any_tie .or. roots(j) == roots(j + 1)
       if (any_tie) kp(ridx(j)) = 0
    end do
    do i = 1, n
       r = par(i)
       if (kp(r) < 0) cycle
       if ((int(t(i)%y1, int64) + KB)*K31 + (side_x_floor(t(i)%l, int(t(i)%y1, int64), int(t(i)%y1, int64)) + KB) &
           /= ckey(r)) cycle
       if (kp(r) == 0) then
          kp(r) = i
       else
          y = int(t(i)%y1, int64) + 1
          if (side_x_cmp(t(i)%l, int(t(i)%y1, int64), t(kp(r))%l, int(t(kp(r))%y1, int64), y) < 0) kp(r) = i
       end if
    end do
    j = 1
    do while (j < m)
       k = j
       do while (k < m)
          if (roots(k + 1) /= roots(j)) exit
          k = k + 1
       end do
       do a = j + 1, k                                ! insertion sort of the run j..k
          b = a
          do while (b > j)
             y = int(t(kp(ridx(b)))%y1, int64) + 1
             if (side_x_cmp(t(kp(ridx(b)))%l, int(t(kp(ridx(b)))%y1, int64), &
                            t(kp(ridx(b - 1)))%l, int(t(kp(ridx(b - 1)))%y1, int64), y) >= 0) exit
             tmp = ridx(b); ridx(b) = ridx(b - 1); ridx(b - 1) = tmp
             b = b - 1
          end do
       end do
       j = k + 1
    end do
    deallocate(kp)
  end subroutine order_shared_keys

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
    !$omp declare target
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

#if defined(MAGPARSER_OFFLOAD)
  pure integer(c_int32_t) function pnum_key_bits(vmax) result(b)
    integer(int64), intent(in) :: vmax
    integer(int64) :: v
    b = 1_c_int32_t
    v = max(vmax, 1_int64)
    do while (v > 1_int64 .and. b < 64_c_int32_t)
       v = v / 2_int64
       b = b + 1_c_int32_t
    end do
  end function pnum_key_bits

  logical function pnum_gpu_fits(need) result(ok)
    integer(int64), intent(in) :: need
    integer(c_size_t) :: fb, tb
    integer(c_int) :: irc
    irc = trap_pnum_gpu_mem_info(fb, tb)
    if (irc /= 0_c_int) then
       ok = .false.; return
    end if
    ok = (int(fb, int64) > 268435456_int64) .and. (need < int(fb, int64) / 2_int64)
  end function pnum_gpu_fits

  subroutine pnum_prep_i64(a, n)
    integer(int64), intent(in) :: n
    integer(int64), intent(in), target :: a(*)
    if (n > 0_int64) call DevicePrepare(c_loc(a(1)), int(n, c_size_t) * 8_c_size_t)
  end subroutine pnum_prep_i64

  subroutine pnum_prep_i32(a, n)
    integer(int64), intent(in) :: n
    integer(int32), intent(in), target :: a(*)
    if (n > 0_int64) call DevicePrepare(c_loc(a(1)), int(n, c_size_t) * 4_c_size_t)
  end subroutine pnum_prep_i32

  !> Pure-Fortran OpenMP GPU implementation of exact 128-bit TrapPNum.
  !> Calls only the existing CUB scan/sort/runs helpers in gpu_morton.cu via use_device_addr.
  !> Returns rc = 0 on success (P fully populated, bit-identical to CPU); rc /= 0 falls back to CPU.
  subroutine trap_pnum_gpu(t, n, P, rc)
    integer(int64), intent(in) :: n
    type(Trapezoid), intent(in), target :: t(n)
    type(TrapPolys), intent(inout) :: P
    integer, intent(out) :: rc
    integer(int64) :: nshared

    integer(int64), allocatable, target :: bx1(:), bx2(:), nreg(:), roff(:), rkey(:), ukey(:), cstart(:)
    integer(int64), allocatable, target :: cnt(:), coff(:), par(:), ckey(:), is_root(:), rpos(:)
    integer(int64), allocatable, target :: roots(:), ord_of_root(:), glab(:), lkey(:), lukey(:), pstart(:)
    integer(int64), allocatable, target :: px1(:), py1(:), px2(:), py2(:), pnp(:), pa2(:)
    integer(int32), allocatable, target :: rval(:), ea(:), eb(:), ridx(:), lpid(:), ovf(:)
    integer(int64) :: i, j, k, c, m, r, e, ru, rv, hi, lo, pv, gp, nchg, base, pos
    integer(int64) :: xmin, xmax, ymin, ymax, s, gx0, gy0, ncx, ncy, cx1, cx2, cy1, cy2, cx, cy, a, b
    integer(int64) :: tot, nu, maxc, npairs, np, lnu, lmax, kv, anom, novf
    integer(int64) :: ya, h, q, rr, fi, fn, fd, sk, sd, ns, idx_s
    integer(int64) :: skey(64), sdy(64)
    type(i128) :: sacc(64), ip128, v128, q128
    real(real64) :: sumarea, frac, t0
    logical :: fex, is_int, found, ov_this
    integer(c_int32_t) :: crc
    logical :: t_mapped

    rc = 0; t_mapped = .false.
    t0 = omp_get_wtime()
    if (.not. pnum_gpu_fits(n * 192_int64)) then
       rc = 99; return
    end if

    ! ---- 1. Exact integer bounding boxes & hull reduction on GPU
    allocate(bx1(n), bx2(n))
    call DevicePrepare(c_loc(t(1)), int(n, c_size_t) * 40_c_size_t)
    call pnum_prep_i64(bx1, n); call pnum_prep_i64(bx2, n)
    !$omp target enter data map(to: t(1:n)) map(alloc: bx1, bx2)
    t_mapped = .true.

    xmin = huge(xmin); xmax = -huge(xmax); ymin = huge(ymin); ymax = -huge(ymax); sumarea = 0.0_real64
    !$omp target teams distribute parallel do private(ya) &
    !$omp& reduction(min:xmin,ymin) reduction(max:xmax,ymax) reduction(+:sumarea) &
    !$omp& map(tofrom: xmin, xmax, ymin, ymax, sumarea)
    do i = 1, n
       ya = int(t(i)%y1, int64)
       bx1(i) = min(side_x_floor(t(i)%l, ya, ya), side_x_floor(t(i)%l, ya, int(t(i)%y2, int64)))
       bx2(i) = max(side_x_ceil(t(i)%r, ya, ya), side_x_ceil(t(i)%r, ya, int(t(i)%y2, int64)))
       xmin = min(xmin, bx1(i)); xmax = max(xmax, bx2(i))
       ymin = min(ymin, ya); ymax = max(ymax, int(t(i)%y2, int64))
       sumarea = sumarea + real(bx2(i) - bx1(i) + 1_int64, real64) * &
                           real(int(t(i)%y2, int64) - ya + 1_int64, real64)
    end do
    !$omp end target teams distribute parallel do

    s = max(1_int64, int(sqrt(sumarea / real(n, real64)), int64))
    gx0 = xmin; gy0 = ymin
    ncx = (xmax - xmin) / s + 1_int64; ncy = (ymax - ymin) / s + 1_int64
    do while (ncx > 0_int64 .and. ncy > huge(1_int64) / max(ncx, 1_int64) / 4_int64)
       s = 2_int64 * s; ncx = (xmax - xmin) / s + 1_int64; ncy = (ymax - ymin) / s + 1_int64
    end do

    ! ---- 2. Uniform cell grid registration + CUB sort + CUB runs
    allocate(nreg(n), roff(n))
    call pnum_prep_i64(nreg, n); call pnum_prep_i64(roff, n)
    !$omp target enter data map(alloc: nreg, roff)
    !$omp target teams distribute parallel do
    do i = 1, n
       nreg(i) = ((bx2(i) - gx0) / s - (bx1(i) - gx0) / s + 1_int64) * &
                 ((int(t(i)%y2, int64) - gy0) / s - (int(t(i)%y1, int64) - gy0) / s + 1_int64)
    end do
    !$omp end target teams distribute parallel do
    !$omp target data use_device_addr(nreg, roff)
    crc = trap_gpu_scan_i64(c_loc(nreg(1)), c_loc(roff(1)), n, tot)
    !$omp end target data
    !$omp target exit data map(delete: nreg)
    deallocate(nreg)
    if (crc /= 0_c_int32_t .or. tot <= 0_int64 .or. .not. pnum_gpu_fits(tot * 32_int64)) then
       rc = 1; goto 900
    end if

    allocate(rkey(tot), rval(tot))
    call pnum_prep_i64(rkey, tot); call pnum_prep_i32(rval, tot)
    !$omp target enter data map(alloc: rkey, rval)
    !$omp target teams distribute parallel do private(cx1, cx2, cy1, cy2, cx, cy, m)
    do i = 1, n
       cx1 = (bx1(i) - gx0) / s; cx2 = (bx2(i) - gx0) / s
       cy1 = (int(t(i)%y1, int64) - gy0) / s; cy2 = (int(t(i)%y2, int64) - gy0) / s
       m = roff(i)
       do cy = cy1, cy2
          do cx = cx1, cx2
             m = m + 1_int64
             rkey(m) = cy * ncx + cx
             rval(m) = int(i, int32)
          end do
       end do
    end do
    !$omp end target teams distribute parallel do
    !$omp target exit data map(delete: roff, bx2)
    deallocate(roff, bx2)

    !$omp target data use_device_addr(rkey, rval)
    crc = trap_gpu_sort_u64_i32(c_loc(rkey(1)), c_loc(rval(1)), tot, pnum_key_bits(ncx * ncy))
    !$omp end target data
    if (crc /= 0_c_int32_t) then
       rc = 2; goto 900
    end if

    allocate(ukey(tot), cstart(tot + 1))
    call pnum_prep_i64(ukey, tot); call pnum_prep_i64(cstart, tot + 1)
    !$omp target enter data map(alloc: ukey, cstart)
    !$omp target data use_device_addr(rkey, ukey, cstart)
    crc = trap_gpu_runs(c_loc(rkey(1)), tot, c_loc(ukey(1)), c_loc(cstart(1)), nu, maxc)
    !$omp end target data
    !$omp target exit data map(delete: rkey)
    deallocate(rkey)
    if (crc /= 0_c_int32_t) then
       rc = 3; goto 900
    end if
    if (maxc > K_CROWDED) then
       rc = 98; goto 900
    end if
    P%t_grid = omp_get_wtime() - t0; t0 = omp_get_wtime()

    ! ---- 3. Exact 128-bit contact search on GPU (2-pass count -> CUB scan -> emit)
    allocate(cnt(n), coff(n))
    call pnum_prep_i64(cnt, n); call pnum_prep_i64(coff, n)
    !$omp target enter data map(alloc: cnt, coff)
    !$omp target teams distribute parallel do private(k, r, cy, cx1, cx2, cx, a, b, j, m)
    do i = 1, n
       m = 0_int64
       do k = 1, 2
          if (k == 1) then
             r = int(t(i)%y1, int64)
          else
             r = int(t(i)%y2, int64)
          end if
          cy = (r - gy0) / s
          cx1 = (side_x_floor(t(i)%l, int(t(i)%y1, int64), r) - gx0) / s
          cx2 = (side_x_ceil(t(i)%r, int(t(i)%y1, int64), r) - gx0) / s
          do cx = cx1, cx2
             a = find_cell(ukey, nu, cy * ncx + cx)
             if (a == 0_int64) cycle
             do b = cstart(a), cstart(a + 1) - 1_int64
                j = int(rval(b), int64)
                if (j == i) cycle
                if (r < int(t(j)%y1, int64) .or. r > int(t(j)%y2, int64)) cycle
                if (max(cx1, (bx1(j) - gx0) / s) /= cx) cycle
                if ((r == int(t(j)%y1, int64) .or. r == int(t(j)%y2, int64)) .and. j < i) cycle
                if (.not. traps_touch(t(i), t(j), r)) cycle
                m = m + 1_int64
             end do
          end do
       end do
       cnt(i) = m
    end do
    !$omp end target teams distribute parallel do

    !$omp target data use_device_addr(cnt, coff)
    crc = trap_gpu_scan_i64(c_loc(cnt(1)), c_loc(coff(1)), n, npairs)
    !$omp end target data
    !$omp target exit data map(delete: cnt)
    deallocate(cnt)
    if (crc /= 0_c_int32_t .or. .not. pnum_gpu_fits(max(npairs, 1_int64) * 16_int64)) then
       rc = 4; goto 900
    end if

    if (npairs > 0_int64) then
       allocate(ea(npairs), eb(npairs))
       call pnum_prep_i32(ea, npairs); call pnum_prep_i32(eb, npairs)
       !$omp target enter data map(alloc: ea, eb)
       !$omp target teams distribute parallel do private(k, r, cy, cx1, cx2, cx, a, b, j, base, m)
       do i = 1, n
          base = coff(i)
          m = 0_int64
          do k = 1, 2
             if (k == 1) then
                r = int(t(i)%y1, int64)
             else
                r = int(t(i)%y2, int64)
             end if
             cy = (r - gy0) / s
             cx1 = (side_x_floor(t(i)%l, int(t(i)%y1, int64), r) - gx0) / s
             cx2 = (side_x_ceil(t(i)%r, int(t(i)%y1, int64), r) - gx0) / s
             do cx = cx1, cx2
                a = find_cell(ukey, nu, cy * ncx + cx)
                if (a == 0_int64) cycle
                do b = cstart(a), cstart(a + 1) - 1_int64
                   j = int(rval(b), int64)
                   if (j == i) cycle
                   if (r < int(t(j)%y1, int64) .or. r > int(t(j)%y2, int64)) cycle
                   if (max(cx1, (bx1(j) - gx0) / s) /= cx) cycle
                   if ((r == int(t(j)%y1, int64) .or. r == int(t(j)%y2, int64)) .and. j < i) cycle
                   if (.not. traps_touch(t(i), t(j), r)) cycle
                   m = m + 1_int64
                   ea(base + m) = int(i, int32)
                   eb(base + m) = int(j, int32)
                end do
             end do
          end do
       end do
       !$omp end target teams distribute parallel do
    end if
    !$omp target exit data map(delete: coff, bx1, ukey, cstart, rval)
    deallocate(coff, bx1, ukey, cstart, rval)
    P%contacts = npairs
    P%t_contacts = omp_get_wtime() - t0; t0 = omp_get_wtime()

    ! ---- 4. Shiloach-Vishkin lock-free GPU Union-Find (identical to pnum_cc.f90)
    allocate(par(n))
    call pnum_prep_i64(par, n)
    !$omp target enter data map(alloc: par)
    !$omp target teams distribute parallel do
    do i = 1, n
       par(i) = i
    end do
    !$omp end target teams distribute parallel do

    nchg = 1_int64
    do while (nchg > 0_int64 .and. npairs > 0_int64)
       nchg = 0_int64
       !$omp target teams distribute parallel do private(ru, rv, hi, lo, pv, gp) reduction(+:nchg) map(tofrom: nchg)
       do e = 1, npairs
          ru = int(ea(e), int64)
          !$omp atomic read
          pv = par(ru)
          do while (pv /= ru)
             !$omp atomic read
             gp = par(pv)
             if (gp /= pv) then
                !$omp atomic update
                par(ru) = min(par(ru), gp)
             end if
             ru = gp
             !$omp atomic read
             pv = par(ru)
          end do
          rv = int(eb(e), int64)
          !$omp atomic read
          pv = par(rv)
          do while (pv /= rv)
             !$omp atomic read
             gp = par(pv)
             if (gp /= pv) then
                !$omp atomic update
                par(rv) = min(par(rv), gp)
             end if
             rv = gp
             !$omp atomic read
             pv = par(rv)
          end do
          if (ru /= rv) then
             hi = max(ru, rv); lo = min(ru, rv)
             !$omp atomic update
             par(hi) = min(par(hi), lo)
             nchg = nchg + 1_int64
          end if
       end do
       !$omp end target teams distribute parallel do
       !$omp target teams distribute parallel do private(ru, pv)
       do i = 1, n
          ru = i
          !$omp atomic read
          pv = par(ru)
          do while (pv /= ru)
             ru = pv
             !$omp atomic read
             pv = par(ru)
          end do
          !$omp atomic write
          par(i) = ru
       end do
       !$omp end target teams distribute parallel do
    end do
    if (allocated(ea)) then
       !$omp target exit data map(delete: ea, eb)
       deallocate(ea, eb)
    end if

    ! ---- 5. Canonical lowest-leftmost vertex keys + CUB root sort + P%lab
    allocate(ckey(n), is_root(n), rpos(n))
    call pnum_prep_i64(ckey, n); call pnum_prep_i64(is_root, n); call pnum_prep_i64(rpos, n)
    !$omp target enter data map(alloc: ckey, is_root, rpos)
    !$omp target teams distribute parallel do
    do i = 1, n
       ckey(i) = huge(1_int64)
       is_root(i) = merge(1_int64, 0_int64, par(i) == i)
    end do
    !$omp end target teams distribute parallel do
    !$omp target teams distribute parallel do private(r, kv)
    do i = 1, n
       r = par(i)
       kv = (int(t(i)%y1, int64) + KB) * K31 + &
            (side_x_floor(t(i)%l, int(t(i)%y1, int64), int(t(i)%y1, int64)) + KB)
       !$omp atomic update
       ckey(r) = min(ckey(r), kv)
    end do
    !$omp end target teams distribute parallel do
    !$omp target data use_device_addr(is_root, rpos)
    crc = trap_gpu_scan_i64(c_loc(is_root(1)), c_loc(rpos(1)), n, np)
    !$omp end target data
    if (crc /= 0_c_int32_t .or. np <= 0_int64) then
       rc = 5; goto 900
    end if

    allocate(roots(np), ridx(np), ord_of_root(n))
    call pnum_prep_i64(roots, np); call pnum_prep_i32(ridx, np); call pnum_prep_i64(ord_of_root, n)
    !$omp target enter data map(alloc: roots, ridx, ord_of_root)
    !$omp target teams distribute parallel do private(pos)
    do i = 1, n
       if (is_root(i) == 0_int64) cycle
       pos = rpos(i) + 1_int64
       roots(pos) = ckey(i)
       ridx(pos) = int(i, int32)
    end do
    !$omp end target teams distribute parallel do
    !$omp target exit data map(delete: ckey, is_root, rpos)
    deallocate(ckey, is_root, rpos)

    if (np > 1_int64) then
       !$omp target data use_device_addr(roots, ridx)
       crc = trap_gpu_sort_u64_i32(c_loc(roots(1)), c_loc(ridx(1)), np, 62_c_int32_t)
       !$omp end target data
       if (crc /= 0_c_int32_t) then
          rc = 6; goto 900
       end if
       ! polygons that share their key vertex (they meet only in that point) need the order of
       ! order_shared_keys: rare, left to the CPU path
       nshared = 0_int64
       !$omp target teams distribute parallel do reduction(+:nshared)
       do j = 2, np
          if (roots(j) == roots(j - 1_int64)) nshared = nshared + 1_int64
       end do
       !$omp end target teams distribute parallel do
       if (nshared > 0_int64) then
          rc = 9; goto 900
       end if
    end if

    allocate(glab(n), lkey(n), lpid(n))
    call pnum_prep_i64(glab, n); call pnum_prep_i64(lkey, n); call pnum_prep_i32(lpid, n)
    !$omp target enter data map(alloc: glab, lkey, lpid)
    !$omp target teams distribute parallel do
    do j = 1, np
       ord_of_root(int(ridx(j), int64)) = j
    end do
    !$omp end target teams distribute parallel do
    !$omp target teams distribute parallel do private(pos)
    do i = 1, n
       pos = ord_of_root(par(i))
       glab(i) = pos
       lkey(i) = pos
       lpid(i) = int(i, int32)
    end do
    !$omp end target teams distribute parallel do
    ! Pre-touch output host pages (1 write / 4 KB page) so GB10 D2H avoids Linux lazy page-fault stall.
    ! Not with one memory for host and device: there the page already holds the result.
#if !defined(MAGPARSER_APU)
    !$omp parallel do
    do i = 1, n, 512
       glab(i) = 0_int64
    end do
    !$omp end parallel do
    !$omp parallel do
    do j = 1, np, 512
       roots(j) = 0_int64
    end do
    !$omp end parallel do
#endif
    !$omp target update from(glab, roots)
    !$omp target exit data map(delete: par, ord_of_root, ridx, glab, roots)
    deallocate(par, ord_of_root, ridx)
    P%t_union = omp_get_wtime() - t0; t0 = omp_get_wtime()

    ! ---- 6. Per-polygon exact 128-bit properties (area2, bbox, npieces) on GPU
    !$omp target data use_device_addr(lkey, lpid)
    crc = trap_gpu_sort_u64_i32(c_loc(lkey(1)), c_loc(lpid(1)), n, pnum_key_bits(np + 1_int64))
    !$omp end target data
    if (crc /= 0_c_int32_t) then
       rc = 7; goto 900
    end if
    allocate(lukey(np), pstart(np + 1))
    call pnum_prep_i64(lukey, np); call pnum_prep_i64(pstart, np + 1)
    !$omp target enter data map(alloc: lukey, pstart)
    !$omp target data use_device_addr(lkey, lukey, pstart)
    crc = trap_gpu_runs(c_loc(lkey(1)), n, c_loc(lukey(1)), c_loc(pstart(1)), lnu, lmax)
    !$omp end target data
    !$omp target exit data map(delete: lkey, lukey)
    deallocate(lkey, lukey)
    if (crc /= 0_c_int32_t .or. lnu /= np) then
       rc = 8; goto 900
    end if

    allocate(px1(np), py1(np), px2(np), py2(np), pnp(np), pa2(np), ovf(np))
    call pnum_prep_i64(px1, np); call pnum_prep_i64(py1, np)
    call pnum_prep_i64(px2, np); call pnum_prep_i64(py2, np)
    call pnum_prep_i64(pnp, np); call pnum_prep_i64(pa2, np); call pnum_prep_i32(ovf, np)
    !$omp target enter data map(alloc: px1, py1, px2, py2, pnp, pa2, ovf)

    anom = 0_int64; novf = 0_int64
    !$omp target teams distribute parallel do &
    !$omp& private(j, i, ya, h, q, rr, fi, fn, fd, frac, fex, is_int, sk, sd, ns, idx_s, &
    !$omp&         found, ov_this, skey, sdy, sacc, ip128, v128, q128, cx1, cy1, cx2, cy2) &
    !$omp& reduction(+:anom, novf) map(tofrom: anom, novf)
    do c = 1, np
       ns = 0_int64
       ov_this = .false.
       ovf(c) = 0_int32
       ip128 = i128_from_int64(0_int64)
       cx1 = huge(1_int64); cy1 = huge(1_int64); cx2 = -huge(1_int64); cy2 = -huge(1_int64)
       pnp(c) = pstart(c + 1) - pstart(c)
       do j = pstart(c), pstart(c + 1) - 1_int64
          i = int(lpid(j), int64)
          ya = int(t(i)%y1, int64)
          h = int(t(i)%y2, int64) - ya
          ip128 = i128_add(ip128, i128_mul64(2_int64 * h, int(t(i)%r%ax, int64) - int(t(i)%l%ax, int64)))
          cy1 = min(cy1, ya); cy2 = max(cy2, int(t(i)%y2, int64))
          cx1 = min(cx1, side_x_floor(t(i)%l, ya, ya), side_x_floor(t(i)%l, ya, int(t(i)%y2, int64)))
          cx2 = max(cx2, side_x_ceil(t(i)%r, ya, ya), side_x_ceil(t(i)%r, ya, int(t(i)%y2, int64)))
          if (t(i)%r%dx /= 0_int32 .and. .not. ov_this) then
             sk = slope_key(t(i)%r); sd = int(t(i)%r%dy, int64)
             v128 = i128_mul_i64(i128_mul64(h, 2_int64 * int(t(i)%r%k, int64) + h), int(t(i)%r%dx, int64))
             found = .false.
             do idx_s = 1, ns
                if (skey(idx_s) == sk) then
                   sacc(idx_s) = i128_add(sacc(idx_s), v128)
                   found = .true.; exit
                end if
             end do
             if (.not. found) then
                if (ns < 64_int64) then
                   ns = ns + 1_int64
                   skey(ns) = sk; sdy(ns) = sd; sacc(ns) = v128
                else
                   ov_this = .true.
                end if
             end if
          end if
          if (t(i)%l%dx /= 0_int32 .and. .not. ov_this) then
             sk = slope_key(t(i)%l); sd = int(t(i)%l%dy, int64)
             v128 = i128_neg(i128_mul_i64(i128_mul64(h, 2_int64 * int(t(i)%l%k, int64) + h), int(t(i)%l%dx, int64)))
             found = .false.
             do idx_s = 1, ns
                if (skey(idx_s) == sk) then
                   sacc(idx_s) = i128_add(sacc(idx_s), v128)
                   found = .true.; exit
                end if
             end do
             if (.not. found) then
                if (ns < 64_int64) then
                   ns = ns + 1_int64
                   skey(ns) = sk; sdy(ns) = sd; sacc(ns) = v128
                else
                   ov_this = .true.
                end if
             end if
          end if
       end do
       px1(c) = cx1; py1(c) = cy1; px2(c) = cx2; py2(c) = cy2
       if (ov_this) then
          ovf(c) = 1_int32
          novf = novf + 1_int64
          pa2(c) = 0_int64
          cycle
       end if
       frac = 0.0_real64; fi = 0_int64; fn = 0_int64; fd = 1_int64; fex = .true.
       do idx_s = 1, ns
          if (sdy(idx_s) == 1_int64) then
             ip128 = i128_add(ip128, sacc(idx_s))
          else
             call i128_divmod_i128(sacc(idx_s), sdy(idx_s), q128, rr)
             ip128 = i128_add(ip128, q128)
             call frac_acc_add(rr, sdy(idx_s), fi, fn, fd, frac, fex)
          end if
       end do
       call frac_acc_final(fi, fn, fd, frac, fex, q, is_int)
       if (.not. is_int) anom = anom + 1_int64
       ip128 = i128_add(ip128, i128_from_int64(q))
       pa2(c) = ip128%hi * 4611686018427387904_int64 + ip128%lo
    end do
    !$omp end target teams distribute parallel do

#if !defined(MAGPARSER_APU)
    !$omp parallel do
    do c = 1, np, 512
       px1(c) = 0_int64; py1(c) = 0_int64; px2(c) = 0_int64; py2(c) = 0_int64
       pnp(c) = 0_int64; pa2(c) = 0_int64; ovf(c) = 0_int32
    end do
    !$omp end parallel do
#endif
    !$omp target update from(px1, py1, px2, py2, pnp, pa2, ovf)
    if (novf > 0_int64) then
#if !defined(MAGPARSER_APU)
       !$omp parallel do
       do i = 1, n, 1024
          lpid(i) = 0_int32
       end do
       !$omp end parallel do
       !$omp parallel do
       do c = 1, np + 1, 512
          pstart(c) = 0_int64
       end do
       !$omp end parallel do
#endif
       !$omp target update from(lpid, pstart)
    end if
    !$omp target exit data map(delete: px1, py1, px2, py2, pnp, pa2, ovf, lpid, pstart, t(1:n))
    t_mapped = .false.

    ! Rare polygons with > 64 distinct slopes: exact host SlopeTab finish
    if (novf > 0_int64) then
       block
         type(SlopeTab) :: TT
         call stab_init(TT, 256_int64)
         do c = 1, np
            if (ovf(c) == 0_int32) cycle
            call stab_clear(TT)
            ip128 = i128_from_int64(0_int64)
            do j = pstart(c), pstart(c + 1) - 1_int64
               i = int(lpid(j), int64)
               ya = int(t(i)%y1, int64)
               h = int(t(i)%y2, int64) - ya
               ip128 = i128_add(ip128, i128_mul64(2_int64 * h, int(t(i)%r%ax, int64) - int(t(i)%l%ax, int64)))
               if (t(i)%r%dx /= 0_int32) then
                  v128 = i128_mul_i64(i128_mul64(h, 2_int64 * int(t(i)%r%k, int64) + h), int(t(i)%r%dx, int64))
                  call stab_add(TT, slope_key(t(i)%r), int(t(i)%r%dy, int64), v128)
               end if
               if (t(i)%l%dx /= 0_int32) then
                  v128 = i128_neg(i128_mul_i64(i128_mul64(h, 2_int64 * int(t(i)%l%k, int64) + h), int(t(i)%l%dx, int64)))
                  call stab_add(TT, slope_key(t(i)%l), int(t(i)%l%dy, int64), v128)
               end if
            end do
            frac = 0.0_real64; fi = 0_int64; fn = 0_int64; fd = 1_int64; fex = .true.
            do h = 1, TT%n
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
            if (.not. is_int) anom = anom + 1_int64
            ip128 = i128_add(ip128, i128_from_int64(q))
            pa2(c) = ip128%hi * 4611686018427387904_int64 + ip128%lo
         end do
       end block
    end if
    deallocate(ovf, lpid, pstart)

    P%np = np
    P%anomalies = anom
    call move_alloc(glab, P%lab)
    call move_alloc(px1, P%x1); call move_alloc(py1, P%y1)
    call move_alloc(px2, P%x2); call move_alloc(py2, P%y2)
    call move_alloc(pnp, P%npieces); call move_alloc(pa2, P%area2)
    allocate(P%vx(np), P%vy(np))
    !$omp parallel do
    do j = 1, np
       P%vy(j) = roots(j) / K31 - KB
       P%vx(j) = mod(roots(j), K31) - KB
    end do
    !$omp end parallel do
    deallocate(roots)
    P%t_props = omp_get_wtime() - t0
    return

900 continue
    if (allocated(bx1)) then
       !$omp target exit data map(delete: bx1)
       deallocate(bx1)
    end if
    if (allocated(bx2)) then
       !$omp target exit data map(delete: bx2)
       deallocate(bx2)
    end if
    if (allocated(nreg)) then
       !$omp target exit data map(delete: nreg)
       deallocate(nreg)
    end if
    if (allocated(roff)) then
       !$omp target exit data map(delete: roff)
       deallocate(roff)
    end if
    if (allocated(rkey)) then
       !$omp target exit data map(delete: rkey)
       deallocate(rkey)
    end if
    if (allocated(rval)) then
       !$omp target exit data map(delete: rval)
       deallocate(rval)
    end if
    if (allocated(ukey)) then
       !$omp target exit data map(delete: ukey)
       deallocate(ukey)
    end if
    if (allocated(cstart)) then
       !$omp target exit data map(delete: cstart)
       deallocate(cstart)
    end if
    if (allocated(cnt)) then
       !$omp target exit data map(delete: cnt)
       deallocate(cnt)
    end if
    if (allocated(coff)) then
       !$omp target exit data map(delete: coff)
       deallocate(coff)
    end if
    if (allocated(ea)) then
       !$omp target exit data map(delete: ea)
       deallocate(ea)
    end if
    if (allocated(eb)) then
       !$omp target exit data map(delete: eb)
       deallocate(eb)
    end if
    if (allocated(par)) then
       !$omp target exit data map(delete: par)
       deallocate(par)
    end if
    if (allocated(ckey)) then
       !$omp target exit data map(delete: ckey)
       deallocate(ckey)
    end if
    if (allocated(is_root)) then
       !$omp target exit data map(delete: is_root)
       deallocate(is_root)
    end if
    if (allocated(rpos)) then
       !$omp target exit data map(delete: rpos)
       deallocate(rpos)
    end if
    if (allocated(roots)) then
       !$omp target exit data map(delete: roots)
       deallocate(roots)
    end if
    if (allocated(ridx)) then
       !$omp target exit data map(delete: ridx)
       deallocate(ridx)
    end if
    if (allocated(ord_of_root)) then
       !$omp target exit data map(delete: ord_of_root)
       deallocate(ord_of_root)
    end if
    if (allocated(glab)) then
       !$omp target exit data map(delete: glab)
       deallocate(glab)
    end if
    if (allocated(lkey)) then
       !$omp target exit data map(delete: lkey)
       deallocate(lkey)
    end if
    if (allocated(lpid)) then
       !$omp target exit data map(delete: lpid)
       deallocate(lpid)
    end if
    if (allocated(lukey)) then
       !$omp target exit data map(delete: lukey)
       deallocate(lukey)
    end if
    if (allocated(pstart)) then
       !$omp target exit data map(delete: pstart)
       deallocate(pstart)
    end if
    if (allocated(px1)) then
       !$omp target exit data map(delete: px1)
       deallocate(px1)
    end if
    if (allocated(py1)) then
       !$omp target exit data map(delete: py1)
       deallocate(py1)
    end if
    if (allocated(px2)) then
       !$omp target exit data map(delete: px2)
       deallocate(px2)
    end if
    if (allocated(py2)) then
       !$omp target exit data map(delete: py2)
       deallocate(py2)
    end if
    if (allocated(pnp)) then
       !$omp target exit data map(delete: pnp)
       deallocate(pnp)
    end if
    if (allocated(pa2)) then
       !$omp target exit data map(delete: pa2)
       deallocate(pa2)
    end if
    if (allocated(ovf)) then
       !$omp target exit data map(delete: ovf)
       deallocate(ovf)
    end if
    if (t_mapped) then
       !$omp target exit data map(delete: t(1:n))
    end if
  end subroutine trap_pnum_gpu
#endif

end module TrapPNumModule
