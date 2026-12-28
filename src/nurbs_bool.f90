! File   : nurbs_bool.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: Native curvilinear NURBS/Bezier Boolean (N1-N3), Offsetting (N4), and
!          Bounded-Memory Y-Band Streaming (N5) engine in Modern idiomatic Fortran
!          with CUDA GPU acceleration (nurbs_gpu.cu via iso_c_binding).
!          Pure-POD, non-polymorphic (no class(...)), OpenMP/ifx-safe.
module NurbsBoolModule
  use, intrinsic :: iso_fortran_env, only: int32, int64, real64
  use, intrinsic :: iso_c_binding,   only: c_int, c_int32_t, c_int64_t, c_double, c_size_t, c_ptr, &
                                           c_null_ptr, c_associated, c_f_pointer, c_loc, c_sizeof
  use omp_lib
  use NurbsCurveModule
#if defined(MAGPARSER_OFFLOAD)
  use DeviceRegistryModule, only: DevicePrepare
#endif
  implicit none
#include "omp_requires.inc"
  private

  public :: NURBS_NONZERO, NURBS_OR, NURBS_AND, NURBS_NOT, NURBS_XOR
  public :: NurbsBoolStats
  public :: nurbs_curved_boolean, nurbs_curved_area, nurbs_curved_area_gpu, nurbs_offset, nurbs_banded_boolean

  integer(int32), parameter :: NURBS_NONZERO = 0
  integer(int32), parameter :: NURBS_OR      = 1
  integer(int32), parameter :: NURBS_AND     = 2
  integer(int32), parameter :: NURBS_NOT     = 3
  integer(int32), parameter :: NURBS_XOR     = 4

  type :: NurbsBoolStats
     integer(int64) :: n_mono = 0, n_overlaps = 0, n_crossings = 0, n_frags = 0, n_slabs = 0, n_traps = 0
     logical        :: used_gpu = .false.
     real(real64)   :: t_n1 = 0.0_real64, t_n2 = 0.0_real64, t_n3 = 0.0_real64, t_total = 0.0_real64
  end type NurbsBoolStats

#if defined(MAGPARSER_OFFLOAD)
  !> Minimal CUB sort/scan/runs primitives from gpu_morton.cu, called via use_device_addr.
  interface
     integer(c_int32_t) function nurbs_cub_scan_i64(din, dout, n, total) bind(c, name='trap_gpu_scan_i64')
       import :: c_ptr, c_int64_t, c_int32_t
       type(c_ptr), value :: din, dout
       integer(c_int64_t), value :: n
       integer(c_int64_t), intent(out) :: total
     end function nurbs_cub_scan_i64

     integer(c_int32_t) function nurbs_cub_sort_u64_i32(k, v, n, endbit) bind(c, name='trap_gpu_sort_u64_i32')
       import :: c_ptr, c_int64_t, c_int32_t
       type(c_ptr), value :: k, v
       integer(c_int64_t), value :: n
       integer(c_int32_t), value :: endbit
     end function nurbs_cub_sort_u64_i32

     integer(c_int32_t) function nurbs_cub_sort_u64_f64(k, v, n, endbit) bind(c, name='trap_gpu_sort_u64_f64')
       import :: c_ptr, c_int64_t, c_int32_t
       type(c_ptr), value :: k, v
       integer(c_int64_t), value :: n
       integer(c_int32_t), value :: endbit
     end function nurbs_cub_sort_u64_f64

     integer(c_int32_t) function nurbs_cub_sort_f64(k, n) bind(c, name='trap_gpu_sort_f64')
       import :: c_ptr, c_int64_t, c_int32_t
       type(c_ptr), value :: k
       integer(c_int64_t), value :: n
     end function nurbs_cub_sort_f64

     integer(c_int32_t) function nurbs_cub_runs(k, n, ukey, ustart, nu, maxrun) bind(c, name='trap_gpu_runs')
       import :: c_ptr, c_int64_t, c_int32_t
       type(c_ptr), value :: k, ukey, ustart
       integer(c_int64_t), value :: n
       integer(c_int64_t), intent(out) :: nu, maxrun
     end function nurbs_cub_runs
  end interface
#endif

contains

  pure logical function nurbs_inside(op, wA, wB) result(res)
    !$omp declare target
    integer(int32), intent(in) :: op, wA, wB
    select case (op)
    case (NURBS_NONZERO); res = (wA /= 0)
    case (NURBS_OR);      res = (wA /= 0) .or. (wB /= 0)
    case (NURBS_AND);     res = (wA /= 0) .and. (wB /= 0)
    case (NURBS_NOT);     res = (wA /= 0) .and. (wB == 0)
    case (NURBS_XOR);     res = (wA /= 0) .neqv. (wB /= 0)
    case default;         res = (wA /= 0)
    end select
  end function nurbs_inside

  pure real(real64) function nurbs_curved_area(traps, n) result(area)
    type(CurvedTrap), intent(in) :: traps(:)
    integer(int64),   intent(in) :: n
    integer(int64) :: i
    area = 0.0_real64
    do i = 1, n
       area = area + curved_trap_area(traps(i))
    end do
  end function nurbs_curved_area

  !> OpenMP GPU (when MAGPARSER_OFFLOAD + device present) / parallel CPU Gauss-Legendre area sum.
  real(real64) function nurbs_curved_area_gpu(traps, n) result(area)
    type(CurvedTrap), intent(in), target :: traps(:)
    integer(int64),   intent(in) :: n
    integer(int64) :: i
    area = 0.0_real64
    if (n <= 0_int64) return
#if defined(MAGPARSER_OFFLOAD)
    if (n >= 1024_int64 .and. omp_get_num_devices() > 0) then
       call DevicePrepare(c_loc(traps(1)), int(n, c_size_t) * c_sizeof(traps(1)))
       !$omp target teams distribute parallel do map(to: traps(1:n)) reduction(+:area) map(tofrom: area)
       do i = 1, n
          area = area + curved_trap_area(traps(i))
       end do
       !$omp end target teams distribute parallel do
       return
    end if
#endif
    !$omp parallel do if (n >= 1024_int64) reduction(+:area)
    do i = 1, n
       area = area + curved_trap_area(traps(i))
    end do
    !$omp end parallel do
  end function nurbs_curved_area_gpu

  !> N1: Split input spans A and B into upward y-monotone spans with operand winding (wA, wB).
  !> Uses CUDA GPU kernel nurbs_gpu_split_y_monotone when use_gpu=.true. and a GPU is present.
  subroutine prepare_monotone(spA, nA, spB, nB, use_gpu, mono, wA, wB, nmono, used_gpu)
    type(BezSpan), intent(in) :: spA(:), spB(:)
    integer(int64), intent(in) :: nA, nB
    logical, intent(in) :: use_gpu
    type(BezSpan), allocatable, intent(out) :: mono(:)
    integer(int32), allocatable, intent(out) :: wA(:), wB(:)
    integer(int64), intent(out) :: nmono
    logical, intent(out) :: used_gpu

    type(BezSpan), allocatable :: all_in(:), raw(:)
    type(BezSpan) :: tmp(8), s
    integer(int64) :: ntot, i, max_out, k
    integer(int32) :: ksub, j, rc
    real(real64) :: y0, y1

    ntot = nA + nB
    used_gpu = .false.
    if (ntot <= 0) then
       allocate(mono(0), wA(0), wB(0)); nmono = 0; return
    end if
    allocate(all_in(ntot))
    do i = 1, nA
       all_in(i) = spA(i); all_in(i)%owner = 1_int64
    end do
    do i = 1, nB
       all_in(nA + i) = spB(i); all_in(nA + i)%owner = 2_int64
    end do

    max_out = max(ntot * 5_int64, 16_int64)
    allocate(raw(max_out))
    k = 0
    if (use_gpu .and. nurbs_gpu_available() == 1 .and. ntot <= huge(1_c_int) / 6) then
       rc = nurbs_gpu_split_y_monotone(all_in, int(ntot, c_int), raw, int(max_out, c_int))
       if (rc >= 0 .and. rc <= max_out) then
          k = int(rc, int64)
          used_gpu = .true.
       end if
    end if
    if (.not. used_gpu) then
       do i = 1, ntot
          call bez_make_y_monotone(all_in(i), ksub, tmp)
          do j = 1, ksub
             k = k + 1
             raw(k) = tmp(j)
          end do
       end do
    end if

    allocate(mono(max(k, 1_int64)), wA(max(k, 1_int64)), wB(max(k, 1_int64)))
    nmono = 0
    do i = 1, k
       s = raw(i)
       y0 = s%cy(1); y1 = s%cy(s%degree + 1)
       if (abs(y1 - y0) <= 1.0e-11_real64) cycle   ! skip horizontal segments
       nmono = nmono + 1
       if (y1 > y0) then
          ! Going UP: CCW right boundary -> winding delta -1 crossing left-to-right
          mono(nmono) = s
          if (s%owner == 1_int64) then
             wA(nmono) = -1; wB(nmono) = 0
          else
             wA(nmono) = 0;  wB(nmono) = -1
          end if
       else
          ! Going DOWN: reverse to upward y1<y2; CCW left boundary -> winding delta +1
          mono(nmono) = bez_reverse(s)
          if (s%owner == 1_int64) then
             wA(nmono) = 1; wB(nmono) = 0
          else
             wA(nmono) = 0; wB(nmono) = 1
          end if
       end if
       mono(nmono)%flags = ior(mono(nmono)%flags, 6_int32)
    end do
  end subroutine prepare_monotone

  !> N2: Find all curve-curve intersections and split monotone spans into non-crossing fragments.
  subroutine split_intersections(mono, wA, wB, nmono, use_gpu, frags, fwA, fwB, nfrags, nover, ncross)
    type(BezSpan),  intent(in) :: mono(:)
    integer(int32), intent(in) :: wA(:), wB(:)
    integer(int64), intent(in) :: nmono
    logical,        intent(in) :: use_gpu
    type(BezSpan),  allocatable, intent(out) :: frags(:)
    integer(int32), allocatable, intent(out) :: fwA(:), fwB(:)
    integer(int64), intent(out) :: nfrags, nover, ncross

    integer(c_int), allocatable :: pa(:), pb(:)
    integer(int32) :: np_gpu, max_pairs, ni, k, idx_a, idx_b
    integer(int64) :: i, j, cap_frags, p, nsp_tot, sp_cap, q, m, ns, ns_uniq
    real(real64), allocatable :: ax0(:), ay0(:), ax1(:), ay1(:)
    real(real64) :: ta(16), tb(16), ix(16), iy(16), eps
    ! Growable flat (span_id, t) split list -> CSR per span (unbounded splits per span)
    integer(int64), allocatable :: sp_sid(:), sp_cnt(:), sp_off(:), sp_cur(:)
    real(real64),   allocatable :: sp_t(:), csr_t(:), tlist(:)
    type(BezSpan) :: sub
    logical :: used_gpu_ov

    nover = 0; ncross = 0; nfrags = 0
    if (nmono <= 0) then
       allocate(frags(0), fwA(0), fwB(0)); return
    end if
    eps = 1.0e-9_real64
    sp_cap = max(nmono * 4_int64, 256_int64)
    allocate(sp_sid(sp_cap), sp_t(sp_cap))
    nsp_tot = 0_int64

    used_gpu_ov = .false.
    if (use_gpu .and. nurbs_gpu_available() == 1 .and. nmono <= 50000_int64) then
       max_pairs = int(min(max(nmono * 32_int64, 1024_int64), 4000000_int64), c_int)
       allocate(pa(max_pairs), pb(max_pairs))
       np_gpu = nurbs_gpu_find_overlaps(mono, int(nmono, c_int), real(eps, c_double), pa, pb, max_pairs)
       if (np_gpu >= 0 .and. np_gpu <= max_pairs) then
          used_gpu_ov = .true.
          nover = int(np_gpu, int64)
          do p = 1, nover
             idx_a = pa(p); idx_b = pb(p)
             call bez_intersect(mono(idx_a), mono(idx_b), ni, ta, tb, ix, iy)
             do k = 1, ni
                ncross = ncross + 1
                call push_split(int(idx_a, int64), ta(k))
                call push_split(int(idx_b, int64), tb(k))
             end do
          end do
       end if
       deallocate(pa, pb)
    end if

    if (.not. used_gpu_ov) then
       block
         integer(int64), allocatable :: ord(:)
         integer(int64) :: ii, jj, p_i, p_j
         allocate(ax0(nmono), ay0(nmono), ax1(nmono), ay1(nmono), ord(nmono))
         do i = 1, nmono
            call bez_aabb(mono(i), ax0(i), ay0(i), ax1(i), ay1(i))
            ord(i) = i
         end do
         if (nmono > 1_int64) call qsort_idx_r64(ax0, ord, 1_int64, nmono)
         ! Sweep-and-prune along X: breaks early once ax0(p_j) > ax1(p_i) + eps
         do ii = 1, nmono
            p_i = ord(ii)
            do jj = ii + 1, nmono
               p_j = ord(jj)
               if (ax0(p_j) > ax1(p_i) + eps) exit
               if (ay1(p_i) + eps < ay0(p_j) .or. ay1(p_j) + eps < ay0(p_i)) cycle
               nover = nover + 1
               call bez_intersect(mono(p_i), mono(p_j), ni, ta, tb, ix, iy)
               do k = 1, ni
                  ncross = ncross + 1
                  call push_split(p_i, ta(k))
                  call push_split(p_j, tb(k))
               end do
            end do
         end do
         deallocate(ord)
       end block
    end if

    allocate(sp_cnt(nmono), sp_off(nmono + 1), sp_cur(nmono))
    sp_cnt = 0_int64
    do p = 1, nsp_tot
       sp_cnt(sp_sid(p)) = sp_cnt(sp_sid(p)) + 1_int64
    end do
    sp_off(1) = 0_int64
    do i = 1, nmono
       sp_off(i + 1) = sp_off(i) + sp_cnt(i)
       sp_cur(i) = sp_off(i)
    end do
    allocate(csr_t(max(1_int64, nsp_tot)))
    do p = 1, nsp_tot
       i = sp_sid(p)
       sp_cur(i) = sp_cur(i) + 1_int64
       csr_t(sp_cur(i)) = sp_t(p)
    end do
    deallocate(sp_sid, sp_t, sp_cur)

    cap_frags = nmono + nsp_tot
    allocate(frags(max(cap_frags, 1_int64)), fwA(max(cap_frags, 1_int64)), fwB(max(cap_frags, 1_int64)))
    allocate(tlist(max(4_int64, maxval(sp_cnt) + 2_int64)))
    nfrags = 0
    do i = 1, nmono
       ns = sp_cnt(i)
       if (ns == 0) then
          nfrags = nfrags + 1
          frags(nfrags) = mono(i); fwA(nfrags) = wA(i); fwB(nfrags) = wB(i)
       else
          tlist(1) = 0.0_real64
          tlist(2:ns + 1) = csr_t(sp_off(i) + 1:sp_off(i + 1))
          if (ns > 1_int64) call qsort_r64(tlist, 2_int64, ns + 1_int64)
          ! Deduplicate close split parameters within 1e-7
          ns_uniq = 1_int64
          do q = 2_int64, ns + 1_int64
             if (tlist(q) - tlist(ns_uniq) >= 1.0e-7_real64) then
                ns_uniq = ns_uniq + 1_int64
                tlist(ns_uniq) = tlist(q)
             end if
          end do
          ns_uniq = ns_uniq + 1_int64
          tlist(ns_uniq) = 1.0_real64
          do m = 1_int64, ns_uniq - 1_int64
             if (tlist(m + 1) - tlist(m) <= 1.0e-9_real64) cycle
             call bez_subspan(mono(i), tlist(m), tlist(m + 1), sub)
             if (abs(sub%cy(sub%degree + 1) - sub%cy(1)) <= 1.0e-11_real64) cycle
             nfrags = nfrags + 1
             frags(nfrags) = sub; fwA(nfrags) = wA(i); fwB(nfrags) = wB(i)
          end do
       end if
    end do
  contains
    subroutine push_split(span_id, t)
      integer(int64), intent(in) :: span_id
      real(real64),   intent(in) :: t
      integer(int64), allocatable :: nsid(:)
      real(real64),   allocatable :: nt(:)
      if (t <= 1.0e-8_real64 .or. t >= 1.0_real64 - 1.0e-8_real64) return
      if (nsp_tot >= sp_cap) then
         sp_cap = sp_cap * 2_int64
         allocate(nsid(sp_cap), nt(sp_cap))
         nsid(1:nsp_tot) = sp_sid(1:nsp_tot)
         nt(1:nsp_tot)   = sp_t(1:nsp_tot)
         call move_alloc(nsid, sp_sid)
         call move_alloc(nt, sp_t)
      end if
      nsp_tot = nsp_tot + 1_int64
      sp_sid(nsp_tot) = span_id
      sp_t(nsp_tot)   = t
    end subroutine push_split
  end subroutine split_intersections

  !> Sort index array ord(lo:hi) by ascending key(ord(i)).
  recursive subroutine qsort_idx_r64(key, ord, lo, hi)
    real(real64),   intent(in)    :: key(:)
    integer(int64), intent(inout) :: ord(:)
    integer(int64), intent(in)    :: lo, hi
    integer(int64) :: i, j, piv_i, tmp
    real(real64) :: piv
    if (hi - lo <= 16_int64) then
       do i = lo + 1, hi
          piv_i = ord(i); piv = key(piv_i); j = i - 1
          do while (j >= lo)
             if (key(ord(j)) <= piv) exit
             ord(j + 1) = ord(j); j = j - 1
          end do
          ord(j + 1) = piv_i
       end do
       return
    end if
    piv = key(ord((lo + hi) / 2_int64))
    i = lo; j = hi
    do
       do while (key(ord(i)) < piv); i = i + 1; end do
       do while (key(ord(j)) > piv); j = j - 1; end do
       if (i >= j) exit
       tmp = ord(i); ord(i) = ord(j); ord(j) = tmp
       i = i + 1; j = j - 1
    end do
    if (lo < j) call qsort_idx_r64(key, ord, lo, j)
    if (j + 1 < hi) call qsort_idx_r64(key, ord, j + 1, hi)
  end subroutine qsort_idx_r64

  !> Sort real64 array ascending (quicksort with insertion sort cutoff).
  recursive subroutine qsort_r64(a, lo, hi)
    real(real64), intent(inout) :: a(:)
    integer(int64), intent(in)  :: lo, hi
    integer(int64) :: i, j
    real(real64) :: piv, tmp
    if (hi - lo <= 16_int64) then
       do i = lo + 1, hi
          piv = a(i); j = i - 1
          do while (j >= lo)
             if (a(j) <= piv) exit
             a(j + 1) = a(j); j = j - 1
          end do
          a(j + 1) = piv
       end do
       return
    end if
    piv = a((lo + hi) / 2_int64)
    i = lo; j = hi
    do
       do while (a(i) < piv); i = i + 1; end do
       do while (a(j) > piv); j = j - 1; end do
       if (i >= j) exit
       tmp = a(i); a(i) = a(j); a(j) = tmp
       i = i + 1; j = j - 1
    end do
    if (lo < j) call qsort_r64(a, lo, j)
    if (j + 1 < hi) call qsort_r64(a, j + 1, hi)
  end subroutine qsort_r64

  !> N1-N3: Native curvilinear Boolean returning exact CurvedTrap slabs.
  subroutine nurbs_curved_boolean(spA, nA, spB, nB, op, traps, ntraps, st, use_gpu)
    type(BezSpan), intent(in) :: spA(:), spB(:)
    integer(int64), intent(in) :: nA, nB
    integer(int32), intent(in) :: op
    type(CurvedTrap), allocatable, intent(out) :: traps(:)
    integer(int64), intent(out) :: ntraps
    type(NurbsBoolStats), intent(out) :: st
    logical, intent(in), optional :: use_gpu

    type(BezSpan),  allocatable :: mono(:), frags(:)
    integer(int32), allocatable :: wA(:), wB(:), fwA(:), fwB(:)
    real(real64),   allocatable :: ys(:), yuniq(:), fy1(:), fy2(:)
    integer(int64), allocatable :: act(:)
    real(real64),   allocatable :: ax(:)
    type(CurvedTrap), allocatable :: buf(:), tmp_buf(:)
    integer(int64) :: nmono, nfrags, ny, k, i, j, ig, q, nact, cap, left_id, nt_out, off
    integer(int32) :: curA, curB, interior_wA, nt, tid
    real(real64) :: t0, t1, t2, ya, yb, ym, tval, xval, tL0, tL1, tR0, tR1, xd, xeps
    type(BezSpan) :: subL, subR
    logical :: gpu_flag, prev_in, now_in, ok, okL0, okL1, okR0, okR1, env_gpu_ok
    character(len=32) :: env_val
    integer :: env_stat
    integer(int64) :: itmp
    real(real64) :: xtmp
    type :: SlabBuf
       type(CurvedTrap), allocatable :: t(:)
       integer(int64) :: n = 0_int64
    end type SlabBuf
    type(SlabBuf), allocatable :: tbufs(:)

    st = NurbsBoolStats()
    ntraps = 0
    t0 = omp_get_wtime()
    gpu_flag = .true.
    if (present(use_gpu)) gpu_flag = use_gpu

    env_gpu_ok = .true.
    call get_environment_variable('MAGPARSER_NURBS_GPU', env_val, status=env_stat)
    if (env_stat == 0) then
       if (trim(env_val) == '0' .or. trim(env_val) == 'false' .or. trim(env_val) == 'no') env_gpu_ok = .false.
    end if
    call get_environment_variable('OMP_TARGET_OFFLOAD', env_val, status=env_stat)
    if (env_stat == 0) then
       if (trim(env_val) == 'DISABLED' .or. trim(env_val) == 'disabled') env_gpu_ok = .false.
    end if

#if defined(MAGPARSER_OFFLOAD)
    ! Pure-Fortran OpenMP GPU N1-N3 path (reuses NurbsCurveModule declare-target + CUB sort/scan)
    block
      integer :: rc_omp
      if (gpu_flag .and. env_gpu_ok .and. omp_get_num_devices() > 0 .and. &
          (nA + nB) > 0_int64 .and. (nA + nB) <= int(huge(1_c_int) / 6, int64)) then
         call nurbs_curved_boolean_omp_gpu(spA, nA, spB, nB, op, traps, ntraps, st, rc_omp)
         if (rc_omp == 0) return
      end if
    end block
#endif

    call prepare_monotone(spA, nA, spB, nB, gpu_flag, mono, wA, wB, nmono, st%used_gpu)
    t1 = omp_get_wtime(); st%t_n1 = t1 - t0; st%n_mono = nmono
    if (nmono == 0) then
       allocate(traps(0)); st%t_total = t1 - t0; return
    end if

    call split_intersections(mono, wA, wB, nmono, gpu_flag, frags, fwA, fwB, nfrags, st%n_overlaps, st%n_crossings)
    t2 = omp_get_wtime(); st%t_n2 = t2 - t1; st%n_frags = nfrags
    if (nfrags == 0) then
       allocate(traps(0)); st%t_total = t2 - t0; return
    end if

    ! N3: Collect unique sorted event rows
    allocate(ys(2_int64 * nfrags), fy1(nfrags), fy2(nfrags))
    do i = 1, nfrags
       fy1(i) = frags(i)%cy(1)
       fy2(i) = frags(i)%cy(frags(i)%degree + 1)
       ys(2*i - 1) = fy1(i)
       ys(2*i)     = fy2(i)
    end do
    call qsort_r64(ys, 1_int64, 2_int64 * nfrags)
    allocate(yuniq(2_int64 * nfrags))
    ny = 1; yuniq(1) = ys(1)
    do i = 2, 2_int64 * nfrags
       if (ys(i) - yuniq(ny) > 1.0e-9_real64) then
          ny = ny + 1; yuniq(ny) = ys(i)
       end if
    end do
    st%n_slabs = max(0_int64, ny - 1)

    nt = 1
    if (st%n_slabs > 64_int64) nt = max(1, omp_get_max_threads())
    allocate(tbufs(nt))

    !$omp parallel if (nt > 1) num_threads(nt) default(none) &
    !$omp shared(ny, yuniq, nfrags, fy1, fy2, frags, fwA, fwB, op, tbufs) &
    !$omp private(tid, k, ya, yb, ym, nact, i, j, ig, q, tval, xval, ok, xtmp, itmp, &
    !$omp         act, ax, buf, tmp_buf, cap, nt_out, curA, curB, interior_wA, prev_in, now_in, &
    !$omp         left_id, xeps, tL0, tL1, tR0, tR1, xd, okL0, okL1, okR0, okR1, subL, subR)
    tid = omp_get_thread_num() + 1
    cap = max(nfrags / int(max(1, omp_get_num_threads()), int64) * 2_int64, 128_int64)
    allocate(buf(cap), act(nfrags), ax(nfrags))
    nt_out = 0_int64

    !$omp do schedule(static)
    do k = 1, ny - 1
       ya = yuniq(k); yb = yuniq(k + 1)
       if (yb - ya <= 1.0e-10_real64) cycle
       ym = 0.5_real64 * (ya + yb)
       nact = 0
       do i = 1, nfrags
          if (fy1(i) <= ym .and. fy2(i) >= ym) then
             call bez_x_at_y(frags(i), ym, tval, xval, ok)
             if (ok) then
                nact = nact + 1; act(nact) = i; ax(nact) = xval
             end if
          end if
       end do
       if (nact < 2) cycle
       ! Sort active spans by x(ym)
       do i = 2, nact
          xtmp = ax(i); itmp = act(i); j = i - 1
          do while (j >= 1)
             if (ax(j) <= xtmp) exit
             ax(j + 1) = ax(j); act(j + 1) = act(j); j = j - 1
          end do
          ax(j + 1) = xtmp; act(j + 1) = itmp
       end do

       xeps = 1.0e-8_real64 * max(1.0_real64, abs(ax(1)), abs(ax(nact)))
       curA = 0; curB = 0; interior_wA = 0; prev_in = .false.; left_id = 0
       i = 1
       do while (i <= nact)
          ! Group coincident spans at the same x(ym) before toggling inside/outside
          ig = i
          do while (ig < nact)
             if (ax(ig + 1) - ax(i) > xeps) exit
             ig = ig + 1
          end do
          do q = i, ig
             curA = curA + fwA(act(q))
             curB = curB + fwB(act(q))
          end do
          now_in = nurbs_inside(op, curA, curB)
          if (.not. prev_in .and. now_in) then
             left_id = act(ig)
             interior_wA = curA
          else if (prev_in .and. .not. now_in) then
             ! Clamp ya/yb into [fy1, fy2] to absorb yuniq's 1e-9 endpoint merge tolerance
             call bez_x_at_y(frags(left_id), min(fy2(left_id), max(fy1(left_id), ya)), tL0, xd, okL0)
             call bez_x_at_y(frags(left_id), min(fy2(left_id), max(fy1(left_id), yb)), tL1, xd, okL1)
             call bez_x_at_y(frags(act(i)),  min(fy2(act(i)),  max(fy1(act(i)),  ya)), tR0, xd, okR0)
             call bez_x_at_y(frags(act(i)),  min(fy2(act(i)),  max(fy1(act(i)),  yb)), tR1, xd, okR1)
             if (okL0 .and. okL1 .and. okR0 .and. okR1) then
                call bez_subspan(frags(left_id), tL0, tL1, subL)
                call bez_subspan(frags(act(i)),  tR0, tR1, subR)
                if (nt_out >= cap) then
                   allocate(tmp_buf(2_int64 * cap))
                   tmp_buf(1:nt_out) = buf(1:nt_out)
                   call move_alloc(tmp_buf, buf)
                   cap = size(buf, kind=int64)
                end if
                nt_out = nt_out + 1_int64
                buf(nt_out) = CurvedTrap(ya, yb, subL, subR, int(interior_wA, int64))
             end if
          end if
          prev_in = now_in
          i = ig + 1
       end do
    end do
    !$omp end do

    tbufs(tid)%n = nt_out
    if (nt_out > 0_int64) then
       allocate(tbufs(tid)%t(nt_out))
       tbufs(tid)%t(1:nt_out) = buf(1:nt_out)
    end if
    deallocate(buf, act, ax)
    !$omp end parallel

    ntraps = 0_int64
    do tid = 1, nt
       ntraps = ntraps + tbufs(tid)%n
    end do
    allocate(traps(ntraps))
    off = 0_int64
    do tid = 1, nt
       if (tbufs(tid)%n > 0_int64) then
          traps(off + 1:off + tbufs(tid)%n) = tbufs(tid)%t(1:tbufs(tid)%n)
          off = off + tbufs(tid)%n
          deallocate(tbufs(tid)%t)
       end if
    end do
    st%n_traps = ntraps
    st%t_n3 = omp_get_wtime() - t2
    st%t_total = omp_get_wtime() - t0
  end subroutine nurbs_curved_boolean

  !> Build an exact/G1 curvilinear offset curve of b by signed distance d along outward normal
  !> (for CCW boundary: outward normal = (dy, -dx)/hypot(dx,dy)).
  pure subroutine offset_span_single(b, d, off)
    !$omp declare target
    type(BezSpan), intent(in)  :: b
    real(real64),  intent(in)  :: d
    type(BezSpan), intent(out) :: off
    real(real64) :: x0, y0, dx0, dy0, l0, nx0, ny0
    real(real64) :: x1, y1, dx1, dy1, l1, nx1, ny1
    real(real64) :: p0x, p0y, p2x, p2y, det, s, xm, ym, dxm, dym, lm, nxm, nym, pmx, pmy
    off = b
    call bez_eval_d1(b, 0.0_real64, x0, y0, dx0, dy0)
    call bez_eval_d1(b, 1.0_real64, x1, y1, dx1, dy1)
    l0 = max(hypot(dx0, dy0), 1.0e-30_real64)
    l1 = max(hypot(dx1, dy1), 1.0e-30_real64)
    nx0 =  dy0 / l0; ny0 = -dx0 / l0
    nx1 =  dy1 / l1; ny1 = -dx1 / l1
    p0x = x0 + d * nx0; p0y = y0 + d * ny0
    p2x = x1 + d * nx1; p2y = y1 + d * ny1
    if (b%degree == 1) then
       off%cx(1) = p0x; off%cx(2) = p2x; off%cy(1) = p0y; off%cy(2) = p2y; return
    end if
    ! Intersect endpoint tangents for quadratic control point (exact for all circular arcs!)
    det = dx0 * dy1 - dy0 * dx1
    if (b%degree == 2 .and. abs(det) > 1.0e-12_real64 * l0 * l1) then
       s = ((p2x - p0x) * dy1 - (p2y - p0y) * dx1) / det
       off%cx(1) = p0x; off%cy(1) = p0y
       off%cx(2) = p0x + s * dx0; off%cy(2) = p0y + s * dy0
       off%cx(3) = p2x; off%cy(3) = p2y
       ! Preserve exact rational weight (exact for concentric circular arcs)
       off%cw(1) = b%cw(1); off%cw(2) = b%cw(2); off%cw(3) = b%cw(3)
    else
       ! Cubic or near-collinear: G1 Hermite midpoint-fitted rational quadratic
       call bez_eval_d1(b, 0.5_real64, xm, ym, dxm, dym)
       lm = max(hypot(dxm, dym), 1.0e-30_real64)
       nxm = dym / lm; nym = -dxm / lm
       pmx = xm + d * nxm; pmy = ym + d * nym
       off%degree = 2; off%flags = 0
       off%cw(1) = 1.0_real64; off%cw(2) = 1.0_real64; off%cw(3) = 1.0_real64; off%cw(4) = 1.0_real64
       off%cx(1) = p0x; off%cx(2) = 2.0_real64*pmx - 0.5_real64*(p0x + p2x); off%cx(3) = p2x
       off%cy(1) = p0y; off%cy(2) = 2.0_real64*pmy - 0.5_real64*(p0y + p2y); off%cy(3) = p2y
    end if
  end subroutine offset_span_single

  !> How the collar goes on from span `prev` to span `cur` of the same loop (sd: signed offset, pad: how
  !> far the outer wall lies outside for a shrink, 0 for a grow).
  !> kind 0: smooth. 1: a corner, which gets a disk. 2: a turn below 1.4 mrad, too small for a disk but
  !> not for a gap: the two offset ends are |d| * turn apart. The collar of `cur` then starts from
  !> the end of the collar of `prev`: (gx, gy) at the offset, (hx, hy) at the outer wall.
  pure subroutine collar_joint(prev, cur, sd, pad, kind, gx, gy, hx, hy)
    !$omp declare target
    type(BezSpan), intent(in) :: prev, cur
    real(real64), intent(in) :: sd, pad
    integer(int32), intent(out) :: kind
    real(real64), intent(out) :: gx, gy, hx, hy
    type(BezSpan) :: sub, off
    real(real64) :: px, py, pdx, pdy, x0, y0, cdx, cdy, lp, lc, t0, ex, ey
    kind = 1_int32
    gx = 0.0_real64; gy = 0.0_real64; hx = 0.0_real64; hy = 0.0_real64
    if (prev%owner /= cur%owner) return
    call bez_eval_d1(prev, 1.0_real64, px, py, pdx, pdy)
    call bez_eval_d1(cur,  0.0_real64, x0, y0, cdx, cdy)
    if (hypot(px - x0, py - y0) > 1.0e-6_real64 * max(1.0_real64, abs(sd))) return
    lp = hypot(pdx, pdy); lc = hypot(cdx, cdy)
    if (lp <= 1.0e-15_real64 .or. lc <= 1.0e-15_real64) return
    if ((pdx * cdx + pdy * cdy) / (lp * lc) < 1.0_real64 - 1.0e-6_real64) return
    ! the last piece of prev, computed as its own collar computes it: the two walls are then the same
    t0 = merge(0.0_real64, 0.75_real64, prev%degree == 1)
    call bez_subspan(prev, t0, 1.0_real64, sub)
    call offset_span_single(sub, sd, off)
    call bez_eval(off, 1.0_real64, gx, gy)
    if (pad > 0.0_real64) then
       call offset_span_single(sub, pad, off)
       call bez_eval(off, 1.0_real64, hx, hy)
    end if
    ex = x0 + sd * cdy / lc; ey = y0 - sd * cdx / lc
    kind = merge(2_int32, 0_int32, hypot(ex - gx, ey - gy) > 1.0e-7_real64 * abs(sd))
  end subroutine collar_joint

  !> One closed CCW loop q(1:nq) of the collar between the walls outer_sp and off. link: 0 closes it with
  !> a straight wall; 1 (grow) and 2 (shrink) lead it over the end of the collar before it.
  pure subroutine collar_loop(outer_sp, off, link, gx, gy, hx, hy, q, nq)
    !$omp declare target
    type(BezSpan), intent(in) :: outer_sp, off
    integer(int32), intent(in) :: link
    real(real64), intent(in) :: gx, gy, hx, hy
    type(BezSpan), intent(out) :: q(6)
    integer(int64), intent(out) :: nq
    type(BezSpan) :: t
    real(real64) :: x0, y0, x1, y1, ox0, oy0, ox1, oy1, a2
    integer(int64) :: k
    call bez_eval(outer_sp, 0.0_real64, x0, y0); call bez_eval(outer_sp, 1.0_real64, x1, y1)
    call bez_eval(off, 0.0_real64, ox0, oy0); call bez_eval(off, 1.0_real64, ox1, oy1)
    q(1) = outer_sp
    q(2) = bez_line_dev(x1, y1, ox1, oy1, 0_int64)
    q(3) = bez_reverse(off)
    if (link == 0_int32) then
       q(4) = bez_line_dev(ox0, oy0, x0, y0, 0_int64)
    else
       q(4) = bez_line_dev(ox0, oy0, gx, gy, 0_int64)
       if (link == 1_int32) then
          q(5) = bez_line_dev(gx, gy, x0, y0, 0_int64)
       else
          q(5) = bez_line_dev(gx, gy, hx, hy, 0_int64)
          q(6) = bez_line_dev(hx, hy, x0, y0, 0_int64)
       end if
    end if
    nq = 4_int64 + int(link, int64)
    a2 = 0.0_real64
    do k = 1, nq
       a2 = a2 + bez_area2_gl(q(k))
    end do
    if (a2 < 0.0_real64) then
       do k = 1, nq / 2
          t = bez_reverse(q(k)); q(k) = bez_reverse(q(nq + 1 - k)); q(nq + 1 - k) = t
       end do
       if (mod(nq, 2_int64) == 1_int64) then
          t = bez_reverse(q(nq / 2 + 1)); q(nq / 2 + 1) = t
       end if
    end if
  end subroutine collar_loop

  !> N4: Native curvilinear offsetting (d > 0 grow, d < 0 shrink) with exact circular fillets
  !> at all vertices and global self-intersection / cusp trimming via N1-N3 Boolean.
  subroutine nurbs_offset(spA, nA, d, traps, ntraps, st, use_gpu)
    type(BezSpan), intent(in) :: spA(:)
    integer(int64), intent(in) :: nA
    real(real64),  intent(in) :: d
    type(CurvedTrap), allocatable, intent(out) :: traps(:)
    integer(int64), intent(out) :: ntraps
    type(NurbsBoolStats), intent(out) :: st
    logical, intent(in), optional :: use_gpu

    type(BezSpan), allocatable :: collar(:), emptyB(:)
    type(BezSpan) :: sub, off, outer_sp, circ(4), q(6)
    integer(int64) :: i, nc, cap, nsub, s, nq
    real(real64) :: ad, x0, y0, sd, t0, t1, gx, gy, hx, hy, pad_out
    integer(int32) :: op, kind, link

    allocate(emptyB(0))
    if (nA <= 0 .or. abs(d) <= 1.0e-12_real64) then
       call nurbs_curved_boolean(spA, nA, emptyB, 0_int64, NURBS_NONZERO, traps, ntraps, st, use_gpu)
       return
    end if
    ad = abs(d)
    sd = merge(ad, -ad, d > 0.0_real64)
    op = merge(NURBS_OR, NURBS_NOT, d > 0.0_real64)
    ! For shrink (A \ collar), push the outer wall of the collar slightly outside A (+0.05*|d|)
    ! so the collar never coincides with spA's boundary: A \ (collar U exterior) == A \ collar
    ! exactly, eliminating all numerical boundary slivers along spA.
    pad_out = 0.05_real64 * ad

    ! Estimate collar spans: per span, up to 4 sub-spans x 4 collar edges + 4 fillet arcs (or 2 links) = 20
    cap = nA * 24_int64 + 16_int64
    allocate(collar(cap))
    nc = 0
#if defined(MAGPARSER_OFFLOAD)
    block
      logical :: gflag
      character(len=32) :: ev
      integer :: estat, rc_omp
      gflag = .true.
      if (present(use_gpu)) gflag = use_gpu
      call get_environment_variable('MAGPARSER_NURBS_GPU', ev, status=estat)
      if (estat == 0 .and. trim(ev) == '0') gflag = .false.
      call get_environment_variable('OMP_TARGET_OFFLOAD', ev, status=estat)
      if (estat == 0 .and. (trim(ev) == 'DISABLED' .or. trim(ev) == 'disabled')) gflag = .false.
      if (gflag .and. omp_get_num_devices() > 0 .and. nA >= 64_int64) then
         call nurbs_build_collar_omp_gpu(spA(1:nA), nA, d, collar, nc, rc_omp)
         if (rc_omp == 0) then
            call nurbs_curved_boolean(spA, nA, collar, nc, op, traps, ntraps, st, use_gpu)
            return
         end if
      end if
    end block
#endif
    do i = 1, nA
       nsub = merge(1_int64, 4_int64, spA(i)%degree == 1)
       kind = 1_int32
       if (nA > 1_int64) call collar_joint(spA(merge(i - 1_int64, nA, i > 1_int64)), spA(i), sd, &
            merge(0.0_real64, pad_out, d > 0.0_real64), kind, gx, gy, hx, hy)
       link = merge(merge(1_int32, 2_int32, d > 0.0_real64), 0_int32, kind == 2_int32)
       do s = 1, nsub
          t0 = real(s - 1, real64) / real(nsub, real64)
          t1 = real(s,     real64) / real(nsub, real64)
          call bez_subspan(spA(i), t0, t1, sub)
          call offset_span_single(sub, sd, off)
          if (d < 0.0_real64) then
             call offset_span_single(sub, pad_out, outer_sp)
          else
             outer_sp = sub
          end if
          call collar_loop(outer_sp, off, merge(link, 0_int32, s == 1_int64), gx, gy, hx, hy, q, nq)
          collar(nc + 1:nc + nq) = q(1:nq)
          nc = nc + nq
       end do
       ! Emit circular fillet disk only at actual G0 corners (skip smooth G1/C2 joints)
       if (kind == 1_int32) then
          call bez_eval(spA(i), 0.0_real64, x0, y0)
          call nurbs_circle_bez(x0, y0, ad, circ)
          collar(nc + 1:nc + 4) = circ(1:4)
          nc = nc + 4
       end if
    end do

    call nurbs_curved_boolean(spA, nA, collar, nc, op, traps, ntraps, st, use_gpu)
  end subroutine nurbs_offset

  !> N5: Bounded-memory Y-band streaming curvilinear Boolean (O(1/M) working set).
  subroutine nurbs_banded_boolean(spA, nA, spB, nB, op, nbands, traps, ntraps, st, use_gpu)
    type(BezSpan), intent(in) :: spA(:), spB(:)
    integer(int64), intent(in) :: nA, nB
    integer(int32), intent(in) :: op
    integer(int32), intent(in) :: nbands
    type(CurvedTrap), allocatable, intent(out) :: traps(:)
    integer(int64), intent(out) :: ntraps
    type(NurbsBoolStats), intent(out) :: st
    logical, intent(in), optional :: use_gpu

    real(real64), allocatable :: y1A(:), y2A(:), y1B(:), y2B(:)
    type(BezSpan), allocatable :: bA(:), bB(:)
    type(CurvedTrap), allocatable :: btr(:), out_buf(:), tmp(:)
    type(NurbsBoolStats) :: bst
    integer(int64) :: i, k, M, bnA, bnB, bnt, cap
    real(real64) :: x0, y0, x1, y1, ymin, ymax, ylo, yhi, H, tL0, tL1, tR0, tR1, xd, t0
    type(CurvedTrap) :: ct
    type(BezSpan) :: sL, sR
    logical :: ok

    st = NurbsBoolStats()
    ntraps = 0
    t0 = omp_get_wtime()
    M = max(1_int64, int(nbands, int64))
    if (M == 1_int64 .or. (nA == 0 .and. nB == 0)) then
       call nurbs_curved_boolean(spA, nA, spB, nB, op, traps, ntraps, st, use_gpu)
       return
    end if

    allocate(y1A(max(nA, 1_int64)), y2A(max(nA, 1_int64)), y1B(max(nB, 1_int64)), y2B(max(nB, 1_int64)))
    ymin = huge(1.0_real64); ymax = -huge(1.0_real64)
    do i = 1, nA
       call bez_aabb(spA(i), x0, y0, x1, y1)
       y1A(i) = y0; y2A(i) = y1
       ymin = min(ymin, y0); ymax = max(ymax, y1)
    end do
    do i = 1, nB
       call bez_aabb(spB(i), x0, y0, x1, y1)
       y1B(i) = y0; y2B(i) = y1
       ymin = min(ymin, y0); ymax = max(ymax, y1)
    end do
    if (ymax <= ymin) then
       allocate(traps(0)); return
    end if

    H = 1.0e-6_real64 * (ymax - ymin)
    allocate(bA(max(nA, 1_int64)), bB(max(nB, 1_int64)))
    cap = 256_int64; allocate(out_buf(cap))

    do k = 0, M - 1
       ylo = ymin + (ymax - ymin) * real(k, real64) / real(M, real64)
       yhi = ymin + (ymax - ymin) * real(k + 1, real64) / real(M, real64)
       bnA = 0
       do i = 1, nA
          if (y2A(i) >= ylo - H .and. y1A(i) <= yhi + H) then
             bnA = bnA + 1; bA(bnA) = spA(i)
          end if
       end do
       bnB = 0
       do i = 1, nB
          if (y2B(i) >= ylo - H .and. y1B(i) <= yhi + H) then
             bnB = bnB + 1; bB(bnB) = spB(i)
          end if
       end do
       if (bnA == 0 .and. bnB == 0) cycle
       call nurbs_curved_boolean(bA, bnA, bB, bnB, op, btr, bnt, bst, use_gpu)
       st%used_gpu = st%used_gpu .or. bst%used_gpu
       st%n_mono = st%n_mono + bst%n_mono
       st%n_crossings = st%n_crossings + bst%n_crossings
       do i = 1, bnt
          ct = btr(i)
          if (ct%y2 <= ylo + 1.0e-11_real64 .or. ct%y1 >= yhi - 1.0e-11_real64) cycle
          if (ct%y1 < ylo .or. ct%y2 > yhi) then
             y0 = max(ct%y1, ylo); y1 = min(ct%y2, yhi)
             if (y1 - y0 <= 1.0e-11_real64) cycle
             call bez_x_at_y(ct%left,  y0, tL0, xd, ok)
             call bez_x_at_y(ct%left,  y1, tL1, xd, ok)
             call bez_subspan(ct%left, tL0, tL1, sL)
             call bez_x_at_y(ct%right, y0, tR0, xd, ok)
             call bez_x_at_y(ct%right, y1, tR1, xd, ok)
             call bez_subspan(ct%right, tR0, tR1, sR)
             ct = CurvedTrap(y0, y1, sL, sR, ct%winding)
          end if
          if (ntraps >= cap) then
             allocate(tmp(2_int64 * cap))
             tmp(1:ntraps) = out_buf(1:ntraps)
             call move_alloc(tmp, out_buf)
             cap = size(out_buf, kind=int64)
          end if
          ntraps = ntraps + 1
          out_buf(ntraps) = ct
       end do
       if (allocated(btr)) deallocate(btr)
    end do

    allocate(traps(ntraps))
    if (ntraps > 0) traps(1:ntraps) = out_buf(1:ntraps)
    st%n_traps = ntraps
    st%t_total = omp_get_wtime() - t0
  end subroutine nurbs_banded_boolean

#if defined(MAGPARSER_OFFLOAD)
  pure integer(c_int32_t) function nurbs_key_bits(vmax) result(b)
    integer(int64), intent(in) :: vmax
    integer(int64) :: v
    b = 1_c_int32_t
    v = max(vmax, 1_int64)
    do while (v > 1_int64 .and. b < 64_c_int32_t)
       v = v / 2_int64
       b = b + 1_c_int32_t
    end do
  end function nurbs_key_bits

  pure integer(int64) function lb_f64_dev(a, n, v) result(lo)
    !$omp declare target
    real(real64), intent(in) :: a(:), v
    integer(int64), intent(in) :: n
    integer(int64) :: hi, mid
    lo = 1_int64; hi = n + 1_int64
    do while (lo < hi)
       mid = (lo + hi) / 2_int64
       if (a(mid) < v) then
          lo = mid + 1_int64
       else
          hi = mid
       end if
    end do
  end function lb_f64_dev

  !> Pure-Fortran OpenMP GPU collar & G0 circular fillet builder (N4).
  subroutine nurbs_build_collar_omp_gpu(spA, nA, d, collar, nc, rc)
    integer(int64), intent(in) :: nA
    type(BezSpan), intent(in), target :: spA(nA)
    real(real64), intent(in) :: d
    type(BezSpan), allocatable, intent(inout) :: collar(:)
    integer(int64), intent(out) :: nc
    integer, intent(out) :: rc

    integer(int64), allocatable, target :: ccnt(:), coff(:)
    type(BezSpan), allocatable, target :: gcol(:)
    integer(int64) :: i, nsub, s, base, m, k, nq
    real(real64) :: ad, sd, pad_out, pad_in, t0, t1, x0, y0, gx, gy, hx, hy
    type(BezSpan) :: sub, off, outer_sp, q(6), circ(4)
    integer(int32) :: kind, link, link2
    integer(c_int32_t) :: crc
    integer(c_size_t) :: sz_bez

    rc = 0; nc = 0_int64
    if (nA <= 0_int64) return
    ad = abs(d)
    sd = merge(ad, -ad, d > 0.0_real64)
    pad_out = 0.05_real64 * ad
    pad_in = merge(0.0_real64, pad_out, d > 0.0_real64)
    link2 = merge(1_int32, 2_int32, d > 0.0_real64)
    sz_bez = c_sizeof(spA(1))

    allocate(ccnt(nA), coff(nA))
    call DevicePrepare(c_loc(spA(1)), int(nA, c_size_t) * sz_bez)
    call DevicePrepare(c_loc(ccnt(1)), int(nA, c_size_t) * 8_c_size_t)
    call DevicePrepare(c_loc(coff(1)), int(nA, c_size_t) * 8_c_size_t)
    !$omp target enter data map(to: spA(1:nA)) map(alloc: ccnt, coff)

    !$omp target teams distribute parallel do private(nsub, kind, gx, gy, hx, hy)
    do i = 1, nA
       nsub = merge(1_int64, 4_int64, spA(i)%degree == 1)
       kind = 1_int32
       if (nA > 1_int64) call collar_joint(spA(merge(i - 1_int64, nA, i > 1_int64)), spA(i), sd, pad_in, kind, gx, gy, hx, hy)
       ccnt(i) = 4_int64 * nsub + merge(4_int64, 0_int64, kind == 1_int32) &
            + merge(int(link2, int64), 0_int64, kind == 2_int32)
    end do
    !$omp end target teams distribute parallel do

    !$omp target data use_device_addr(ccnt, coff)
    crc = nurbs_cub_scan_i64(c_loc(ccnt(1)), c_loc(coff(1)), nA, nc)
    !$omp end target data
    !$omp target exit data map(delete: ccnt)
    deallocate(ccnt)
    if (crc /= 0_c_int32_t .or. nc <= 0_int64) then
       !$omp target exit data map(delete: coff, spA(1:nA))
       rc = 1; return
    end if

    allocate(gcol(nc))
    call DevicePrepare(c_loc(gcol(1)), int(nc, c_size_t) * sz_bez)
    !$omp target enter data map(alloc: gcol)

    !$omp target teams distribute parallel do &
    !$omp& private(nsub, s, base, m, t0, t1, sub, off, outer_sp, x0, y0, q, nq, k, kind, link, gx, gy, hx, hy, circ)
    do i = 1, nA
       base = coff(i)
       m = 0_int64
       nsub = merge(1_int64, 4_int64, spA(i)%degree == 1)
       kind = 1_int32
       if (nA > 1_int64) call collar_joint(spA(merge(i - 1_int64, nA, i > 1_int64)), spA(i), sd, pad_in, kind, gx, gy, hx, hy)
       link = merge(link2, 0_int32, kind == 2_int32)
       do s = 1, nsub
          t0 = real(s - 1, real64) / real(nsub, real64)
          t1 = real(s,     real64) / real(nsub, real64)
          call bez_subspan(spA(i), t0, t1, sub)
          call offset_span_single(sub, sd, off)
          if (d < 0.0_real64) then
             call offset_span_single(sub, pad_out, outer_sp)
          else
             outer_sp = sub
          end if
          call collar_loop(outer_sp, off, merge(link, 0_int32, s == 1_int64), gx, gy, hx, hy, q, nq)
          do k = 1, nq
             gcol(base + m + k) = q(k)
          end do
          m = m + nq
       end do
       if (kind == 1_int32) then
          call bez_eval(spA(i), 0.0_real64, x0, y0)
          call nurbs_circle_bez(x0, y0, ad, circ)
          gcol(base + m + 1) = circ(1)
          gcol(base + m + 2) = circ(2)
          gcol(base + m + 3) = circ(3)
          gcol(base + m + 4) = circ(4)
       end if
    end do
    !$omp end target teams distribute parallel do

    ! Pre-touch host pages (120 B/span -> stride 32 ~ 3.8 KB/page) before GB10 D2H; with one memory for
    ! host and device (APU) the page already holds the result
#if !defined(MAGPARSER_APU)
    !$omp parallel do
    do i = 1, nc, 32
       gcol(i)%degree = 0
    end do
    !$omp end parallel do
#endif
    !$omp target update from(gcol)
    !$omp target exit data map(delete: gcol, coff, spA(1:nA))
    deallocate(coff)
    call move_alloc(gcol, collar)
  end subroutine nurbs_build_collar_omp_gpu

  !> Pure-Fortran OpenMP GPU end-to-end N1 -> N2a -> N2b -> N2c -> N3 curvilinear Boolean.
  !> Uses only pure Fortran !$omp target + minimal CUB sort/scan/runs primitives from gpu_morton.cu.
  subroutine nurbs_curved_boolean_omp_gpu(spA, nA, spB, nB, op, traps, ntraps, st, rc)
    type(BezSpan), intent(in) :: spA(:), spB(:)
    integer(int64), intent(in) :: nA, nB
    integer(int32), intent(in) :: op
    type(CurvedTrap), allocatable, intent(out) :: traps(:)
    integer(int64), intent(out) :: ntraps
    type(NurbsBoolStats), intent(out) :: st
    integer, intent(out) :: rc

    integer(int64), parameter :: K_SLAB_CAP = 512_int64
    type(BezSpan), allocatable, target :: all_in(:), mono(:), frags(:)
    type(CurvedTrap), allocatable, target :: gtraps(:)
    integer(int32), allocatable, target :: wA(:), wB(:), fwA(:), fwB(:), cid(:), pa(:), pb(:), sfids(:), ovf(:)
    integer(int64), allocatable, target :: mcnt(:), moff(:), nreg(:), roff(:), ckey(:), ucell(:), cstart(:)
    integer(int64), allocatable, target :: pcnt(:), poff(:), sp_sid(:), sp_cnt(:), sp_off(:), fcnt(:), foff(:)
    integer(int64), allocatable, target :: scnt(:), soff(:), scur(:)
    real(real64),   allocatable, target :: ax0(:), ay0(:), ax1(:), ay1(:), sp_t(:), fy1(:), fy2(:), ys(:), yuniq(:)
    integer(int64) :: ntot, nmono, tot_reg, nu, maxc, npairs, sp_cap, nsp_tot, ncross, nfrags
    integer(int64) :: ny, nslabs, tot_act, tcap, gpu_nt, novf, nx, ny_g, dummy_tot
    integer(int64) :: i, j, k, p, q, u, a_s, z_s, ia, ib, base, m, pos, ci0, ci1, cj0, cj1, cx, cy
    integer(int64) :: ai0, ai1, aj0, aj1, bi0, bi1, bj0, bj1, lo_i, hi_i, ns, sa_s, sz_s, nraw, nact, left_id, ig
    integer(int64) :: lsid(32), act(K_SLAB_CAP)
    integer(int32) :: ksub, ni, kk, curA, curB, iwA, attempt
    real(real64) :: gx0, gy0, gx1, gy1, sw, sh, W, H, s_cell, ox, oy, inv_s, eps, t0, t1, t2
    real(real64) :: x0, y0, x1, y1, ya, yb, ym, tv, xv, xeps, tL0, tL1, tR0, tR1, xd, xtmp, key_t
    real(real64) :: ta(16), tb(16), ix(16), iy(16), lt(32), ax_loc(K_SLAB_CAP)
    type(BezSpan) :: tmp(8), sp_tmp, sub, subL, subR
    logical :: ok, prev_in, now_in, okL0, okL1, okR0, okR1, yuniq_mapped
    integer(c_int32_t) :: crc
    integer(c_size_t) :: sz_bez, sz_ct
    integer(int64) :: itmp, fid
    type(CurvedTrap), allocatable :: extra_tr(:), etmp(:)
    integer(int64) :: n_extra, cap_extra

    st = NurbsBoolStats()
    ntraps = 0_int64; rc = 0; yuniq_mapped = .false.
    t0 = omp_get_wtime()
    ntot = nA + nB
    if (ntot <= 0_int64) then
       allocate(traps(0)); return
    end if
    eps = 1.0e-9_real64

    ! ---- N1: Tag owners, split y-monotone, orient upward on GPU
    allocate(all_in(ntot))
    sz_bez = c_sizeof(all_in(1))
    !$omp parallel do if (nA > 2048)
    do i = 1, nA
       all_in(i) = spA(i); all_in(i)%owner = 1_int64
    end do
    !$omp end parallel do
    !$omp parallel do if (nB > 2048)
    do i = 1, nB
       all_in(nA + i) = spB(i); all_in(nA + i)%owner = 2_int64
    end do
    !$omp end parallel do

    allocate(mcnt(ntot), moff(ntot))
    call DevicePrepare(c_loc(all_in(1)), int(ntot, c_size_t) * sz_bez)
    call DevicePrepare(c_loc(mcnt(1)), int(ntot, c_size_t) * 8_c_size_t)
    call DevicePrepare(c_loc(moff(1)), int(ntot, c_size_t) * 8_c_size_t)
    !$omp target enter data map(to: all_in(1:ntot)) map(alloc: mcnt, moff)

    !$omp target teams distribute parallel do private(ksub, tmp, kk, m, y0, y1)
    do i = 1, ntot
       call bez_make_y_monotone(all_in(i), ksub, tmp)
       m = 0_int64
       do kk = 1, ksub
          y0 = tmp(kk)%cy(1); y1 = tmp(kk)%cy(tmp(kk)%degree + 1)
          if (abs(y1 - y0) > 1.0e-11_real64) m = m + 1_int64
       end do
       mcnt(i) = m
    end do
    !$omp end target teams distribute parallel do

    !$omp target data use_device_addr(mcnt, moff)
    crc = nurbs_cub_scan_i64(c_loc(mcnt(1)), c_loc(moff(1)), ntot, nmono)
    !$omp end target data
    !$omp target exit data map(delete: mcnt)
    deallocate(mcnt)
    if (crc /= 0_c_int32_t) then
       rc = 1; goto 900
    end if
    st%n_mono = nmono
    if (nmono == 0_int64) then
       !$omp target exit data map(delete: all_in, moff)
       deallocate(all_in, moff)
       allocate(traps(0)); st%used_gpu = .true.; st%t_total = omp_get_wtime() - t0; return
    end if

    allocate(mono(nmono), wA(nmono), wB(nmono))
    call DevicePrepare(c_loc(mono(1)), int(nmono, c_size_t) * sz_bez)
    call DevicePrepare(c_loc(wA(1)), int(nmono, c_size_t) * 4_c_size_t)
    call DevicePrepare(c_loc(wB(1)), int(nmono, c_size_t) * 4_c_size_t)
    !$omp target enter data map(alloc: mono, wA, wB)

    !$omp target teams distribute parallel do private(ksub, tmp, kk, base, m, sp_tmp, y0, y1)
    do i = 1, ntot
       call bez_make_y_monotone(all_in(i), ksub, tmp)
       base = moff(i); m = 0_int64
       do kk = 1, ksub
          sp_tmp = tmp(kk)
          y0 = sp_tmp%cy(1); y1 = sp_tmp%cy(sp_tmp%degree + 1)
          if (abs(y1 - y0) <= 1.0e-11_real64) cycle
          m = m + 1_int64
          if (y1 > y0) then
             sp_tmp%flags = ior(sp_tmp%flags, 6_int32)
             mono(base + m) = sp_tmp
             wA(base + m) = merge(-1_int32, 0_int32, sp_tmp%owner == 1_int64)
             wB(base + m) = merge(0_int32, -1_int32, sp_tmp%owner == 1_int64)
          else
             sp_tmp = bez_reverse(sp_tmp)
             sp_tmp%flags = ior(sp_tmp%flags, 6_int32)
             mono(base + m) = sp_tmp
             wA(base + m) = merge(1_int32, 0_int32, sp_tmp%owner == 1_int64)
             wB(base + m) = merge(0_int32, 1_int32, sp_tmp%owner == 1_int64)
          end if
       end do
    end do
    !$omp end target teams distribute parallel do
    !$omp target exit data map(delete: all_in, moff)
    deallocate(all_in, moff)
    t1 = omp_get_wtime(); st%t_n1 = t1 - t0

    ! ---- N2a: AABB + O(N + K) GPU Uniform-Grid Broadphase
    allocate(ax0(nmono), ay0(nmono), ax1(nmono), ay1(nmono))
    call DevicePrepare(c_loc(ax0(1)), int(nmono, c_size_t) * 8_c_size_t)
    call DevicePrepare(c_loc(ay0(1)), int(nmono, c_size_t) * 8_c_size_t)
    call DevicePrepare(c_loc(ax1(1)), int(nmono, c_size_t) * 8_c_size_t)
    call DevicePrepare(c_loc(ay1(1)), int(nmono, c_size_t) * 8_c_size_t)
    !$omp target enter data map(alloc: ax0, ay0, ax1, ay1)

    gx0 = 1.0e300_real64; gy0 = 1.0e300_real64; gx1 = -1.0e300_real64; gy1 = -1.0e300_real64
    sw = 0.0_real64; sh = 0.0_real64
    !$omp target teams distribute parallel do private(x0, y0, x1, y1) &
    !$omp& reduction(min:gx0, gy0) reduction(max:gx1, gy1) reduction(+:sw, sh) &
    !$omp& map(tofrom: gx0, gy0, gx1, gy1, sw, sh)
    do i = 1, nmono
       call bez_aabb(mono(i), x0, y0, x1, y1)
       ax0(i) = x0; ay0(i) = y0; ax1(i) = x1; ay1(i) = y1
       gx0 = min(gx0, x0); gy0 = min(gy0, y0); gx1 = max(gx1, x1); gy1 = max(gy1, y1)
       sw = sw + (x1 - x0); sh = sh + (y1 - y0)
    end do
    !$omp end target teams distribute parallel do

    npairs = 0_int64
    if (nmono > 1_int64) then
       if (nmono <= 1024_int64) then
          allocate(pcnt(nmono), poff(nmono))
          call DevicePrepare(c_loc(pcnt(1)), int(nmono, c_size_t) * 8_c_size_t)
          call DevicePrepare(c_loc(poff(1)), int(nmono, c_size_t) * 8_c_size_t)
          !$omp target enter data map(alloc: pcnt, poff)
          !$omp target teams distribute parallel do private(j, m, x0, y0, x1, y1)
          do i = 1, nmono
             x0 = ax0(i); y0 = ay0(i); x1 = ax1(i); y1 = ay1(i)
             m = 0_int64
             do j = i + 1_int64, nmono
                if (x1 + eps < ax0(j) .or. ax1(j) + eps < x0) cycle
                if (y1 + eps < ay0(j) .or. ay1(j) + eps < y0) cycle
                m = m + 1_int64
             end do
             pcnt(i) = m
          end do
          !$omp end target teams distribute parallel do
          !$omp target data use_device_addr(pcnt, poff)
          crc = nurbs_cub_scan_i64(c_loc(pcnt(1)), c_loc(poff(1)), nmono, npairs)
          !$omp end target data
          !$omp target exit data map(delete: pcnt)
          deallocate(pcnt)
          if (crc /= 0_c_int32_t) then
             rc = 2; goto 900
          end if
          if (npairs > 0_int64) then
             allocate(pa(npairs), pb(npairs))
             call DevicePrepare(c_loc(pa(1)), int(npairs, c_size_t) * 4_c_size_t)
             call DevicePrepare(c_loc(pb(1)), int(npairs, c_size_t) * 4_c_size_t)
             !$omp target enter data map(alloc: pa, pb)
             !$omp target teams distribute parallel do private(j, base, m, x0, y0, x1, y1)
             do i = 1, nmono
                x0 = ax0(i); y0 = ay0(i); x1 = ax1(i); y1 = ay1(i)
                base = poff(i); m = 0_int64
                do j = i + 1_int64, nmono
                   if (x1 + eps < ax0(j) .or. ax1(j) + eps < x0) cycle
                   if (y1 + eps < ay0(j) .or. ay1(j) + eps < y0) cycle
                   m = m + 1_int64
                   pa(base + m) = int(i, int32)
                   pb(base + m) = int(j, int32)
                end do
             end do
             !$omp end target teams distribute parallel do
          end if
          !$omp target exit data map(delete: poff)
          deallocate(poff)
       else
          sw = sw / real(nmono, real64); sh = sh / real(nmono, real64)
          W = max(1.0e-6_real64, (gx1 - gx0) + 2.0_real64 * eps)
          H = max(1.0e-6_real64, (gy1 - gy0) + 2.0_real64 * eps)
          s_cell = max(sqrt(W * H / real(nmono, real64)), 2.0_real64 * max(sw, sh) + 4.0_real64 * eps, 1.0e-6_real64)
          nx = max(1_int64, ceiling(W / s_cell, int64))
          ny_g = max(1_int64, ceiling(H / s_cell, int64))
          do while (nx * ny_g > 4_int64 * nmono + 1024_int64)
             s_cell = s_cell * 2.0_real64
             nx = max(1_int64, ceiling(W / s_cell, int64))
             ny_g = max(1_int64, ceiling(H / s_cell, int64))
          end do
          ox = gx0 - eps; oy = gy0 - eps; inv_s = 1.0_real64 / s_cell

          allocate(nreg(nmono), roff(nmono))
          call DevicePrepare(c_loc(nreg(1)), int(nmono, c_size_t) * 8_c_size_t)
          call DevicePrepare(c_loc(roff(1)), int(nmono, c_size_t) * 8_c_size_t)
          !$omp target enter data map(alloc: nreg, roff)
          !$omp target teams distribute parallel do private(ci0, ci1, cj0, cj1)
          do i = 1, nmono
             ci0 = min(max(floor((ax0(i) - eps - ox) * inv_s, int64), 0_int64), nx - 1_int64)
             ci1 = min(max(floor((ax1(i) + eps - ox) * inv_s, int64), 0_int64), nx - 1_int64)
             cj0 = min(max(floor((ay0(i) - eps - oy) * inv_s, int64), 0_int64), ny_g - 1_int64)
             cj1 = min(max(floor((ay1(i) + eps - oy) * inv_s, int64), 0_int64), ny_g - 1_int64)
             nreg(i) = (ci1 - ci0 + 1_int64) * (cj1 - cj0 + 1_int64)
          end do
          !$omp end target teams distribute parallel do
          !$omp target data use_device_addr(nreg, roff)
          crc = nurbs_cub_scan_i64(c_loc(nreg(1)), c_loc(roff(1)), nmono, tot_reg)
          !$omp end target data
          !$omp target exit data map(delete: nreg)
          deallocate(nreg)
          if (crc /= 0_c_int32_t .or. tot_reg <= 0_int64) then
             rc = 3; goto 900
          end if

          allocate(ckey(tot_reg), cid(tot_reg))
          call DevicePrepare(c_loc(ckey(1)), int(tot_reg, c_size_t) * 8_c_size_t)
          call DevicePrepare(c_loc(cid(1)), int(tot_reg, c_size_t) * 4_c_size_t)
          !$omp target enter data map(alloc: ckey, cid)
          !$omp target teams distribute parallel do private(ci0, ci1, cj0, cj1, cx, cy, m)
          do i = 1, nmono
             ci0 = min(max(floor((ax0(i) - eps - ox) * inv_s, int64), 0_int64), nx - 1_int64)
             ci1 = min(max(floor((ax1(i) + eps - ox) * inv_s, int64), 0_int64), nx - 1_int64)
             cj0 = min(max(floor((ay0(i) - eps - oy) * inv_s, int64), 0_int64), ny_g - 1_int64)
             cj1 = min(max(floor((ay1(i) + eps - oy) * inv_s, int64), 0_int64), ny_g - 1_int64)
             m = roff(i)
             do cy = cj0, cj1
                do cx = ci0, ci1
                   m = m + 1_int64
                   ckey(m) = cy * nx + cx
                   cid(m) = int(i, int32)
                end do
             end do
          end do
          !$omp end target teams distribute parallel do
          !$omp target exit data map(delete: roff)
          deallocate(roff)

          !$omp target data use_device_addr(ckey, cid)
          crc = nurbs_cub_sort_u64_i32(c_loc(ckey(1)), c_loc(cid(1)), tot_reg, nurbs_key_bits(nx * ny_g))
          !$omp end target data
          if (crc /= 0_c_int32_t) then
             rc = 4; goto 900
          end if
          allocate(ucell(tot_reg), cstart(tot_reg + 1))
          call DevicePrepare(c_loc(ucell(1)), int(tot_reg, c_size_t) * 8_c_size_t)
          call DevicePrepare(c_loc(cstart(1)), int(tot_reg + 1, c_size_t) * 8_c_size_t)
          !$omp target enter data map(alloc: ucell, cstart)
          !$omp target data use_device_addr(ckey, ucell, cstart)
          crc = nurbs_cub_runs(c_loc(ckey(1)), tot_reg, c_loc(ucell(1)), c_loc(cstart(1)), nu, maxc)
          !$omp end target data
          !$omp target exit data map(delete: ckey)
          deallocate(ckey)
          if (crc /= 0_c_int32_t .or. nu <= 0_int64) then
             rc = 5; goto 900
          end if

          allocate(pcnt(nu), poff(nu))
          call DevicePrepare(c_loc(pcnt(1)), int(nu, c_size_t) * 8_c_size_t)
          call DevicePrepare(c_loc(poff(1)), int(nu, c_size_t) * 8_c_size_t)
          !$omp target enter data map(alloc: pcnt, poff)
          !$omp target teams distribute parallel do &
          !$omp& private(a_s, z_s, cx, cy, p, q, ia, ib, ai0, ai1, aj0, aj1, bi0, bi1, bj0, bj1, m)
          do u = 1, nu
             a_s = cstart(u); z_s = cstart(u + 1) - 1_int64
             if (z_s <= a_s) then
                pcnt(u) = 0_int64; cycle
             end if
             cx = mod(ucell(u), nx); cy = ucell(u) / nx
             m = 0_int64
             do p = a_s, z_s - 1_int64
                ia = int(cid(p), int64)
                ai0 = min(max(floor((ax0(ia) - eps - ox) * inv_s, int64), 0_int64), nx - 1_int64)
                aj0 = min(max(floor((ay0(ia) - eps - oy) * inv_s, int64), 0_int64), ny_g - 1_int64)
                do q = p + 1_int64, z_s
                   ib = int(cid(q), int64)
                   if (ax1(ia) + eps < ax0(ib) .or. ax1(ib) + eps < ax0(ia)) cycle
                   if (ay1(ia) + eps < ay0(ib) .or. ay1(ib) + eps < ay0(ia)) cycle
                   bi0 = min(max(floor((ax0(ib) - eps - ox) * inv_s, int64), 0_int64), nx - 1_int64)
                   bj0 = min(max(floor((ay0(ib) - eps - oy) * inv_s, int64), 0_int64), ny_g - 1_int64)
                   if (max(ai0, bi0) /= cx .or. max(aj0, bj0) /= cy) cycle
                   m = m + 1_int64
                end do
             end do
             pcnt(u) = m
          end do
          !$omp end target teams distribute parallel do
          !$omp target data use_device_addr(pcnt, poff)
          crc = nurbs_cub_scan_i64(c_loc(pcnt(1)), c_loc(poff(1)), nu, npairs)
          !$omp end target data
          !$omp target exit data map(delete: pcnt)
          deallocate(pcnt)
          if (crc /= 0_c_int32_t) then
             rc = 6; goto 900
          end if
          if (npairs > 0_int64) then
             allocate(pa(npairs), pb(npairs))
             call DevicePrepare(c_loc(pa(1)), int(npairs, c_size_t) * 4_c_size_t)
             call DevicePrepare(c_loc(pb(1)), int(npairs, c_size_t) * 4_c_size_t)
             !$omp target enter data map(alloc: pa, pb)
             !$omp target teams distribute parallel do &
             !$omp& private(a_s, z_s, cx, cy, p, q, ia, ib, ai0, aj0, bi0, bj0, base, m, lo_i, hi_i)
             do u = 1, nu
                a_s = cstart(u); z_s = cstart(u + 1) - 1_int64
                if (z_s <= a_s) cycle
                cx = mod(ucell(u), nx); cy = ucell(u) / nx
                base = poff(u); m = 0_int64
                do p = a_s, z_s - 1_int64
                   ia = int(cid(p), int64)
                   ai0 = min(max(floor((ax0(ia) - eps - ox) * inv_s, int64), 0_int64), nx - 1_int64)
                   aj0 = min(max(floor((ay0(ia) - eps - oy) * inv_s, int64), 0_int64), ny_g - 1_int64)
                   do q = p + 1_int64, z_s
                      ib = int(cid(q), int64)
                      if (ax1(ia) + eps < ax0(ib) .or. ax1(ib) + eps < ax0(ia)) cycle
                      if (ay1(ia) + eps < ay0(ib) .or. ay1(ib) + eps < ay0(ia)) cycle
                      bi0 = min(max(floor((ax0(ib) - eps - ox) * inv_s, int64), 0_int64), nx - 1_int64)
                      bj0 = min(max(floor((ay0(ib) - eps - oy) * inv_s, int64), 0_int64), ny_g - 1_int64)
                      if (max(ai0, bi0) /= cx .or. max(aj0, bj0) /= cy) cycle
                      m = m + 1_int64
                      lo_i = min(ia, ib); hi_i = max(ia, ib)
                      pa(base + m) = int(lo_i, int32)
                      pb(base + m) = int(hi_i, int32)
                   end do
                end do
             end do
             !$omp end target teams distribute parallel do
          end if
          !$omp target exit data map(delete: poff, ucell, cstart, cid)
          deallocate(poff, ucell, cstart, cid)
       end if
    end if
    !$omp target exit data map(delete: ax0, ay0, ax1, ay1)
    deallocate(ax0, ay0, ax1, ay1)
    st%n_overlaps = npairs

    ! ---- N2b: Single-Pass Parallel Exact Bezier-Bezier Intersection on GPU
    allocate(sp_off(nmono + 1))
    call DevicePrepare(c_loc(sp_off(1)), int(nmono + 1, c_size_t) * 8_c_size_t)
    !$omp target enter data map(alloc: sp_off)
    !$omp target teams distribute parallel do
    do i = 1, nmono + 1
       sp_off(i) = 0_int64
    end do
    !$omp end target teams distribute parallel do

    nsp_tot = 0_int64; ncross = 0_int64
    if (npairs > 0_int64) then
       sp_cap = max(npairs * 4_int64, 4096_int64)
       do attempt = 1, 2
          allocate(sp_sid(sp_cap), sp_t(sp_cap))
          call DevicePrepare(c_loc(sp_sid(1)), int(sp_cap, c_size_t) * 8_c_size_t)
          call DevicePrepare(c_loc(sp_t(1)), int(sp_cap, c_size_t) * 8_c_size_t)
          !$omp target enter data map(alloc: sp_sid, sp_t)
          nsp_tot = 0_int64; ncross = 0_int64
          !$omp target teams distribute parallel do &
          !$omp& private(ia, ib, ni, ta, tb, ix, iy, kk, m, lsid, lt, pos) &
          !$omp& map(tofrom: nsp_tot, ncross)
          do p = 1, npairs
             ia = int(pa(p), int64); ib = int(pb(p), int64)
             call bez_intersect(mono(ia), mono(ib), ni, ta, tb, ix, iy)
             if (ni <= 0) cycle
             !$omp atomic update
             ncross = ncross + int(ni, int64)
             m = 0_int64
             do kk = 1, ni
                if (ta(kk) > 1.0e-8_real64 .and. ta(kk) < 1.0_real64 - 1.0e-8_real64) then
                   m = m + 1_int64; lsid(m) = ia; lt(m) = ta(kk)
                end if
                if (tb(kk) > 1.0e-8_real64 .and. tb(kk) < 1.0_real64 - 1.0e-8_real64) then
                   m = m + 1_int64; lsid(m) = ib; lt(m) = tb(kk)
                end if
             end do
             if (m == 0_int64) cycle
             !$omp atomic capture
             pos = nsp_tot
             nsp_tot = nsp_tot + m
             !$omp end atomic
             if (pos + m <= sp_cap) then
                do kk = 1, int(m, int32)
                   sp_sid(pos + int(kk, int64)) = lsid(kk)
                   sp_t(pos + int(kk, int64)) = lt(kk)
                end do
             end if
          end do
          !$omp end target teams distribute parallel do
          if (nsp_tot <= sp_cap) exit
          !$omp target exit data map(delete: sp_sid, sp_t)
          deallocate(sp_sid, sp_t)
          sp_cap = nsp_tot
       end do
       !$omp target exit data map(delete: pa, pb)
       deallocate(pa, pb)
       if (nsp_tot > sp_cap) then
          rc = 7; goto 900
       end if
       if (nsp_tot > 0_int64) then
          !$omp target data use_device_addr(sp_sid, sp_t)
          ! by t, then (stable) by span: t > 0, so its bits order as an integer
          crc = nurbs_cub_sort_u64_f64(c_loc(sp_t(1)), c_loc(sp_sid(1)), nsp_tot, 64_c_int32_t)
          if (crc == 0_c_int32_t) &
               crc = nurbs_cub_sort_u64_f64(c_loc(sp_sid(1)), c_loc(sp_t(1)), nsp_tot, nurbs_key_bits(nmono + 1_int64))
          !$omp end target data
          if (crc /= 0_c_int32_t) then
             rc = 8; goto 900
          end if
          allocate(sp_cnt(nmono))
          call DevicePrepare(c_loc(sp_cnt(1)), int(nmono, c_size_t) * 8_c_size_t)
          !$omp target enter data map(alloc: sp_cnt)
          !$omp target teams distribute parallel do
          do i = 1, nmono
             sp_cnt(i) = 0_int64
          end do
          !$omp end target teams distribute parallel do
          !$omp target teams distribute parallel do
          do i = 1, nsp_tot
             !$omp atomic update
             sp_cnt(sp_sid(i)) = sp_cnt(sp_sid(i)) + 1_int64
          end do
          !$omp end target teams distribute parallel do
          !$omp target data use_device_addr(sp_cnt, sp_off)
          crc = nurbs_cub_scan_i64(c_loc(sp_cnt(1)), c_loc(sp_off(1)), nmono, dummy_tot)
          !$omp end target data
          !$omp target exit data map(delete: sp_cnt)
          deallocate(sp_cnt)
          if (crc /= 0_c_int32_t) then
             rc = 9; goto 900
          end if
          !$omp target
          sp_off(nmono + 1) = nsp_tot
          !$omp end target
       else
          !$omp target exit data map(delete: sp_sid, sp_t)
          deallocate(sp_sid, sp_t)
       end if
    end if
    st%n_crossings = ncross
    if (.not. allocated(sp_t)) then
       allocate(sp_t(1))
       call DevicePrepare(c_loc(sp_t(1)), 8_c_size_t)
       !$omp target enter data map(alloc: sp_t)
    end if

    ! ---- N2c: Parallel GPU Fragment Splitting
    allocate(fcnt(nmono), foff(nmono))
    call DevicePrepare(c_loc(fcnt(1)), int(nmono, c_size_t) * 8_c_size_t)
    call DevicePrepare(c_loc(foff(1)), int(nmono, c_size_t) * 8_c_size_t)
    !$omp target enter data map(alloc: fcnt, foff)

    !$omp target teams distribute parallel do private(a_s, z_s, ns, k, key_t, tv, m, sub)
    do i = 1, nmono
       a_s = sp_off(i); z_s = sp_off(i + 1)
       ns = z_s - a_s
       if (ns == 0_int64) then
          fcnt(i) = 1_int64; cycle
       end if
       ! the splits of a span are in order of t; any number of them
       m = 0_int64; tv = 0.0_real64
       do k = a_s + 1, z_s + 1
          key_t = 1.0_real64
          if (k <= z_s) then
             key_t = sp_t(k)
             if (key_t - tv < 1.0e-7_real64) cycle
          end if
          if (key_t - tv <= 1.0e-9_real64) cycle
          call bez_subspan(mono(i), tv, key_t, sub)
          tv = key_t
          if (abs(sub%cy(sub%degree + 1) - sub%cy(1)) <= 1.0e-11_real64) cycle
          m = m + 1_int64
       end do
       fcnt(i) = m
    end do
    !$omp end target teams distribute parallel do

    !$omp target data use_device_addr(fcnt, foff)
    crc = nurbs_cub_scan_i64(c_loc(fcnt(1)), c_loc(foff(1)), nmono, nfrags)
    !$omp end target data
    !$omp target exit data map(delete: fcnt)
    deallocate(fcnt)
    if (crc /= 0_c_int32_t) then
       rc = 10; goto 900
    end if
    st%n_frags = nfrags
    t2 = omp_get_wtime(); st%t_n2 = t2 - t1
    if (nfrags == 0_int64) then
       allocate(traps(0)); st%used_gpu = .true.; st%t_total = t2 - t0; goto 900
    end if

    allocate(frags(nfrags), fwA(nfrags), fwB(nfrags))
    call DevicePrepare(c_loc(frags(1)), int(nfrags, c_size_t) * sz_bez)
    call DevicePrepare(c_loc(fwA(1)), int(nfrags, c_size_t) * 4_c_size_t)
    call DevicePrepare(c_loc(fwB(1)), int(nfrags, c_size_t) * 4_c_size_t)
    !$omp target enter data map(alloc: frags, fwA, fwB)

    !$omp target teams distribute parallel do private(a_s, z_s, ns, k, key_t, tv, base, m, sub)
    do i = 1, nmono
       a_s = sp_off(i); z_s = sp_off(i + 1)
       ns = z_s - a_s
       base = foff(i)
       if (ns == 0_int64) then
          frags(base + 1) = mono(i); fwA(base + 1) = wA(i); fwB(base + 1) = wB(i); cycle
       end if
       ! the splits of a span are in order of t; any number of them
       m = 0_int64; tv = 0.0_real64
       do k = a_s + 1, z_s + 1
          key_t = 1.0_real64
          if (k <= z_s) then
             key_t = sp_t(k)
             if (key_t - tv < 1.0e-7_real64) cycle
          end if
          if (key_t - tv <= 1.0e-9_real64) cycle
          call bez_subspan(mono(i), tv, key_t, sub)
          tv = key_t
          if (abs(sub%cy(sub%degree + 1) - sub%cy(1)) <= 1.0e-11_real64) cycle
          m = m + 1_int64
          frags(base + m) = sub; fwA(base + m) = wA(i); fwB(base + m) = wB(i)
       end do
    end do
    !$omp end target teams distribute parallel do
    !$omp target exit data map(delete: mono, wA, wB, sp_off, foff, sp_t)
    deallocate(mono, wA, wB, sp_off, foff, sp_t)
    if (allocated(sp_sid)) then
       !$omp target exit data map(delete: sp_sid)
       deallocate(sp_sid)
    end if

    ! ---- N3: Sort unique event Y rows + O(N log N + active) GPU Slab Sweep
    allocate(fy1(nfrags), fy2(nfrags), ys(2_int64 * nfrags))
    call DevicePrepare(c_loc(fy1(1)), int(nfrags, c_size_t) * 8_c_size_t)
    call DevicePrepare(c_loc(fy2(1)), int(nfrags, c_size_t) * 8_c_size_t)
    call DevicePrepare(c_loc(ys(1)), int(2_int64 * nfrags, c_size_t) * 8_c_size_t)
    !$omp target enter data map(alloc: fy1, fy2, ys)

    !$omp target teams distribute parallel do private(y0, y1)
    do i = 1, nfrags
       y0 = frags(i)%cy(1); y1 = frags(i)%cy(frags(i)%degree + 1)
       fy1(i) = y0; fy2(i) = y1
       ys(2*i - 1) = y0; ys(2*i) = y1
    end do
    !$omp end target teams distribute parallel do

    !$omp target data use_device_addr(ys)
    crc = nurbs_cub_sort_f64(c_loc(ys(1)), 2_int64 * nfrags)
    !$omp end target data
    if (crc /= 0_c_int32_t) then
       rc = 11; goto 900
    end if
#if !defined(MAGPARSER_APU)
    !$omp parallel do if (2_int64 * nfrags > 4096)
    do i = 1, 2_int64 * nfrags, 512
       ys(i) = 0.0_real64
    end do
    !$omp end parallel do
#endif
    !$omp target update from(ys)
    !$omp target exit data map(delete: ys)

    allocate(yuniq(2_int64 * nfrags))
    ny = 1_int64; yuniq(1) = ys(1)
    do i = 2_int64, 2_int64 * nfrags
       if (ys(i) - yuniq(ny) > 1.0e-9_real64) then
          ny = ny + 1_int64; yuniq(ny) = ys(i)
       end if
    end do
    deallocate(ys)
    nslabs = max(0_int64, ny - 1_int64)
    st%n_slabs = nslabs
    if (nslabs == 0_int64) then
       allocate(traps(0)); st%used_gpu = .true.; st%t_n3 = omp_get_wtime() - t2; st%t_total = omp_get_wtime() - t0; goto 900
    end if

    allocate(scnt(nslabs), soff(nslabs + 1), scur(nslabs))
    call DevicePrepare(c_loc(yuniq(1)), int(ny, c_size_t) * 8_c_size_t)
    call DevicePrepare(c_loc(scnt(1)), int(nslabs, c_size_t) * 8_c_size_t)
    call DevicePrepare(c_loc(soff(1)), int(nslabs + 1, c_size_t) * 8_c_size_t)
    call DevicePrepare(c_loc(scur(1)), int(nslabs, c_size_t) * 8_c_size_t)
    !$omp target enter data map(to: yuniq(1:ny)) map(alloc: scnt, soff, scur)
    yuniq_mapped = .true.

    !$omp target teams distribute parallel do
    do k = 1, nslabs
       scnt(k) = 0_int64
    end do
    !$omp end target teams distribute parallel do

    !$omp target teams distribute parallel do private(y0, y1, k, ya, yb, ym)
    do i = 1, nfrags
       y0 = fy1(i); y1 = fy2(i)
       k = max(1_int64, lb_f64_dev(yuniq, ny, y0 - 1.0e-9_real64) - 1_int64)
       do while (k <= nslabs)
          ya = yuniq(k); yb = yuniq(k + 1)
          if (ya > y1 + 1.0e-9_real64) exit
          if (yb - ya > 1.0e-10_real64) then
             ym = 0.5_real64 * (ya + yb)
             if (y0 <= ym .and. y1 >= ym) then
                !$omp atomic update
                scnt(k) = scnt(k) + 1_int64
             end if
          end if
          k = k + 1_int64
       end do
    end do
    !$omp end target teams distribute parallel do

    !$omp target data use_device_addr(scnt, soff)
    crc = nurbs_cub_scan_i64(c_loc(scnt(1)), c_loc(soff(1)), nslabs, tot_act)
    !$omp end target data
    !$omp target exit data map(delete: scnt)
    deallocate(scnt)
    if (crc /= 0_c_int32_t) then
       rc = 12; goto 900
    end if
    if (tot_act == 0_int64) then
       allocate(traps(0)); st%used_gpu = .true.; st%t_n3 = omp_get_wtime() - t2; st%t_total = omp_get_wtime() - t0; goto 900
    end if
    !$omp target
    soff(nslabs + 1) = tot_act
    !$omp end target
    !$omp target teams distribute parallel do
    do k = 1, nslabs
       scur(k) = soff(k)
    end do
    !$omp end target teams distribute parallel do

    allocate(sfids(tot_act))
    call DevicePrepare(c_loc(sfids(1)), int(tot_act, c_size_t) * 4_c_size_t)
    !$omp target enter data map(alloc: sfids)
    !$omp target teams distribute parallel do private(y0, y1, k, ya, yb, ym, pos)
    do i = 1, nfrags
       y0 = fy1(i); y1 = fy2(i)
       k = max(1_int64, lb_f64_dev(yuniq, ny, y0 - 1.0e-9_real64) - 1_int64)
       do while (k <= nslabs)
          ya = yuniq(k); yb = yuniq(k + 1)
          if (ya > y1 + 1.0e-9_real64) exit
          if (yb - ya > 1.0e-10_real64) then
             ym = 0.5_real64 * (ya + yb)
             if (y0 <= ym .and. y1 >= ym) then
                !$omp atomic capture
                pos = scur(k)
                scur(k) = scur(k) + 1_int64
                !$omp end atomic
                sfids(pos + 1_int64) = int(i, int32)
             end if
          end if
          k = k + 1_int64
       end do
    end do
    !$omp end target teams distribute parallel do
    !$omp target exit data map(delete: scur)
    deallocate(scur)

    ! Single-pass parallel GPU slab sweep (up to K_SLAB_CAP=512 active spans/slab on GPU)
    tcap = max(tot_act / 2_int64 + nslabs + 64_int64, 4096_int64)
    allocate(ovf(nslabs))
    call DevicePrepare(c_loc(ovf(1)), int(nslabs, c_size_t) * 4_c_size_t)
    !$omp target enter data map(alloc: ovf)
    sz_ct = 0_c_size_t
    gpu_nt = 0_int64; novf = 0_int64

    do attempt = 1, 2
       allocate(gtraps(tcap))
       sz_ct = c_sizeof(gtraps(1))
       call DevicePrepare(c_loc(gtraps(1)), int(tcap, c_size_t) * sz_ct)
       !$omp target enter data map(alloc: gtraps)
       gpu_nt = 0_int64; novf = 0_int64
       !$omp target teams distribute parallel do &
       !$omp& private(ya, yb, ym, sa_s, sz_s, nraw, nact, q, fid, tv, xv, ok, i, j, xtmp, itmp, &
       !$omp&         xeps, curA, curB, iwA, prev_in, now_in, left_id, ig, tL0, tL1, tR0, tR1, xd, &
       !$omp&         okL0, okL1, okR0, okR1, subL, subR, pos, act, ax_loc) &
       !$omp& map(tofrom: gpu_nt, novf)
       do k = 1, nslabs
          ovf(k) = 0_int32
          ya = yuniq(k); yb = yuniq(k + 1)
          if (yb - ya <= 1.0e-10_real64) cycle
          sa_s = soff(k) + 1_int64; sz_s = soff(k + 1)
          nraw = sz_s - sa_s + 1_int64
          if (nraw < 2_int64) cycle
          if (nraw > K_SLAB_CAP) then
             ovf(k) = 1_int32
             !$omp atomic update
             novf = novf + 1_int64
             cycle
          end if
          ym = 0.5_real64 * (ya + yb)
          nact = 0_int64
          do q = sa_s, sz_s
             fid = int(sfids(q), int64)
             call bez_x_at_y(frags(fid), ym, tv, xv, ok)
             if (.not. ok) cycle
             nact = nact + 1_int64
             act(nact) = fid; ax_loc(nact) = xv
          end do
          if (nact < 2_int64) cycle
          do i = 2_int64, nact
             xtmp = ax_loc(i); itmp = act(i); j = i - 1_int64
             do while (j >= 1_int64)
                if (ax_loc(j) <= xtmp) exit
                ax_loc(j + 1) = ax_loc(j); act(j + 1) = act(j); j = j - 1_int64
             end do
             ax_loc(j + 1) = xtmp; act(j + 1) = itmp
          end do
          xeps = 1.0e-8_real64 * max(1.0_real64, abs(ax_loc(1)), abs(ax_loc(nact)))
          curA = 0_int32; curB = 0_int32; iwA = 0_int32; prev_in = .false.; left_id = 0_int64
          i = 1_int64
          do while (i <= nact)
             ig = i
             do while (ig < nact)
                if (ax_loc(ig + 1) - ax_loc(i) > xeps) exit
                ig = ig + 1_int64
             end do
             do q = i, ig
                curA = curA + fwA(act(q))
                curB = curB + fwB(act(q))
             end do
             now_in = nurbs_inside(op, curA, curB)
             if (.not. prev_in .and. now_in) then
                left_id = act(ig); iwA = curA
             else if (prev_in .and. .not. now_in) then
                call bez_x_at_y(frags(left_id), min(fy2(left_id), max(fy1(left_id), ya)), tL0, xd, okL0)
                call bez_x_at_y(frags(left_id), min(fy2(left_id), max(fy1(left_id), yb)), tL1, xd, okL1)
                call bez_x_at_y(frags(act(i)),  min(fy2(act(i)),  max(fy1(act(i)),  ya)), tR0, xd, okR0)
                call bez_x_at_y(frags(act(i)),  min(fy2(act(i)),  max(fy1(act(i)),  yb)), tR1, xd, okR1)
                if (okL0 .and. okL1 .and. okR0 .and. okR1) then
                   !$omp atomic capture
                   pos = gpu_nt
                   gpu_nt = gpu_nt + 1_int64
                   !$omp end atomic
                   if (pos + 1_int64 <= tcap) then
                      call bez_subspan(frags(left_id), tL0, tL1, subL)
                      call bez_subspan(frags(act(i)),  tR0, tR1, subR)
                      gtraps(pos + 1_int64) = CurvedTrap(ya, yb, subL, subR, int(iwA, int64))
                   end if
                end if
             end if
             prev_in = now_in
             i = ig + 1_int64
          end do
       end do
       !$omp end target teams distribute parallel do
       if (gpu_nt <= tcap) exit
       !$omp target exit data map(delete: gtraps)
       deallocate(gtraps)
       tcap = gpu_nt
    end do
    if (gpu_nt > tcap) then
       rc = 13; goto 900
    end if

    ! Pre-touch host pages of gtraps(1:gpu_nt) (264 B each -> stride 16 ~ 4 KB/page) before D2H
    if (gpu_nt > 0_int64) then
#if !defined(MAGPARSER_APU)
       !$omp parallel do if (gpu_nt > 512)
       do i = 1, gpu_nt, 16
          gtraps(i)%y1 = 0.0_real64
       end do
       !$omp end parallel do
#endif
       !$omp target update from(gtraps(1:gpu_nt))
    end if

    n_extra = 0_int64; cap_extra = 0_int64
    if (novf > 0_int64) then
#if !defined(MAGPARSER_APU)
       !$omp parallel do if (nslabs > 2048)
       do k = 1, nslabs, 1024
          ovf(k) = 0_int32
       end do
       !$omp end parallel do
       !$omp parallel do if (nfrags > 512)
       do i = 1, nfrags, 32
          frags(i)%degree = 0
       end do
       !$omp end parallel do
#endif
       !$omp target update from(ovf, frags, fwA, fwB, fy1, fy2, soff, sfids)
       block
         type :: HostSlabOut
            type(CurvedTrap), allocatable :: t(:)
            integer(int64) :: n = 0_int64
         end type HostSlabOut
         type(HostSlabOut), allocatable :: houts(:)
         integer(int64), allocatable :: ha(:)
         real(real64),   allocatable :: hx(:)
         type(CurvedTrap), allocatable :: lbuf(:), ltmp(:)
         integer(int64) :: lcap, ln, off_e, tid_h, nt_h, kh, ih, jh, qh, igh, nacth, fidh, lidh, itmph
         integer(int32) :: cAh, cBh, iwAh
         real(real64) :: yah, ybh, ymh, tvh, xvh, xtmph, xepsh, tL0h, tL1h, tR0h, tR1h, xdh
         logical :: okh, pinh, ninh, oL0h, oL1h, oR0h, oR1h
         type(BezSpan) :: sLh, sRh

         nt_h = max(1_int64, int(omp_get_max_threads(), int64))
         allocate(houts(nt_h))
         !$omp parallel num_threads(int(nt_h)) default(none) &
         !$omp shared(nslabs, ovf, yuniq, soff, sfids, frags, fwA, fwB, fy1, fy2, nfrags, op, houts) &
         !$omp private(tid_h, kh, yah, ybh, ymh, nacth, qh, fidh, tvh, xvh, okh, ih, jh, xtmph, itmph, &
         !$omp         xepsh, cAh, cBh, iwAh, pinh, ninh, lidh, igh, tL0h, tL1h, tR0h, tR1h, xdh, &
         !$omp         oL0h, oL1h, oR0h, oR1h, sLh, sRh, ha, hx, lbuf, ltmp, lcap, ln)
         tid_h = int(omp_get_thread_num(), int64) + 1_int64
         lcap = 256_int64; ln = 0_int64
         allocate(lbuf(lcap), ha(nfrags), hx(nfrags))
         !$omp do schedule(dynamic, 16)
         do kh = 1, nslabs
            if (ovf(kh) == 0_int32) cycle
            yah = yuniq(kh); ybh = yuniq(kh + 1); ymh = 0.5_real64 * (yah + ybh)
            nacth = 0_int64
            do qh = soff(kh) + 1_int64, soff(kh + 1)
               fidh = int(sfids(qh), int64)
               call bez_x_at_y(frags(fidh), ymh, tvh, xvh, okh)
               if (okh) then
                  nacth = nacth + 1_int64; ha(nacth) = fidh; hx(nacth) = xvh
               end if
            end do
            if (nacth < 2_int64) cycle
            do ih = 2_int64, nacth
               xtmph = hx(ih); itmph = ha(ih); jh = ih - 1_int64
               do while (jh >= 1_int64)
                  if (hx(jh) <= xtmph) exit
                  hx(jh + 1) = hx(jh); ha(jh + 1) = ha(jh); jh = jh - 1_int64
               end do
               hx(jh + 1) = xtmph; ha(jh + 1) = itmph
            end do
            xepsh = 1.0e-8_real64 * max(1.0_real64, abs(hx(1)), abs(hx(nacth)))
            cAh = 0_int32; cBh = 0_int32; iwAh = 0_int32; pinh = .false.; lidh = 0_int64
            ih = 1_int64
            do while (ih <= nacth)
               igh = ih
               do while (igh < nacth)
                  if (hx(igh + 1) - hx(ih) > xepsh) exit
                  igh = igh + 1_int64
               end do
               do qh = ih, igh
                  cAh = cAh + fwA(ha(qh)); cBh = cBh + fwB(ha(qh))
               end do
               ninh = nurbs_inside(op, cAh, cBh)
               if (.not. pinh .and. ninh) then
                  lidh = ha(igh); iwAh = cAh
               else if (pinh .and. .not. ninh) then
                  call bez_x_at_y(frags(lidh),  min(fy2(lidh),  max(fy1(lidh),  yah)), tL0h, xdh, oL0h)
                  call bez_x_at_y(frags(lidh),  min(fy2(lidh),  max(fy1(lidh),  ybh)), tL1h, xdh, oL1h)
                  call bez_x_at_y(frags(ha(ih)), min(fy2(ha(ih)), max(fy1(ha(ih)), yah)), tR0h, xdh, oR0h)
                  call bez_x_at_y(frags(ha(ih)), min(fy2(ha(ih)), max(fy1(ha(ih)), ybh)), tR1h, xdh, oR1h)
                  if (oL0h .and. oL1h .and. oR0h .and. oR1h) then
                     call bez_subspan(frags(lidh),  tL0h, tL1h, sLh)
                     call bez_subspan(frags(ha(ih)), tR0h, tR1h, sRh)
                     if (ln >= lcap) then
                        allocate(ltmp(2_int64 * lcap))
                        ltmp(1:ln) = lbuf(1:ln)
                        call move_alloc(ltmp, lbuf)
                        lcap = size(lbuf, kind=int64)
                     end if
                     ln = ln + 1_int64
                     lbuf(ln) = CurvedTrap(yah, ybh, sLh, sRh, int(iwAh, int64))
                  end if
               end if
               pinh = ninh; ih = igh + 1_int64
            end do
         end do
         !$omp end do
         houts(tid_h)%n = ln
         if (ln > 0_int64) then
            allocate(houts(tid_h)%t(ln))
            houts(tid_h)%t(1:ln) = lbuf(1:ln)
         end if
         deallocate(lbuf, ha, hx)
         !$omp end parallel

         n_extra = 0_int64
         do tid_h = 1_int64, nt_h
            n_extra = n_extra + houts(tid_h)%n
         end do
         if (n_extra > 0_int64) then
            allocate(extra_tr(n_extra))
            off_e = 0_int64
            do tid_h = 1_int64, nt_h
               if (houts(tid_h)%n > 0_int64) then
                  extra_tr(off_e + 1:off_e + houts(tid_h)%n) = houts(tid_h)%t(1:houts(tid_h)%n)
                  off_e = off_e + houts(tid_h)%n
                  deallocate(houts(tid_h)%t)
               end if
            end do
         end if
       end block
    end if

    ntraps = gpu_nt + n_extra
    allocate(traps(ntraps))
    if (gpu_nt > 0_int64) traps(1:gpu_nt) = gtraps(1:gpu_nt)
    if (n_extra > 0_int64) traps(gpu_nt + 1:ntraps) = extra_tr(1:n_extra)
    st%used_gpu = .true.
    st%n_traps = ntraps
    st%t_n3 = omp_get_wtime() - t2
    st%t_total = omp_get_wtime() - t0

900 continue
    if (allocated(all_in)) then
       !$omp target exit data map(delete: all_in)
       deallocate(all_in)
    end if
    if (allocated(mcnt)) then
       !$omp target exit data map(delete: mcnt)
       deallocate(mcnt)
    end if
    if (allocated(moff)) then
       !$omp target exit data map(delete: moff)
       deallocate(moff)
    end if
    if (allocated(mono)) then
       !$omp target exit data map(delete: mono)
       deallocate(mono)
    end if
    if (allocated(wA)) then
       !$omp target exit data map(delete: wA)
       deallocate(wA)
    end if
    if (allocated(wB)) then
       !$omp target exit data map(delete: wB)
       deallocate(wB)
    end if
    if (allocated(ax0)) then
       !$omp target exit data map(delete: ax0)
       deallocate(ax0)
    end if
    if (allocated(ay0)) then
       !$omp target exit data map(delete: ay0)
       deallocate(ay0)
    end if
    if (allocated(ax1)) then
       !$omp target exit data map(delete: ax1)
       deallocate(ax1)
    end if
    if (allocated(ay1)) then
       !$omp target exit data map(delete: ay1)
       deallocate(ay1)
    end if
    if (allocated(nreg)) then
       !$omp target exit data map(delete: nreg)
       deallocate(nreg)
    end if
    if (allocated(roff)) then
       !$omp target exit data map(delete: roff)
       deallocate(roff)
    end if
    if (allocated(ckey)) then
       !$omp target exit data map(delete: ckey)
       deallocate(ckey)
    end if
    if (allocated(cid)) then
       !$omp target exit data map(delete: cid)
       deallocate(cid)
    end if
    if (allocated(ucell)) then
       !$omp target exit data map(delete: ucell)
       deallocate(ucell)
    end if
    if (allocated(cstart)) then
       !$omp target exit data map(delete: cstart)
       deallocate(cstart)
    end if
    if (allocated(pcnt)) then
       !$omp target exit data map(delete: pcnt)
       deallocate(pcnt)
    end if
    if (allocated(poff)) then
       !$omp target exit data map(delete: poff)
       deallocate(poff)
    end if
    if (allocated(pa)) then
       !$omp target exit data map(delete: pa)
       deallocate(pa)
    end if
    if (allocated(pb)) then
       !$omp target exit data map(delete: pb)
       deallocate(pb)
    end if
    if (allocated(sp_sid)) then
       !$omp target exit data map(delete: sp_sid)
       deallocate(sp_sid)
    end if
    if (allocated(sp_t)) then
       !$omp target exit data map(delete: sp_t)
       deallocate(sp_t)
    end if
    if (allocated(sp_cnt)) then
       !$omp target exit data map(delete: sp_cnt)
       deallocate(sp_cnt)
    end if
    if (allocated(sp_off)) then
       !$omp target exit data map(delete: sp_off)
       deallocate(sp_off)
    end if
    if (allocated(fcnt)) then
       !$omp target exit data map(delete: fcnt)
       deallocate(fcnt)
    end if
    if (allocated(foff)) then
       !$omp target exit data map(delete: foff)
       deallocate(foff)
    end if
    if (allocated(frags)) then
       !$omp target exit data map(delete: frags)
       deallocate(frags)
    end if
    if (allocated(fwA)) then
       !$omp target exit data map(delete: fwA)
       deallocate(fwA)
    end if
    if (allocated(fwB)) then
       !$omp target exit data map(delete: fwB)
       deallocate(fwB)
    end if
    if (allocated(fy1)) then
       !$omp target exit data map(delete: fy1)
       deallocate(fy1)
    end if
    if (allocated(fy2)) then
       !$omp target exit data map(delete: fy2)
       deallocate(fy2)
    end if
    if (allocated(ys)) then
       !$omp target exit data map(delete: ys)
       deallocate(ys)
    end if
    if (allocated(yuniq)) then
       if (yuniq_mapped) then
          !$omp target exit data map(delete: yuniq(1:ny))
       end if
       deallocate(yuniq)
    end if
    if (allocated(scnt)) then
       !$omp target exit data map(delete: scnt)
       deallocate(scnt)
    end if
    if (allocated(soff)) then
       !$omp target exit data map(delete: soff)
       deallocate(soff)
    end if
    if (allocated(scur)) then
       !$omp target exit data map(delete: scur)
       deallocate(scur)
    end if
    if (allocated(sfids)) then
       !$omp target exit data map(delete: sfids)
       deallocate(sfids)
    end if
    if (allocated(ovf)) then
       !$omp target exit data map(delete: ovf)
       deallocate(ovf)
    end if
    if (allocated(gtraps)) then
       !$omp target exit data map(delete: gtraps)
       deallocate(gtraps)
    end if
  end subroutine nurbs_curved_boolean_omp_gpu
#endif

end module NurbsBoolModule
