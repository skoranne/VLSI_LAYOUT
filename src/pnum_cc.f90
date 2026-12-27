! File    : pnum_cc.f90
! Purpose : Parallel connected-component labelling for PNum (replaces the serial union-find loop
!           over the GPU-computed overlap edges in PerformMerge).
!
! Algorithm (identical in pnum_cc_gpu.cu so Fortran and CUDA/HIP can be compared as languages):
!   init    parent(i) = i ; touched(u) = touched(v) = 1 for every edge
!   repeat
!     hook  for every edge with roots ru /= rv: parent(max) = min(parent(max), min)  (atomic min)
!     jump  parent(i) = root(i)                                                    (full jumping)
!   until no edge spans two roots
!   relabel roots (parent(i) == i and touched) ranked 1..R in index order
! Invariant parent(i) <= i, so there are no cycles and the final root of a component is its
! minimum index: the result equals UnionFind%fullreduce of the serial code bit for bit
! (arr(i) = 0 for an index in no edge, else the rank of its component's minimum index).
!
! Implementations, selected by MAGPARSER_KERNEL_IMPL = omp (default) | native | serial:
!   omp    : Fortran OpenMP, target offload when gpu_offload_enabled, else host parallel do
!   native : pnum_cc_native (CUDA via nvcc, HIP via hipcc; gpu_portable.h)
!   serial : the original type-bound UnionFind loop (reference)
module PNumCCModule
  use, intrinsic :: iso_fortran_env, only: int8, int32, int64, real64
  use, intrinsic :: iso_c_binding, only: c_int, c_int64_t, c_loc, c_size_t
  use omp_lib
  use DeviceRegistryModule, only: DevicePrepare
  implicit none
#include "omp_requires.inc"
  private
  public :: pnum_cc_label, pnum_cc_impl, K_CC_OMP, K_CC_NATIVE, K_CC_SERIAL

  integer, parameter :: K_CC_OMP = 0, K_CC_NATIVE = 1, K_CC_SERIAL = 2
  integer, save :: cached_impl = -1

  interface
     integer(c_int) function pnum_cc_native(n, ne, edges, arr, iters) bind(C, name='pnum_cc_native')
       import :: c_int, c_int64_t
       integer(c_int64_t), value :: n, ne
       integer(c_int64_t), intent(in) :: edges(*)
       integer(c_int64_t), intent(out) :: arr(*)
       integer(c_int64_t), intent(out) :: iters
     end function pnum_cc_native
  end interface

contains

  !> Implementation selected by MAGPARSER_KERNEL_IMPL (read once, thread-safe).
  integer function pnum_cc_impl() result(impl)
    character(len=16) :: v
    integer :: l, st, val
    !$omp atomic read
    impl = cached_impl
    if (impl >= 0) return
    !$omp critical (pnum_cc_impl_init)
    !$omp atomic read
    val = cached_impl
    if (val < 0) then
       val = K_CC_OMP
       call get_environment_variable('MAGPARSER_KERNEL_IMPL', v, length=l, status=st)
       if (st == 0 .and. l > 0) then
          select case (trim(v))
          case ('native', 'cuda', 'hip'); val = K_CC_NATIVE
          case ('serial');                val = K_CC_SERIAL
          end select
       end if
       !$omp atomic write
       cached_impl = val
    end if
    !$omp end critical (pnum_cc_impl_init)
    impl = val
  end function pnum_cc_impl

  !> Label the components of the graph (1..n, edges(2,ne), 1-based) into arr(1:n).
  !> Returns .false. only when the requested native path is unavailable (caller falls back).
  logical function pnum_cc_label(n, ne, edges, arr, use_gpu, impl, iters) result(ok)
    integer(int64), intent(in) :: n, ne
    integer(int64), intent(in), contiguous :: edges(:,:)
    integer(int64), intent(out), contiguous :: arr(:)
    logical, intent(in) :: use_gpu
    integer, intent(in) :: impl
    integer(int64), intent(out) :: iters
    integer(c_int) :: rc
    ok = .true.
    iters = 0
    if (n <= 0) return
    if (ne <= 0) then
       arr(1:n) = 0_int64
       return
    end if
    if (impl == K_CC_NATIVE) then
       rc = pnum_cc_native(int(n, c_int64_t), int(ne, c_int64_t), edges, arr, iters)
       ok = (rc == 0)
       return
    end if
    if (use_gpu) then
       call cc_omp_target(n, ne, edges, arr, iters)
    else
       call cc_omp_host(n, ne, edges, arr, iters)
    end if
  end function pnum_cc_label

  !------------------------------------------------------------------ OpenMP target (GPU)
  subroutine cc_omp_target(n, ne, edges, arr, iters)
    integer(int64), intent(in) :: n, ne
    integer(int64), intent(in), contiguous, target :: edges(:,:)
    integer(int64), intent(out), contiguous, target :: arr(:)
    integer(int64), intent(out) :: iters
    integer(int64), allocatable, target :: parent(:)
    ! Use int32 (4-byte aligned) for touched on GPU: nvfortran emits 32-bit PTX atomics for
    ! `!$omp atomic write`, which faults with CUDA_ERROR_MISALIGNED_ADDRESS on 1-byte int8.
    integer(int32), allocatable, target :: touched(:)
    integer(int64) :: i, e, ru, rv, hi, lo, p, gp, nchg, c, nch, chunk, s, t
    ! 1024-element chunks: ~n/1024 GPU threads for the two-level scan. With 65536 the scan
    ! ran on ~200 threads and cost 2/3 of the kernel time (nsys, MW4x4 cc_1).
    chunk = 1024_int64
    nch = (n + chunk - 1) / chunk
    ! The chunk sums live in the tail of parent (csum(c) == parent(n + c)): a separate small
    ! scratch array could be placed by malloc inside host memory that an enclosing target
    ! data region still maps after it was freed ("partially present", check_band_interact).
    allocate(parent(n + nch + 1), touched(n))
    iters = 0
    ! Drop any registry range that overlaps freshly malloc'd (reused) host memory before
    ! mapping it, otherwise the map finds a stale, differently sized device buffer
    ! ("partially present: touched(:)", sdt_oasis GPU).
    call DevicePrepare(c_loc(parent(1)), int(size(parent, kind=int64)*8_int64, c_size_t))
    call DevicePrepare(c_loc(touched(1)), int(size(touched, kind=int64)*4_int64, c_size_t))
    call DevicePrepare(c_loc(edges(1,1)), int(2_int64*ne*8_int64, c_size_t))
    call DevicePrepare(c_loc(arr(1)), int(n*8_int64, c_size_t))
    !$omp target data map(to: edges(:, 1:ne)) map(alloc: parent, touched) map(from: arr(1:n))
    !$omp target teams distribute parallel do
    do i = 1, n
       parent(i) = i
       touched(i) = 0_int32
    end do
    !$omp target teams distribute parallel do
    do e = 1, ne
       !$omp atomic write
       touched(edges(1, e)) = 1_int32
       !$omp atomic write
       touched(edges(2, e)) = 1_int32
    end do
    nchg = 1
    do while (nchg > 0 .and. ne > 0)
       nchg = 0
       !$omp target teams distribute parallel do private(ru, rv, hi, lo, p, gp) reduction(+:nchg) map(tofrom: nchg)
       do e = 1, ne
          ru = edges(1, e)
          !$omp atomic read
          p = parent(ru)
          do while (p /= ru)                ! find with path halving
             !$omp atomic read
             gp = parent(p)
             if (gp /= p) then
                !$omp atomic update
                parent(ru) = min(parent(ru), gp)
             end if
             ru = gp
             !$omp atomic read
             p = parent(ru)
          end do
          rv = edges(2, e)
          !$omp atomic read
          p = parent(rv)
          do while (p /= rv)
             !$omp atomic read
             gp = parent(p)
             if (gp /= p) then
                !$omp atomic update
                parent(rv) = min(parent(rv), gp)
             end if
             rv = gp
             !$omp atomic read
             p = parent(rv)
          end do
          if (ru /= rv) then
             hi = max(ru, rv); lo = min(ru, rv)
             !$omp atomic update
             parent(hi) = min(parent(hi), lo)
             nchg = nchg + 1
          end if
       end do
       !$omp target teams distribute parallel do private(ru, p)
       do i = 1, n
          ru = i
          !$omp atomic read
          p = parent(ru)
          do while (p /= ru)
             ru = p
             !$omp atomic read
             p = parent(ru)
          end do
          !$omp atomic write
          parent(i) = ru
       end do
       iters = iters + 1
    end do
    ! relabel: OpenMP/Fortran has no device-wide scan, so a two-level chunked scan is hand-written
    !$omp target teams distribute parallel do private(i, s)
    do c = 1, nch
       s = 0
       do i = (c - 1) * chunk + 1, min(n, c * chunk)
          if (touched(i) /= 0 .and. parent(i) == i) s = s + 1
       end do
       parent(n + c + 1) = s
    end do
    !$omp target update from(parent(n + 2:n + nch + 1))
    parent(n + 1) = 0
    do c = 2, nch + 1
       parent(n + c) = parent(n + c) + parent(n + c - 1)
    end do
    !$omp target update to(parent(n + 1:n + nch))
    ! rank of each root stored in arr(root) (roots precede their members, parent(i) <= i)
    !$omp target teams distribute parallel do private(i, t)
    do c = 1, nch
       t = parent(n + c)
       do i = (c - 1) * chunk + 1, min(n, c * chunk)
          if (touched(i) /= 0 .and. parent(i) == i) then
             t = t + 1
             arr(i) = t
          end if
       end do
    end do
    !$omp target teams distribute parallel do
    do i = 1, n
       if (touched(i) == 0) then
          arr(i) = 0
       else if (parent(i) /= i) then
          arr(i) = arr(parent(i))        ! root ranks were final after the previous kernel
       end if
    end do
    !$omp end target data
    deallocate(parent, touched)
  end subroutine cc_omp_target

  !------------------------------------------------------------------ OpenMP host
  subroutine cc_omp_host(n, ne, edges, arr, iters)
    integer(int64), intent(in) :: n, ne
    integer(int64), intent(in) :: edges(:,:)
    integer(int64), intent(out) :: arr(:)
    integer(int64), intent(out) :: iters
    integer(int64), allocatable :: parent(:)
    integer(int8), allocatable :: touched(:)
    integer(int64), allocatable :: csum(:)
    integer(int64) :: i, e, ru, rv, hi, lo, p, gp, nchg, c, nch, chunk, s, t
    allocate(parent(n), touched(n))
    chunk = 65536_int64
    nch = (n + chunk - 1) / chunk
    allocate(csum(nch + 1))
    iters = 0
    !$omp parallel do schedule(static)
    do i = 1, n
       parent(i) = i
       touched(i) = 0_int8
    end do
    !$omp parallel do schedule(static)
    do e = 1, ne
       !$omp atomic write
       touched(edges(1, e)) = 1_int8
       !$omp atomic write
       touched(edges(2, e)) = 1_int8
    end do
    nchg = 1
    do while (nchg > 0 .and. ne > 0)
       nchg = 0
       !$omp parallel do schedule(static) private(ru, rv, hi, lo, p, gp) reduction(+:nchg)
       do e = 1, ne
          ru = edges(1, e)
          !$omp atomic read
          p = parent(ru)
          do while (p /= ru)                ! find with path halving
             !$omp atomic read
             gp = parent(p)
             if (gp /= p) then
                !$omp atomic update
                parent(ru) = min(parent(ru), gp)
             end if
             ru = gp
             !$omp atomic read
             p = parent(ru)
          end do
          rv = edges(2, e)
          !$omp atomic read
          p = parent(rv)
          do while (p /= rv)
             !$omp atomic read
             gp = parent(p)
             if (gp /= p) then
                !$omp atomic update
                parent(rv) = min(parent(rv), gp)
             end if
             rv = gp
             !$omp atomic read
             p = parent(rv)
          end do
          if (ru /= rv) then
             hi = max(ru, rv); lo = min(ru, rv)
             !$omp atomic update
             parent(hi) = min(parent(hi), lo)
             nchg = nchg + 1
          end if
       end do
       !$omp parallel do schedule(static) private(ru, p)
       do i = 1, n
          ru = i
          !$omp atomic read
          p = parent(ru)
          do while (p /= ru)
             ru = p
             !$omp atomic read
             p = parent(ru)
          end do
          !$omp atomic write
          parent(i) = ru
       end do
       iters = iters + 1
    end do
    !$omp parallel do schedule(static) private(i, s)
    do c = 1, nch
       s = 0
       do i = (c - 1) * chunk + 1, min(n, c * chunk)
          if (touched(i) /= 0 .and. parent(i) == i) s = s + 1
       end do
       csum(c + 1) = s
    end do
    csum(1) = 0
    do c = 2, nch + 1
       csum(c) = csum(c) + csum(c - 1)
    end do
    !$omp parallel do schedule(static) private(i, t)
    do c = 1, nch
       t = csum(c)
       do i = (c - 1) * chunk + 1, min(n, c * chunk)
          if (touched(i) /= 0 .and. parent(i) == i) then
             t = t + 1
             arr(i) = t
          end if
       end do
    end do
    !$omp parallel do schedule(static)
    do i = 1, n
       if (touched(i) == 0) then
          arr(i) = 0
       else if (parent(i) /= i) then
          arr(i) = arr(parent(i))      ! roots were written in the previous loop
       end if
    end do
    deallocate(parent, touched, csum)
  end subroutine cc_omp_host
end module PNumCCModule
