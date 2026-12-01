! File    : bench_kernels.f90
! Purpose : Fortran-vs-native (CUDA/HIP) kernel comparison harness.
!   K1  connected components for PNum (pnum_cc.f90 vs pnum_cc_gpu.cu vs serial UnionFind)
!   K2  box NOT subtraction (interaction.f90 ComputeNOTGPU vs box_not_gpu.cu)
! Usage:
!   bench_kernels.exe k1 synth  N  DEG  [reps]       random geometric-like graph
!   bench_kernels.exe k1 file   edges.bin [reps]     dump from MAGPARSER_DUMP_KERNEL_INPUTS
!   bench_kernels.exe k2 file   not_<id>.bin [reps]
! Every implementation's output is compared to the reference bit for bit; timings are the
! median of `reps` runs (wall clock, including host<->device transfers).
program bench_kernels
  use, intrinsic :: iso_fortran_env, only: int32, int64, real64
  use omp_lib
  use DataStructuresModule, only: UnionFind
  use PNumCCModule
  use GeometryModule, only: Box
  use RTreeBuilder, only: RTreeNode
  use RTreeBuilderGPU, only: ComputeNOTGPU
  use BoxNotNativeModule, only: ComputeNOTNative
  implicit none
  character(len=256) :: a1, a2, a3, a4, a5
  integer :: reps
  call get_command_argument(1, a1)
  call get_command_argument(2, a2)
  call get_command_argument(3, a3)
  call get_command_argument(4, a4)
  call get_command_argument(5, a5)
  if (trim(a1) == 'k1') then
     call bench_k1()
  else if (trim(a1) == 'k2') then
     reps = 5
     if (len_trim(a4) > 0) read(a4, *) reps
     call bench_k2()
  else
     print '(A)', 'usage: bench_kernels.exe k1 synth N DEG [reps] | k1 file edges.bin [reps] | k2 file not.bin [reps]'
     error stop 2
  end if
contains

  subroutine bench_k1()
    integer(int64) :: n, ne, deg, i, e, iters, u
    integer(int64), allocatable :: edges(:,:), ref(:), out(:)
    real(real64) :: t(64), r, tref
    integer :: k, impl, u_in
    logical :: ok
    character(len=8) :: names(4)
    type(UnionFind) :: uf
    reps = 5
    if (trim(a2) == 'synth') then
       read(a3, *) n; read(a4, *) deg
       if (len_trim(a5) > 0) read(a5, *) reps
       ! boxes sorted along a space-filling curve overlap mostly near neighbours: edges (i, i+d)
       ! with small random d, plus a few long-range edges (merging far-apart fragments)
       ne = n * deg / 2
       allocate(edges(2, ne))
       do e = 1, ne
          call random_number(r)
          i = 1 + int(r * real(n - 1, real64), int64)
          call random_number(r)
          if (r < 0.98_real64) then
             call random_number(r); u = min(n, i + 1 + int(r * 32.0_real64, int64))
          else
             call random_number(r); u = 1 + int(r * real(n - 1, real64), int64)
          end if
          edges(1, e) = min(i, u); edges(2, e) = max(i, u)
       end do
    else
       open(newunit=u_in, file=trim(a3), access='stream', form='unformatted', status='old')
       read(u_in) n, ne
       allocate(edges(2, ne))
       read(u_in) edges
       close(u_in)
       if (len_trim(a4) > 0) read(a4, *) reps
    end if
    print '(A,I0,A,I0,A,I0)', 'K1 n=', n, ' edges=', ne, ' reps=', reps
    allocate(ref(n), out(n))
    ! reference: the original serial type-bound UnionFind
    t = 0
    do k = 1, reps
       r = omp_get_wtime()
       call uf%init(n)
       do e = 1, ne
          call uf%insert(edges(1, e)); call uf%insert(edges(2, e))
          call uf%merge(edges(1, e), edges(2, e))
       end do
       call uf%fullreduce()
       t(k) = omp_get_wtime() - r
    end do
    ref = uf%arr
    tref = median(t(1:reps))
    print '(A,F10.4,A,I0)', '  serial-UF       ', tref, ' s   components=', maxval(ref)
    names = [character(len=8) :: 'omp-host', 'omp-gpu ', 'native  ', '']
    do impl = 1, 3
       t = 0; ok = .true.
       do k = 1, reps
          out = -1
          r = omp_get_wtime()
          select case (impl)
          case (1); ok = pnum_cc_label(n, ne, edges, out, .false., K_CC_OMP, iters)
          case (2); ok = pnum_cc_label(n, ne, edges, out, .true., K_CC_OMP, iters)
          case (3); ok = pnum_cc_label(n, ne, edges, out, .true., K_CC_NATIVE, iters)
          end select
          t(k) = omp_get_wtime() - r
          if (.not. ok) exit
       end do
       if (.not. ok) then
          print '(3A)', '  ', names(impl), '        unavailable'
          cycle
       end if
       print '(3A,F10.4,A,F7.2,A,I0,A,L1)', '  ', names(impl), '        ', median(t(1:reps)), ' s  x', &
            tref / max(median(t(1:reps)), 1.0e-9_real64), '  iters=', iters, '  identical=', all(out == ref)
    end do
  end subroutine bench_k1

  subroutine bench_k2()
    integer(int64) :: nnodes, nB, root, nA, oc(2), nfb(2), k
    type(RTreeNode), allocatable :: nodes(:)
    type(Box), allocatable :: bB(:), bA(:), o1(:), o2(:)
    integer(int64), allocatable :: f1(:), f2(:)
    integer(int32) :: st(2)
    integer :: u_in, impl
    real(real64) :: t(64), r, tm(2)
    logical :: same
    open(newunit=u_in, file=trim(a3), access='stream', form='unformatted', status='old')
    read(u_in) nnodes, nB, root, nA
    allocate(nodes(nnodes), bB(nB), bA(nA))
    read(u_in) nodes, bB, bA
    close(u_in)
    print '(A,I0,A,I0,A,I0,A,I0)', 'K2 nA=', nA, ' nB=', nB, ' nodes=', nnodes, ' reps=', reps
    do impl = 1, 2
       do k = 1, reps
          r = omp_get_wtime()
          if (impl == 1) then
             if (allocated(o1)) deallocate(o1)
             if (allocated(f1)) deallocate(f1)
             call ComputeNOTGPU(nodes, nnodes, bB, nB, root, bA, nA, o1, oc(1), f1, nfb(1), st(1))
          else
             if (allocated(o2)) deallocate(o2)
             if (allocated(f2)) deallocate(f2)
             call ComputeNOTNative(nodes, nnodes, bB, nB, root, bA, nA, o2, oc(2), f2, nfb(2), st(2))
          end if
          t(k) = omp_get_wtime() - r
       end do
       tm(impl) = median(t(1:reps))
    end do
    same = (st(1) == 0 .and. st(2) == 0 .and. oc(1) == oc(2) .and. nfb(1) == nfb(2))
    if (same .and. oc(1) > 0) same = all(o1(1:oc(1))%x1 == o2(1:oc(1))%x1) .and. all(o1(1:oc(1))%y1 == o2(1:oc(1))%y1) &
         .and. all(o1(1:oc(1))%x2 == o2(1:oc(1))%x2) .and. all(o1(1:oc(1))%y2 == o2(1:oc(1))%y2)
    if (same .and. nfb(1) > 0) same = all(f1 == f2)
    print '(A,F10.4,A,I0,A,I0,A,I0)', '  omp-target(Fortran) ', tm(1), ' s  out=', oc(1), ' fallback=', nfb(1), ' status=', st(1)
    print '(A,F10.4,A,I0,A,I0,A,I0)', '  native(CUDA/HIP)    ', tm(2), ' s  out=', oc(2), ' fallback=', nfb(2), ' status=', st(2)
    print '(A,F7.2,A,L1)', '  native speedup x', tm(1) / max(tm(2), 1.0e-9_real64), '  identical=', same
  end subroutine bench_k2

  real(real64) function median(x)
    real(real64), intent(in) :: x(:)
    real(real64) :: y(size(x)), s
    integer :: i, j
    y = x
    do i = 2, size(y)
       s = y(i); j = i - 1
       do while (j >= 1)
          if (y(j) <= s) exit
          y(j + 1) = y(j); j = j - 1
       end do
       y(j + 1) = s
    end do
    median = y((size(y) + 1) / 2)
  end function median
end program bench_kernels
