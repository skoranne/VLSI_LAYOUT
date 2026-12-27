! File   : test_trapsr_gpu.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: Host vs device equality of the snap rounding (SR) GPU kernels of TrapMergeModule:
!   * TrapIdentReps (identical-edge groups): gmode 1 (device, ident_reps_gpu) == gmode 0 (host),
!     element by element, and gmode 2 (both, compared inside) reports no anomaly;
!   * TrapSnapRound with MAGPARSER_TRAP_GPU=1 (device-resident chain: ident_compact_gpu +
!     snap_gpu_chain) == TrapSnapRound(cpu_only=.true.), fragment by fragment (exact, same
!     order), plain and with a seam grid + row window (band mode);
!   * MAGPARSER_TRAP_GPU_CHECK=1 (every phase compared inside TrapSnapRound): no anomaly.
! Random segment sets with many exact duplicates (groups of 2..9 copies, windings that cancel),
! shared endpoints, horizontals and dense small grids (many crossings / hits), 1e2 .. 2e5 edges.
! Run it under OMP_TARGET_OFFLOAD=MANDATORY (and at OMP_NUM_THREADS=1 and 20): the device must
! be used and the result must not depend on the thread count. Without a device / offload build
! both sides run on the host and the test still checks the host paths agree.
! Exit status: 0 pass, 1 mismatch.
!   usage: test_trapsr_gpu.exe [ncases] [seed]
program test_trapsr_gpu
  use, intrinsic :: iso_fortran_env, only: int32, int64, real64
  use, intrinsic :: iso_c_binding, only: c_char, c_int, c_null_char
  use omp_lib
  use TrapMergeModule
  implicit none
  interface
     integer(c_int) function c_setenv(name, value, overwrite) bind(c, name='setenv')
       import :: c_char, c_int
       character(kind=c_char), intent(in) :: name(*), value(*)
       integer(c_int), value :: overwrite
     end function c_setenv
  end interface
  integer :: ncase, seed, icase, nfail, k
  real(real64) :: dupfrac = 0.3_real64
  integer(int64) :: lmax = 0                  ! max segment extent (0: G/4)
  integer(int64) :: n, G, seam, lo, hi, ndup0, ndup1, nmis
  integer(int64), allocatable :: rep0(:), rep1(:)
  type(FragSet) :: E, F0, F1
  type(TrapMergeStats) :: st0, st1
  character(len=32) :: arg
  integer(int64), parameter :: sizes(6) = [100_int64, 1000_int64, 5000_int64, 20000_int64, 60000_int64, 200000_int64]
  integer(int64), parameter :: grids(4) = [12_int64, 60_int64, 1000_int64, 100000_int64]

  ncase = 20; seed = 4242
  if (command_argument_count() >= 1) then
     call get_command_argument(1, arg)
     if (trim(arg) == 'bench') then
        call bench(); stop
     end if
  end if
  if (command_argument_count() >= 1) then
     call get_command_argument(1, arg); read(arg, *) ncase
  end if
  if (command_argument_count() >= 2) then
     call get_command_argument(2, arg); read(arg, *) seed
  end if
  call init_rng(seed)
  write(*, '(a,i0,a,i0)') 'test_trapsr_gpu: devices=', omp_get_num_devices(), ' threads=', omp_get_max_threads()
  nfail = 0
  do icase = 1, ncase
     G = grids(1 + mod(icase - 1, size(grids)))
     n = sizes(1 + mod((icase - 1) / size(grids), size(sizes)))
     call make_edges(n, G, E)
     ! ---- TrapIdentReps: device vs host
     allocate(rep0(E%n), rep1(E%n))
     st0 = TrapMergeStats(); st1 = TrapMergeStats()
     call TrapIdentReps(E%n, E%x1, E%y1, E%x2, E%y2, rep0, ndup0, 0, st0)
     call TrapIdentReps(E%n, E%x1, E%y1, E%x2, E%y2, rep1, ndup1, 1, st1)
     nmis = count(rep0 /= rep1, kind=int64)
     if (nmis /= 0 .or. ndup0 /= ndup1 .or. st1%anomalies /= 0) &
          call fail('TrapIdentReps gpu/cpu', nmis + abs(ndup0 - ndup1))
     st1 = TrapMergeStats()
     call TrapIdentReps(E%n, E%x1, E%y1, E%x2, E%y2, rep1, ndup1, 2, st1)
     if (st1%anomalies /= 0 .or. any(rep0 /= rep1)) call fail('TrapIdentReps check mode', st1%anomalies)
     deallocate(rep0, rep1)
     ! ---- TrapSnapRound: device chain vs host, plain and banded (seam + window)
     do k = 1, 2
        seam = 0; lo = 0; hi = 0
        if (k == 2) then
           seam = max(2_int64, G / 7)
           lo = seam*2; hi = seam*5
        end if
        st0 = TrapMergeStats(); st1 = TrapMergeStats()
        call setenv_s('MAGPARSER_TRAP_GPU', '1')
        call setenv_s('MAGPARSER_TRAP_GPU_CHECK', '0')
        if (k == 1) then
           call TrapSnapRound(E, F0, st0, cpu_only=.true.)
           call TrapSnapRound(E, F1, st1)
        else
           call TrapSnapRound(E, F0, st0, seam=seam, rlo=lo, rhi=hi, cpu_only=.true.)
           call TrapSnapRound(E, F1, st1, seam=seam, rlo=lo, rhi=hi)
        end if
        call compare_sets(F0, F1, st0, st1, k)
        ! check mode: both paths, every phase compared inside (anomaly on a mismatch)
        call setenv_s('MAGPARSER_TRAP_GPU_CHECK', '1')
        st1 = TrapMergeStats()
        call free_set(F1)
        if (k == 1) then
           call TrapSnapRound(E, F1, st1)
        else
           call TrapSnapRound(E, F1, st1, seam=seam, rlo=lo, rhi=hi)
        end if
        call setenv_s('MAGPARSER_TRAP_GPU_CHECK', '0')
        if (st1%anomalies /= 0) call fail('TRAP_GPU_CHECK anomalies', st1%anomalies)
        call compare_sets(F0, F1, st0, st1, k + 10)
        call free_set(F0); call free_set(F1)
     end do
     write(*, '(a,i0,a,i0,a,i0,a,i0,a,i0)') 'case ', icase, ' edges=', E%n, ' grid=', G, ' dups=', ndup0, &
          ' fails=', nfail
     call free_set(E)
  end do
  if (nfail > 0) then
     write(*, '(a,i0,a)') 'test_trapsr_gpu: FAIL (', nfail, ' mismatches)'
     stop 1
  end if
  write(*, '(a,i0,a)') 'test_trapsr_gpu: PASS (', ncase, ' cases)'

contains

  !> test_trapsr_gpu.exe bench N G DUPFRAC REPS [LMAX]: in-process timing of TrapSnapRound on one random
  !> edge set (N edges in [0,G]^2 of extent <= LMAX, DUPFRAC of them copies), interleaved per rep:
  !> cpu (cpu_only), gpu_hostident (MAGPARSER_TRAP_GPU=1, MAGPARSER_TRAP_GPU_IDENT=0: the chain
  !> with the host identical-edge merge, as before P1) and gpu (device-resident path); one
  !> warm-up of each first; results compared fragment by fragment. Prints medians.
  subroutine bench()
    integer(int64) :: nb, gb
    integer :: reps, r, v
    real(real64) :: tm(3, 64), t0, mt(3)
    type(FragSet) :: Fv(3)
    type(TrapMergeStats) :: sv
    character(len=16), parameter :: nm(3) = [character(len=16) :: 'cpu', 'gpu_hostident', 'gpu']
    call get_command_argument(2, arg); read(arg, *) nb
    call get_command_argument(3, arg); read(arg, *) gb
    call get_command_argument(4, arg); read(arg, *) dupfrac
    call get_command_argument(5, arg); read(arg, *) reps
    if (command_argument_count() >= 6) then
       call get_command_argument(6, arg); read(arg, *) lmax
    end if
    reps = min(reps, 63)
    call init_rng(seed)
    call make_edges(nb, gb, E)
    call setenv_s('MAGPARSER_TRAP_GPU', '1')
    call setenv_s('MAGPARSER_TRAP_GPU_CHECK', '0')
    do r = 0, reps
       do v = 1, 3
          call setenv_s('MAGPARSER_TRAP_GPU_IDENT', merge('0', '1', v == 2))
          call free_set(Fv(v)); sv = TrapMergeStats()
          t0 = omp_get_wtime()
          call TrapSnapRound(E, Fv(v), sv, cpu_only=(v == 1))
          if (r > 0) tm(v, r) = omp_get_wtime() - t0
       end do
       if (Fv(1)%n /= Fv(3)%n .or. Fv(2)%n /= Fv(3)%n) then
          write(*, '(a)') 'BENCH FAIL: fragment counts differ'; stop 1
       end if
       if (any(Fv(1)%x1 /= Fv(3)%x1) .or. any(Fv(1)%y1 /= Fv(3)%y1) .or. any(Fv(1)%x2 /= Fv(3)%x2) .or. &
           any(Fv(1)%y2 /= Fv(3)%y2) .or. any(Fv(1)%w /= Fv(3)%w) .or. any(Fv(2)%w /= Fv(3)%w)) then
          write(*, '(a)') 'BENCH FAIL: fragments differ'; stop 1
       end if
    end do
    do v = 1, 3
       mt(v) = median(tm(v, 1:reps))
    end do
    write(*, '(a,i0,a,i0,a,f0.3,a,i0,a,i0,3(a,a,a,f0.4),a)') 'BENCH edges=', nb, ' grid=', gb, ' dupfrac=', dupfrac, &
         ' reps=', reps, ' threads=', omp_get_max_threads(), (' ', trim(nm(v)), '=', mt(v), v = 1, 3), ' s (median)'
  end subroutine bench

  real(real64) function median(a)
    real(real64), intent(in) :: a(:)
    real(real64) :: b(size(a)), t
    integer :: i, j
    b = a
    do i = 2, size(b)
       t = b(i); j = i - 1
       do while (j >= 1)
          if (b(j) <= t) exit
          b(j + 1) = b(j); j = j - 1
       end do
       b(j + 1) = t
    end do
    median = b((size(b) + 1) / 2)
    if (mod(size(b), 2) == 0) median = 0.5_real64*(b(size(b)/2) + b(size(b)/2 + 1))
  end function median

  subroutine setenv_s(name, value)
    character(len=*), intent(in) :: name, value
    integer(c_int) :: rc
    rc = c_setenv(name // c_null_char, value // c_null_char, 1_c_int)
  end subroutine setenv_s

  subroutine compare_sets(A, B, sa, sb, k)
    type(FragSet), intent(in) :: A, B
    type(TrapMergeStats), intent(in) :: sa, sb
    integer, intent(in) :: k
    integer(int64) :: m, i
    integer(int64), allocatable :: oa(:), ob(:)
    character(len=48) :: what
    write(what, '(a,i0)') 'TrapSnapRound gpu/cpu variant ', k
    if (A%n /= B%n) then
       call fail(trim(what) // ' fragment count', abs(A%n - B%n)); return
    end if
    m = A%n
    if (sa%anomalies /= 0 .or. sb%anomalies /= 0) call fail(trim(what) // ' anomalies', sa%anomalies + sb%anomalies)
    ! In check mode (k > 10, TRAP_GPU_CHECK=1), snap_core disables cut_crowded so GPU and CPU
    ! compare on identical un-cut input inside snap_gpu_check; F0 (cpu_only) may have run
    ! cut_crowded on crowded collinear edges, which yields the exact same fragment multiset
    ! in a different edge order and fewer internal crossing tests.
    if (k > 10 .and. sa%crossings /= sb%crossings) then
       allocate(oa(m), ob(m))
       call sort_frags(A, m, oa)
       call sort_frags(B, m, ob)
       nmis = 0
       do i = 1, m
          if (A%x1(oa(i)) /= B%x1(ob(i)) .or. A%y1(oa(i)) /= B%y1(ob(i)) .or. &
              A%x2(oa(i)) /= B%x2(ob(i)) .or. A%y2(oa(i)) /= B%y2(ob(i)) .or. &
              A%w(oa(i))  /= B%w(ob(i))) nmis = nmis + 1
       end do
       deallocate(oa, ob)
       if (nmis /= 0) call fail(trim(what) // ' fragments(sorted)', nmis)
       return
    end if
    nmis = count(A%x1(1:m) /= B%x1(1:m) .or. A%y1(1:m) /= B%y1(1:m) .or. A%x2(1:m) /= B%x2(1:m) &
                 .or. A%y2(1:m) /= B%y2(1:m) .or. A%w(1:m) /= B%w(1:m), kind=int64)
    if (nmis /= 0) call fail(trim(what) // ' fragments', nmis)
    if (sa%crossings /= sb%crossings .or. sa%hot_pixels /= sb%hot_pixels .or. sa%hits /= sb%hits) &
         call fail(trim(what) // ' counters', 1_int64)
  end subroutine compare_sets

  pure logical function frag_lt(S, i, j) result(lt)
    type(FragSet), intent(in) :: S
    integer(int64), intent(in) :: i, j
    if (S%y1(i) /= S%y1(j)) then; lt = S%y1(i) < S%y1(j); return; end if
    if (S%x1(i) /= S%x1(j)) then; lt = S%x1(i) < S%x1(j); return; end if
    if (S%y2(i) /= S%y2(j)) then; lt = S%y2(i) < S%y2(j); return; end if
    if (S%x2(i) /= S%x2(j)) then; lt = S%x2(i) < S%x2(j); return; end if
    lt = S%w(i) < S%w(j)
  end function frag_lt

  subroutine sort_frags(S, n, ord)
    type(FragSet), intent(in) :: S
    integer(int64), intent(in) :: n
    integer(int64), intent(out) :: ord(n)
    integer(int64) :: i, hi, root, ch, tmp
    do i = 1, n
       ord(i) = i
    end do
    do i = n / 2, 1, -1
       root = i
       do
          ch = 2 * root
          if (ch > n) exit
          if (ch < n) then
             if (frag_lt(S, ord(ch), ord(ch + 1))) ch = ch + 1
          end if
          if (.not. frag_lt(S, ord(root), ord(ch))) exit
          tmp = ord(root); ord(root) = ord(ch); ord(ch) = tmp
          root = ch
       end do
    end do
    do hi = n, 2, -1
       tmp = ord(1); ord(1) = ord(hi); ord(hi) = tmp
       root = 1
       do
          ch = 2 * root
          if (ch > hi - 1) exit
          if (ch < hi - 1) then
             if (frag_lt(S, ord(ch), ord(ch + 1))) ch = ch + 1
          end if
          if (.not. frag_lt(S, ord(root), ord(ch))) exit
          tmp = ord(root); ord(root) = ord(ch); ord(ch) = tmp
          root = ch
       end do
    end do
  end subroutine sort_frags

  !> n random edges in [0, G]^2: ~70% fresh segments (some sharing an endpoint with the previous
  !> one, ~10% horizontal), ~30% exact copies of earlier edges (groups up to 9, winding of
  !> either operand and sign, so some groups cancel to winding 0).
  subroutine make_edges(n, G, E)
    integer(int64), intent(in) :: n, G
    type(FragSet), intent(inout) :: E
    integer(int64) :: i, j, c, x1, y1, x2, y2, t, ln
    real(real64) :: u
    call free_set(E)
    E%n = n
    allocate(E%x1(n), E%y1(n), E%x2(n), E%y2(n), E%w(n))
    i = 0
    do while (i < n)
       call random_number(u)
       if (u < dupfrac .and. i > 0) then
          j = irand(1_int64, i)
          c = irand(1_int64, 8_int64)
          do t = 1, c
             if (i >= n) exit
             i = i + 1
             E%x1(i) = E%x1(j); E%y1(i) = E%y1(j); E%x2(i) = E%x2(j); E%y2(i) = E%y2(j)
             E%w(i) = 0
             if (E%y1(i) /= E%y2(i)) E%w(i) = rand_w()
          end do
          cycle
       end if
       x1 = irand(0_int64, G); y1 = irand(0_int64, G)
       if (u < dupfrac + 0.15_real64 .and. i > 0) then       ! share an endpoint
          x1 = E%x2(i); y1 = E%y2(i)
       end if
       ln = G/4
       if (lmax > 0) ln = lmax
       x2 = irand(max(0_int64, x1 - ln), min(G, x1 + ln)); y2 = irand(max(0_int64, y1 - ln), min(G, y1 + ln))
       if (u > 0.92_real64) y2 = y1                          ! horizontal
       if (x1 == x2 .and. y1 == y2) cycle
       i = i + 1
       if (y1 == y2) then
          E%x1(i) = min(x1, x2); E%x2(i) = max(x1, x2); E%y1(i) = y1; E%y2(i) = y1; E%w(i) = 0
       else if (y1 < y2) then
          E%x1(i) = x1; E%y1(i) = y1; E%x2(i) = x2; E%y2(i) = y2; E%w(i) = rand_w()
       else
          E%x1(i) = x2; E%y1(i) = y2; E%x2(i) = x1; E%y2(i) = y1; E%w(i) = rand_w()
       end if
    end do
  end subroutine make_edges

  integer(int64) function rand_w() result(w)
    integer(int64) :: s, o
    s = merge(1_int64, -1_int64, irand(0_int64, 1_int64) == 1)
    o = irand(0_int64, 1_int64)
    if (o == 0) then
       w = wpack(s, 0_int64)
    else
       w = wpack(0_int64, s)
    end if
  end function rand_w

  subroutine init_rng(s)
    integer, intent(in) :: s
    integer :: nn, i
    integer, allocatable :: sd(:)
    call random_seed(size=nn)
    allocate(sd(nn)); sd = s + 37*[(i, i = 1, nn)]
    call random_seed(put=sd)
  end subroutine init_rng

  integer(int64) function irand(lo, hi)
    integer(int64), intent(in) :: lo, hi
    real(real64) :: u
    call random_number(u)
    irand = lo + min(int(u*real(hi - lo + 1, real64), int64), hi - lo)
  end function irand

  subroutine fail(msg, cnt)
    character(len=*), intent(in) :: msg
    integer(int64), intent(in) :: cnt
    nfail = nfail + 1
    if (nfail <= 10) write(*, '(a,i0,a,a,a,i0)') 'FAIL case ', icase, ': ', msg, ' count=', cnt
  end subroutine fail
end program test_trapsr_gpu
