! File   : test_trapscan.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: Regression tests for the December 2026 review of the any-angle scanline
!          (docs/anyangle/app_c_review.tex, docs/review/resolution_w4.md):
!   1. self-intersecting input polygons follow the nonzero rule per polygon (KLayout semantics):
!      bow-tie, figure-eight with a shape inside its clockwise lobe, double-traversed square,
!      pentagram, bow-tie as a Boolean operand; keyhole polygons are unchanged;
!   2. deterministic output order (run to run, thread counts, band counts, multi-op sweep);
!   3. process_cluster interval matching is ~linear (corner-touching stripes);
!   4. snap rounding of many identical copies is ~linear (identical-edge removal);
!   5. band mode: TrapBooleanBanded equals the one-pass seam result, and a tall edge with many
!      bands is ~linear in the number of bands;
!   6. TrapSnapRound rejects a row window without a seam (anomaly, no fragments);
!   7. per-op statistics of the multi-op sweep (traps_raw, boxes) are filled;
!   8. reentrancy: the engine called from inside an OpenMP parallel region gives the serial result.
! Timing checks compare growth ratios (size x4 => time < x9), not absolute times, and run on one
! thread (on a loaded machine OpenMP fork/join times would dominate).
! Exit status: 0 = PASS, 1 = FAIL.
program test_trapscan
  use, intrinsic :: iso_fortran_env, only: int32, int64, real64
  use omp_lib
  use WideIntModule
  use TrapezoidModule
  use TrapMergeModule
  implicit none
  integer :: nfail, nthr0
  nfail = 0
  nthr0 = omp_get_max_threads()
  call t_selfint(nfail)
  call t_determinism(nfail)
  call t_stripes(nfail)
  call t_duplicates(nfail)
  call t_banded(nfail)
  call t_window_without_seam(nfail)
  call t_stats(nfail)
  call t_reentrant(nfail)
  call t_arena_toggle(nfail)
  call t_thread_counts(nfail)
  if (nfail == 0) then
     write(*, '(a)') 'test_trapscan: PASS'
  else
     write(*, '(a,i0)') 'test_trapscan: FAIL nfail=', nfail
     error stop 1
  end if

contains

  subroutine check(ok, what, nfail)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    integer, intent(inout) :: nfail
    if (ok) then
       write(*, '(a,a)') '  ok   ', what
    else
       write(*, '(a,a)') '  FAIL ', what
       nfail = nfail + 1
    end if
    flush(6)
  end subroutine check

  integer(int64) function a2of(t, n) result(a)
    type(Trapezoid), intent(in) :: t(:)
    integer(int64), intent(in) :: n
    type(i128) :: v
    logical :: isint
    a = 0
    if (n <= 0) return
    call trap_area2(t, n, v, isint)
    a = nint(i128_to_real64(v), int64)
    if (.not. isint) a = -999999
  end function a2of

  !> merge of polygons given as a flat list, -1 separating polygons in xs
  subroutine merge_list(xs, ys, a2, nt, anom, st_out)
    integer(int64), intent(in) :: xs(:), ys(:)
    integer(int64), intent(out) :: a2, nt
    integer(int64), intent(out) :: anom
    integer, intent(out), optional :: st_out
    integer(int64), allocatable :: poff(:), px(:), py(:)
    type(Trapezoid), allocatable :: tr(:)
    type(TrapMergeStats) :: st
    integer :: status
    call build(xs, ys, poff, px, py)
    call TrapMergePolygons(size(poff, kind=int64) - 1, poff, px, py, tr, nt, st, status)
    a2 = a2of(tr, nt); anom = st%anomalies
    if (present(st_out)) st_out = status
  end subroutine merge_list

  subroutine build(xs, ys, poff, px, py)
    integer(int64), intent(in) :: xs(:), ys(:)
    integer(int64), allocatable, intent(out) :: poff(:), px(:), py(:)
    integer(int64) :: i, np, nv
    np = 1; nv = 0
    do i = 1, size(xs)
       if (xs(i) == -1 .and. ys(i) == -1) then
          np = np + 1
       else
          nv = nv + 1
       end if
    end do
    allocate(poff(np + 1), px(nv), py(nv))
    poff(1) = 1; np = 1; nv = 0
    do i = 1, size(xs)
       if (xs(i) == -1 .and. ys(i) == -1) then
          np = np + 1; poff(np) = nv + 1
       else
          nv = nv + 1; px(nv) = xs(i); py(nv) = ys(i)
       end if
    end do
    poff(np + 1) = nv + 1
  end subroutine build

  ! ---------------------------------------------------------------- 1. self-intersection
  subroutine t_selfint(nfail)
    integer, intent(inout) :: nfail
    integer(int64) :: a2, nt, an, a2b, ntb, anb
    integer :: status
    type(TrapList) :: res(3)
    integer(int64), allocatable :: pa(:), xa(:), ya(:), pb(:), xb(:), yb(:)
    type(TrapMergeStats) :: st
    write(*, '(a)') 'self-intersecting polygons'
    ! bow-tie: two lobes of winding +1 and -1, net area 0 (was dropped silently)
    call merge_list([0_int64, 20_int64, 20_int64, 0_int64], [0_int64, 20_int64, 0_int64, 20_int64], &
                    a2, nt, an, status)
    write(*, '(a,i0,a,i0,a,i0)') '    bow-tie area2=', a2, ' traps=', nt, ' anomalies=', an
    call check(status == 0 .and. a2 == 400 .and. an == 0, 'bow-tie area2 = 400 (nonzero rule)', nfail)
    ! figure-eight P (lobes 1600 + 400 after rounding) with Q inside its clockwise lobe
    call merge_list([0_int64, 60_int64, 60_int64, 0_int64], [0_int64, 20_int64, 0_int64, 40_int64], a2, nt, an)
    call check(a2 == 2000 .and. an == 0, 'figure-eight P area2 = 2000', nfail)
    call merge_list([0_int64, 60_int64, 60_int64, 0_int64, -1_int64, 52_int64, 60_int64, 60_int64, 52_int64], &
                    [0_int64, 20_int64, 0_int64, 40_int64, -1_int64, 8_int64, 8_int64, 14_int64, 14_int64], a2, nt, an)
    write(*, '(a,i0)') '    P u Q area2=', a2
    call check(a2 == 2000 .and. an == 0, 'P u Q (Q in the cw lobe) area2 = 2000 (was 1904)', nfail)
    ! double-traversed square: winding 2 inside, region = the square
    call merge_list([0_int64, 10_int64, 10_int64, 0_int64, 0_int64, 10_int64, 10_int64, 0_int64], &
                    [0_int64, 0_int64, 10_int64, 10_int64, 0_int64, 0_int64, 10_int64, 10_int64], a2, nt, an)
    call check(a2 == 200 .and. an == 0, 'double-traversed square area2 = 200', nfail)
    ! pentagram: the centre (winding 2) is inside; adding a box inside the centre changes nothing
    call merge_list([0_int64, 20_int64, 40_int64, -10_int64, 50_int64], [0_int64, 60_int64, 0_int64, 40_int64, 40_int64], &
                    a2, nt, an)
    call merge_list([0_int64, 20_int64, 40_int64, -10_int64, 50_int64, -1_int64, 18_int64, 22_int64, 22_int64, 18_int64], &
                    [0_int64, 60_int64, 0_int64, 40_int64, 40_int64, -1_int64, 23_int64, 23_int64, 27_int64, 27_int64], &
                    a2b, ntb, anb)
    write(*, '(a,i0,a,i0)') '    pentagram area2=', a2, ' with centre box=', a2b
    call check(a2 == a2b .and. a2 > 2000 .and. an == 0 .and. anb == 0, 'pentagram centre is inside (nonzero)', nfail)
    ! bow-tie crossing at a vertex (lobes ccw / cw through the repeated vertex (10,10))
    call merge_list([0_int64, 10_int64, 20_int64, 20_int64, 10_int64, 0_int64], &
                    [0_int64, 10_int64, 20_int64, 0_int64, 10_int64, 20_int64], a2, nt, an)
    call check(a2 == 400 .and. an == 0, 'vertex-crossing bow-tie area2 = 400', nfail)
    ! keyhole polygon (square 0..30 with hole 10..20 through a cut line): unchanged, 1800
    call merge_list([0_int64, 30_int64, 30_int64, 0_int64, 0_int64, 10_int64, 10_int64, 20_int64, 20_int64, 10_int64, 0_int64], &
                    [0_int64, 0_int64, 30_int64, 30_int64, 10_int64, 10_int64, 20_int64, 20_int64, 10_int64, 10_int64, 10_int64], &
                    a2, nt, an)
    call check(a2 == 1600 .and. an == 0, 'keyhole square-with-hole area2 = 1600', nfail)
    ! bow-tie as Boolean operand A, B = right half: AND = right lobe (200), NOT = left lobe (200)
    call build([0_int64, 20_int64, 20_int64, 0_int64], [0_int64, 20_int64, 0_int64, 20_int64], pa, xa, ya)
    call build([10_int64, 30_int64, 30_int64, 10_int64], [0_int64, 0_int64, 20_int64, 20_int64], pb, xb, yb)
    call TrapBooleanPolygons(1_int64, pa, xa, ya, 1_int64, pb, xb, yb, 3, [TOP_AND, TOP_NOT, TOP_OR], res, st, status)
    write(*, '(a,3(1x,i0))') '    bow-tie AND/NOT/OR box area2:', a2of(res(1)%t, res(1)%n), a2of(res(2)%t, res(2)%n), &
         a2of(res(3)%t, res(3)%n)
    call check(a2of(res(1)%t, res(1)%n) == 200 .and. a2of(res(2)%t, res(2)%n) == 200 .and. &
               a2of(res(3)%t, res(3)%n) == 1000 .and. st%anomalies == 0, 'bow-tie AND/NOT/OR box', nfail)
  end subroutine t_selfint

  ! ---------------------------------------------------------------- 2. determinism
  subroutine random_quads(k, poff, px, py, seed0)
    integer(int64), intent(in) :: k, seed0
    integer(int64), allocatable, intent(out) :: poff(:), px(:), py(:)
    integer(int64) :: i, s, h1, h2
    allocate(poff(k + 1), px(4*k), py(4*k))
    s = seed0
    do i = 1, k
       poff(i) = 4*(i - 1) + 1
       s = mod(s*1103515245_int64 + 12345_int64, 2147483648_int64); h1 = mod(s, 20000_int64)
       s = mod(s*1103515245_int64 + 12345_int64, 2147483648_int64); h2 = mod(s, 20000_int64)
       px(4*i - 3:4*i) = [h1, h1 + 37, h1 + 50, h1 + 3]; py(4*i - 3:4*i) = [h2, h2 + 5, h2 + 60, h2 + 41]
    end do
    poff(k + 1) = 4*k + 1
  end subroutine random_quads

  integer(int64) function ordhash(t, n) result(h)
    type(Trapezoid), intent(in) :: t(:)
    integer(int64), intent(in) :: n
    integer(int64) :: j
    h = 0
    do j = 1, n
       h = h*31 + trap_hash(t(j))
    end do
  end function ordhash

  subroutine t_determinism(nfail)
    integer, intent(inout) :: nfail
    integer(int64), allocatable :: poff(:), px(:), py(:), pb(:), xb(:), yb(:)
    type(Trapezoid), allocatable :: tr(:)
    type(TrapMergeStats) :: st
    type(TrapList) :: res(4)
    integer(int64) :: n, h0, h, hb0(4), hb(4)
    integer :: status, run, nth(5), nbs(3), k, nmax
    logical :: same
    write(*, '(a)') 'deterministic order'
    nth = [1, 3, 8, 13, 20]
    nbs = [0, 7, 64]
    nmax = omp_get_max_threads()
    call random_quads(3000_int64, poff, px, py, 12345_int64)
    call random_quads(2000_int64, pb, xb, yb, 777_int64)
    same = .true.; h0 = 0; hb0 = 0
    do run = 1, 5
       call omp_set_num_threads(nth(run))
       do k = 1, 3
          st = TrapMergeStats()
          call TrapMergePolygons(3000_int64, poff, px, py, tr, n, st, status, nbands=nbs(k))
          h = ordhash(tr, n)
          if (run == 1 .and. k == 1) h0 = h
          if (h /= h0) same = .false.
          st = TrapMergeStats()
          call TrapBooleanPolygons(3000_int64, poff, px, py, 2000_int64, pb, xb, yb, 4, &
                                   [TOP_OR, TOP_AND, TOP_NOT, TOP_XOR], res, st, status, nbands=nbs(k))
          hb = [ordhash(res(1)%t, res(1)%n), ordhash(res(2)%t, res(2)%n), ordhash(res(3)%t, res(3)%n), &
                ordhash(res(4)%t, res(4)%n)]
          if (run == 1 .and. k == 1) hb0 = hb
          if (any(hb /= hb0)) same = .false.
       end do
    end do
    call omp_set_num_threads(nmax)
    call check(same, 'merge and multi-op Boolean order identical for 1/3/8/13/20 threads x 0/7/64 bands', nfail)
  end subroutine t_determinism

  ! ---------------------------------------------------------------- 3. stripes
  subroutine stripes(k, tsec, ntrap)
    integer(int64), intent(in) :: k
    real(real64), intent(out) :: tsec
    integer(int64), intent(out) :: ntrap
    integer(int64), allocatable :: poff(:), px(:), py(:)
    type(Trapezoid), allocatable :: tr(:)
    type(TrapMergeStats) :: st
    integer(int64) :: i
    integer :: status
    real(real64) :: t0
    allocate(poff(2*k + 1), px(8*k), py(8*k))
    do i = 1, k
       poff(2*i - 1) = 8*(i - 1) + 1; poff(2*i) = 8*(i - 1) + 5
       px(8*i - 7:8*i - 4) = [4*i, 4*i + 2, 4*i + 2, 4*i]; py(8*i - 7:8*i - 4) = [-10_int64, -10_int64, 0_int64, 0_int64]
       px(8*i - 3:8*i) = [4*i + 2, 4*i + 4, 4*i + 4, 4*i + 2]; py(8*i - 3:8*i) = [0_int64, 0_int64, 10_int64, 10_int64]
    end do
    poff(2*k + 1) = 8*k + 1
    t0 = omp_get_wtime()
    call TrapMergePolygons(2*k, poff, px, py, tr, ntrap, st, status, nbands=1)
    tsec = omp_get_wtime() - t0
  end subroutine stripes

  subroutine t_stripes(nfail)
    integer, intent(inout) :: nfail
    real(real64) :: t1, t2
    integer(int64) :: n1, n2
    write(*, '(a)') 'corner-touching stripes (one cluster)'
    call omp_set_num_threads(1)
    call stripes(100_int64, t1, n1)                    ! warm-up
    call stripes(8000_int64, t1, n1)
    call stripes(32000_int64, t2, n2)
    call omp_set_num_threads(nthr0)
    write(*, '(a,f0.3,a,f0.3,a,f0.1)') '    8k stripes ', t1, ' s, 32k stripes ', t2, ' s, ratio ', t2 / max(t1, 1.0e-3_real64)
    call check(n1 == 16000 .and. n2 == 64000, 'stripes trapezoid count', nfail)
    call check(t2 < 9.0_real64*max(t1, 0.02_real64), 'stripes time ratio (x4 size) < 9', nfail)
  end subroutine t_stripes

  ! ---------------------------------------------------------------- 4. duplicates
  subroutine copies(k, tsec, a2, nt)
    integer(int64), intent(in) :: k
    real(real64), intent(out) :: tsec
    integer(int64), intent(out) :: a2, nt
    integer(int64), allocatable :: poff(:), px(:), py(:)
    type(Trapezoid), allocatable :: tr(:)
    type(TrapMergeStats) :: st
    integer(int64) :: i
    integer :: status
    real(real64) :: t0
    allocate(poff(k + 1), px(4*k), py(4*k))
    do i = 1, k
       poff(i) = 4*(i - 1) + 1
       px(4*i - 3:4*i) = [0_int64, 100_int64, 103_int64, 3_int64]; py(4*i - 3:4*i) = [0_int64, 7_int64, 50_int64, 41_int64]
    end do
    poff(k + 1) = 4*k + 1
    t0 = omp_get_wtime()
    call TrapMergePolygons(k, poff, px, py, tr, nt, st, status)
    tsec = omp_get_wtime() - t0
    a2 = a2of(tr, nt)
  end subroutine copies

  subroutine t_duplicates(nfail)
    integer, intent(inout) :: nfail
    real(real64) :: t0, t1, t2
    integer(int64) :: a0, a1, a2, n0, n1, n2
    write(*, '(a)') 'identical copies'
    call omp_set_num_threads(1)
    call copies(1_int64, t0, a0, n0)
    call copies(1000_int64, t1, a1, n1)
    call copies(4000_int64, t2, a2, n2)
    call omp_set_num_threads(nthr0)
    write(*, '(a,f0.3,a,f0.3,a,f0.1)') '    1k copies ', t1, ' s, 4k copies ', t2, ' s, ratio ', t2 / max(t1, 1.0e-3_real64)
    call check(a1 == a0 .and. a2 == a0 .and. n1 == n0 .and. n2 == n0, 'copies give the single-copy result', nfail)
    call check(t2 < 9.0_real64*max(t1, 0.02_real64), 'copies time ratio (x4 size) < 9', nfail)
  end subroutine t_duplicates

  ! ---------------------------------------------------------------- 5. band mode
  subroutine t_banded(nfail)
    integer, intent(inout) :: nfail
    integer(int64), allocatable :: pa(:), xa(:), ya(:), pb(:), xb(:), yb(:)
    type(TrapList) :: r1(2), r2(2)
    type(TrapMergeStats) :: st
    integer :: status, k
    integer(int64) :: H, h1, h2, j
    real(real64) :: t0, ta, tb
    logical :: same
    write(*, '(a)') 'band mode'
    call random_quads(400_int64, pa, xa, ya, 99_int64)
    call random_quads(300_int64, pb, xb, yb, 5_int64)
    st = TrapMergeStats()
    call TrapBooleanPolygons(400_int64, pa, xa, ya, 300_int64, pb, xb, yb, 2, [TOP_OR, TOP_XOR], r1, st, status, &
                             seam=64_int64)
    st = TrapMergeStats()
    call TrapBooleanBanded(400_int64, pa, xa, ya, 300_int64, pb, xb, yb, 2, [TOP_OR, TOP_XOR], r2, st, status, &
                           seam=64_int64, band_rows=3_int64)
    same = status == 0
    do k = 1, 2
       h1 = 0; h2 = 0
       do j = 1, r1(k)%n
          h1 = ieor(h1, trap_hash(r1(k)%t(j)))
       end do
       do j = 1, r2(k)%n
          h2 = ieor(h2, trap_hash(r2(k)%t(j)))
       end do
       if (h1 /= h2 .or. r1(k)%n /= r2(k)%n) same = .false.
    end do
    call check(same, 'TrapBooleanBanded = one-pass seam result (set)', nfail)
    ! a tall wide parallelogram (two long slanted edges; wide, so the grid cells are large and the
    ! per-band cost is the seam rows), seam 1, bands of 500 rows: time ~linear in the height
    call omp_set_num_threads(1)
    do k = 1, 2
       H = merge(200000_int64, 800000_int64, k == 1)
       deallocate(pa, xa, ya)
       allocate(pa(2), xa(4), ya(4))
       pa = [1_int64, 5_int64]; xa = [0_int64, 100000_int64, 100002_int64, 2_int64]; ya = [0_int64, 0_int64, H, H]
       t0 = omp_get_wtime()
       st = TrapMergeStats()
       call TrapBooleanBanded(1_int64, pa, xa, ya, 0_int64, [1_int64], [0_int64], [0_int64], 1, [TOP_OR], r2, st, &
                              status, seam=1_int64, band_rows=500_int64)
       if (k == 1) then
          ta = omp_get_wtime() - t0
       else
          tb = omp_get_wtime() - t0
       end if
       if (status /= 0 .or. st%anomalies /= 0 .or. a2of(r2(1)%t, r2(1)%n) /= 200000*H) then
          call check(.false., 'tall polygon banded area', nfail)
       end if
    end do
    call omp_set_num_threads(nthr0)
    write(*, '(a,f0.3,a,f0.3,a,f0.1)') '    tall edge 200k rows ', ta, ' s, 800k rows ', tb, ' s, ratio ', &
         tb / max(ta, 1.0e-3_real64)
    call check(tb < 9.0_real64*max(ta, 0.05_real64), 'banded tall edge time ratio (x4 height) < 9', nfail)
  end subroutine t_banded

  ! ---------------------------------------------------------------- 6. window without seam
  subroutine t_window_without_seam(nfail)
    integer, intent(inout) :: nfail
    integer(int64), allocatable :: pa(:), xa(:), ya(:)
    type(FragSet) :: E, F
    type(TrapMergeStats) :: st
    integer :: status
    write(*, '(a)') 'TrapSnapRound window without seam'
    call random_quads(50_int64, pa, xa, ya, 3_int64)
    call TrapBuildEdges(50_int64, pa, xa, ya, E, status)
    st = TrapMergeStats()
    call TrapSnapRound(E, F, st, rlo=100_int64, rhi=5000_int64)
    call check(st%anomalies > 0 .and. F%n == 0, 'rlo/rhi without seam is rejected (anomaly)', nfail)
    st = TrapMergeStats()
    call TrapSnapRound(E, F, st)
    call check(st%anomalies == 0 .and. F%n > 0, 'plain TrapSnapRound still works', nfail)
  end subroutine t_window_without_seam

  ! ---------------------------------------------------------------- 7. statistics
  subroutine t_stats(nfail)
    integer, intent(inout) :: nfail
    integer(int64), allocatable :: pa(:), xa(:), ya(:), pb(:), xb(:), yb(:)
    type(TrapList) :: res(3)
    type(TrapMergeStats) :: st
    integer :: status, k
    logical :: ok
    write(*, '(a)') 'per-op statistics'
    ! A = two boxes and a slanted quad, B = a box: the results hold boxes and slanted trapezoids
    call build([0_int64, 10_int64, 10_int64, 0_int64, -1_int64, 20_int64, 30_int64, 30_int64, 20_int64, -1_int64, &
                40_int64, 60_int64, 63_int64, 41_int64], &
               [0_int64, 0_int64, 10_int64, 10_int64, -1_int64, 0_int64, 0_int64, 10_int64, 10_int64, -1_int64, &
                0_int64, 2_int64, 20_int64, 17_int64], pa, xa, ya)
    call build([5_int64, 25_int64, 25_int64, 5_int64], [5_int64, 5_int64, 30_int64, 30_int64], pb, xb, yb)
    st = TrapMergeStats()
    call TrapBooleanPolygons(3_int64, pa, xa, ya, 1_int64, pb, xb, yb, 3, [TOP_OR, TOP_AND, TOP_NOT], res, st, status)
    ok = status == 0
    do k = 1, 3
       write(*, '(a,i0,a,i0,a,i0,a,i0)') '    op ', k, ' traps=', res(k)%n, ' raw=', res(k)%traps_raw, ' boxes=', res(k)%boxes
       if (res(k)%traps_raw < res(k)%n .or. res(k)%traps_raw <= 0) ok = .false.
       if (res(k)%boxes /= count(trap_is_box(res(k)%t(1:res(k)%n)))) ok = .false.
    end do
    if (st%boxes /= sum(res(1:3)%boxes)) ok = .false.
    call check(ok, 'multi-op sweep fills traps_raw / boxes per op; st%boxes is their sum', nfail)
  end subroutine t_stats

  ! ---------------------------------------------------------------- 8. reentrancy
  subroutine t_reentrant(nfail)
    integer, intent(inout) :: nfail
    integer(int64), allocatable :: poff(:), px(:), py(:)
    type(Trapezoid), allocatable :: tr(:)
    type(TrapMergeStats) :: st
    integer(int64) :: n, h0, hs(8)
    integer :: status, i
    logical :: ok
    write(*, '(a)') 'reentrancy'
    call random_quads(1500_int64, poff, px, py, 4242_int64)
    call TrapMergePolygons(1500_int64, poff, px, py, tr, n, st, status)
    h0 = ordhash(tr, n)
    hs = 0
    deallocate(tr)          !> ifx 2025.0: a private copy of an *allocated* array frees a bad pointer
    !$omp parallel do num_threads(4) private(tr, st, n, status) schedule(static, 1)
    do i = 1, 8
       st = TrapMergeStats()
       call TrapMergePolygons(1500_int64, poff, px, py, tr, n, st, status)
       hs(i) = ordhash(tr, n)
       if (st%anomalies /= 0 .or. status /= 0) hs(i) = -1
    end do
    !$omp end parallel do
    ok = all(hs == h0)
    call check(ok, 'TrapMergePolygons inside a parallel region = serial result', nfail)
  end subroutine t_reentrant

  ! ---------------------------------------------------------------- 9. arena capacity
  !> Alternating 1-op merges and multi-op Booleans on the same sweep arenas: ensure2_* used to
  !> double the arena rows on every change of the op count, so after ~40 alternations an
  !> ALLOCATE of terabytes aborted the run (seen at 20+ threads in the full test, where the
  !> thread-0 arena alternates most). One thread, 60 alternations: deterministic.
  subroutine t_arena_toggle(nfail)
    integer, intent(inout) :: nfail
    integer(int64), allocatable :: poff(:), px(:), py(:), pb(:), xb(:), yb(:)
    type(Trapezoid), allocatable :: tr(:)
    type(TrapMergeStats) :: st
    type(TrapList) :: res(4)
    integer(int64) :: n, h0, hb0
    integer :: status, it
    logical :: ok
    write(*, '(a)') 'arena capacity under alternating op counts'
    call random_quads(200_int64, poff, px, py, 31_int64)
    call random_quads(150_int64, pb, xb, yb, 37_int64)
    call omp_set_num_threads(1)
    ok = .true.; h0 = 0; hb0 = 0
    do it = 1, 60
       st = TrapMergeStats()
       call TrapMergePolygons(200_int64, poff, px, py, tr, n, st, status, nbands=5)
       if (it == 1) h0 = ordhash(tr, n)
       if (status /= 0 .or. ordhash(tr, n) /= h0) ok = .false.
       st = TrapMergeStats()
       call TrapBooleanPolygons(200_int64, poff, px, py, 150_int64, pb, xb, yb, 4, &
                                [TOP_OR, TOP_AND, TOP_NOT, TOP_XOR], res, st, status, nbands=5)
       if (it == 1) hb0 = ordhash(res(4)%t, res(4)%n)
       if (status /= 0 .or. ordhash(res(4)%t, res(4)%n) /= hb0) ok = .false.
    end do
    call omp_set_num_threads(nthr0)
    call check(ok, '60 alternating merge / 4-op Boolean calls on one arena (no runaway growth)', nfail)
  end subroutine t_arena_toggle

  ! ---------------------------------------------------------------- 10. thread counts
  !> The multi-op, banded and merge cases at 1, 2, 8, 20, 40 and 64 threads (more threads than
  !> bands and than cores included): every run must give the 1-thread result, in the same order.
  subroutine t_thread_counts(nfail)
    integer, intent(inout) :: nfail
    integer, parameter :: NTH(6) = [1, 2, 8, 20, 40, 64]
    integer(int64), allocatable :: pa(:), xa(:), ya(:), pb(:), xb(:), yb(:)
    type(Trapezoid), allocatable :: tr(:)
    type(TrapList) :: r3(3), r2(2)
    type(TrapMergeStats) :: st
    integer(int64) :: n, h(6), h0(6)
    integer :: status, it, k
    logical :: ok
    write(*, '(a)') 'thread counts 1/2/8/20/40/64'
    call random_quads(400_int64, pa, xa, ya, 99_int64)
    call random_quads(300_int64, pb, xb, yb, 5_int64)
    ok = .true.; h0 = 0
    do it = 1, size(NTH)
       call omp_set_num_threads(NTH(it))
       do k = 1, 2                                     ! twice per count: reused arenas
          st = TrapMergeStats()
          call TrapBooleanPolygons(400_int64, pa, xa, ya, 300_int64, pb, xb, yb, 3, [TOP_OR, TOP_AND, TOP_NOT], &
                                   r3, st, status)
          if (status /= 0 .or. st%anomalies /= 0) ok = .false.
          h(1) = ordhash(r3(1)%t, r3(1)%n); h(2) = ordhash(r3(2)%t, r3(2)%n); h(3) = ordhash(r3(3)%t, r3(3)%n)
          st = TrapMergeStats()
          call TrapBooleanBanded(400_int64, pa, xa, ya, 300_int64, pb, xb, yb, 2, [TOP_OR, TOP_XOR], r2, st, status, &
                                 seam=64_int64, band_rows=3_int64)
          if (status /= 0 .or. st%anomalies /= 0) ok = .false.
          h(4) = ordhash(r2(1)%t, r2(1)%n); h(5) = ordhash(r2(2)%t, r2(2)%n)
          st = TrapMergeStats()
          call TrapMergePolygons(400_int64, pa, xa, ya, tr, n, st, status)
          if (status /= 0 .or. st%anomalies /= 0) ok = .false.
          h(6) = ordhash(tr, n)
          if (it == 1 .and. k == 1) h0 = h
          if (any(h /= h0)) then
             ok = .false.
             write(*, '(a,i0,a,6(1x,l1))') '    threads=', NTH(it), ' differs:', h /= h0
          end if
       end do
    end do
    call omp_set_num_threads(nthr0)
    call check(ok, 'multi-op / banded / merge results identical at 1..64 threads', nfail)
  end subroutine t_thread_counts

end program test_trapscan
