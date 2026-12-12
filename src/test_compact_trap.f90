! File   : test_compact_trap.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: Round-trip test of CompactTrapModule (compact_trap.f90): encode -> pack -> decode equals
!          the input exactly (as a multiset in storage order, record for record in canonical
!          order) over random trapezoid sets with extreme slopes, coordinates near 2**30 and
!          0 / 1 / 127 / 128 / 129 / many pieces; windowed block decode equals a brute-force
!          filter; the canonical order equals the order of TrapMergePolygons (canon_sort).
!          Prints bytes per trapezoid for the compact form and the zstd cold form.
!          Exit status = number of failures.
program test_compact_trap
  use, intrinsic :: iso_fortran_env, only: int32, int64, real64
  use omp_lib
  use TrapezoidModule
  use CompactTrapModule
  use TrapCompactModule, only: TrapCold, TrapColdEncode, TrapColdBytes, TrapColdRelease
  use TrapMergeModule, only: TrapMergePolygons, TrapMergeStats
  implicit none
  integer :: nfail
  integer(int64) :: seed
  integer(int64), parameter :: L30 = 1073741823_int64       ! 2**30 - 1
  nfail = 0
  seed = 12345_int64

  call run_random('empty', 0_int64, 1000_int64, 1000_int64, 0)
  call run_random('one', 1_int64, 1000_int64, 1000_int64, 0)
  call run_random('n127', 127_int64, 1000_int64, 1000_int64, 0)
  call run_random('n128', 128_int64, 1000_int64, 1000_int64, 0)
  call run_random('n129', 129_int64, 1000_int64, 1000_int64, 0)
  call run_random('n1000', 1000_int64, 100000_int64, 1000_int64, 0)
  call run_random('extreme_slopes', 5000_int64, 100000_int64, 50_int64, 1)
  call run_random('wide_coords', 5000_int64, L30, L30 / 4, 2)
  call run_random('wide_and_extreme', 3000_int64, L30, 100_int64, 3)
  call run_random('dup_heavy', 20000_int64, 50_int64, 5_int64, 0)
  call run_random('n300k', 300000_int64, 10000000_int64, 2000_int64, 0)
  call run_array('array_64x64', 64, 64)
  call run_range_reject()
  call run_canonical_merge()

  if (nfail == 0) then
     write(*, '(A)') 'test_compact_trap: PASS'
  else
     write(*, '(A,I0,A)') 'test_compact_trap: FAIL (', nfail, ' failures)'
  end if
  call exit(nfail)

contains

  integer(int64) function rnd(lo, hi)
    integer(int64), intent(in) :: lo, hi
    seed = ieor(seed, shiftl(seed, 13)); seed = ieor(seed, shiftr(seed, 7)); seed = ieor(seed, shiftl(seed, 17))
    rnd = lo + modulo(seed, hi - lo + 1)
  end function rnd

  integer(int64) function gcd(a0, b0)
    integer(int64), intent(in) :: a0, b0
    integer(int64) :: a, b, t
    a = abs(a0); b = abs(b0)
    do while (b /= 0)
       t = mod(a, b); a = b; b = t
    end do
    gcd = a
  end function gcd

  !> random canonical side: vertical or primitive (dx, dy), 0 <= k < dy
  type(TrapSide) function rside(x, mode) result(s)
    integer(int64), intent(in) :: x
    integer, intent(in) :: mode
    integer(int64) :: dx, dy, g, sm
    if (rnd(0_int64, 3_int64) == 0) then
       s = TrapSide(int(x, int32), 0_int32, 0_int32, 1_int32); return
    end if
    sm = 7
    if (mode == 1 .or. mode == 3) sm = 1073741823_int64
    dy = rnd(1_int64, sm)
    dx = rnd(-sm, sm)
    if (mode == 1 .or. mode == 3) then
       if (rnd(0_int64, 1_int64) == 0) dy = rnd(1_int64, 3_int64)    ! steep / shallow extremes
       if (rnd(0_int64, 2_int64) == 0) dx = merge(1_int64, -1_int64, rnd(0_int64, 1_int64) == 0)
    end if
    if (dx == 0) then
       s = TrapSide(int(x, int32), 0_int32, 0_int32, 1_int32); return
    end if
    g = gcd(dx, dy); dx = dx / g; dy = dy / g
    s = TrapSide(int(x, int32), int(rnd(0_int64, dy - 1), int32), int(dx, int32), int(dy, int32))
  end function rside

  subroutine gen(n, span, hmax, mode, t)
    integer(int64), intent(in) :: n, span, hmax
    integer, intent(in) :: mode
    type(Trapezoid), allocatable, intent(out) :: t(:)
    integer(int64) :: i, x, y, h
    allocate(t(max(n, 1_int64)))
    do i = 1, n
       if (mode >= 2) then
          x = rnd(-span, span); y = rnd(-span, span - 1)
       else
          x = rnd(0_int64, span); y = rnd(0_int64, span)
       end if
       h = rnd(1_int64, hmax)
       if (y + h > L30) h = max(1_int64, L30 - y)
       t(i)%y1 = int(y, int32); t(i)%y2 = int(y + h, int32)
       t(i)%l = rside(x, mode)
       t(i)%r = rside(min(x + rnd(0_int64, 1000_int64), L30), mode)
    end do
  end subroutine gen

  logical function same(a, b)
    type(Trapezoid), intent(in) :: a, b
    same = a%y1 == b%y1 .and. a%y2 == b%y2 .and. a%l%ax == b%l%ax .and. a%l%k == b%l%k .and. &
           a%l%dx == b%l%dx .and. a%l%dy == b%l%dy .and. a%r%ax == b%r%ax .and. a%r%k == b%r%k .and. &
           a%r%dx == b%r%dx .and. a%r%dy == b%r%dy
  end function same

  subroutine check(tag, ok)
    character(*), intent(in) :: tag
    logical, intent(in) :: ok
    if (.not. ok) then
       nfail = nfail + 1
       write(*, '(A,A)') 'FAIL ', tag
    end if
  end subroutine check

  !> encode t(1:n); check storage-order decode (multiset), canonical decode, window decode
  subroutine roundtrip(tag, t, n)
    character(*), intent(in) :: tag
    type(Trapezoid), intent(inout) :: t(:)
    integer(int64), intent(in) :: n
    type(CompactTrap) :: C
    type(TrapCold) :: Z
    type(Trapezoid), allocatable :: d(:), ref(:), w(:)
    integer(int64) :: i, m, nb, x1, y1, x2, y2, wx1, wy1, wx2, wy2, nref, iw
    integer :: st
    logical :: ok
    real(real64) :: t0, tenc, tdec
    integer :: md
    real(real64) :: bpt(2)
    ! forced shape-table (1) and inline (2) modes: storage-order decode is a permutation
    do md = 1, 2
       call CompactTrapEncode(t, n, C, st, mode=md)
       call check(tag // ' encode status (forced mode)', st == 0)
       if (st /= 0) return
       call CompactTrapDecode(C, d)
       allocate(ref(max(n, 1_int64)))
       if (n > 0) ref(1:n) = t(1:n)
       call CompactTrapCanonSort(ref, n)
       call CompactTrapCanonSort(d, n)
       ok = .true.
       do i = 1, n
          if (.not. same(d(i), ref(i))) ok = .false.
       end do
       call check(tag // ' decode (multiset, forced mode)', ok)
       bpt(md) = real(CompactTrapBytes(C), real64) / max(1_int64, n)
       deallocate(ref)
    end do
    t0 = omp_get_wtime()
    call CompactTrapEncode(t, n, C, st)
    tenc = omp_get_wtime() - t0
    call check(tag // ' encode status', st == 0)
    if (st /= 0) return
    call check(tag // ' n', C%n == n)
    ! storage order: a permutation of the input
    t0 = omp_get_wtime()
    call CompactTrapDecode(C, d)
    tdec = omp_get_wtime() - t0
    allocate(ref(max(n, 1_int64)))
    if (n > 0) ref(1:n) = t(1:n)
    call CompactTrapCanonSort(ref, n)
    call CompactTrapCanonSort(d, n)
    ok = .true.
    do i = 1, n
       if (.not. same(d(i), ref(i))) ok = .false.
    end do
    call check(tag // ' decode (multiset)', ok)
    ! canonical input -> canonical decode reproduces it record for record
    call CompactTrapEncode(ref, n, C, st)
    call check(tag // ' canonical flag', C%canonical)
    call CompactTrapDecode(C, d, canonical=.true.)
    ok = .true.
    do i = 1, n
       if (.not. same(d(i), ref(i))) ok = .false.
    end do
    call check(tag // ' decode (canonical order)', ok)
    ! windows: blocks whose MBR meets the window, filtered by exact piece MBR = brute force
    do iw = 1, 3
       if (n == 0) exit
       call trap_mbr(ref(rnd(1_int64, n)), wx1, wy1, wx2, wy2)
       wx1 = wx1 - rnd(0_int64, 5000_int64); wx2 = wx2 + rnd(0_int64, 5000_int64)
       wy1 = wy1 - rnd(0_int64, 5000_int64); wy2 = wy2 + rnd(0_int64, 5000_int64)
       call CompactTrapDecodeWindow(C, wx1, wy1, wx2, wy2, w, m)
       nref = 0
       do i = 1, n
          call trap_mbr(ref(i), x1, y1, x2, y2)
          if (x1 <= wx2 .and. x2 >= wx1 .and. y1 <= wy2 .and. y2 >= wy1) then
             nref = nref + 1; d(nref) = ref(i)
          end if
       end do
       ok = m == nref
       if (ok .and. m > 0) then
          call CompactTrapCanonSort(w, m)
          do i = 1, m
             if (.not. same(w(i), d(i))) ok = .false.
          end do
       end if
       call check(tag // ' window decode', ok)
    end do
    nb = CompactTrapBytes(C)
    call TrapColdEncode(ref, n, Z, st)
    write(*, '(100(g0,1x))') 'INFO ', tag, ' n=', n, &
         ' inline=', C%inline, ' slopes=', C%nslope, ' compact_B/trap=', real(nb, real64) / max(1_int64, n), &
         ' (shape=', bpt(1), ' inline=', bpt(2), ')', &
         ' zstd_B/trap=', real(TrapColdBytes(Z), real64) / max(1_int64, n), &
         ' enc_Mtps=', n / max(tenc, 1e-9_real64) / 1e6, ' dec_Mtps=', n / max(tdec, 1e-9_real64) / 1e6
    call TrapColdRelease(Z)
    call CompactTrapRelease(C)
  end subroutine roundtrip

  subroutine run_random(tag, n, span, hmax, mode)
    character(*), intent(in) :: tag
    integer(int64), intent(in) :: n, span, hmax
    integer, intent(in) :: mode
    type(Trapezoid), allocatable :: t(:)
    integer(int64) :: i
    call gen(n, span, hmax, mode, t)
    if (tag == 'dup_heavy') then                      ! many exact duplicates
       do i = 2, n, 3
          t(i) = t(i - 1)
       end do
    end if
    call roundtrip(tag, t, n)
  end subroutine run_random

  !> translated copies of a small cell: few shapes (the layout case)
  subroutine run_array(tag, nx, ny)
    character(*), intent(in) :: tag
    integer, intent(in) :: nx, ny
    type(Trapezoid), allocatable :: cell(:), t(:)
    integer(int64) :: nc, i, j, k, m
    nc = 40
    call gen(nc, 2000_int64, 300_int64, 0, cell)
    allocate(t(nc * nx * ny))
    m = 0
    do i = 0, nx - 1
       do j = 0, ny - 1
          do k = 1, nc
             m = m + 1
             t(m) = cell(k)
             t(m)%y1 = t(m)%y1 + int(j * 2600, int32); t(m)%y2 = t(m)%y2 + int(j * 2600, int32)
             t(m)%l%ax = t(m)%l%ax + int(i * 3100, int32); t(m)%r%ax = t(m)%r%ax + int(i * 3100, int32)
          end do
       end do
    end do
    call roundtrip(tag, t, m)
  end subroutine run_array

  subroutine run_range_reject()
    type(Trapezoid) :: t(2)
    type(CompactTrap) :: C
    integer :: st
    t(1)%y1 = -1073741823; t(1)%y2 = -1073741822
    t(1)%l = TrapSide(-2147483647_int32, 0_int32, 0_int32, 1_int32)
    t(1)%r = TrapSide(0_int32, 0_int32, 0_int32, 1_int32)
    t(2) = t(1); t(2)%l%ax = 2147483000_int32
    call CompactTrapEncode(t, 2_int64, C, st)
    call check('range reject (status 2)', st == 2)
  end subroutine run_range_reject

  !> TrapMergePolygons output is canonical; the compact round trip reproduces it exactly
  subroutine run_canonical_merge()
    integer(int64), parameter :: np = 3000
    integer(int64), allocatable :: poff(:), px(:), py(:)
    type(Trapezoid), allocatable :: t(:)
    type(TrapMergeStats) :: st
    integer(int64) :: i, cx, cy, a, b, ntrap
    integer :: status
    allocate(poff(np + 1), px(4 * np), py(4 * np))
    do i = 1, np                                       ! rotated rectangles (any angle)
       cx = rnd(0_int64, 200000_int64); cy = rnd(0_int64, 200000_int64)
       a = rnd(50_int64, 2000_int64); b = rnd(-600_int64, 600_int64)
       poff(i) = 4 * (i - 1) + 1
       px(4*i - 3) = cx;         py(4*i - 3) = cy
       px(4*i - 2) = cx + a;     py(4*i - 2) = cy + b
       px(4*i - 1) = cx + a - b / 3; py(4*i - 1) = cy + b + a / 3
       px(4*i)     = cx - b / 3; py(4*i)     = cy + a / 3
    end do
    poff(np + 1) = 4 * np + 1
    st = TrapMergeStats()
    call TrapMergePolygons(np, poff, px, py, t, ntrap, st, status)
    call check('merge status', status == 0 .and. st%anomalies == 0)
    call check('merge output is canonical (CompactTrapCanonSort = canon_sort)', CompactTrapIsCanonical(t, ntrap))
    call roundtrip('merge_rot_rects', t, ntrap)
  end subroutine run_canonical_merge

end program test_compact_trap
