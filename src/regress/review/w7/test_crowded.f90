! File   : test_crowded.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: Layouts that crowd one cell of the any-angle engine's grids. Prints per case the number
!          of polygons, the canonical result (count, order-independent hash, exact 2A), the PNUM
!          polygon count and the time.        test_crowded.exe [n]        (default 2000)
!          With no argument: n = 1000 and 4000. Fails when a hash for 1000 differs from the one of the
!          engine that tests all pairs (EXPECT), or when the time grows like n**2.
program test_crowded
  use, intrinsic :: iso_fortran_env, only: int32, int64, real64
  use omp_lib
  use TrapezoidModule
  use TrapMergeModule
  use TrapPNumModule
  use SlabPairsModule
  implicit none
  integer, parameter :: NCASE = 8
  character(len=12), parameter :: NAMES(NCASE) = [character(len=12) :: 'cluster', 'bundle', 'collinear', 'fan', &
       'comb', 'comb_bowtie', 'random', 'random45']
  integer(int64), parameter :: EXPECT(NCASE) = [int(z'0000047C0CBCCADA', int64), int(z'000001EEA94696FA', int64), &
       int(z'00000001E8F1FBCF', int64), int(z'000003F2ACD93DF5', int64), int(z'00000204AD359D80', int64), &
       int(z'000002044F177036', int64), int(z'0000012EFDEBE801', int64), int(z'0000003DBDC06AC0', int64)]
  integer(int64), allocatable, save :: off(:), px(:), py(:)
  integer(int64), save :: np = 0
  character(len=32) :: arg
  integer(int64) :: n
  integer :: c, bad
  real(real64) :: t1, t2, t3
  bad = 0
  if (command_argument_count() > 0) then
     call get_command_argument(1, arg); read(arg, *) n
     if (command_argument_count() > 1) then               ! n case
        call get_command_argument(2, arg); read(arg, *) c
        call run(c, n, t1)
     else
        do c = 1, NCASE
           call run(c, n, t1)
        end do
     end if
     stop
  end if
  do c = 1, NCASE
     call run(c, 1000_int64, t1, EXPECT(c))
     if (c >= 7) cycle                                  ! crossings grow like n**2 there
     call run(c, 4000_int64, t2)
     ! 4 x the input: linear 4, n log n about 5, quadratic 16. Cells below K_CROWDED are compared
     ! pair by pair, so small inputs grow faster until the cells are full. Repeat before failing.
     if (t2 > 0.5_real64 .and. t2 > 11*t1) then
        call run(c, 1000_int64, t3); t1 = max(t1, t3)
        call run(c, 4000_int64, t3); t2 = min(t2, t3)
     end if
     if (t2 > 0.5_real64 .and. t2 > 13*t1) then
        write(*, '(3a,f0.1,a)') 'FAIL ', trim(NAMES(c)), ': 4 x the polygons take ', t2/t1, ' x the time'
        bad = bad + 1
     end if
  end do
  do c = 1, 60
     call check_slabs(c, bad)
  end do
  if (bad > 0) error stop 1
  write(*, '(a)') 'test_crowded: PASS'
contains
  subroutine run(c, n, t, want)
    integer(int64), intent(in), optional :: want
    integer, intent(in) :: c
    integer(int64), intent(in) :: n
    real(real64), intent(out) :: t
    type(Trapezoid), allocatable :: tr(:)
    type(TrapMergeStats) :: st
    type(TrapPolys) :: P
    integer(int64) :: nt, i, h, a2
    integer :: status
    call make(c, n)
    t = omp_get_wtime()
    call TrapMergePolygons(np, off, px, py, tr, nt, st, status)
    call TrapPNum(tr, nt, P)
    t = omp_get_wtime() - t
    h = 0; a2 = sum(P%area2(1:P%np))
    do i = 1, nt
       h = h + trap_hash(tr(i))
    end do
    write(*, '(a,2(1x,i0),a,i0,a,z16.16,a,i0,a,i0,a,i0,a,i0,a,f0.3)') NAMES(c), n, np, ' traps=', nt, ' hash=', h, &
         ' area2=', a2, ' polys=', P%np, ' crossings=', st%crossings, ' anomalies=', st%anomalies + status, ' t=', t
    if (st%anomalies + status + P%anomalies /= 0) bad = bad + 1
    if (present(want)) then
       if (h /= want) then
          write(*, '(3a,z16.16)') 'FAIL ', trim(NAMES(c)), ': expected hash ', want
          bad = bad + 1
       end if
    end if
  end subroutine run

  !> SlabCrossings and SlabHits against all pairs, on random segments without overlaps on a line.
  !> Small extents give many common ends, touches, and crossings on rows and half rows.
  subroutine check_slabs(seed, bad)
    integer, intent(in) :: seed
    integer, intent(inout) :: bad
    integer(int64), parameter :: NMAX = 160, NPIX = 200, K31 = 2147483648_int64
    integer(int64) :: x1(NMAX), y1(NMAX), x2(NMAX), y2(NMAX), hx(NPIX), hy(NPIX), state, w, h, i, j, n, t
    integer(int64) :: fx, fy, row, key, nc, ni, nt, mc, mi, x0, y0, s
    integer(int32) :: reg(NMAX), hot(NPIX)
    integer :: r
    type(I64Buf) :: a, b
    type(SlabCell) :: cell
    state = 777 + 1000*seed; w = 6 + 5*seed; h = 4 + 4*mod(seed, 13); n = 0
    do while (n < NMAX)
       n = n + 1
       x1(n) = rnd(state, w); y1(n) = rnd(state, h); x2(n) = rnd(state, w); y2(n) = rnd(state, h)
       if (y1(n) > y2(n) .or. (y1(n) == y2(n) .and. x1(n) > x2(n))) then
          t = x1(n); x1(n) = x2(n); x2(n) = t; t = y1(n); y1(n) = y2(n); y2(n) = t
       end if
       if (x1(n) == x2(n) .and. y1(n) == y2(n)) then
          n = n - 1; cycle
       end if
       do j = 1, n - 1
          if ((x2(n) - x1(n))*(y2(j) - y1(j)) /= (y2(n) - y1(n))*(x2(j) - x1(j))) cycle
          if ((x1(j) - x1(n))*(y2(n) - y1(n)) /= (y1(j) - y1(n))*(x2(n) - x1(n))) cycle
          exit                                          ! on one line: leave it out
       end do
       if (j < n) n = n - 1
       state = state + 1
       if (n >= 40 .and. mod(state, 50_int64) == 0) exit
    end do
    reg(1:n) = [(int(i, int32), i = 1, n)]
    do i = 1, NPIX
       hx(i) = rnd(state, w); hy(i) = rnd(state, h); hot(i) = int(i, int32)
    end do
    x0 = w/4; y0 = h/4; s = max(w, h)/2                 ! the cell: only part of the segments' box
    call SlabInit(cell, x1, y1, x2, y2, reg(1:n), x0, y0, s)
    nc = 0; ni = 0; nt = 0; mc = 0; mi = 0
    call SlabCrossings(cell, a, nc, ni, nt)
    do i = 1, n - 1
       do j = i + 1, n
          call cross_point(x1(i), y1(i), x2(i), y2(i), x1(j), y1(j), x2(j), y2(j), r, fx, fy, row, key)
          if (r < 2 .or. fx < x0 .or. fx >= x0 + s .or. fy < y0 .or. fy >= y0 + s) cycle
          mc = mc + 1; if (r == 3) mi = mi + 1
          call buf_push(b, key)
       end do
    end do
    if (nc /= mc .or. ni /= mi .or. .not. same_set(a, b)) then
       write(*, '(a,i0,4(1x,i0))') 'FAIL slab crossings, seed ', seed, nc, mc, ni, mi
       bad = bad + 1
    end if
    a%n = 0; b%n = 0
    do i = 1, NPIX                                      ! pixels of the cell only
       if (hx(i) < x0 .or. hx(i) >= x0 + s .or. hy(i) < y0 .or. hy(i) >= y0 + s) hot(i) = 0
    end do
    call SlabHits(cell, hx, hy, pack(hot, hot > 0), a)
    do i = 1, n
       do j = 1, NPIX
          if (hot(j) == 0) cycle
          if (edge_hits_pixel(x1(i), y1(i), x2(i), y2(i), hx(j), hy(j))) call buf_push(b, i*K31 + j)
       end do
    end do
    if (.not. same_set(a, b)) then
       write(*, '(a,i0,2(1x,i0))') 'FAIL slab hits, seed ', seed, a%n, b%n
       bad = bad + 1
    end if
  end subroutine check_slabs

  logical function same_set(a, b)
    type(I64Buf), intent(inout) :: a, b
    integer(int64), allocatable :: d(:)
    same_set = a%n == b%n
    if (.not. same_set .or. a%n == 0) return
    allocate(d(a%n), source=0_int64)
    call sort_by_key(a%v, d, a%n); call sort_by_key(b%v, d, b%n)
    same_set = all(a%v(1:a%n) == b%v(1:b%n))
  end function same_set

  subroutine start(npoly, nv)
    integer(int64), intent(in) :: npoly, nv
    if (allocated(off)) deallocate(off, px, py)
    allocate(off(npoly + 1), px(nv), py(nv))
    np = 0; off(1) = 1
  end subroutine start

  subroutine poly(x, y)
    integer(int64), intent(in) :: x(:), y(:)
    integer(int64) :: a, m
    m = size(x); a = off(np + 1)
    px(a:a + m - 1) = x; py(a:a + m - 1) = y
    np = np + 1; off(np + 1) = a + m
  end subroutine poly

  subroutine make(c, n)
    integer, intent(in) :: c
    integer(int64), intent(in) :: n
    integer(int64) :: i, x, y, m, k, s
    select case (c)
    case (1)                                            ! small diamonds in one corner of a wide layout
       call start(n + 1, 4*n + 4)
       m = nint(sqrt(real(n, real64)), int64)
       do i = 0, n - 1
          x = 30*mod(i, m) + mod(7*i, 11_int64); y = 30*(i/m) + mod(5*i, 13_int64)
          call poly([x, x + 14, x, x - 14], [y - 13, y, y + 15, y])
       end do
       call poly([900000000_int64, 900000040_int64, 900000000_int64, 900000000_int64], &
                 [900000000_int64, 900000000_int64, 900000040_int64, 900000040_int64])
    case (2)                                            ! long parallel strips, 45 degrees
       call start(n + 1, 4*n + 4)
       do i = 0, n - 1
          x = 6*i
          call poly([x, x + 3, x + 3 + 40*n, x + 40*n], [-x, -x, 40*n - x, 40*n - x])
       end do
       call poly([0_int64, 9_int64, 0_int64], [900000000_int64, 900000000_int64, 900000009_int64])
    case (3)                                            ! parallelograms that overlap along one line
       call start(n, 4*n)
       do i = 0, n - 1
          k = 3*i; s = 3*n
          call poly([k, k + 2*s, k + 2*s - 50, k - 50], [2*k, 2*(k + 2*s), 2*(k + 2*s) + 30, 2*k + 30])
       end do
    case (4)                                            ! triangles with one common corner
       call start(n, 3*n)
       do i = 0, n - 1
          call poly([0_int64, 100000000_int64, 100000000_int64], [0_int64, 1000*i, 1000*i + 500])
       end do
    case (5, 6)                                         ! one polygon with n long teeth
       call start(1_int64, 4*n + 6)
       m = 0; s = 40*n
       do i = 0, n - 1
          x = 8*i
          px(m + 1:m + 4) = [x, x + 1, x + 4, x + 5]; py(m + 1:m + 4) = [0_int64, s, s, 0_int64]
          m = m + 4
       end do
       if (c == 6) then                                 ! close through a bow-tie
          px(m + 1:m + 4) = [8*n, 8*n + 60, 8*n, 8*n + 60]; py(m + 1:m + 4) = [0_int64, 0_int64, 50_int64, 50_int64]
          m = m + 4
       end if
       px(m + 1:m + 2) = [8*n + 60, 0_int64]; py(m + 1:m + 2) = -100_int64
       np = 1; off(2) = m + 3
    case (7, 8)                                         ! random triangles / octilinear shapes, one far away
       call start(n + 1, 4*n + 4)
       m = 12345
       do i = 1, n
          x = rnd(m, 1500_int64); y = rnd(m, 1500_int64); k = 8 + rnd(m, 300_int64); s = 8 + rnd(m, 300_int64)
          if (c == 7) then
             call poly([x, x + k, x + rnd(m, 400_int64) - 200], [y, y + rnd(m, 20_int64), y + s])
          else if (mod(i, 2_int64) == 0) then
             call poly([x, x + k, x + k, x], [y, y, y + s, y + s])
          else
             call poly([x, x + k, x, x - k], [y - k, y, y + k, y])
          end if
       end do
       call poly([900000000_int64, 900000040_int64, 900000000_int64], [900000000_int64, 900000000_int64, 900000040_int64])
    end select
  end subroutine make

  integer(int64) function rnd(state, m)
    integer(int64), intent(inout) :: state
    integer(int64), intent(in) :: m
    state = mod(state*48271_int64, 2147483647_int64)
    rnd = mod(state/7, m)
  end function rnd
end program test_crowded
