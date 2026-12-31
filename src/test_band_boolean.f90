! File   : test_band_boolean.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: Randomised checks of the compressed any-angle path against the one-pass engine. Per case:
!   * OutlineStoreModule: the polygons of OutlineAppend/OutlineDecodeAll are the input polygons (as a
!     set, vertex by vertex), and OutlineTransform multiplies and rounds as defined;
!     OutlineRegroup keeps the polygons of a set that was appended in many parts
!   * BandBooleanModule: for OR, AND, NOT, XOR, B-A and any number of bands (down to a band per row) the
!     trapezoids are those of TrapBooleanPolygons, one by one; also TOP_POSITIVE of oriented polygons
!   * AnyAngleMorph / AnyAngleMorphPair of a layer in parts (AnyAngleSetBand > 0) and in one piece (0):
!     the same trapezoids
!   The operands hold rectangles, triangles, rotated rectangles, stars that cross themselves, slivers
!   as tall as the case, and shifted copies, so that edges are shared and pass close to vertices.
!   Without arguments the program runs itself once more with all packed blocks on disk, in the coders used there.
!   usage: test_band_boolean.exe [ncases] [seed]
program test_band_boolean
  use, intrinsic :: iso_fortran_env, only: int32, int64, real64
  use TrapezoidModule
  use TrapMergeModule
  use TrapCompactModule
  use OutlineStoreModule
  use BandBooleanModule
  use DesignModule, only: Layer, ClearLayer
  use AnyAngleOpsModule, only: AnyAngleSetBand, AnyAngleMorph, AnyAngleMorphPair, AnyAngleStoreTraps, AnyAngleLayerTraps
  implicit none
  integer, parameter :: NOP = 5
  integer(int32), parameter :: OPS(NOP) = [TOP_OR, TOP_AND, TOP_NOT, TOP_XOR, TOP_BNOTA]
  integer(int64), parameter :: sizes(5) = [12_int64, 40_int64, 300_int64, 5000_int64, 200000_int64]
  integer(int64), parameter :: parts(3) = [2_int64, 9_int64, 60_int64]
  type :: Polys
     integer(int64) :: n = 0, m = 0
     integer(int64), allocatable :: o(:), x(:), y(:)
  end type Polys
  type(Polys) :: A, B, none
  type(OutlineSet) :: SA, SB, SN
  type(TrapCold) :: R
  type(TrapList) :: res(NOP), one(1)
  type(TrapMergeStats) :: st
  type(BandBooleanStats) :: bs
  type(Trapezoid), allocatable :: t(:)
  integer :: ncase, seed, icase, nfail, k, s, q
  integer(int64) :: G, nb, bands_seen, traps_seen, off
  integer, allocatable :: sd(:)
  character(len=32) :: arg
  character(len=1024) :: arg_long
  ncase = 12; seed = 4711
  if (command_argument_count() >= 1) then
     call get_command_argument(1, arg); read(arg, *) ncase
  end if
  if (command_argument_count() >= 2) then
     call get_command_argument(2, arg); read(arg, *) seed
  end if
  call random_seed(size=k); allocate(sd(k)); sd = [(seed + 37*q, q = 1, k)]; call random_seed(put=sd)
  nfail = 0; bands_seen = 0; traps_seen = 0
  call reset(none)
  do icase = 1, ncase
     G = sizes(1 + mod(icase, 5))
     off = merge(1000000000_int64 - 4*G, 0_int64, mod(icase, 7) == 0)       ! near the coordinate limit
     call random_polys(A, G, merge(400_int64, 30_int64, mod(icase, 3) == 0), off)
     call random_polys(B, G, merge(300_int64, 20_int64, mod(icase, 3) == 0), off)
     call add_copies(B, A)
     call store(A, SA); call store(B, SB)
     call check_store(A, SA); call check_store(B, SB)
     call check_regroup(A)
     if (mod(icase, 2) == 0) then                                             ! else every band finds out itself
        call BandPrepare(SA, s); call BandPrepare(SB, k)
        if (s /= 0 .or. k /= 0) call bad('BandPrepare')
     end if
     call TrapBooleanPolygons(A%n, A%o, A%x, A%y, B%n, B%o, B%x, B%y, NOP, OPS, res, st, s)
     if (s /= 0 .or. st%anomalies /= 0) call bad('one pass')
     do k = 1, NOP
        do q = 1, 3
           nb = BandPlanCount(SA, SB, max(1_int64, (SA%nv + SB%nv)/parts(q)))
           if (q == 3 .and. G <= 40) nb = 2*G                               ! about one row per band
           call BandBoolean(SA, SB, OPS(k), nb, 4, R, bs, s)
           if (s /= 0 .or. bs%anomalies /= 0) call bad('band status')
           call same(R, res(k)%t, res(k)%n, 'band Boolean')
           bands_seen = bands_seen + bs%bands; traps_seen = traps_seen + res(k)%n
        end do
     end do
     call TrapMergePolygons(A%n, A%o, A%x, A%y, one(1)%t, one(1)%n, st, s, oriented=.true., op=TOP_POSITIVE)
     call BandBoolean(SA, SN, TOP_POSITIVE, BandPlanCount(SA, SN, max(1_int64, SA%nv/7)), 4, R, bs, s, .true.)
     if (s /= 0) call bad('oriented band status')
     call same(R, one(1)%t, one(1)%n, 'oriented')
     if (mod(icase, 4) == 0 .and. off == 0) call check_morph(res(1)%t, res(1)%n)
  end do
  write(*, '(A,I0,A,I0,A,I0,A,I0)') 'test_band_boolean: cases=', ncase, ' bands=', bands_seen, ' traps=', traps_seen, &
       ' failures=', nfail
  if (command_argument_count() == 0) then
     call get_command_argument(0, arg_long)
     call execute_command_line('MAGPARSER_COLD_RAM_GB=0 "'//trim(arg_long)//'" 12 815', exitstat=s)
     if (s /= 0) nfail = nfail + 1
  end if
  if (nfail /= 0) error stop 1

contains

  subroutine check_regroup(P)
    type(Polys), intent(in) :: P
    type(OutlineSet) :: S
    type(Polys) :: Q
    integer(int64) :: i, m, a, b
    integer :: s1, flat
    m = max(1_int64, P%n/9)
    do flat = 0, 2                                    ! 1: all polygons begin on one row; 2: on one column too
       Q = P
       do i = 1, P%n
          a = P%o(i); b = P%o(i + 1) - 1
          if (flat >= 1 .and. b >= a) Q%y(a:b) = P%y(a:b) - minval(P%y(a:b))
          if (flat == 2 .and. b >= a) Q%x(a:b) = P%x(a:b) - minval(P%x(a:b))
       end do
       do i = 0, P%n - 1, m
          a = P%o(i + 1); b = min(P%n, i + m)
          call OutlineAppend(S, b - i, P%o(i + 1:b + 1) - a + 1, Q%x(a:P%o(b + 1) - 1), Q%y(a:P%o(b + 1) - 1), s1, &
               quick=flat == 1)
          if (s1 /= 0) call bad('OutlineAppend of a part')
       end do
       call OutlineRegroup(S, 100_int64, s1)
       if (s1 /= 0) call bad('OutlineRegroup')
       if (S%np /= P%n .or. S%nv /= P%m) call bad('OutlineRegroup: counts')
       call check_store(Q, S)
       call OutlineRelease(S)
    end do
  end subroutine check_regroup

  subroutine bad(what)
    character(len=*), intent(in) :: what
    nfail = nfail + 1
    if (nfail <= 20) write(*, '(A,A,A,I0)') 'FAIL ', what, ' case=', icase
  end subroutine bad

  integer(int64) function irand(lo, hi)
    integer(int64), intent(in) :: lo, hi
    real(real64) :: u
    call random_number(u)
    irand = lo + min(hi - lo, int(u*real(hi - lo + 1, real64), int64))
  end function irand

  subroutine reset(P)
    type(Polys), intent(inout) :: P
    if (allocated(P%o)) deallocate(P%o, P%x, P%y)
    allocate(P%o(4096), P%x(65536), P%y(65536))
    P%n = 0; P%m = 0; P%o(1) = 1
  end subroutine reset

  subroutine add(P, x, y)
    type(Polys), intent(inout) :: P
    integer(int64), intent(in) :: x(:), y(:)
    integer(int64) :: k
    k = size(x)
    P%x(P%m + 1:P%m + k) = x; P%y(P%m + 1:P%m + k) = y
    P%m = P%m + k; P%n = P%n + 1; P%o(P%n + 1) = P%m + 1
  end subroutine add

  subroutine random_polys(P, G, np, off)
    type(Polys), intent(inout) :: P
    integer(int64), intent(in) :: G, np, off
    integer(int64) :: i, j, x, y, w, h, m, vx(12), vy(12), sz
    real(real64) :: a, rr
    call reset(P)
    sz = max(3_int64, G/6)
    do i = 1, irand(1_int64, np)
       x = off + irand(0_int64, G); y = off + irand(0_int64, G); w = irand(1_int64, sz); h = irand(1_int64, sz)
       select case (irand(1_int64, 6_int64))
       case (1); call add(P, [x, x + w, x + w, x], [y, y, y + h, y + h])
       case (2); call add(P, [x, x + w, x + irand(-sz, sz)], [y, y + irand(-sz, sz), y + h])
       case (3); call add(P, [x, x + w, x + w - h, x - h], [y, y + h, y + h + w, y + w])
       case (4)
          m = irand(5_int64, 12_int64)
          do j = 1, m
             call random_number(a); call random_number(rr)
             vx(j) = x + nint(rr*sz*cos(6.2831853_real64*a), int64); vy(j) = y + nint(rr*sz*sin(6.2831853_real64*a), int64)
          end do
          call add(P, vx(1:m), vy(1:m))
       case (5); call add(P, [x, x + 1, x + w + 1, x + w], [off, off, off + G, off + G])
       case (6); call add(P, [off, off + G, off + G], [y, y + h, y + h + 1])
       end select
    end do
  end subroutine random_polys

  subroutine add_copies(P, Q)
    type(Polys), intent(inout) :: P
    type(Polys), intent(in) :: Q
    integer(int64) :: i, a, b, dx, dy
    do i = 1, Q%n, 3
       a = Q%o(i); b = Q%o(i + 1) - 1
       dx = irand(-1_int64, 1_int64); dy = irand(-1_int64, 1_int64)
       call add(P, Q%x(a:b) + dx, Q%y(a:b) + dy)
    end do
  end subroutine add_copies

  !> In two parts, as a loader does.
  subroutine store(P, S)
    type(Polys), intent(in) :: P
    type(OutlineSet), intent(inout) :: S
    integer(int64) :: h, a
    integer :: s1, s2
    call OutlineRelease(S)
    h = P%n/2; a = P%o(h + 1)
    call OutlineAppend(S, h, P%o, P%x, P%y, s1)
    call OutlineAppend(S, P%n - h, P%o(h + 1:P%n + 1) - a + 1, P%x(a:P%m), P%y(a:P%m), s2)
    if (s1 /= 0 .or. s2 /= 0) call bad('OutlineAppend')
  end subroutine store

  !> The number of polygons, and a sum over the polygons of a hash of their vertices, of the set and of
  !> its magnified and rounded forms.
  subroutine check_store(P, S)
    type(Polys), intent(in) :: P
    type(OutlineSet), intent(in) :: S
    type(OutlineSet) :: T
    integer(int64), allocatable :: x(:), y(:)
    integer(int64) :: i
    integer :: s1
    if (poly_sum(P%n, P%o, P%x, P%y) /= set_sum(S)) call bad('outline store')
    allocate(x(P%m), y(P%m))
    s1 = 0
    if (maxval(P%x(1:P%m)) < 500000000) call OutlineTransform(S, 4_int64, 1_int64, T, s1)   ! must stay in 32 bits
    if (T%np > 0 .and. s1 == 0) s1 = merge(0, 1, poly_sum(P%n, P%o, 4*P%x(1:P%m), 4*P%y(1:P%m)) == set_sum(T))
    if (s1 /= 0) call bad('outline magnification')
    call OutlineTransform(S, 1_int64, 8_int64, T, s1)
    do i = 1, P%m
       x(i) = floor(real(P%x(i) + 4, real64)/8.0_real64, int64); y(i) = floor(real(P%y(i) + 4, real64)/8.0_real64, int64)
    end do
    if (s1 /= 0 .or. poly_sum(P%n, P%o, x, y) /= set_sum(T)) call bad('outline rounding')
  end subroutine check_store

  integer(int64) function set_sum(S)
    type(OutlineSet), intent(in) :: S
    integer(int64), allocatable :: o(:), x(:), y(:)
    integer(int64) :: n
    integer :: s1
    call OutlineDecodeAll(S, n, o, x, y, s1)
    set_sum = -1
    if (s1 == 0) set_sum = poly_sum(n, o, x, y)
  end function set_sum

  integer(int64) function poly_sum(n, o, x, y) result(h)
    integer(int64), intent(in) :: n, o(:), x(:), y(:)
    integer(int64), parameter :: M = 2147483629_int64
    integer(int64) :: i, j, u
    h = n
    do i = 1, n
       u = o(i + 1) - o(i)
       do j = o(i), o(i + 1) - 1
          u = modulo(u*48271 + modulo(x(j), M), M); u = modulo(u*40692 + modulo(y(j), M), M)
       end do
       h = h + u
    end do
  end function poly_sum

  subroutine same(R, t0, n0, what)
    type(TrapCold), intent(in) :: R
    type(Trapezoid), intent(in) :: t0(:)
    integer(int64), intent(in) :: n0
    character(len=*), intent(in) :: what
    integer :: s1
    if (R%n /= n0) then
       call bad(what//' count'); return
    end if
    if (n0 == 0) return
    call TrapColdDecode(R, t, s1)
    if (s1 /= 0 .or. .not. equal(t, t0, n0)) call bad(what)
  end subroutine same

  logical function equal(a, b, n)
    type(Trapezoid), intent(in) :: a(:), b(:)
    integer(int64), intent(in) :: n
    integer(int64) :: i
    equal = .false.
    do i = 1, n
       if (any(transfer(a(i), [0_int32]) /= transfer(b(i), [0_int32]))) return
    end do
    equal = .true.
  end function equal

  subroutine check_morph(t0, n0)
    type(Trapezoid), intent(in) :: t0(:)
    integer(int64), intent(in) :: n0
    type(Layer), target :: L, P, W
    type(Trapezoid), allocatable :: tp(:), tw(:)
    integer(int64) :: np, nw, d
    integer :: m, s1, s2
    if (n0 == 0) return
    d = max(2_int64, G/60)
    do m = 1, 5
       call AnyAngleStoreTraps(L, t0, n0)
       call AnyAngleSetBand(60_int64); call morph(L, P, m, d, s1)
       call AnyAngleStoreTraps(L, t0, n0)
       call AnyAngleSetBand(0_int64); call morph(L, W, m, d, s2)
       if (s1 /= 0 .or. s2 /= 0) then
          call bad('morph status'); cycle
       end if
       call AnyAngleLayerTraps(P, tp, np, s1); call AnyAngleLayerTraps(W, tw, nw, s2)
       if (s1 /= 0 .or. s2 /= 0 .or. np /= nw) then
          call bad('morph count')
       else if (np > 0) then
          if (.not. equal(tp, tw, np)) call bad('morph')
       end if
       call ClearLayer(P); call ClearLayer(W)
    end do
    call ClearLayer(L)
  end subroutine check_morph

  subroutine morph(L, O, m, d, s1)
    type(Layer), intent(inout), target :: L, O
    integer, intent(in) :: m
    integer(int64), intent(in) :: d
    integer, intent(out) :: s1
    select case (m)
    case (1); call AnyAngleMorph(L, O, d, d, d, d, .false., s1)
    case (2); call AnyAngleMorph(L, O, d, d, d, d, .true., s1)
    case (3); call AnyAngleMorph(L, O, d, 2*d, 0_int64, d + 1, .true., s1)
    case (4); call AnyAngleMorphPair(L, O, d, .false., s1)
    case (5); call AnyAngleMorphPair(L, O, d, .true., s1)
    end select
  end subroutine morph
end program test_band_boolean
