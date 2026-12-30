! File   : trap_compact.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: lossless cold (compressed) form of a trapezoid set, the any-angle counterpart of the
!          compact box layers: idle trapezoid layers are encoded when the expanded working set
!          exceeds MAGPARSER_COMPACT_BUDGET_GB and decoded on next use.
!
! Encoding, per chunk of K_TC_CHUNK trapezoids (chunks are independent -> OpenMP parallel):
!   10 int32 columns  dy1 = y1 - y1(prev), h = y2 - y1, dlax = l%ax - l%ax(prev), l%k, l%dx, l%dy,
!                     w = r%ax - l%ax, r%k, r%dx, r%dy        (zigzag mapped)
!   byte-plane shuffle (4 planes per column) and zstd (level MAGPARSER_TC_LEVEL, default 1).
! Canonical trapezoid sets come out of the sweep in y order with shared side lines, so the
! deltas and repeated slopes compress well. Round trip is bit exact.
!
! A set can also be put together from chunks of any size (TrapColdJoin): a banded Boolean encodes each
! band when it is done and never holds the whole result expanded. Readers that need one pass over
! the trapezoids take them chunk by chunk (TrapColdChunkRange, TrapColdChunkGet).
module TrapCompactModule
  use iso_fortran_env, only: int8, int32, int64, real64
  use iso_c_binding
  use TrapezoidModule, only: Trapezoid
  implicit none
  private

  integer(int64), parameter :: K_TC_CHUNK = 262144_int64
  integer, parameter :: K_TC_COLS = 10

  !> Compressed trapezoid set: chunk c occupies buf(off(c)+1 : off(c+1)) and holds the trapezoids
  !> cbeg(c)+1 .. cbeg(c+1); without cbeg every chunk but the last has K_TC_CHUNK trapezoids.
  type, public :: TrapCold
     integer(int64) :: n = 0, nch = 0
     integer(int64), allocatable :: off(:)
     integer(int8), allocatable :: buf(:)
     integer(int64), allocatable :: cbeg(:)
  end type TrapCold

  !> One encoded chunk on its own (n trapezoids).
  type, public :: TrapPack
     integer(int64) :: n = 0
     integer(int8), allocatable :: b(:)
  end type TrapPack

  public :: TrapColdEncode, TrapColdDecode, TrapColdRelease, TrapColdBytes, TrapColdMove
  public :: TrapPackEncode, TrapPackDecode, TrapColdJoin, TrapColdChunkRange, TrapColdChunkGet
  public :: PlanesPack, PlanesUnpack

  !> Trapezoids per chunk of a cold layer: small enough that a reader can hold one per thread.
  integer(int64), parameter, public :: K_TC_LAYER_CHUNK = 65536_int64

  interface
     function ZSTD_compressBound(n) bind(c, name='ZSTD_compressBound')
       import :: c_size_t
       integer(c_size_t), value :: n
       integer(c_size_t) :: ZSTD_compressBound
     end function ZSTD_compressBound
     function ZSTD_compress(dst, cap, src, n, lev) bind(c, name='ZSTD_compress')
       import :: c_ptr, c_size_t, c_int
       type(c_ptr), value :: dst, src
       integer(c_size_t), value :: cap, n
       integer(c_int), value :: lev
       integer(c_size_t) :: ZSTD_compress
     end function ZSTD_compress
     function ZSTD_decompress(dst, cap, src, n) bind(c, name='ZSTD_decompress')
       import :: c_ptr, c_size_t
       type(c_ptr), value :: dst, src
       integer(c_size_t), value :: cap, n
       integer(c_size_t) :: ZSTD_decompress
     end function ZSTD_decompress
     function ZSTD_isError(code) bind(c, name='ZSTD_isError')
       import :: c_size_t, c_int
       integer(c_size_t), value :: code
       integer(c_int) :: ZSTD_isError
     end function ZSTD_isError
  end interface

contains

  pure elemental integer(int32) function zz(v)
    integer(int32), intent(in) :: v
    zz = ieor(ishft(v, 1), ishft(v, -31) * (-1_int32))   ! (v << 1) ^ (v >> 31), arithmetic
  end function zz

  pure elemental integer(int32) function unzz(u)
    integer(int32), intent(in) :: u
    unzz = ieor(ishft(u, -1), -iand(u, 1_int32))
  end function unzz

  integer(int64) function TrapColdBytes(C)
    type(TrapCold), intent(in) :: C
    TrapColdBytes = 0
    if (allocated(C%buf)) TrapColdBytes = size(C%buf, kind=int64)
  end function TrapColdBytes

  subroutine TrapColdRelease(C)
    type(TrapCold), intent(inout) :: C
    if (allocated(C%off)) deallocate(C%off)
    if (allocated(C%buf)) deallocate(C%buf)
    if (allocated(C%cbeg)) deallocate(C%cbeg)
    C%n = 0; C%nch = 0
  end subroutine TrapColdRelease

  subroutine TrapColdMove(from, to)
    type(TrapCold), intent(inout) :: from, to
    call TrapColdRelease(to)
    to%n = from%n; to%nch = from%nch
    call move_alloc(from%off, to%off); call move_alloc(from%buf, to%buf)
    call move_alloc(from%cbeg, to%cbeg)
    from%n = 0; from%nch = 0
  end subroutine TrapColdMove

  integer function tc_level()
    character(len=8) :: v
    integer :: ln, ist, lv
    tc_level = 1
    call get_environment_variable('MAGPARSER_TC_LEVEL', v, ln, ist)
    if (ist == 0 .and. ln > 0) then
       read(v, *, iostat=ist) lv
       if (ist == 0) tc_level = max(1, min(19, lv))
    end if
  end function tc_level

  !> status: 0 ok, 1 zstd error (C released). chunk (optional): trapezoids per chunk.
  subroutine TrapColdEncode(t, n, C, status, chunk)
    type(Trapezoid), intent(in) :: t(:)
    integer(int64), intent(in) :: n
    type(TrapCold), intent(inout) :: C
    integer, intent(out) :: status
    integer(int64), intent(in), optional :: chunk
    type(TrapPack), allocatable :: out(:)
    integer(int64) :: nch, j, c0, sz
    integer :: st, s1
    call TrapColdRelease(C)
    sz = K_TC_CHUNK
    if (present(chunk)) sz = chunk
    nch = (n + sz - 1) / sz
    allocate(out(nch))
    st = 0
    !$omp parallel do schedule(dynamic, 1) private(c0, s1) reduction(max:st)
    do j = 1, nch
       c0 = (j - 1) * sz
       call TrapPackEncode(t(c0 + 1:min(n, c0 + sz)), min(sz, n - c0), out(j), s1)
       st = max(st, s1)
    end do
    !$omp end parallel do
    status = st
    if (st /= 0) return
    call TrapColdJoin(out, nch, C)
    if (sz == K_TC_CHUNK) deallocate(C%cbeg)
  end subroutine TrapColdEncode

  !> C = the chunks p(1:np) one after the other; empty ones are left out. p is released.
  subroutine TrapColdJoin(p, np, C)
    type(TrapPack), intent(inout) :: p(:)
    integer(int64), intent(in) :: np
    type(TrapCold), intent(inout) :: C
    integer(int64) :: j, m
    integer(int64), allocatable :: src(:)
    call TrapColdRelease(C)
    allocate(C%off(np + 1), C%cbeg(np + 1), src(np))
    m = 0
    C%off(1) = 0; C%cbeg(1) = 0
    do j = 1, np
       if (p(j)%n == 0) cycle
       m = m + 1; src(m) = j
       C%off(m + 1) = C%off(m) + size(p(j)%b, kind=int64)
       C%cbeg(m + 1) = C%cbeg(m) + p(j)%n
    end do
    C%nch = m; C%n = C%cbeg(m + 1)
    allocate(C%buf(max(1_int64, C%off(m + 1))))
    !$omp parallel do schedule(dynamic, 1)
    do j = 1, m
       C%buf(C%off(j) + 1:C%off(j + 1)) = p(src(j))%b
       deallocate(p(src(j))%b)
    end do
    !$omp end parallel do
  end subroutine TrapColdJoin

  !> t is (re)allocated to C%n. status: 0 ok, 1 zstd error / size mismatch.
  subroutine TrapColdDecode(C, t, status)
    type(TrapCold), intent(in) :: C
    type(Trapezoid), allocatable, intent(inout) :: t(:)
    integer, intent(out) :: status
    integer(int64) :: j, c0, m
    integer :: st, s1
    if (allocated(t)) deallocate(t)
    allocate(t(max(1_int64, C%n)))
    st = 0
    !$omp parallel do schedule(dynamic, 1) private(c0, m, s1) reduction(max:st)
    do j = 1, C%nch
       call TrapColdChunkRange(C, j, c0, m)
       call decode_bytes(C%buf(C%off(j) + 1:C%off(j + 1)), t(c0 + 1:c0 + m), m, s1)
       st = max(st, s1)
    end do
    !$omp end parallel do
    status = st
  end subroutine TrapColdDecode

  !> Chunk j holds the trapezoids c0+1 .. c0+m of the set.
  pure subroutine TrapColdChunkRange(C, j, c0, m)
    type(TrapCold), intent(in) :: C
    integer(int64), intent(in) :: j
    integer(int64), intent(out) :: c0, m
    if (allocated(C%cbeg)) then
       c0 = C%cbeg(j); m = C%cbeg(j + 1) - c0
    else
       c0 = (j - 1) * K_TC_CHUNK; m = min(K_TC_CHUNK, C%n - c0)
    end if
  end subroutine TrapColdChunkRange

  !> Trapezoids of chunk j in t(1:m); t is grown when it is too small.
  subroutine TrapColdChunkGet(C, j, t, m, status)
    type(TrapCold), intent(in) :: C
    integer(int64), intent(in) :: j
    type(Trapezoid), allocatable, intent(inout) :: t(:)
    integer(int64), intent(out) :: m
    integer, intent(out) :: status
    integer(int64) :: c0
    call TrapColdChunkRange(C, j, c0, m)
    call fit(t, m)
    call decode_bytes(C%buf(C%off(j) + 1:C%off(j + 1)), t, m, status)
  end subroutine TrapColdChunkGet

  subroutine fit(t, m)
    type(Trapezoid), allocatable, intent(inout) :: t(:)
    integer(int64), intent(in) :: m
    if (allocated(t)) then
       if (size(t, kind=int64) >= m) return
       deallocate(t)
    end if
    allocate(t(max(1_int64, m)))
  end subroutine fit

  !> One chunk: t(1:n) -> p. status: 0 ok, 1 zstd error.
  subroutine TrapPackEncode(t, n, p, status)
    type(Trapezoid), intent(in) :: t(:)
    integer(int64), intent(in) :: n
    type(TrapPack), intent(inout) :: p
    integer, intent(out) :: status
    integer(int32), allocatable :: col(:)
    integer(int64) :: i, m
    m = n; p%n = n
    status = 0
    if (n == 0) return
    allocate(col(m * K_TC_COLS))
    do i = 1, m
       if (i == 1) then
          col(i) = t(i)%y1; col(2*m + i) = t(i)%l%ax
       else
          col(i) = t(i)%y1 - t(i - 1)%y1; col(2*m + i) = t(i)%l%ax - t(i - 1)%l%ax
       end if
       col(m + i) = t(i)%y2 - t(i)%y1
       col(3*m + i) = t(i)%l%k; col(4*m + i) = t(i)%l%dx; col(5*m + i) = t(i)%l%dy
       col(6*m + i) = t(i)%r%ax - t(i)%l%ax
       col(7*m + i) = t(i)%r%k; col(8*m + i) = t(i)%r%dx; col(9*m + i) = t(i)%r%dy
    end do
    call PlanesPack(col, m * K_TC_COLS, p%b, status)
  end subroutine TrapPackEncode

  !> The trapezoids of p in t(1:p%n); t is grown when it is too small.
  subroutine TrapPackDecode(p, t, status)
    type(TrapPack), intent(in) :: p
    type(Trapezoid), allocatable, intent(inout) :: t(:)
    integer, intent(out) :: status
    call fit(t, p%n)
    status = 0
    if (p%n > 0) call decode_bytes(p%b, t, p%n, status)
  end subroutine TrapPackDecode

  subroutine decode_bytes(b, t, m, status)
    integer(int8), intent(in), contiguous :: b(:)
    type(Trapezoid), intent(inout) :: t(:)
    integer(int64), intent(in) :: m
    integer, intent(out) :: status
    integer(int32), allocatable :: col(:)
    integer(int64) :: i
    allocate(col(m * K_TC_COLS))
    call PlanesUnpack(b, col, m * K_TC_COLS, status)
    if (status /= 0) return
    do i = 1, m
       if (i == 1) then
          t(i)%y1 = col(i); t(i)%l%ax = col(2*m + i)
       else
          t(i)%y1 = t(i - 1)%y1 + col(i); t(i)%l%ax = t(i - 1)%l%ax + col(2*m + i)
       end if
       t(i)%y2 = t(i)%y1 + col(m + i)
       t(i)%l%k = col(3*m + i); t(i)%l%dx = col(4*m + i); t(i)%l%dy = col(5*m + i)
       t(i)%r%ax = t(i)%l%ax + col(6*m + i)
       t(i)%r%k = col(7*m + i); t(i)%r%dx = col(8*m + i); t(i)%r%dy = col(9*m + i)
    end do
  end subroutine decode_bytes

  !> v(1:n) -> b: zigzag, byte planes, zstd (lossless). status: 0 ok, 1 zstd error.
  subroutine PlanesPack(v, n, b, status)
    integer(int32), intent(inout) :: v(:)                !< zigzag mapped on return
    integer(int64), intent(in) :: n
    integer(int8), allocatable, intent(inout) :: b(:)
    integer, intent(out) :: status
    integer(int8), allocatable, target :: plane(:), cbuf(:)
    integer(c_size_t) :: cap, r
    integer(int64) :: i
    status = 0
    if (allocated(b)) deallocate(b)
    allocate(plane(max(1_int64, 4*n)))
    do i = 1, n
       v(i) = zz(v(i))
    end do
    call shuffle(v, plane, n)
    cap = ZSTD_compressBound(int(4*n, c_size_t))
    allocate(cbuf(cap))
    r = ZSTD_compress(c_loc(cbuf), cap, c_loc(plane), int(4*n, c_size_t), int(tc_level(), c_int))
    if (ZSTD_isError(r) /= 0) then
       status = 1; allocate(b(0)); return
    end if
    allocate(b(r))
    b(1:r) = cbuf(1:r)
  end subroutine PlanesPack

  !> Inverse of PlanesPack. status: 0 ok, 1 zstd error / size mismatch.
  subroutine PlanesUnpack(b, v, n, status)
    integer(int8), intent(in), contiguous, target :: b(:)
    integer(int32), intent(out) :: v(:)
    integer(int64), intent(in) :: n
    integer, intent(out) :: status
    integer(int8), allocatable, target :: plane(:)
    integer(c_size_t) :: r
    integer(int64) :: i
    allocate(plane(max(1_int64, 4*n)))
    r = ZSTD_decompress(c_loc(plane), int(4*n, c_size_t), c_loc(b), size(b, kind=c_size_t))
    status = 0
    if (ZSTD_isError(r) /= 0) then
       status = 1; return
    end if
    if (r /= int(4*n, c_size_t)) then
       status = 1; return
    end if
    call unshuffle(plane, v, n)
    do i = 1, n
       v(i) = unzz(v(i))
    end do
  end subroutine PlanesUnpack

  !> int32 words -> 4 byte planes (little endian byte b of word i at plane(b*n + i))
  subroutine shuffle(w, p, n)
    integer(int64), intent(in) :: n
    integer(int32), intent(in) :: w(n)
    integer(int8), intent(out) :: p(4 * n)
    integer(int64) :: i
    do i = 1, n
       p(i)         = int(iand(w(i), 255_int32) - merge(256, 0, iand(w(i), 255_int32) > 127), int8)
       p(n + i)     = int(iand(ishft(w(i), -8), 255_int32) - merge(256, 0, iand(ishft(w(i), -8), 255_int32) > 127), int8)
       p(2*n + i)   = int(iand(ishft(w(i), -16), 255_int32) - merge(256, 0, iand(ishft(w(i), -16), 255_int32) > 127), int8)
       p(3*n + i)   = int(iand(ishft(w(i), -24), 255_int32) - merge(256, 0, iand(ishft(w(i), -24), 255_int32) > 127), int8)
    end do
  end subroutine shuffle

  subroutine unshuffle(p, w, n)
    integer(int64), intent(in) :: n
    integer(int8), intent(in) :: p(4 * n)
    integer(int32), intent(out) :: w(n)
    integer(int64) :: i
    do i = 1, n
       w(i) = ior(ior(iand(int(p(i), int32), 255_int32), ishft(iand(int(p(n + i), int32), 255_int32), 8)), &
                  ior(ishft(iand(int(p(2*n + i), int32), 255_int32), 16), ishft(int(p(3*n + i), int32), 24)))
    end do
  end subroutine unshuffle

end module TrapCompactModule
