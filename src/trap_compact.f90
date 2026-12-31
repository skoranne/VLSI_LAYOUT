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
!
! Chunks of layers may be on disk (cold_file.c, disk=.true.): then id > 0 is their block there. A set
! copied by assignment must be followed by TrapColdShare. Those chunks are coded by trap_codec.cpp, which
! follows the outlines up through the set: 1.2 to 2.5 bytes per trapezoid against 10 for the planes, but
! ten times slower, so the chunks in memory keep the planes (MAGPARSER_COLD_CODER=1: not these either).
module TrapCompactModule
  use iso_fortran_env, only: int8, int32, int64, real64
  use iso_c_binding
  use TrapezoidModule, only: Trapezoid, trap_less
  use ColdFileModule
  use CompactLayerModule, only: CompactSortPairs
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
     integer(int64), allocatable :: id(:)                 !< when allocated: chunk c is block id(c) on disk (0: in buf)
     logical, allocatable :: geo(:)                       !< when allocated: chunk c is coded by trap_codec
  end type TrapCold

  !> One encoded chunk on its own (n trapezoids).
  type, public :: TrapPack
     integer(int64) :: n = 0
     integer(int64) :: id = 0                             !< > 0: the bytes are on disk, not in b
     logical :: geo = .false.                             !< coded by trap_codec, else planes and zstd
     integer(int8), allocatable :: b(:)
  end type TrapPack

  public :: TrapColdEncode, TrapColdDecode, TrapColdRelease, TrapColdBytes, TrapColdMove, TrapColdShare
  public :: TrapPackRelease, TrapPackMove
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

  !> Packed bytes, on disk or not.
  integer(int64) function TrapColdBytes(C)
    type(TrapCold), intent(in) :: C
    integer(int64) :: j
    TrapColdBytes = 0
    if (allocated(C%id)) then
       do j = 1, C%nch
          if (C%id(j) > 0) TrapColdBytes = TrapColdBytes + ColdSize(C%id(j))
       end do
    end if
    if (allocated(C%buf)) TrapColdBytes = TrapColdBytes + size(C%buf, kind=int64)
  end function TrapColdBytes

  subroutine TrapColdRelease(C)
    type(TrapCold), intent(inout) :: C
    integer(int64) :: j
    if (allocated(C%id)) then
       do j = 1, size(C%id, kind=int64)
          call ColdDrop(C%id(j))
       end do
       deallocate(C%id)
    end if
    if (allocated(C%off)) deallocate(C%off)
    if (allocated(C%buf)) deallocate(C%buf)
    if (allocated(C%cbeg)) deallocate(C%cbeg)
    if (allocated(C%geo)) deallocate(C%geo)
    C%n = 0; C%nch = 0
  end subroutine TrapColdRelease

  !> C was made by assignment: it owns the blocks on disk too.
  subroutine TrapColdShare(C)
    type(TrapCold), intent(in) :: C
    integer(int64) :: j
    if (.not. allocated(C%id)) return
    do j = 1, size(C%id, kind=int64)
       if (C%id(j) > 0) call ColdShare(C%id(j))
    end do
  end subroutine TrapColdShare

  subroutine TrapPackRelease(p)
    type(TrapPack), intent(inout) :: p
    call ColdDrop(p%id)
    if (allocated(p%b)) deallocate(p%b)
    p%n = 0; p%geo = .false.
  end subroutine TrapPackRelease

  subroutine TrapPackMove(from, to)
    type(TrapPack), intent(inout) :: from, to
    call TrapPackRelease(to)
    to%n = from%n; to%id = from%id; to%geo = from%geo
    call move_alloc(from%b, to%b)
    from%n = 0; from%id = 0
  end subroutine TrapPackMove

  subroutine TrapColdMove(from, to)
    type(TrapCold), intent(inout) :: from, to
    call TrapColdRelease(to)
    to%n = from%n; to%nch = from%nch
    call move_alloc(from%off, to%off); call move_alloc(from%buf, to%buf)
    call move_alloc(from%cbeg, to%cbeg); call move_alloc(from%id, to%id)
    call move_alloc(from%geo, to%geo)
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
  !> disk (optional): chunks may go to disk (TrapPackEncode).
  subroutine TrapColdEncode(t, n, C, status, chunk, disk)
    type(Trapezoid), intent(in) :: t(:)
    integer(int64), intent(in) :: n
    type(TrapCold), intent(inout) :: C
    integer, intent(out) :: status
    integer(int64), intent(in), optional :: chunk
    logical, intent(in), optional :: disk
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
       call TrapPackEncode(t(c0 + 1:min(n, c0 + sz)), min(sz, n - c0), out(j), s1, disk)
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
       C%off(m + 1) = C%off(m)
       if (p(j)%id == 0) C%off(m + 1) = C%off(m) + size(p(j)%b, kind=int64)
       C%cbeg(m + 1) = C%cbeg(m) + p(j)%n
    end do
    C%nch = m; C%n = C%cbeg(m + 1)
    allocate(C%buf(max(1_int64, C%off(m + 1))))
    if (any(p(1:np)%geo)) then
       allocate(C%geo(m))
       C%geo = p(src(1:m))%geo
    end if
    if (any(p(1:np)%id > 0)) then
       allocate(C%id(m))
       do j = 1, m
          C%id(j) = p(src(j))%id; p(src(j))%id = 0
       end do
    end if
    !$omp parallel do schedule(dynamic, 1)
    do j = 1, m
       if (.not. allocated(p(src(j))%b)) cycle              ! on disk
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
    status = 0
    if (allocated(t)) deallocate(t)
    allocate(t(max(1_int64, C%n)))
    st = 0
    !$omp parallel do schedule(dynamic, 1) private(c0, m, s1) reduction(max:st)
    do j = 1, C%nch
       call TrapColdChunkRange(C, j, c0, m)
       call chunk_get(C, j, t(c0 + 1:c0 + m), m, s1)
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
    call chunk_get(C, j, t, m, status)
  end subroutine TrapColdChunkGet

  subroutine chunk_get(C, j, t, m, status)
    type(TrapCold), intent(in) :: C
    integer(int64), intent(in) :: j, m
    type(Trapezoid), intent(inout), contiguous :: t(:)
    integer, intent(out) :: status
    integer(int8), allocatable :: b(:)
    integer(int64) :: k
    logical :: geo
    k = 0; geo = .false.
    if (allocated(C%id)) k = C%id(j)
    if (allocated(C%geo)) geo = C%geo(j)
    if (k > 0) then
       call ColdGet(k, b, status)
       if (status == 0) call decode_any(b, geo, t, m, status)
    else
       call decode_any(C%buf(C%off(j) + 1:C%off(j + 1)), geo, t, m, status)
    end if
  end subroutine chunk_get

  subroutine fit(t, m)
    type(Trapezoid), allocatable, intent(inout) :: t(:)
    integer(int64), intent(in) :: m
    if (allocated(t)) then
       if (size(t, kind=int64) >= m) return
       deallocate(t)
    end if
    allocate(t(max(1_int64, m)))
  end subroutine fit

  !> One chunk: t(1:n) -> p. status: 0 ok, 1 zstd error. disk (optional): it goes to disk when the
  !> memory is over its budget.
  subroutine TrapPackEncode(t, n, p, status, disk)
    type(Trapezoid), intent(in) :: t(:)
    integer(int64), intent(in) :: n
    type(TrapPack), intent(inout) :: p
    integer, intent(out) :: status
    logical, intent(in), optional :: disk
    integer(int32), allocatable :: col(:)
    integer(int64) :: i, m
    logical :: out
    call TrapPackRelease(p)
    m = n; p%n = n
    status = 0
    if (n == 0) return
    out = .false.
    if (present(disk)) then
       if (disk) out = ColdWanted()
       if (disk .and. (out .or. ColdCoder())) call pack_geo(t, n, p)
       if (p%geo) then
          if (out) call ColdPut(p%b, p%id)
          return
       end if
    end if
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
    if (status == 0 .and. out) call ColdPut(p%b, p%id)
  end subroutine TrapPackEncode

  !> trap_codec, for a canonical set; else p%geo stays false.
  subroutine pack_geo(t, n, p)
    type(Trapezoid), intent(in) :: t(:)
    integer(int64), intent(in) :: n
    type(TrapPack), intent(inout) :: p
    integer(int8), allocatable :: d(:)
    integer(int64) :: i, nb
    do i = 2, n
       if (canon_after(t(i - 1), t(i))) return
    end do
    allocate(d(16*n + 1024))
    nb = trap_encode(n, t, d, size(d, kind=int64))
    if (nb <= 0) return
    allocate(p%b(nb))
    p%b(1:nb) = d(1:nb)
    p%geo = .true.
  end subroutine pack_geo

  !> a comes after b in the canonical order of TrapMergeModule: row, hash of the left side, trap_less.
  pure logical function canon_after(a, b)
    type(Trapezoid), intent(in) :: a, b
    integer(int64) :: ka, kb
    ka = canon_key(a); kb = canon_key(b)
    canon_after = ka > kb
    if (ka == kb) canon_after = trap_less(b, a)
  end function canon_after

  pure integer(int64) function canon_key(t) result(k)
    type(Trapezoid), intent(in) :: t
    k = (int(t%y1, int64) + 1073741824_int64)*4294967296_int64 + iand(mix64(mix64(mix64(mix64( &
         int(t%l%ax, int64)) + t%l%k) + t%l%dx) + t%l%dy), 4294967295_int64)
  end function canon_key

  pure integer(int64) function mix64(a) result(z)              !> of TrapMergeModule
    integer(int64), intent(in) :: a
    z = a + (-7046029254386353131_int64)
    z = ieor(z, shiftr(z, 30)) * (-4658895280553007687_int64)
    z = ieor(z, shiftr(z, 27)) * (-7723592293110705685_int64)
    z = ieor(z, shiftr(z, 31))
  end function mix64

  !> t(1:m), sorted by rows, to the canonical order.
  subroutine canon_rows(t, m)
    type(Trapezoid), intent(inout) :: t(:)
    integer(int64), intent(in) :: m
    integer(int64), allocatable :: key(:)
    integer(int32), allocatable :: idx(:)
    type(Trapezoid), allocatable :: u(:)
    integer(int64) :: i, j, k
    integer(int32) :: v
    allocate(key(m), idx(m), u(m))
    do i = 1, m
       u(i) = t(i); key(i) = canon_key(t(i)); idx(i) = int(i, int32)
    end do
    i = 1
    do while (i <= m)
       j = i
       do while (j < m)
          if (t(j + 1)%y1 /= t(i)%y1) exit
          j = j + 1
       end do
       if (j - i > 64) then
          call CompactSortPairs(key(i:j), idx(i:j), j - i + 1)
       else
          call insert_pairs(key(i:j), idx(i:j))
       end if
       i = j + 1
    end do
    do i = 2, m                                               ! equal keys are almost never met
       if (key(i) /= key(i - 1)) cycle
       v = idx(i); k = i - 1
       do while (k >= 1)
          if (key(k) /= key(i)) exit
          if (.not. trap_less(u(v), u(idx(k)))) exit
          idx(k + 1) = idx(k); k = k - 1
       end do
       idx(k + 1) = v
    end do
    do i = 1, m
       t(i) = u(idx(i))
    end do
  end subroutine canon_rows

  pure subroutine insert_pairs(a, v)
    integer(int64), intent(inout) :: a(:)
    integer(int32), intent(inout) :: v(:)
    integer(int64) :: x, i, k
    integer(int32) :: w
    do i = 2, size(a, kind=int64)
       x = a(i); w = v(i); k = i - 1
       do while (k >= 1)
          if (a(k) <= x) exit
          a(k + 1) = a(k); v(k + 1) = v(k); k = k - 1
       end do
       a(k + 1) = x; v(k + 1) = w
    end do
  end subroutine insert_pairs

  subroutine decode_any(b, geo, t, m, status)
    integer(int8), intent(in), contiguous :: b(:)
    logical, intent(in) :: geo
    type(Trapezoid), intent(inout), contiguous :: t(:)
    integer(int64), intent(in) :: m
    integer, intent(out) :: status
    if (.not. geo) then
       call decode_bytes(b, t, m, status); return
    end if
    status = trap_decode(b, size(b, kind=int64), m, t)
    if (status /= 0) return
    call canon_rows(t, m)
    status = trap_check(b, m, t)
  end subroutine decode_any

  !> The trapezoids of p in t(1:p%n); t is grown when it is too small.
  subroutine TrapPackDecode(p, t, status)
    type(TrapPack), intent(in) :: p
    type(Trapezoid), allocatable, intent(inout) :: t(:)
    integer, intent(out) :: status
    integer(int8), allocatable :: b(:)
    call fit(t, p%n)
    status = 0
    if (p%id > 0) then
       call ColdGet(p%id, b, status)
       if (status == 0) call decode_any(b, p%geo, t, p%n, status)
    else if (p%n > 0) then
       call decode_any(p%b, p%geo, t, p%n, status)
    end if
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
