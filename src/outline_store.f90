! File   : outline_store.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: lossless compressed store of a polygon set (lattice outlines) that can be read by region.
!
! The operands of an any-angle Boolean are polygon outlines: the source polygons of a loaded layer, or
! the exact outlines of a result's trapezoids. As coordinate arrays they cost 8 to 16 B per vertex and
! were copied for every operation. Here they are kept as chunks of about K_OC_VERT vertices:
!
!   columns  vertex count per polygon; x and y as differences (first vertex: to the first vertex of
!            the previous polygon, other vertices: to the vertex before), zigzag mapped
!   coding   4 byte planes, then zstd (level 1). Repeated cells give repeated differences, which the
!            dictionary coder finds
!   index    bounding box, vertex and polygon count of every chunk
!
! When the memory is over its budget (cold_file.c) new chunks go to disk. They are larger there
! (K_OC_DISK times), so that the index stays small, and are coded by contour_codec.cpp: a third to a half
! smaller, but slower than zstd, which is what the chunks in memory keep. A set copied by assignment
! must be followed by OutlineShare.
!
! A Boolean depends only on the set of polygons, not on their order, so OutlineAppend may reorder them:
! by rows of about K_OC_STRIP vertices, then by x, with the polygons much taller than a row apart. A
! chunk then covers a small box, and a band of a Boolean decodes only the chunks near it.
module OutlineStoreModule
  use, intrinsic :: iso_fortran_env, only: int8, int32, int64, real64
  use TrapCompactModule, only: PlanesPack, PlanesUnpack
  use CompactLayerModule, only: CompactSortPairs
  use omp_lib, only: omp_get_max_threads
  use ColdFileModule
  implicit none
  private

  integer(int64), parameter :: K_OC_VERT = 4096_int64
  integer(int64), parameter :: K_OC_STRIP = 32768_int64
  integer(int64), parameter :: K_OC_DISK = 8_int64
  integer(int64), parameter :: K2G = 2147483648_int64

  type, public :: OutlineChunk
     integer(int64) :: np = 0, nv = 0
     integer(int64) :: x1 = 0, y1 = 0, x2 = 0, y2 = 0
     integer(int64) :: kx = 0, ky = 0                      !< largest first column and first row of its polygons
     integer(int64) :: h = 0                             !< mean height of its polygons
     integer(int64) :: id = 0                            !< > 0: the bytes are on disk, not in b
     logical :: contour = .false.                        !< coded by contour_codec, else planes and zstd
     integer(int8), allocatable :: b(:)
     integer(int32), allocatable :: rough(:)             !< its polygons that touch themselves (BandPrepare), when known
  end type OutlineChunk

  type, public :: OutlineSet
     integer(int64) :: np = 0, nv = 0
     integer(int64) :: nch = 0
     type(OutlineChunk), allocatable :: ch(:)
  end type OutlineSet

  public :: OutlineTransform, OutlineJoin, OutlineAppend, OutlineChunkDecode, OutlineDecodeAll, OutlineRelease, OutlineBytes, OutlineMove, OutlineShare
  public :: OutlineRegroup, OutlineReach, OutlineRecode

contains

  subroutine OutlineRelease(S)
    type(OutlineSet), intent(inout) :: S
    integer(int64) :: c
    if (allocated(S%ch)) then
       do c = 1, S%nch
          call ColdDrop(S%ch(c)%id)
       end do
       deallocate(S%ch)
    end if
    S%np = 0; S%nv = 0; S%nch = 0
  end subroutine OutlineRelease

  !> S was made by assignment: it owns the chunks on disk too.
  subroutine OutlineShare(S)
    type(OutlineSet), intent(in) :: S
    integer(int64) :: c
    do c = 1, S%nch
       if (S%ch(c)%id > 0) call ColdShare(S%ch(c)%id)
    end do
  end subroutine OutlineShare

  subroutine OutlineMove(from, to)
    type(OutlineSet), intent(inout) :: from, to
    call OutlineRelease(to)
    call move_alloc(from%ch, to%ch)
    to%np = from%np; to%nv = from%nv; to%nch = from%nch
    from%np = 0; from%nv = 0; from%nch = 0
  end subroutine OutlineMove

  !> Bytes of S in memory.
  pure integer(int64) function OutlineBytes(S) result(nb)
    type(OutlineSet), intent(in) :: S
    integer(int64) :: c
    nb = 0
    do c = 1, S%nch
       nb = nb + 128
       if (allocated(S%ch(c)%b)) nb = nb + size(S%ch(c)%b, kind=int64)
    end do
  end function OutlineBytes

  !> Room for m more chunks.
  subroutine reserve_chunks(S, m)
    type(OutlineSet), intent(inout) :: S
    integer(int64), intent(in) :: m
    type(OutlineChunk), allocatable :: g(:)
    integer(int64) :: c, cap
    cap = 0
    if (allocated(S%ch)) cap = size(S%ch, kind=int64)
    if (cap >= S%nch + m) return
    allocate(g(max(S%nch + m, cap + cap/2)))
    do c = 1, S%nch
       call move_chunk(S%ch(c), g(c))
    end do
    call move_alloc(g, S%ch)
  end subroutine reserve_chunks

  subroutine move_chunk(from, to)
    type(OutlineChunk), intent(inout) :: from, to
    to%np = from%np; to%nv = from%nv; to%h = from%h
    to%x1 = from%x1; to%y1 = from%y1; to%x2 = from%x2; to%y2 = from%y2; to%kx = from%kx; to%ky = from%ky
    to%id = from%id; to%contour = from%contour
    from%id = 0
    call move_alloc(from%b, to%b)
    call move_alloc(from%rough, to%rough)
  end subroutine move_chunk

  !> Move the chunks of T to the end of S.
  subroutine OutlineJoin(S, T)
    type(OutlineSet), intent(inout) :: S, T
    integer(int64) :: c, d
    call reserve_chunks(S, T%nch)
    do c = 1, T%nch
       d = S%nch + c
       call move_chunk(T%ch(c), S%ch(d))
    end do
    S%nch = S%nch + T%nch; S%np = S%np + T%np; S%nv = S%nv + T%nv
    call OutlineRelease(T)
  end subroutine OutlineJoin

  !> Add np polygons (vertices poff(i) .. poff(i+1)-1 of px, py; 1-based) to S. status: 0 ok, 1 the
  !> coder failed, 2 a coordinate is outside int32 (S is then incomplete and must be released).
  !> quick: these chunks are soon read again (OutlineRegroup, OutlineRecode), so they get no contour coding.
  subroutine OutlineAppend(S, np, poff, px, py, status, quick)
    type(OutlineSet), intent(inout) :: S
    integer(int64), intent(in) :: np, poff(:), px(:), py(:)
    integer, intent(out) :: status
    logical, intent(in), optional :: quick
    integer(int64), allocatable :: key(:), y1(:), x1(:), h(:), cbeg(:)
    integer(int32), allocatable :: idx(:)
    integer(int64) :: i, j, nv, acc, strip, nc, htall, hsum, base, kv, ks
    integer :: st, s1
    logical :: disk, best
    status = 0
    best = .true.
    if (present(quick)) best = .not. quick
    if (np <= 0) return
    if (np >= K2G) then
       status = 2; return
    end if
    nv = poff(np + 1) - poff(1)
    allocate(key(np), y1(np), x1(np), h(np), idx(np))
    st = 0; hsum = 0
    !$omp parallel do private(j) reduction(max:st) reduction(+:hsum)
    do i = 1, np
       y1(i) = huge(1_int64); x1(i) = huge(1_int64); h(i) = -huge(1_int64)
       do j = poff(i), poff(i + 1) - 1
          y1(i) = min(y1(i), py(j)); x1(i) = min(x1(i), px(j)); h(i) = max(h(i), py(j))
          if (abs(px(j)) >= K2G/2 .or. abs(py(j)) >= K2G/2) st = 2
       end do
       if (poff(i + 1) <= poff(i)) then
          y1(i) = 0; x1(i) = 0; h(i) = 0
       end if
       h(i) = h(i) - y1(i)
       hsum = hsum + h(i)
       key(i) = y1(i) + K2G; idx(i) = int(i, int32)
    end do
    !$omp end parallel do
    if (st /= 0) then
       status = st; return
    end if
    call CompactSortPairs(key, idx, np)
    disk = ColdWanted()
    kv = merge(K_OC_DISK, 1_int64, disk)*K_OC_VERT; ks = merge(2_int64, 1_int64, disk)*K_OC_STRIP
    ! tall polygons go to chunks of their own: one would stretch the box of a whole chunk
    htall = max(64_int64, 8*(hsum/np))
    strip = 0; acc = 0
    do i = 1, np
       j = idx(i)
       acc = acc + poff(j + 1) - poff(j)
       key(i) = (merge(K2G/2, 0_int64, h(j) > htall) + strip)*(2*K2G) + (x1(j) + K2G)
       if (acc >= ks) then
          acc = 0; strip = strip + 1
       end if
    end do
    call CompactSortPairs(key, idx, np)
    ! chunk starts
    allocate(cbeg(nv/kv + nv/ks + 5))
    nc = 0; acc = huge(1_int64)
    do i = 1, np
       if (i > 1) then
          if (key(i)/(2*K2G) /= key(i - 1)/(2*K2G)) acc = huge(1_int64)     ! next row of polygons
       end if
       if (acc >= kv) then
          nc = nc + 1; cbeg(nc) = i; acc = 0
       end if
       acc = acc + poff(idx(i) + 1) - poff(idx(i))
    end do
    cbeg(nc + 1) = np + 1
    call reserve_chunks(S, nc)
    base = S%nch
    !$omp parallel do schedule(dynamic, 1) private(s1) reduction(max:st)
    do i = 1, nc
       call encode_chunk(S%ch(base + i), idx(cbeg(i):cbeg(i + 1) - 1), poff, px, py, disk, best, s1)
       st = max(st, s1)
    end do
    !$omp end parallel do
    S%nch = base + nc
    S%np = S%np + np; S%nv = S%nv + nv
    status = st
  end subroutine OutlineAppend

  !> The contour coding for the chunks on disk that were appended quickly.
  subroutine OutlineRecode(S, status)
    type(OutlineSet), intent(inout) :: S
    integer, intent(out) :: status
    integer(int64) :: c
    integer :: s1
    status = 0
    !$omp parallel do schedule(dynamic, 1) private(s1) reduction(max:status)
    do c = 1, S%nch
       if (S%ch(c)%contour .or. (S%ch(c)%id <= 0 .and. .not. ColdCoder())) cycle
       call recode_chunk(S%ch(c), s1)
       status = max(status, s1)
    end do
    !$omp end parallel do
  end subroutine OutlineRecode

  subroutine recode_chunk(C, status)
    type(OutlineChunk), intent(inout) :: C
    integer, intent(out) :: status
    integer(int64), allocatable :: po(:), x(:), y(:)
    integer(int64) :: k
    call OutlineChunkDecode(C, po, x, y, status)
    if (status /= 0) return
    call pack_contours(C, [(int(k, int32), k = 1, C%np)], po, x, y)
    if (.not. C%contour .or. C%id <= 0) return
    call ColdDrop(C%id)
    call ColdPut(C%b, C%id)
  end subroutine recode_chunk

  subroutine encode_chunk(C, ids, poff, px, py, disk, best, st)
    type(OutlineChunk), intent(inout) :: C
    integer(int32), intent(in) :: ids(:)
    integer(int64), intent(in) :: poff(:), px(:), py(:)
    logical, intent(in) :: disk, best
    integer, intent(out) :: st
    integer(int64) :: k, i, j, np, nv, xa, ya, yb, hs
    np = size(ids, kind=int64)
    nv = 0; hs = 0
    C%x1 = huge(1_int64); C%y1 = huge(1_int64); C%x2 = -huge(1_int64); C%y2 = -huge(1_int64)
    C%kx = -huge(1_int64); C%ky = -huge(1_int64)
    do k = 1, np
       i = ids(k)
       nv = nv + poff(i + 1) - poff(i)
       if (poff(i + 1) == poff(i)) cycle
       ya = huge(ya); yb = -huge(yb); xa = huge(xa)
       do j = poff(i), poff(i + 1) - 1
          xa = min(xa, px(j)); C%x2 = max(C%x2, px(j)); ya = min(ya, py(j)); yb = max(yb, py(j))
       end do
       C%x1 = min(C%x1, xa); C%kx = max(C%kx, xa)
       C%y1 = min(C%y1, ya); C%y2 = max(C%y2, yb); C%ky = max(C%ky, ya)
       hs = hs + max(0_int64, yb - ya)
    end do
    C%np = np; C%nv = nv
    C%h = hs/max(1_int64, np)
    C%contour = .false.
    if (best .and. (disk .or. ColdCoder())) call pack_contours(C, ids, poff, px, py)
    st = 0
    if (.not. C%contour) call pack_planes(C, ids, poff, px, py, st)
    if (disk .and. st == 0) call ColdPut(C%b, C%id)
  end subroutine encode_chunk

  subroutine pack_planes(C, ids, poff, px, py, st)
    type(OutlineChunk), intent(inout) :: C
    integer(int32), intent(in) :: ids(:)
    integer(int64), intent(in) :: poff(:), px(:), py(:)
    integer, intent(out) :: st
    integer(int32), allocatable :: col(:)
    integer(int64) :: k, i, j, v, x0, y0, xp, yp
    allocate(col(C%np + 2*C%nv))
    x0 = 0; y0 = 0; v = C%np
    do k = 1, C%np
       i = ids(k)
       col(k) = int(poff(i + 1) - poff(i), int32)
       xp = x0; yp = y0
       do j = poff(i), poff(i + 1) - 1
          v = v + 1
          col(v) = int(px(j) - xp, int32); col(C%nv + v) = int(py(j) - yp, int32)
          xp = px(j); yp = py(j)
          if (j == poff(i)) then
             x0 = xp; y0 = yp
          end if
       end do
    end do
    call PlanesPack(col, C%np + 2*C%nv, C%b, st)
  end subroutine pack_planes

  !> C%contour is false when it did not fit, which only noise does.
  subroutine pack_contours(C, ids, poff, px, py)
    type(OutlineChunk), intent(inout) :: C
    integer(int32), intent(in) :: ids(:)
    integer(int64), intent(in) :: poff(:), px(:), py(:)
    integer(int32), allocatable :: n(:), xy(:)
    integer(int8), allocatable :: d(:)
    integer(int64) :: k, i, j, v, nb
    allocate(n(C%np), xy(2*C%nv), d(8*C%nv + 8*C%np + 64))
    v = 0
    do k = 1, C%np
       i = ids(k)
       n(k) = int(poff(i + 1) - poff(i), int32)
       do j = poff(i), poff(i + 1) - 1
          xy(v + 1) = int(px(j), int32); xy(v + 2) = int(py(j), int32); v = v + 2
       end do
    end do
    nb = contour_encode(C%np, n, xy, d, size(d, kind=int64))
    C%contour = nb > 0
    if (nb <= 0) return
    if (allocated(C%b)) deallocate(C%b)
    allocate(C%b(nb))
    C%b(1:nb) = d(1:nb)
  end subroutine pack_contours

  !> Polygons of chunk C: po(1:np+1) (1-based), x, y (1:nv). The arrays are grown when too small.
  subroutine OutlineChunkDecode(C, po, x, y, status)
    type(OutlineChunk), intent(in) :: C
    integer(int64), allocatable, intent(inout) :: po(:), x(:), y(:)
    integer, intent(out) :: status
    integer(int8), allocatable :: b(:)
    call grow(po, C%np + 1); call grow(x, C%nv); call grow(y, C%nv)
    if (C%id > 0) then
       call ColdGet(C%id, b, status)
       if (status == 0) call unpack(C, b, po, x, y, status)
    else
       call unpack(C, C%b, po, x, y, status)
    end if
  end subroutine OutlineChunkDecode

  subroutine unpack(C, b, po, x, y, status)
    type(OutlineChunk), intent(in) :: C
    integer(int8), intent(in), contiguous :: b(:)
    integer(int64), intent(inout) :: po(:), x(:), y(:)
    integer, intent(out) :: status
    integer(int32), allocatable :: col(:), n(:)
    integer(int64) :: k, j, v, x0, y0, xp, yp
    po(1) = 1
    if (C%contour) then
       allocate(n(C%np), col(2*C%nv))
       status = contour_decode(b, size(b, kind=int64), C%np, C%nv, n, col)
       if (status /= 0) return
       do k = 1, C%np
          po(k + 1) = po(k) + n(k)
       end do
       do v = 1, C%nv
          x(v) = col(2*v - 1); y(v) = col(2*v)
       end do
       return
    end if
    allocate(col(C%np + 2*C%nv))
    call PlanesUnpack(b, col, C%np + 2*C%nv, status)
    if (status /= 0) return
    v = 0; x0 = 0; y0 = 0
    do k = 1, C%np
       po(k + 1) = po(k) + col(k)
       xp = x0; yp = y0
       do j = po(k), po(k + 1) - 1
          v = v + 1
          xp = xp + col(C%np + v); yp = yp + col(C%np + C%nv + v)
          x(v) = xp; y(v) = yp
          if (j == po(k)) then
             x0 = xp; y0 = yp
          end if
       end do
    end do
  end subroutine unpack

  subroutine grow(a, n)
    integer(int64), allocatable, intent(inout) :: a(:)
    integer(int64), intent(in) :: n
    if (allocated(a)) then
       if (size(a, kind=int64) >= n) return
       deallocate(a)
    end if
    allocate(a(max(1_int64, n)))
  end subroutine grow

  !> T = S with every coordinate v replaced by v*m (d = 1), or by v/d rounded to the nearest
  !> integer, halves up (m = 1).
  subroutine OutlineTransform(S, m, d, T, status)
    type(OutlineSet), intent(in) :: S
    integer(int64), intent(in) :: m, d
    type(OutlineSet), intent(inout) :: T
    integer, intent(out) :: status
    type(OutlineSet), allocatable :: P(:)
    integer(int64) :: c
    integer :: s1
    call OutlineRelease(T)
    allocate(P(S%nch))
    status = 0
    !$omp parallel do schedule(dynamic, 4) private(s1) reduction(max:status)
    do c = 1, S%nch
       call transform_chunk(S%ch(c), m, d, P(c), s1)
       status = max(status, s1)
    end do
    !$omp end parallel do
    if (status /= 0) return
    do c = 1, S%nch
       call OutlineJoin(T, P(c))
    end do
  end subroutine OutlineTransform

  subroutine transform_chunk(C, m, d, P, status)
    type(OutlineChunk), intent(in) :: C
    integer(int64), intent(in) :: m, d
    type(OutlineSet), intent(inout) :: P
    integer, intent(out) :: status
    integer(int64), allocatable :: o(:), x(:), y(:)
    integer(int64) :: i
    call OutlineChunkDecode(C, o, x, y, status)
    if (status /= 0) return
    do i = 1, C%nv
       x(i) = x(i)*m + d/2; y(i) = y(i)*m + d/2
       x(i) = (x(i) - modulo(x(i), d))/d; y(i) = (y(i) - modulo(y(i), d))/d
    end do
    call OutlineAppend(P, C%np, o, x, y, status)
  end subroutine transform_chunk

  !> How often a chunk is decoded when S is read in bands of about band_nv vertices: 1 when the chunks lie
  !> in rows, up to the number of bands when the polygons came in no spatial order.
  real(real64) function OutlineReach(S, band_nv) result(r)
    type(OutlineSet), intent(in) :: S
    integer(int64), intent(in) :: band_nv
    integer(int64) :: c, y1, y2
    real(real64) :: w, hb
    r = 1
    if (S%nch == 0 .or. S%nv <= band_nv) return
    y1 = minval(S%ch(1:S%nch)%y1); y2 = maxval(S%ch(1:S%nch)%y2)
    hb = max(1.0_real64, real(y2 - y1, real64)*real(band_nv, real64)/real(S%nv, real64))
    w = 0
    do c = 1, S%nch
       w = w + real(S%ch(c)%nv, real64)*(1 + real(S%ch(c)%y2 - S%ch(c)%y1, real64)/hb)
    end do
    r = w/real(max(1_int64, S%nv), real64)
  end function OutlineReach

  !> The same polygons in chunks that lie in rows. A set that was appended in many parts has chunks of
  !> every part all over the area; it is split by the first rows into up to K_WAYS sets, and these again, until
  !> a set has at most part_nv vertices and can be sorted in memory (an external radix sort). Where more than
  !> that begin on the same rows, as on a wide mask of regular rows, the set is split by the first columns
  !> (columns = .true.), and polygons on top of each other stay as they are. S and at most about 2 part_nv
  !> vertices are held at a time. status as OutlineAppend.
  recursive subroutine OutlineRegroup(S, part_nv, status, columns)
    type(OutlineSet), intent(inout) :: S
    integer(int64), intent(in) :: part_nv
    integer, intent(out) :: status
    logical, intent(in), optional :: columns
    integer(int64), parameter :: K_WAYS = 64_int64, K_ROWS = 4096_int64
    type :: Bin
       integer(int64) :: np = 0, nv = 0
       integer(int64), allocatable :: po(:), x(:), y(:)
       type(OutlineSet) :: s
    end type Bin
    type(Bin), allocatable :: B(:), G(:)
    type(OutlineSet) :: T
    integer :: nt, ig, i
    integer(int64), allocatable :: po(:), x(:), y(:), w(:), way(:)
    integer(int64) :: np, c, k, j, m, k1, k2, r, i1, i2, n, ways, acc, cap, nv0
    logical :: cols
    status = 0
    cols = .false.
    if (present(columns)) cols = columns
    if (S%nch <= 1) then
       call OutlineRecode(S, status); return
    end if
    nv0 = S%nv
    ways = min(K_WAYS, (nv0 + part_nv - 1)/max(1_int64, part_nv))
    if (ways <= 1) then
       call OutlineDecodeAll(S, np, po, x, y, status)
       if (status /= 0) return
       call OutlineRelease(S)
       call OutlineAppend(S, np, po, x, y, status)
       return
    end if
    if (cols) then
       k1 = minval(S%ch(1:S%nch)%x1); k2 = max(k1, maxval(S%ch(1:S%nch)%kx))
    else
       k1 = minval(S%ch(1:S%nch)%y1); k2 = max(k1, maxval(S%ch(1:S%nch)%ky))
    end if
    if (k1 == k2) then
       if (cols) then
          call OutlineRecode(S, status)
       else
          call OutlineRegroup(S, part_nv, status, columns=.true.)
       end if
       return
    end if
    ! rows (columns) -> way, about equally many vertices each
    allocate(w(0:K_ROWS - 1), way(0:K_ROWS - 1))
    w = 0
    do c = 1, S%nch
       if (S%ch(c)%nv == 0) cycle
       if (cols) then
          i1 = slot(S%ch(c)%x1); i2 = slot(S%ch(c)%kx)
       else
          i1 = slot(S%ch(c)%y1); i2 = slot(S%ch(c)%ky)
       end if
       w(i1:i2) = w(i1:i2) + S%ch(c)%nv/(i2 - i1 + 1) + 1
    end do
    acc = 0; n = sum(w)
    do r = 0, K_ROWS - 1
       way(r) = min(ways - 1, int(real(acc, real64)/real(n, real64)*real(ways, real64), int64)); acc = acc + w(r)
    end do
    allocate(B(0:ways - 1))
    cap = max(65536_int64, part_nv/ways)
    nt = min(int(S%nch), omp_get_max_threads(), 32)
    allocate(G(nt))
    do c = 1, S%nch
       ig = int(mod(c - 1, int(nt, int64))) + 1
       if (ig == 1) then                                     ! the next nt chunks, side by side
          !$omp parallel do num_threads(nt) schedule(dynamic, 1) reduction(max:status)
          do i = 1, nt
             if (c + i - 1 <= S%nch) call take(S%ch(c + i - 1), G(i), status)
          end do
          !$omp end parallel do
          if (status /= 0) return
       end if
       call move_alloc(G(ig)%po, po); call move_alloc(G(ig)%x, x); call move_alloc(G(ig)%y, y)
       do k = 1, S%ch(c)%np
          m = po(k + 1) - po(k)
          if (m == 0) cycle
          if (cols) then
             r = way(slot(minval(x(po(k):po(k + 1) - 1))))
          else
             r = way(slot(minval(y(po(k):po(k + 1) - 1))))
          end if
          if (B(r)%nv > 0 .and. B(r)%nv + m > cap) then
             call flush_bin(B(r), status)
             if (status /= 0) return
          end if
          call room(B(r)%po, B(r)%np, 2_int64); call room(B(r)%x, B(r)%nv, m); call room(B(r)%y, B(r)%nv, m)
          B(r)%po(B(r)%np + 1) = B(r)%nv + 1
          do j = 0, m - 1
             B(r)%x(B(r)%nv + j + 1) = x(po(k) + j); B(r)%y(B(r)%nv + j + 1) = y(po(k) + j)
          end do
          B(r)%np = B(r)%np + 1; B(r)%nv = B(r)%nv + m
          B(r)%po(B(r)%np + 1) = B(r)%nv + 1
       end do
    end do
    call OutlineRelease(S)
    do r = 0, ways - 1
       call flush_bin(B(r), status)
       if (status /= 0) return
       if (allocated(B(r)%po)) deallocate(B(r)%po, B(r)%x, B(r)%y)
    end do
    do r = 0, ways - 1
       if (B(r)%s%np == 0) cycle
       if (B(r)%s%nv <= nv0 - nv0/8 .or. B(r)%s%nv <= part_nv .or. key_range(B(r)%s) <= (k2 - k1)/2) then
          call OutlineRegroup(B(r)%s, part_nv, status, columns=cols)
       else if (.not. cols) then                             ! rows do not divide it any more
          call OutlineRegroup(B(r)%s, part_nv, status, columns=.true.)
       else
          call OutlineRecode(B(r)%s, status)
       end if
       if (status /= 0) return
       call OutlineJoin(T, B(r)%s)
    end do
    call OutlineMove(T, S)
  contains
    pure integer(int64) function slot(k)
      integer(int64), intent(in) :: k
      slot = ((k - k1)*K_ROWS)/(k2 - k1 + 1)
    end function slot
    pure integer(int64) function key_range(Q)
      type(OutlineSet), intent(in) :: Q
      if (cols) then
         key_range = maxval(Q%ch(1:Q%nch)%kx) - minval(Q%ch(1:Q%nch)%x1)
      else
         key_range = maxval(Q%ch(1:Q%nch)%ky) - minval(Q%ch(1:Q%nch)%y1)
      end if
    end function key_range
    subroutine take(C, Q, st)
      type(OutlineChunk), intent(inout) :: C
      type(Bin), intent(inout) :: Q
      integer, intent(inout) :: st
      integer :: s1
      call OutlineChunkDecode(C, Q%po, Q%x, Q%y, s1)
      st = max(st, s1)
      if (s1 /= 0) return
      call ColdDrop(C%id); C%id = 0
      if (allocated(C%b)) deallocate(C%b)
    end subroutine take
    subroutine flush_bin(Q, st)
      type(Bin), intent(inout) :: Q
      integer, intent(out) :: st
      st = 0
      if (Q%np == 0) return
      call OutlineAppend(Q%s, Q%np, Q%po, Q%x, Q%y, st, quick=.true.)
      Q%np = 0; Q%nv = 0
    end subroutine flush_bin
    subroutine room(a, n, m)
      integer(int64), allocatable, intent(inout) :: a(:)
      integer(int64), intent(in) :: n, m
      integer(int64), allocatable :: g(:)
      integer(int64) :: have
      have = 0
      if (allocated(a)) have = size(a, kind=int64)
      if (have >= n + m) return
      allocate(g(max(n + m, 2*have, 1024_int64)))
      if (n > 0) g(1:n) = a(1:n)
      call move_alloc(g, a)
    end subroutine room
  end subroutine OutlineRegroup

  !> The whole set as coordinate arrays.
  subroutine OutlineDecodeAll(S, np, poff, px, py, status)
    type(OutlineSet), intent(in) :: S
    integer(int64), intent(out) :: np
    integer(int64), allocatable, intent(out) :: poff(:), px(:), py(:)
    integer, intent(out) :: status
    integer(int64), allocatable :: bp(:), bv(:)
    integer(int64) :: c
    integer :: s1
    np = S%np
    allocate(poff(np + 1), px(max(1_int64, S%nv)), py(max(1_int64, S%nv)), bp(S%nch + 1), bv(S%nch + 1))
    bp(1) = 0; bv(1) = 0
    do c = 1, S%nch
       bp(c + 1) = bp(c) + S%ch(c)%np; bv(c + 1) = bv(c) + S%ch(c)%nv
    end do
    status = 0
    !$omp parallel do schedule(dynamic, 4) private(s1) reduction(max:status)
    do c = 1, S%nch
       call place_chunk(S%ch(c), bv(c), poff(bp(c) + 1:bp(c + 1)), px(bv(c) + 1:bv(c + 1)), py(bv(c) + 1:bv(c + 1)), s1)
       status = max(status, s1)
    end do
    !$omp end parallel do
    poff(np + 1) = S%nv + 1
  end subroutine OutlineDecodeAll

  !> Polygons of C as part of a set, v0 vertices after its start.
  subroutine place_chunk(C, v0, poff, px, py, status)
    type(OutlineChunk), intent(in) :: C
    integer(int64), intent(in) :: v0
    integer(int64), intent(inout) :: poff(:), px(:), py(:)
    integer, intent(out) :: status
    integer(int64), allocatable :: o(:), x(:), y(:)
    call OutlineChunkDecode(C, o, x, y, status)
    if (status /= 0) return
    poff(1:C%np) = v0 + o(1:C%np)
    px(1:C%nv) = x(1:C%nv); py(1:C%nv) = y(1:C%nv)
  end subroutine place_chunk

end module OutlineStoreModule
