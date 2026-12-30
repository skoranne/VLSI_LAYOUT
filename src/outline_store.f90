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
! A Boolean depends only on the set of polygons, not on their order, so OutlineAppend may reorder them:
! by rows of about K_OC_STRIP vertices, then by x, with the polygons much taller than a row apart. A
! chunk then covers a small box, and a band of a Boolean decodes only the chunks near it.
module OutlineStoreModule
  use, intrinsic :: iso_fortran_env, only: int8, int32, int64, real64
  use TrapCompactModule, only: PlanesPack, PlanesUnpack
  use CompactLayerModule, only: CompactSortPairs
  implicit none
  private

  integer(int64), parameter :: K_OC_VERT = 4096_int64
  integer(int64), parameter :: K_OC_STRIP = 32768_int64
  integer(int64), parameter :: K2G = 2147483648_int64

  type, public :: OutlineChunk
     integer(int64) :: np = 0, nv = 0
     integer(int64) :: x1 = 0, y1 = 0, x2 = 0, y2 = 0
     integer(int64) :: h = 0                             !< mean height of its polygons
     integer(int8), allocatable :: b(:)
  end type OutlineChunk

  type, public :: OutlineSet
     integer(int64) :: np = 0, nv = 0
     integer(int64) :: nch = 0
     type(OutlineChunk), allocatable :: ch(:)
  end type OutlineSet

  public :: OutlineTransform, OutlineJoin, OutlineAppend, OutlineChunkDecode, OutlineDecodeAll, OutlineRelease, OutlineBytes, OutlineMove

contains

  subroutine OutlineRelease(S)
    type(OutlineSet), intent(inout) :: S
    if (allocated(S%ch)) deallocate(S%ch)
    S%np = 0; S%nv = 0; S%nch = 0
  end subroutine OutlineRelease

  subroutine OutlineMove(from, to)
    type(OutlineSet), intent(inout) :: from, to
    if (allocated(to%ch)) deallocate(to%ch)
    call move_alloc(from%ch, to%ch)
    to%np = from%np; to%nv = from%nv; to%nch = from%nch
    from%np = 0; from%nv = 0; from%nch = 0
  end subroutine OutlineMove

  pure integer(int64) function OutlineBytes(S) result(nb)
    type(OutlineSet), intent(in) :: S
    integer(int64) :: c
    nb = 0
    do c = 1, S%nch
       if (allocated(S%ch(c)%b)) nb = nb + size(S%ch(c)%b, kind=int64) + 96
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
       g(c)%np = S%ch(c)%np; g(c)%nv = S%ch(c)%nv
       g(c)%x1 = S%ch(c)%x1; g(c)%y1 = S%ch(c)%y1; g(c)%x2 = S%ch(c)%x2; g(c)%y2 = S%ch(c)%y2
       g(c)%h = S%ch(c)%h
       call move_alloc(S%ch(c)%b, g(c)%b)
    end do
    call move_alloc(g, S%ch)
  end subroutine reserve_chunks

  !> Move the chunks of T to the end of S.
  subroutine OutlineJoin(S, T)
    type(OutlineSet), intent(inout) :: S, T
    integer(int64) :: c, d
    call reserve_chunks(S, T%nch)
    do c = 1, T%nch
       d = S%nch + c
       S%ch(d)%np = T%ch(c)%np; S%ch(d)%nv = T%ch(c)%nv; S%ch(d)%h = T%ch(c)%h
       S%ch(d)%x1 = T%ch(c)%x1; S%ch(d)%y1 = T%ch(c)%y1; S%ch(d)%x2 = T%ch(c)%x2; S%ch(d)%y2 = T%ch(c)%y2
       call move_alloc(T%ch(c)%b, S%ch(d)%b)
    end do
    S%nch = S%nch + T%nch; S%np = S%np + T%np; S%nv = S%nv + T%nv
    call OutlineRelease(T)
  end subroutine OutlineJoin

  !> Add np polygons (vertices poff(i) .. poff(i+1)-1 of px, py; 1-based) to S. status: 0 ok, 1 the
  !> coder failed, 2 a coordinate is outside int32 (S is then incomplete and must be released).
  subroutine OutlineAppend(S, np, poff, px, py, status)
    type(OutlineSet), intent(inout) :: S
    integer(int64), intent(in) :: np, poff(:), px(:), py(:)
    integer, intent(out) :: status
    integer(int64), allocatable :: key(:), y1(:), x1(:), h(:), cbeg(:)
    integer(int32), allocatable :: idx(:)
    integer(int64) :: i, j, nv, acc, strip, nc, htall, hsum, base
    integer :: st, s1
    status = 0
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
    ! tall polygons go to chunks of their own: one would stretch the box of a whole chunk
    htall = max(64_int64, 8*(hsum/np))
    strip = 0; acc = 0
    do i = 1, np
       j = idx(i)
       acc = acc + poff(j + 1) - poff(j)
       key(i) = (merge(K2G/2, 0_int64, h(j) > htall) + strip)*(2*K2G) + (x1(j) + K2G)
       if (acc >= K_OC_STRIP) then
          acc = 0; strip = strip + 1
       end if
    end do
    call CompactSortPairs(key, idx, np)
    ! chunk starts
    allocate(cbeg(nv/K_OC_VERT + nv/K_OC_STRIP + 5))
    nc = 0; acc = huge(1_int64)
    do i = 1, np
       if (i > 1) then
          if (key(i)/(2*K2G) /= key(i - 1)/(2*K2G)) acc = huge(1_int64)     ! next row of polygons
       end if
       if (acc >= K_OC_VERT) then
          nc = nc + 1; cbeg(nc) = i; acc = 0
       end if
       acc = acc + poff(idx(i) + 1) - poff(idx(i))
    end do
    cbeg(nc + 1) = np + 1
    call reserve_chunks(S, nc)
    base = S%nch
    !$omp parallel do schedule(dynamic, 1) private(s1) reduction(max:st)
    do i = 1, nc
       call encode_chunk(S%ch(base + i), idx(cbeg(i):cbeg(i + 1) - 1), poff, px, py, s1)
       st = max(st, s1)
    end do
    !$omp end parallel do
    S%nch = base + nc
    S%np = S%np + np; S%nv = S%nv + nv
    status = st
  end subroutine OutlineAppend

  subroutine encode_chunk(C, ids, poff, px, py, st)
    type(OutlineChunk), intent(inout) :: C
    integer(int32), intent(in) :: ids(:)
    integer(int64), intent(in) :: poff(:), px(:), py(:)
    integer, intent(out) :: st
    integer(int32), allocatable :: col(:)
    integer(int64) :: k, i, j, v, np, nv, x0, y0, xp, yp, ya, yb, hs
    np = size(ids, kind=int64)
    nv = 0
    do k = 1, np
       nv = nv + poff(ids(k) + 1) - poff(ids(k))
    end do
    allocate(col(np + 2*nv))
    C%np = np; C%nv = nv
    C%x1 = huge(1_int64); C%y1 = huge(1_int64); C%x2 = -huge(1_int64); C%y2 = -huge(1_int64)
    x0 = 0; y0 = 0; v = np; hs = 0
    do k = 1, np
       i = ids(k)
       ya = huge(ya); yb = -huge(yb)
       col(k) = int(poff(i + 1) - poff(i), int32)
       xp = x0; yp = y0
       do j = poff(i), poff(i + 1) - 1
          v = v + 1
          col(v) = int(px(j) - xp, int32); col(nv + v) = int(py(j) - yp, int32)
          xp = px(j); yp = py(j)
          if (j == poff(i)) then
             x0 = xp; y0 = yp
          end if
          C%x1 = min(C%x1, xp); C%x2 = max(C%x2, xp); ya = min(ya, yp); yb = max(yb, yp)
       end do
       C%y1 = min(C%y1, ya); C%y2 = max(C%y2, yb)
       hs = hs + max(0_int64, yb - ya)
    end do
    C%h = hs/max(1_int64, np)
    call PlanesPack(col, np + 2*nv, C%b, st)
  end subroutine encode_chunk

  !> Polygons of chunk C: po(1:np+1) (1-based), x, y (1:nv). The arrays are grown when too small.
  subroutine OutlineChunkDecode(C, po, x, y, status)
    type(OutlineChunk), intent(in) :: C
    integer(int64), allocatable, intent(inout) :: po(:), x(:), y(:)
    integer, intent(out) :: status
    integer(int32), allocatable :: col(:)
    integer(int64) :: k, j, v, x0, y0, xp, yp
    allocate(col(C%np + 2*C%nv))
    call PlanesUnpack(C%b, col, C%np + 2*C%nv, status)
    if (status /= 0) return
    call grow(po, C%np + 1); call grow(x, C%nv); call grow(y, C%nv)
    po(1) = 1; v = 0; x0 = 0; y0 = 0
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
  end subroutine OutlineChunkDecode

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
