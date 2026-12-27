! File   : compact_trap.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: Compact, exact, block-indexed storage of a trapezoid set (any-angle layers), the
!          trapezoid counterpart of compact_layer.f90 (CompactLayerModule) for boxes.
!
! A canonical trapezoid (TrapezoidModule) is y1 < y2 plus two lattice-line sides (ax, k, dx, dy).
! Under an integer translation (tx, ty) the slopes (dx, dy), the anchor offsets k, the height
! h = y2 - y1 and the anchor width w = r%ax - l%ax do not change; only the position
! (l%ax, y1) moves. So a piece is
!
!     position (l%ax - ox, y1 - oy)   +   shape id -> (h, left slope id, l%k, right slope id, r%k, w)
!
! with a per-layer slope dictionary of primitive (dx, dy) and a per-layer shape table. Layouts
! repeat few shapes (instances of the same cell at the same angle), so the shape table is small.
!
!   key = morton(l%ax - ox, y1 - oy)  (< 2**62, both offsets < 2**31)
!
! Pieces are sorted by (key, shape id) and stored in blocks of K_CT_BLOCK = 128 pieces:
!   blk_base   first key of the block           blk_kw   bit width of the key deltas
!   blk_sbase  smallest shape id of the block   blk_sw   bit width of the shape id offsets
!   blk_bitoff bit offset of the block payload  blk_box  exact MBR (x1, y1, x2, y2) of the block
! payload = (nb-1) key deltas of blk_kw bits, then nb shape id offsets of blk_sw bits, LSB first.
! The shape id lives in its own stream (the "wide" mode of compact_layer.f90): key << sbits | sid
! would not fit 64 bits for 31-bit coordinates.
!
! Decoding is exact (bit identical Trapezoid records). The storage order is Morton order; with
! canonical=.true. the decoder restores the canonical order of TrapMergeModule (canon_sort: row
! y1, then a hash of the left side, ties by trap_less), which is the order every trapezoid
! Boolean emits, so a layer written and read back is identical record for record.
! Blocks decode independently (OpenMP over blocks); CompactTrapDecodeWindow decodes only the
! blocks whose MBR meets a window (TileExtract-style partial access).
!
! Limits: n < 2**30 pieces per CompactTrap, and the anchor ranges max(l%ax) - min(l%ax) and
! max(y1) - min(y1) < 2**31 (status 2 otherwise; the caller keeps another form).
module CompactTrapModule
  use, intrinsic :: iso_fortran_env, only: int8, int16, int32, int64, real64
  use TrapezoidModule, only: Trapezoid, TrapSide, trap_mbr, trap_less
  use CompactLayerModule, only: CompactSortPairs
  use omp_lib
  implicit none
  private

  integer(int64), parameter, public :: K_CT_BLOCK = 128_int64
  integer(int64), parameter :: KB = 1073741824_int64        ! 2**30 (canon_sort key bias)
  integer(int64), parameter :: K31 = 2147483648_int64       ! 2**31

  type, public :: CompactTrap
     integer(int64) :: n = 0, nblk = 0, nshape = 0, nslope = 0
     integer(int64) :: ox = 0, oy = 0
     !> the encoded set was in canonical order (CompactTrapIsCanonical): decoding with
     !> canonical=.true. reproduces the input record for record
     logical :: canonical = .false.
     !> slope dictionary (primitive dx, dy > 0)
     integer(int32), allocatable :: sl_dx(:), sl_dy(:)
     !> shape table
     integer(int64), allocatable :: sh_h(:), sh_w(:)
     integer(int32), allocatable :: sh_ls(:), sh_lk(:), sh_rs(:), sh_rk(:)
     !> blocks
     integer(int64), allocatable :: blk_base(:), blk_bitoff(:)
     integer(int32), allocatable :: blk_sbase(:)
     integer(int8),  allocatable :: blk_kw(:)
     integer(int16), allocatable :: blk_sw(:)               !< inline sums 6 cols (up to 372 bits > 127)
     integer(int64), allocatable :: blk_box(:,:)            !< (4, nblk): exact x1, y1, x2, y2 (never clipped)
     !> inline mode (few repeated shapes): no shape table; each block stores the six shape
     !> columns (h, w, l%k, r%k, left slope id, right slope id) frame-of-reference packed
     logical :: inline = .false.
     integer(int64), allocatable :: blk_cb(:,:)             !< (6, nblk) column bases
     integer(int8),  allocatable :: blk_cw(:,:)             !< (6, nblk) column bit widths
     integer(int64), allocatable :: packed(:)
  end type CompactTrap

  public :: CompactTrapEncode, CompactTrapDecode, CompactTrapDecodeWindow, CompactTrapRelease
  public :: CompactTrapBytes, CompactTrapCanonSort, CompactTrapIsCanonical, CompactTrapMove

contains

  !------------------------------------------------------------------ helpers
  pure elemental integer(int64) function spread_bits(v) result(r)
    integer(int64), intent(in) :: v      !< < 2**31
    r = iand(v, int(z'00000000FFFFFFFF', int64))
    r = iand(ior(r, shiftl(r, 16)), int(z'0000FFFF0000FFFF', int64))
    r = iand(ior(r, shiftl(r, 8)),  int(z'00FF00FF00FF00FF', int64))
    r = iand(ior(r, shiftl(r, 4)),  int(z'0F0F0F0F0F0F0F0F', int64))
    r = iand(ior(r, shiftl(r, 2)),  int(z'3333333333333333', int64))
    r = iand(ior(r, shiftl(r, 1)),  int(z'5555555555555555', int64))
  end function spread_bits

  pure elemental integer(int64) function compact_bits(v) result(r)
    integer(int64), intent(in) :: v
    r = iand(v, int(z'5555555555555555', int64))
    r = iand(ior(r, shiftr(r, 1)),  int(z'3333333333333333', int64))
    r = iand(ior(r, shiftr(r, 2)),  int(z'0F0F0F0F0F0F0F0F', int64))
    r = iand(ior(r, shiftr(r, 4)),  int(z'00FF00FF00FF00FF', int64))
    r = iand(ior(r, shiftr(r, 8)),  int(z'0000FFFF0000FFFF', int64))
    r = iand(ior(r, shiftr(r, 16)), int(z'00000000FFFFFFFF', int64))
  end function compact_bits

  pure integer(int32) function bit_length(v) result(nb)
    integer(int64), intent(in) :: v
    if (v <= 0_int64) then
       nb = 0
    else
       nb = 64 - leadz(v)
    end if
  end function bit_length

  pure integer(int64) function mix64(a) result(z)
    integer(int64), intent(in) :: a
    z = a + (-7046029254386353131_int64)
    z = ieor(z, shiftr(z, 30)) * (-4658895280553007687_int64)
    z = ieor(z, shiftr(z, 27)) * (-7723592293110705685_int64)
    z = ieor(z, shiftr(z, 31))
  end function mix64

  !> left-side hash of TrapMergeModule's canon_sort
  pure integer(int64) function canon_lhash(t) result(h)
    type(Trapezoid), intent(in) :: t
    h = iand(mix64(mix64(mix64(mix64(int(t%l%ax, int64)) + t%l%k) + t%l%dx) + t%l%dy), 4294967295_int64)
  end function canon_lhash

  !> canon_sort key of TrapMergeModule (row, then a hash of the left side), shifted by ybias
  pure integer(int64) function canon_key_biased(t, ybias) result(key)
    type(Trapezoid), intent(in) :: t
    integer(int64), intent(in) :: ybias
    key = (int(t%y1, int64) - ybias)*4294967296_int64 + canon_lhash(t)
  end function canon_key_biased

  !> Pack v (0 <= v < 2**w, w <= 63) into a block-local word buffer at relative bit pos.
  pure subroutine put_bits_local(lbuf, rel_pos, v, w)
    integer(int64), intent(inout) :: lbuf(:)
    integer(int64), intent(in) :: rel_pos, v
    integer(int32), intent(in) :: w
    integer(int64) :: lw
    integer :: off
    if (w <= 0) return
    lw = rel_pos / 64_int64 + 1_int64
    off = int(iand(rel_pos, 63_int64))
    lbuf(lw) = ior(lbuf(lw), shiftl(v, off))
    if (off + w > 64) then
       lbuf(lw + 1_int64) = ior(lbuf(lw + 1_int64), shiftr(v, 64 - off))
    end if
  end subroutine put_bits_local

  pure integer(int64) function get_bits(p, pos, w) result(r)
    integer(int64), intent(in) :: p(:)
    integer(int64), intent(in) :: pos
    integer(int32), intent(in) :: w
    integer(int64) :: iw
    integer :: off
    r = 0
    if (w <= 0) return
    iw = pos / 64 + 1
    off = int(mod(pos, 64_int64))
    r = shiftr(p(iw), off)
    if (off + w > 64) r = ior(r, shiftl(p(iw + 1), 64 - off))
    if (w < 64) r = iand(r, shiftr(-1_int64, 64 - w))
  end function get_bits

  integer(int64) function CompactTrapBytes(C) result(nb)
    type(CompactTrap), intent(in) :: C
    nb = 0
    if (allocated(C%packed)) nb = nb + 8_int64 * size(C%packed, kind=int64)
    if (allocated(C%blk_base)) nb = nb + 8_int64 * size(C%blk_base, kind=int64)
    if (allocated(C%blk_bitoff)) nb = nb + 8_int64 * size(C%blk_bitoff, kind=int64)
    if (allocated(C%blk_sbase)) nb = nb + 4_int64 * size(C%blk_sbase, kind=int64)
    if (allocated(C%blk_kw)) nb = nb + size(C%blk_kw, kind=int64)
    if (allocated(C%blk_sw)) nb = nb + 2_int64 * size(C%blk_sw, kind=int64)
    if (allocated(C%blk_box)) nb = nb + 8_int64 * size(C%blk_box, kind=int64)
    if (allocated(C%sh_h)) nb = nb + 32_int64 * size(C%sh_h, kind=int64)
    if (allocated(C%sl_dx)) nb = nb + 8_int64 * size(C%sl_dx, kind=int64)
    if (allocated(C%blk_cb)) nb = nb + 9_int64 * size(C%blk_cb, kind=int64)
  end function CompactTrapBytes

  subroutine CompactTrapRelease(C)
    type(CompactTrap), intent(inout) :: C
    if (allocated(C%sl_dx)) deallocate(C%sl_dx)
    if (allocated(C%sl_dy)) deallocate(C%sl_dy)
    if (allocated(C%sh_h)) deallocate(C%sh_h)
    if (allocated(C%sh_w)) deallocate(C%sh_w)
    if (allocated(C%sh_ls)) deallocate(C%sh_ls)
    if (allocated(C%sh_lk)) deallocate(C%sh_lk)
    if (allocated(C%sh_rs)) deallocate(C%sh_rs)
    if (allocated(C%sh_rk)) deallocate(C%sh_rk)
    if (allocated(C%blk_base)) deallocate(C%blk_base)
    if (allocated(C%blk_bitoff)) deallocate(C%blk_bitoff)
    if (allocated(C%blk_sbase)) deallocate(C%blk_sbase)
    if (allocated(C%blk_kw)) deallocate(C%blk_kw)
    if (allocated(C%blk_sw)) deallocate(C%blk_sw)
    if (allocated(C%blk_box)) deallocate(C%blk_box)
    if (allocated(C%packed)) deallocate(C%packed)
    if (allocated(C%blk_cb)) deallocate(C%blk_cb)
    if (allocated(C%blk_cw)) deallocate(C%blk_cw)
    C%inline = .false.
    C%n = 0; C%nblk = 0; C%nshape = 0; C%nslope = 0; C%ox = 0; C%oy = 0
    C%canonical = .false.
  end subroutine CompactTrapRelease

  !> dst takes over src (allocations moved); src is left empty.
  subroutine CompactTrapMove(src, dst)
    type(CompactTrap), intent(inout) :: src, dst
    call CompactTrapRelease(dst)
    dst%n = src%n; dst%nblk = src%nblk; dst%nshape = src%nshape; dst%nslope = src%nslope
    dst%ox = src%ox; dst%oy = src%oy; dst%canonical = src%canonical
    if (allocated(src%sl_dx)) call move_alloc(src%sl_dx, dst%sl_dx)
    if (allocated(src%sl_dy)) call move_alloc(src%sl_dy, dst%sl_dy)
    if (allocated(src%sh_h)) call move_alloc(src%sh_h, dst%sh_h)
    if (allocated(src%sh_w)) call move_alloc(src%sh_w, dst%sh_w)
    if (allocated(src%sh_ls)) call move_alloc(src%sh_ls, dst%sh_ls)
    if (allocated(src%sh_lk)) call move_alloc(src%sh_lk, dst%sh_lk)
    if (allocated(src%sh_rs)) call move_alloc(src%sh_rs, dst%sh_rs)
    if (allocated(src%sh_rk)) call move_alloc(src%sh_rk, dst%sh_rk)
    if (allocated(src%blk_base)) call move_alloc(src%blk_base, dst%blk_base)
    if (allocated(src%blk_bitoff)) call move_alloc(src%blk_bitoff, dst%blk_bitoff)
    if (allocated(src%blk_sbase)) call move_alloc(src%blk_sbase, dst%blk_sbase)
    if (allocated(src%blk_kw)) call move_alloc(src%blk_kw, dst%blk_kw)
    if (allocated(src%blk_sw)) call move_alloc(src%blk_sw, dst%blk_sw)
    if (allocated(src%blk_box)) call move_alloc(src%blk_box, dst%blk_box)
    if (allocated(src%packed)) call move_alloc(src%packed, dst%packed)
    if (allocated(src%blk_cb)) call move_alloc(src%blk_cb, dst%blk_cb)
    if (allocated(src%blk_cw)) call move_alloc(src%blk_cw, dst%blk_cw)
    dst%inline = src%inline
    call CompactTrapRelease(src)
  end subroutine CompactTrapMove

  !> t(1:n) is in the canonical order of TrapMergeModule's canon_sort.
  logical function CompactTrapIsCanonical(t, n) result(ok)
    type(Trapezoid), intent(in) :: t(:)
    integer(int64), intent(in) :: n
    integer(int64) :: i, bad, ha, hb
    bad = 0
    !$omp parallel do private(ha, hb) reduction(+:bad)
    do i = 1, n - 1
       if (t(i)%y1 > t(i + 1)%y1) then
          bad = bad + 1
       else if (t(i)%y1 == t(i + 1)%y1) then
          ha = canon_lhash(t(i)); hb = canon_lhash(t(i + 1))
          if (ha > hb) then
             bad = bad + 1
          else if (ha == hb) then
             if (trap_less(t(i + 1), t(i))) bad = bad + 1
          end if
       end if
    end do
    !$omp end parallel do
    ok = bad == 0
  end function CompactTrapIsCanonical

  !> Sort t(1:n) into the canonical order of TrapMergeModule (identical to its canon_sort:
  !> key = row and left-side hash, equal keys ordered by trap_less).
  subroutine CompactTrapCanonSort(t, n)
    type(Trapezoid), intent(inout) :: t(:)
    integer(int64), intent(in) :: n
    integer(int64), allocatable :: key(:)
    integer(int32), allocatable :: idx(:)
    type(Trapezoid), allocatable :: tmp(:)
    type(Trapezoid) :: tv
    integer(int64) :: i, p, q, r, iv, ybias
    if (n < 2) return
    ! Bias by -2**31 so (int(y1, int64) - ybias) lies in [0, 2**32 - 1] for every int32 y1;
    ! CompactSortPairs sorts as unsigned uint64, preserving exact ascending (y1, lhash) order.
    ybias = -K31
    allocate(key(n), idx(n))
    !$omp parallel do
    do i = 1, n
       key(i) = canon_key_biased(t(i), ybias)
       idx(i) = int(i, int32)
    end do
    !$omp end parallel do
    call CompactSortPairs(key, idx, n)
    p = 1
    do while (p <= n)
       r = p
       do while (r < n)
          if (key(r + 1) /= key(p)) exit
          r = r + 1
       end do
       do q = p + 1, r
          iv = idx(q); tv = t(iv); i = q - 1
          do while (i >= p)
             if (.not. trap_less(tv, t(idx(i)))) exit
             idx(i + 1) = idx(i); i = i - 1
          end do
          idx(i + 1) = int(iv, int32)
       end do
       p = r + 1
    end do
    deallocate(key)
    allocate(tmp(n))
    !$omp parallel do
    do i = 1, n
       tmp(i) = t(idx(i))
    end do
    !$omp end parallel do
    !$omp parallel do
    do i = 1, n
       t(i) = tmp(i)
    end do
    !$omp end parallel do
  end subroutine CompactTrapCanonSort

  !------------------------------------------------------------------ encode
  !> status: 0 ok, 2 anchor range >= 2**31, 3 too many pieces (n >= 2**30). C is released on error.
  !> mode: 0 (default) automatic (shape table when shapes repeat: nshape*4 <= n, else inline
  !> columns), 1 shape table, 2 inline columns.
  subroutine CompactTrapEncode(t, n, C, status, mode)
    type(Trapezoid), intent(in) :: t(:)
    integer(int64), intent(in) :: n
    type(CompactTrap), intent(inout) :: C
    integer, intent(out) :: status
    integer, intent(in), optional :: mode
    integer(int64) :: cmin(6), cmax(6), cv(6)
    integer(int32) :: cwid(6)
    integer :: md, jc
    integer(int64), allocatable :: skey(:), shp(:), mk(:)
    integer(int32), allocatable :: idx(:), slope_of(:), sid(:), ord(:), rep(:), first(:)
    integer(int64) :: i, j, p, r, q, ns, nsh, xmax, ymax, nb, b, i0, m, kmax, smin, smax, pos
    integer(int64) :: x1, y1, x2, y2, bx1, by1, bx2, by2, nwords, xmin, ymin
    integer(int32) :: iv, nrep, kw, sw
    integer(int64), allocatable :: bits(:)
    logical :: found
    call CompactTrapRelease(C)
    status = 0
    md = 0
    if (present(mode)) md = mode
    if (n <= 0) then
       C%canonical = .true.; return
    end if
    if (n >= 1073741824_int64) then
       status = 3; return
    end if
    xmin = huge(xmin); ymin = huge(ymin); xmax = -huge(xmax); ymax = -huge(ymax)
    !$omp parallel do reduction(min:xmin, ymin) reduction(max:xmax, ymax)
    do i = 1, n
       xmin = min(xmin, int(t(i)%l%ax, int64)); ymin = min(ymin, int(t(i)%y1, int64))
       xmax = max(xmax, int(t(i)%l%ax, int64)); ymax = max(ymax, int(t(i)%y1, int64))
    end do
    !$omp end parallel do
    C%ox = xmin; C%oy = ymin
    if (xmax - C%ox >= K31 .or. ymax - C%oy >= K31) then
       call CompactTrapRelease(C); status = 2; return
    end if
    C%n = n
    C%canonical = CompactTrapIsCanonical(t, n)

    ! ---- slope dictionary: key dx << 32 | dy (dy > 0 fits 31 bits), sorted, ids in key order
    allocate(skey(2*n), idx(2*n), slope_of(2*n))
    !$omp parallel do
    do i = 1, n
       skey(2*i - 1) = shiftl(int(t(i)%l%dx, int64), 32) + int(t(i)%l%dy, int64)
       skey(2*i)     = shiftl(int(t(i)%r%dx, int64), 32) + int(t(i)%r%dy, int64)
       idx(2*i - 1) = int(2*i - 1, int32); idx(2*i) = int(2*i, int32)
    end do
    !$omp end parallel do
    call CompactSortPairs(skey, idx, 2*n)
    ns = 0
    do i = 1, 2*n
       if (i == 1) then
          ns = 1
       else if (skey(i) /= skey(i - 1)) then
          ns = ns + 1
       end if
       slope_of(idx(i)) = int(ns, int32)
    end do
    C%nslope = ns
    allocate(C%sl_dx(ns), C%sl_dy(ns))
    do i = 1, 2*n
       j = slope_of(idx(i))
       if (mod(int(idx(i), int64), 2_int64) == 1) then
          q = (int(idx(i), int64) + 1) / 2
          C%sl_dx(j) = t(q)%l%dx; C%sl_dy(j) = t(q)%l%dy
       else
          q = int(idx(i), int64) / 2
          C%sl_dx(j) = t(q)%r%dx; C%sl_dy(j) = t(q)%r%dy
       end if
    end do
    deallocate(skey, idx)

    ! ---- shape table: skip completely when inline mode is forced (md == 2)
    allocate(idx(n))
    if (md == 2) then
       C%inline = .true.
       C%nshape = 0
       allocate(C%sh_h(0), C%sh_w(0), C%sh_ls(0), C%sh_lk(0), C%sh_rs(0), C%sh_rk(0))
    else
       allocate(shp(n), sid(n))
       !$omp parallel do
       do i = 1, n
          shp(i) = shiftr(mix64(mix64(mix64(mix64(mix64(mix64( &
               int(t(i)%y2, int64) - t(i)%y1) + slope_of(2*i - 1)) + t(i)%l%k) + slope_of(2*i)) &
               + t(i)%r%k) + (int(t(i)%r%ax, int64) - t(i)%l%ax)), 1)
          idx(i) = int(i, int32)
       end do
       !$omp end parallel do
       call CompactSortPairs(shp, idx, n)
       nsh = 0
       allocate(rep(64), first(1024))
       p = 1
       do while (p <= n)
          r = p
          do while (r < n)
             if (shp(r + 1) /= shp(p)) exit
             r = r + 1
          end do
          nrep = 0
          do q = p, r
             iv = idx(q)
             found = .false.
             do j = 1, nrep
                if (same_shape(int(iv, int64), int(rep(j), int64))) then
                   sid(iv) = sid(rep(j)); found = .true.; exit
                end if
             end do
             if (.not. found) then
                nsh = nsh + 1
                sid(iv) = int(nsh, int32)
                if (nsh > size(first)) call grow_i32(first)
                first(nsh) = iv
                if (nrep == size(rep)) call grow_i32(rep)
                nrep = nrep + 1; rep(nrep) = iv
             end if
          end do
          p = r + 1
       end do
       deallocate(shp, rep)
       C%inline = (md == 0 .and. nsh * 4 > n)
       if (C%inline) then
          deallocate(first, sid)
          allocate(C%sh_h(0), C%sh_w(0), C%sh_ls(0), C%sh_lk(0), C%sh_rs(0), C%sh_rk(0))
          C%nshape = 0
       else
          C%nshape = nsh
          allocate(C%sh_h(nsh), C%sh_w(nsh), C%sh_ls(nsh), C%sh_lk(nsh), C%sh_rs(nsh), C%sh_rk(nsh))
          !$omp parallel do private(i)
          do j = 1, nsh
             i = first(j)
             C%sh_h(j) = int(t(i)%y2, int64) - t(i)%y1
             C%sh_w(j) = int(t(i)%r%ax, int64) - t(i)%l%ax
             C%sh_ls(j) = slope_of(2*i - 1); C%sh_lk(j) = t(i)%l%k
             C%sh_rs(j) = slope_of(2*i);     C%sh_rk(j) = t(i)%r%k
          end do
          !$omp end parallel do
          deallocate(first)
       end if
    end if

    ! ---- Morton keys, sorted by (key, sid) in shape mode or key in inline mode
    allocate(mk(n))
    !$omp parallel do
    do i = 1, n
       mk(i) = ior(spread_bits(int(t(i)%l%ax, int64) - C%ox), shiftl(spread_bits(int(t(i)%y1, int64) - C%oy), 1))
       idx(i) = int(i, int32)
    end do
    !$omp end parallel do
    call CompactSortPairs(mk, idx, n)
    if (.not. C%inline) then
       p = 1
       do while (p <= n)
          r = p
          do while (r < n)
             if (mk(r + 1) /= mk(p)) exit
             r = r + 1
          end do
          do q = p + 1, r                                ! insertion sort of the run by sid
             iv = idx(q); i = q - 1
             do while (i >= p)
                if (sid(idx(i)) <= sid(iv)) exit
                idx(i + 1) = idx(i); i = i - 1
             end do
             idx(i + 1) = iv
          end do
          p = r + 1
       end do
       allocate(ord(n))
       !$omp parallel do
       do i = 1, n
          ord(i) = sid(idx(i))
       end do
       !$omp end parallel do
       deallocate(sid)
    end if

    ! ---- blocks
    nb = (n + K_CT_BLOCK - 1) / K_CT_BLOCK
    C%nblk = nb
    allocate(C%blk_base(nb), C%blk_bitoff(nb + 1), C%blk_sbase(nb), C%blk_kw(nb), C%blk_sw(nb), &
             C%blk_box(4, nb), bits(nb))
    if (C%inline) then
       allocate(C%blk_cb(6, nb), C%blk_cw(6, nb))
    end if
    !$omp parallel do private(i0, m, kmax, smin, smax, i, bx1, by1, bx2, by2, x1, y1, x2, y2, kw, sw, &
    !$omp&   cmin, cmax, cv, cwid, jc)
    do b = 1, nb
       i0 = (b - 1) * K_CT_BLOCK
       m = min(K_CT_BLOCK, n - i0)
       kmax = 0; smin = huge(smin); smax = -huge(smax)
       bx1 = huge(bx1); by1 = huge(by1); bx2 = -huge(bx2); by2 = -huge(by2)
       do i = i0 + 1, i0 + m
          if (i > i0 + 1) kmax = max(kmax, mk(i) - mk(i - 1))
          if (.not. C%inline) then
             smin = min(smin, int(ord(i), int64)); smax = max(smax, int(ord(i), int64))
          end if
          call trap_mbr(t(idx(i)), x1, y1, x2, y2)
          bx1 = min(bx1, x1); by1 = min(by1, y1); bx2 = max(bx2, x2); by2 = max(by2, y2)
       end do
       kw = bit_length(kmax)
       if (C%inline) then
          cmin = huge(cmin); cmax = -huge(cmax)
          do i = i0 + 1, i0 + m
             call shape_cols(idx(i), cv)
             cmin = min(cmin, cv); cmax = max(cmax, cv)
          end do
          sw = 0
          do jc = 1, 6
             cwid(jc) = bit_length(cmax(jc) - cmin(jc))
             sw = sw + cwid(jc)
             C%blk_cb(jc, b) = cmin(jc); C%blk_cw(jc, b) = int(cwid(jc), int8)
          end do
          smin = 0
       else
          sw = bit_length(smax - smin)
       end if
       C%blk_base(b) = mk(i0 + 1)
       C%blk_sbase(b) = int(smin, int32)
       C%blk_kw(b) = int(kw, int8); C%blk_sw(b) = int(sw, int16)
       C%blk_box(1, b) = bx1; C%blk_box(2, b) = by1
       C%blk_box(3, b) = bx2; C%blk_box(4, b) = by2
       bits(b) = (m - 1) * int(kw, int64) + m * int(sw, int64)
    end do
    !$omp end parallel do
    C%blk_bitoff(1) = 0
    do b = 1, nb
       C%blk_bitoff(b + 1) = C%blk_bitoff(b) + bits(b)
    end do
    nwords = C%blk_bitoff(nb + 1) / 64 + 2
    allocate(C%packed(nwords))
    C%packed = 0
    block
      integer(int64) :: max_bw, w0, w1, bbits, kword
      integer(int32) :: nw
      integer(int64), allocatable :: lbuf(:)
      max_bw = maxval(bits) / 64_int64 + 3_int64
      !$omp parallel private(b, i0, m, pos, i, kw, sw, cv, jc, bbits, w0, w1, nw, kword, lbuf)
      allocate(lbuf(max_bw))
      !$omp do
      do b = 1, nb
         bbits = bits(b)
         if (bbits <= 0_int64) cycle
         i0 = (b - 1) * K_CT_BLOCK
         m = min(K_CT_BLOCK, n - i0)
         kw = int(C%blk_kw(b), int32); sw = int(C%blk_sw(b), int32)
         w0 = C%blk_bitoff(b) / 64_int64 + 1_int64
         w1 = (C%blk_bitoff(b) + bbits - 1_int64) / 64_int64 + 1_int64
         nw = int(w1 - w0 + 1_int64, int32)
         lbuf(1:nw) = 0_int64
         pos = C%blk_bitoff(b) - (w0 - 1_int64) * 64_int64
         do i = i0 + 2, i0 + m
            call put_bits_local(lbuf, pos, mk(i) - mk(i - 1), kw)
            pos = pos + int(kw, int64)
         end do
         if (C%inline) then
            do i = i0 + 1, i0 + m
               call shape_cols(idx(i), cv)
               do jc = 1, 6
                  call put_bits_local(lbuf, pos, cv(jc) - C%blk_cb(jc, b), int(C%blk_cw(jc, b), int32))
                  pos = pos + int(C%blk_cw(jc, b), int64)
               end do
            end do
         else
            do i = i0 + 1, i0 + m
               call put_bits_local(lbuf, pos, int(ord(i), int64) - C%blk_sbase(b), sw)
               pos = pos + int(sw, int64)
            end do
         end if
         !$omp atomic update
         C%packed(w0) = ior(C%packed(w0), lbuf(1))
         if (nw > 1) then
            do kword = 2, nw - 1
               C%packed(w0 + kword - 1_int64) = lbuf(kword)
            end do
            !$omp atomic update
            C%packed(w1) = ior(C%packed(w1), lbuf(nw))
         end if
      end do
      !$omp end do
      deallocate(lbuf)
      !$omp end parallel
    end block
    deallocate(mk, idx, bits, slope_of)
    if (allocated(ord)) deallocate(ord)
  contains
    subroutine shape_cols(j0, v)
      integer(int32), intent(in) :: j0
      integer(int64), intent(out) :: v(6)
      integer(int64) :: j
      j = j0
      v(1) = int(t(j)%y2, int64) - t(j)%y1
      v(2) = int(t(j)%r%ax, int64) - t(j)%l%ax
      v(3) = t(j)%l%k; v(4) = t(j)%r%k
      v(5) = slope_of(2*j - 1); v(6) = slope_of(2*j)
    end subroutine shape_cols
    logical function same_shape(a, c) result(eq)
      integer(int64), intent(in) :: a, c
      eq = (int(t(a)%y2, int64) - t(a)%y1) == (int(t(c)%y2, int64) - t(c)%y1) .and. &
           slope_of(2*a - 1) == slope_of(2*c - 1) .and. t(a)%l%k == t(c)%l%k .and. &
           slope_of(2*a) == slope_of(2*c) .and. t(a)%r%k == t(c)%r%k .and. &
           (int(t(a)%r%ax, int64) - t(a)%l%ax) == (int(t(c)%r%ax, int64) - t(c)%l%ax)
    end function same_shape
  end subroutine CompactTrapEncode

  subroutine grow_i32(a)
    integer(int32), allocatable, intent(inout) :: a(:)
    integer(int32), allocatable :: g(:)
    allocate(g(2*size(a)))
    g(1:size(a)) = a
    call move_alloc(g, a)
  end subroutine grow_i32

  !------------------------------------------------------------------ decode
  !> Pieces of block b into t(o+1 : o+m) (m = pieces of the block).
  subroutine decode_block(C, b, t, o)
    type(CompactTrap), intent(in) :: C
    integer(int64), intent(in) :: b, o
    type(Trapezoid), intent(inout) :: t(:)
    integer(int64) :: m, i, pos, key, s, x, y
    integer(int64) :: kd(K_CT_BLOCK), cv(6)
    integer(int32) :: kw, sw
    integer :: jc
    m = min(K_CT_BLOCK, C%n - (b - 1) * K_CT_BLOCK)
    kw = int(C%blk_kw(b), int32); sw = int(C%blk_sw(b), int32)
    pos = C%blk_bitoff(b)
    kd(1) = C%blk_base(b)
    do i = 2, m
       kd(i) = kd(i - 1) + get_bits(C%packed, pos, kw)
       pos = pos + kw
    end do
    if (C%inline) then
       do i = 1, m
          do jc = 1, 6
             cv(jc) = C%blk_cb(jc, b) + get_bits(C%packed, pos, int(C%blk_cw(jc, b), int32))
             pos = pos + C%blk_cw(jc, b)
          end do
          x = compact_bits(kd(i)) + C%ox
          y = compact_bits(shiftr(kd(i), 1)) + C%oy
          t(o + i)%y1 = int(y, int32)
          t(o + i)%y2 = int(y + cv(1), int32)
          t(o + i)%l = TrapSide(int(x, int32), int(cv(3), int32), C%sl_dx(cv(5)), C%sl_dy(cv(5)))
          t(o + i)%r = TrapSide(int(x + cv(2), int32), int(cv(4), int32), C%sl_dx(cv(6)), C%sl_dy(cv(6)))
       end do
       return
    end if
    do i = 1, m
       key = kd(i)
       s = C%blk_sbase(b) + get_bits(C%packed, pos, sw)
       pos = pos + sw
       x = compact_bits(key) + C%ox
       y = compact_bits(shiftr(key, 1)) + C%oy
       t(o + i)%y1 = int(y, int32)
       t(o + i)%y2 = int(y + C%sh_h(s), int32)
       t(o + i)%l = TrapSide(int(x, int32), C%sh_lk(s), C%sl_dx(C%sh_ls(s)), C%sl_dy(C%sh_ls(s)))
       t(o + i)%r = TrapSide(int(x + C%sh_w(s), int32), C%sh_rk(s), C%sl_dx(C%sh_rs(s)), C%sl_dy(C%sh_rs(s)))
    end do
  end subroutine decode_block

  !> t is (re)allocated to C%n and filled in storage (Morton) order, or in canonical order when
  !> canonical = .true. (equal to the encoded input record for record if C%canonical).
  subroutine CompactTrapDecode(C, t, canonical)
    type(CompactTrap), intent(in) :: C
    type(Trapezoid), allocatable, intent(inout) :: t(:)
    logical, intent(in), optional :: canonical
    integer(int64) :: b
    if (allocated(t)) deallocate(t)
    allocate(t(max(1_int64, C%n)))
    if (C%n <= 0) return
    !$omp parallel do schedule(dynamic, 64)
    do b = 1, C%nblk
       call decode_block(C, b, t, (b - 1) * K_CT_BLOCK)
    end do
    !$omp end parallel do
    if (present(canonical)) then
       if (canonical) call CompactTrapCanonSort(t, C%n)
    end if
  end subroutine CompactTrapDecode

  !> The pieces whose exact MBR meets the closed window [wx1, wx2] x [wy1, wy2], in storage
  !> order: only the blocks whose MBR meets the window are decoded. t is (re)allocated; m = count.
  subroutine CompactTrapDecodeWindow(C, wx1, wy1, wx2, wy2, t, m)
    type(CompactTrap), intent(in) :: C
    integer(int64), intent(in) :: wx1, wy1, wx2, wy2
    type(Trapezoid), allocatable, intent(inout) :: t(:)
    integer(int64), intent(out) :: m
    integer(int64), allocatable :: off(:)
    logical, allocatable :: keep(:)
    integer(int64) :: b, nsel, i, x1, y1, x2, y2
    if (allocated(t)) deallocate(t)
    m = 0
    if (C%n <= 0) then
       allocate(t(1)); return
    end if
    allocate(off(C%nblk + 1))
    off(1) = 0
    do b = 1, C%nblk
       nsel = 0
       if (C%blk_box(1, b) <= wx2 .and. C%blk_box(3, b) >= wx1 .and. &
           C%blk_box(2, b) <= wy2 .and. C%blk_box(4, b) >= wy1) nsel = min(K_CT_BLOCK, C%n - (b - 1) * K_CT_BLOCK)
       off(b + 1) = off(b) + nsel
    end do
    allocate(t(max(1_int64, off(C%nblk + 1))), keep(max(1_int64, off(C%nblk + 1))))
    !$omp parallel do schedule(dynamic, 64)
    do b = 1, C%nblk
       if (off(b + 1) > off(b)) call decode_block(C, b, t, off(b))
    end do
    !$omp end parallel do
    !$omp parallel do private(x1, y1, x2, y2)
    do i = 1, off(C%nblk + 1)
       call trap_mbr(t(i), x1, y1, x2, y2)
       keep(i) = x1 <= wx2 .and. x2 >= wx1 .and. y1 <= wy2 .and. y2 >= wy1
    end do
    !$omp end parallel do
    do i = 1, off(C%nblk + 1)
       if (keep(i)) then
          m = m + 1
          if (m /= i) t(m) = t(i)
       end if
    end do
  end subroutine CompactTrapDecodeWindow

end module CompactTrapModule
