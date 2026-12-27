! File   : compact_layer.f90
! Author : Sandeep Koranne (C) 2026
! Purpose: Compact, exact representation of a rectilinear layer as sorted 64-bit keys.
!
!  Layout data is heavily quantized: every layer's box *centre sums* (x1+x2, y1+y2) lie
!  on a coarse grid (5..40 DBU in SKY130 data) and a layer uses few distinct (w,h)
!  shapes (contacts/vias: exactly one; drawing layers: 18..6600).  So a box is fully
!  described by (quantized centre, shape id):
!
!     key = morton( (x1+x2-ox)/g , (y1+y2-oy)/g ) << sbits  |  shape_id
!
!  with a per-layer shape table (w,h).  Decoding is exact: x1 = (sx - w)/2 where
!  sx = x1+x2, because sx - w = 2*x1.  For a single-shape (contact) layer sbits = 0 and
!  the key is just the Morton code of the centre.
!
!  Hot form : keys(1:n), sorted ascending (8 B/box), exact duplicates removed.
!             Sorted Morton order is also a good R-tree packing order, so a decoded
!             layer is marked SORT and goes straight to BuildRTree.
!  Cold form: blocks of K_CL_BLOCK keys, each stored as base key + fixed-width deltas
!             (frame-of-reference bit packing, 2..4.5 B/box on SKY130 data), plus one
!             MBR per block (0.125 B/box) as a coarse spatial index.  Blocks decode
!             independently (OpenMP over blocks; same layout suits a GPU decode).
!
!  2*cbits + sbits must be <= 62 (keys stay non-negative int64); otherwise encoding
!  reports status /= 0 and the caller keeps the plain Box array.
!
!  Key order: keys and the (w,h) shape keys whk = w<<32 | h are sorted with an *unsigned*
!  64-bit sort (Thrust / std::sort on uint64) and searched with Fortran's *signed* `<`.
!  The two orders agree because every such key is non-negative: Morton keys use at most 62
!  bits, and CompactEncode rejects (status 2) any box whose width or height does not fit a
!  non-negative int32, so w < 2**31 and h < 2**31. All coordinate differences are formed in
!  int64 (int(x2,int64) - int(x1,int64)), never in the 32-bit coordinate kind.
module CompactLayerModule
  use, intrinsic :: iso_fortran_env, only: int8, int32, int64, real64
  use, intrinsic :: iso_c_binding, only: c_loc, c_int32_t, c_int64_t, c_ptr, c_null_ptr
  use CommonModule, only: K_COORDINATE_KIND
  use GeometryModule, only: Box
  use ProfilerModule, only: PhaseBegin, PhaseEnd
  use GeomBackendModule, only: K_SCHEME_PLAIN, K_GB_LANES, GeomBlock, gb_encode_block, &
       gb_pack_payload, gb_unpack_payload, gb_put_bits, gb_require_plain, gb_bit_length
  use omp_lib
  implicit none
  private

  public :: CompactLayer, CompactEncode, CompactDecode, CompactPack, CompactUnpack, &
       CompactRelease, CompactBytes, CompactPrintStats, CompactKeyOf, CompactKeySidOf, K_CL_BLOCK, &
       CompactDecodeBlocks, CompactMove, CompactDecodeCold, BoxSetHash, CompactMergeParts, CompactSortU64, CompactDecodeColdInto, &
       CompactSortPairs, CompactValidate, CompactEncodeLevels

  integer(kind=int64), parameter :: K_CL_BLOCK = 128_int64
  !> largest width/height the int32 shape table holds (and keeps w<<32|h non-negative)
  integer(kind=int64), parameter :: K_MAX_WH = int(huge(0_int32), int64)
  !> per-thread (w,h) shape hash set of CompactEncode: 2**K_SH_LG slots, at most half used
  integer, parameter :: K_SH_LG = 14
  integer(kind=int64), parameter :: K_SH_TAB = 2_int64**K_SH_LG

  type :: CompactLayer
     integer(kind=int64) :: n = 0              !< number of (unique) boxes
     integer(kind=int64) :: n_input = 0        !< boxes before duplicate removal
     integer(kind=int64) :: ox = 0, oy = 0     !< origin of centre sums
     integer(kind=int64) :: grid = 1           !< gcd of centre sums (relative to origin)
     integer(kind=int32) :: cbits = 0, sbits = 0
     integer(kind=int32), allocatable :: shape_w(:), shape_h(:)
     !> hot form
     integer(kind=int64), allocatable :: keys(:)
     !> cold form
     integer(kind=int64), allocatable :: blk_base(:)     !< first key of each block
     integer(kind=int64), allocatable :: blk_bitoff(:)   !< bit offset of the block's deltas
     integer(kind=int8),  allocatable :: blk_width(:)    !< delta width in bits (0..62)
     integer(kind=int64), allocatable :: packed(:)       !< delta bit stream, LSB first
     !> coarse spatial index (one MBR per block), valid in both forms
     type(Box), allocatable :: blk_mbr(:)
     integer(kind=int64) :: nblk = 0
     !> wide layers (2*cbits + sbits > 62): keys hold the Morton code only and the shape
     !> ids live in a parallel stream, sid (hot, int32) / sidpack (cold, sbits per box).
     logical :: wide = .false.
     integer(kind=int32), allocatable :: sid(:)
     integer(kind=int64), allocatable :: sidpack(:)
     !> computable-form scheme of the block payloads (GeomBackendModule: 0 = plain; the FHE
     !> ids are reserved). Headers (blk_base, blk_bitoff, blk_width, blk_mbr, n) are public.
     integer(kind=int32) :: scheme = K_SCHEME_PLAIN
     !> at-rest entropy form (compact_entropy.f90): when frozen, packed(:) is released and the
     !> payload lives in zbuf as zstd pages of varint deltas; ops must thaw first.
     logical :: frozen = .false.
     integer(kind=int64) :: zpage = 0                    !< blocks per entropy page
     integer(kind=int64) :: npacked = 0                  !< size(packed) to restore
     integer(kind=int64), allocatable :: zoff(:)         !< npages+1, 0-based byte offsets
     integer(kind=int64), allocatable :: zraw(:)         !< raw (varint) bytes per page
     integer(kind=int8),  allocatable :: zbuf(:)
  end type CompactLayer

  interface
     function thrust_sort_u64_host(h_keys, n) result(rc) bind(c, name="thrust_sort_u64_host")
       import :: c_ptr, c_int64_t, c_int32_t
       type(c_ptr), value :: h_keys
       integer(c_int64_t), value :: n
       integer(c_int32_t) :: rc
     end function thrust_sort_u64_host
     function thrust_sort_u64_i32_host(h_keys, h_vals, n) result(rc) bind(c, name="thrust_sort_u64_i32_host")
       import :: c_ptr, c_int64_t, c_int32_t
       type(c_ptr), value :: h_keys, h_vals
       integer(c_int64_t), value :: n
       integer(c_int32_t) :: rc
     end function thrust_sort_u64_i32_host
     !> gpu_morton.cu: encode (and pack) on the device; see there for meta
     function compact_gpu_encode(boxes, n, blk, pack, meta, rc) result(h) bind(c, name="magparser_compact_gpu_encode")
       import :: c_ptr, c_int64_t, c_int32_t
       type(c_ptr), value :: boxes
       integer(c_int64_t), value :: n, blk
       integer(c_int32_t), value :: pack
       integer(c_int64_t), intent(out) :: meta(10)
       integer(c_int32_t), intent(out) :: rc
       type(c_ptr) :: h
     end function compact_gpu_encode
     function compact_gpu_fetch(h, shp, mbr, keys, base, off, width, packed) result(rc) bind(c, name="magparser_compact_gpu_fetch")
       import :: c_ptr, c_int32_t
       type(c_ptr), value :: h, shp, mbr, keys, base, off, width, packed
       integer(c_int32_t) :: rc
     end function compact_gpu_fetch
  end interface

contains

  !------------------------------------------------------------------ bit helpers
  pure elemental integer(kind=int64) function spread_bits(v) result(r)
    integer(kind=int64), intent(in) :: v      !< < 2**31
    r = iand(v, int(z'00000000FFFFFFFF', int64))
    r = iand(ior(r, shiftl(r, 16)), int(z'0000FFFF0000FFFF', int64))
    r = iand(ior(r, shiftl(r, 8)),  int(z'00FF00FF00FF00FF', int64))
    r = iand(ior(r, shiftl(r, 4)),  int(z'0F0F0F0F0F0F0F0F', int64))
    r = iand(ior(r, shiftl(r, 2)),  int(z'3333333333333333', int64))
    r = iand(ior(r, shiftl(r, 1)),  int(z'5555555555555555', int64))
  end function spread_bits

  pure elemental integer(kind=int64) function compact_bits(v) result(r)
    integer(kind=int64), intent(in) :: v
    r = iand(v, int(z'5555555555555555', int64))
    r = iand(ior(r, shiftr(r, 1)),  int(z'3333333333333333', int64))
    r = iand(ior(r, shiftr(r, 2)),  int(z'0F0F0F0F0F0F0F0F', int64))
    r = iand(ior(r, shiftr(r, 4)),  int(z'00FF00FF00FF00FF', int64))
    r = iand(ior(r, shiftr(r, 8)),  int(z'0000FFFF0000FFFF', int64))
    r = iand(ior(r, shiftr(r, 16)), int(z'00000000FFFFFFFF', int64))
  end function compact_bits

  pure integer(kind=int32) function bit_length(v) result(nb)
    integer(kind=int64), intent(in) :: v
    if (v <= 0_int64) then
       nb = 0
    else
       nb = 64 - leadz(v)
    end if
  end function bit_length

  pure integer(kind=int64) function gcd64(a0, b0) result(a)
    integer(kind=int64), intent(in) :: a0, b0
    integer(kind=int64) :: b, t
    a = abs(a0); b = abs(b0)
    do while (b /= 0_int64)
       t = mod(a, b); a = b; b = t
    end do
  end function gcd64

  subroutine sort_u64(a, n)
    integer(kind=int64), intent(inout), target :: a(:)
    integer(kind=int64), intent(in) :: n
    integer(c_int32_t) :: rc
    if (n <= 1) return
    rc = thrust_sort_u64_host(c_loc(a(1)), int(n, c_int64_t))
    if (rc /= 0) error stop "CompactLayer: key sort failed"
  end subroutine sort_u64

  subroutine sort_pairs(a, v, n)
    integer(kind=int64), intent(inout), target :: a(:)
    integer(kind=int32), intent(inout), target :: v(:)
    integer(kind=int64), intent(in) :: n
    integer(c_int32_t) :: rc
    if (n <= 1) return
    rc = thrust_sort_u64_i32_host(c_loc(a(1)), c_loc(v(1)), int(n, c_int64_t))
    if (rc /= 0) error stop "CompactLayer: pair sort failed"
  end subroutine sort_pairs

  !> The address of a new array for the device to fill. Its pages are touched here, by all threads:
  !> a copy from the device into untouched memory takes the page faults one by one (1.5 GB/s).
  type(c_ptr) function address(a) result(p)
    integer(kind=int64), intent(inout), target, contiguous :: a(:)
    integer(kind=int64) :: i
    !$omp parallel do schedule(static) if (size(a, kind=int64) > 65536)
    do i = 1, size(a, kind=int64), 512
       a(i) = 0
    end do
    p = c_loc(a)
  end function address

  type(c_ptr) function address8(a) result(p)
    integer(kind=int8), intent(in), target, contiguous :: a(:)
    p = c_loc(a)
  end function address8

  type(c_ptr) function mbr_address(a) result(p)
    type(Box), intent(inout), target, contiguous :: a(:)
    integer(kind=int64) :: i
    !$omp parallel do schedule(static) if (size(a, kind=int64) > 65536)
    do i = 1, size(a, kind=int64), 256
       a(i)%x1 = 0
    end do
    p = c_loc(a)
  end function mbr_address

  !> MAGPARSER_COMPACT_FORCE_WIDE=1 (testing): use the wide layout for every layer.
  logical function force_wide()
    character(len=4) :: ev
    integer :: evlen, evstat
    call get_environment_variable('MAGPARSER_COMPACT_FORCE_WIDE', ev, evlen, evstat)
    force_wide = (evstat == 0 .and. evlen > 0 .and. ev(1:1) == '1')
  end function force_wide

  !> w-bit field number i (1-based) of a fixed-width bit stream.
  pure integer(kind=int64) function get_field(buf, i, w) result(v)
    integer(kind=int64), intent(in) :: buf(:)
    integer(kind=int64), intent(in) :: i
    integer(kind=int32), intent(in) :: w
    integer(kind=int64) :: pos, word, off
    v = 0
    if (w <= 0) return
    pos = (i - 1) * w
    word = pos / 64 + 1
    off = mod(pos, 64_int64)
    v = shiftr(buf(word), int(off))
    if (off + w > 64) v = ior(v, shiftl(buf(word + 1), int(64 - off)))
    if (w < 64) v = iand(v, shiftr(-1_int64, 64 - w))
  end function get_field

  !> Shape-id stream (wide layers) of box i: hot array or cold bit stream.
  pure integer(kind=int64) function sid_of(cl, i) result(sid)
    type(CompactLayer), intent(in) :: cl
    integer(kind=int64), intent(in) :: i
    if (allocated(cl%sid)) then
       sid = cl%sid(i)
    else
       sid = get_field(cl%sidpack, i, cl%sbits)
    end if
  end function sid_of

  !> Box i (1-based, key = its key) of cl, narrow or wide.
  pure subroutine decode_at(cl, key, i, b)
    type(CompactLayer), intent(in) :: cl
    integer(kind=int64), intent(in) :: key, i
    type(Box), intent(out) :: b
    if (cl%wide) then
       call decode_ms(key, sid_of(cl, i), cl%ox, cl%oy, cl%grid, cl%shape_w, cl%shape_h, b)
    else
       call decode_key(key, cl%sbits, shiftl(1_int64, cl%sbits) - 1_int64, cl%ox, cl%oy, cl%grid, &
            cl%shape_w, cl%shape_h, b)
    end if
  end subroutine decode_at

  !> (w,h) shape key w<<32 | h, differences formed in int64 (no 32-bit overflow).
  pure integer(kind=int64) function wh_key(b) result(k)
    type(Box), intent(in) :: b
    k = ior(shiftl(int(b%x2, int64) - int(b%x1, int64), 32), int(b%y2, int64) - int(b%y1, int64))
  end function wh_key

  !> Key (and 0-based shape id for wide layers) of one box under cl's parameters.
  pure subroutine CompactKeySidOf(cl, b, key, sid)
    type(CompactLayer), intent(in) :: cl
    type(Box), intent(in) :: b
    integer(kind=int64), intent(out) :: key
    integer(kind=int32), intent(out) :: sid
    integer(kind=int64) :: qx, qy, wh, m
    integer :: lo, hi, mid
    qx = (int(b%x1, int64) + int(b%x2, int64) - cl%ox) / cl%grid
    qy = (int(b%y1, int64) + int(b%y2, int64) - cl%oy) / cl%grid
    wh = wh_key(b)
    lo = 1; hi = size(cl%shape_w)
    do while (lo < hi)
       mid = (lo + hi) / 2
       if (ior(shiftl(int(cl%shape_w(mid), int64), 32), int(cl%shape_h(mid), int64)) < wh) then
          lo = mid + 1
       else
          hi = mid
       end if
    end do
    m = ior(spread_bits(qx), shiftl(spread_bits(qy), 1))
    if (cl%wide) then
       key = m
       sid = int(lo - 1, int32)
    else
       key = ior(shiftl(m, cl%sbits), int(lo - 1, int64))
       sid = 0_int32
    end if
  end subroutine CompactKeySidOf

  !> Key of one box under cl's parameters (shape must exist in cl's table).
  !> For wide layers returns the Morton-only key; callers needing both use CompactKeySidOf.
  pure integer(kind=int64) function CompactKeyOf(cl, b) result(key)
    type(CompactLayer), intent(in) :: cl
    type(Box), intent(in) :: b
    integer(kind=int32) :: sid
    call CompactKeySidOf(cl, b, key, sid)
  end function CompactKeyOf

  !------------------------------------------------------------------ encode
  !> Build the hot form (sorted, de-duplicated keys) and the per-block MBR index.
  !> status: 0 ok, 1 empty, 2 coordinate/shape range too large for 62-bit keys,
  !>         3 invalid (inverted) box.
  subroutine CompactEncode(boxes, n, cl, status, keep_dups, pack)
    type(Box), intent(in), target :: boxes(:)
    integer(kind=int64), intent(in) :: n
    type(CompactLayer), intent(inout) :: cl
    integer, intent(out) :: status
    !> keep_dups: leave the sorted keys with their repeats and build no block index
    !> (cl%n = n); only for CompactEncodeLevels, which splits them by multiplicity.
    logical, intent(in), optional :: keep_dups
    !> pack: the caller packs the result next. The device then returns the cold form at once
    !> (and CompactPack has nothing left to do); without a device it changes nothing.
    logical, intent(in), optional :: pack
    integer(kind=int64) :: i, j, ox, oy, g, qmax, wh, nshape, mx, my, rx, ry, sx, sy, cnt, h
    integer(kind=int64), allocatable :: whk(:), tab(:,:)
    integer :: nt, t
    logical :: overflow, ovf
    integer :: lo, hi, mid
    logical :: bad, wide_box
    real(kind=real64) :: tp

    call CompactRelease(cl)
    status = 0
    if (n <= 0) then
       status = 1
       return
    end if

    if (.not. present(keep_dups)) then
       if (encode_on_device()) return
    end if

    tp = PhaseBegin('cl.scan')
    ! one pass: origin (min centre sums), max centre sums, validity, and the grid. The grid is the
    ! gcd of the centre-sum offsets from box 1, which equals the gcd of the offsets from the
    ! origin (both generate the same lattice of differences), so it needs no second pass; and
    ! since the grid divides every offset, qmax = (max centre sum - origin) / grid exactly.
    ox = huge(ox); oy = huge(oy); mx = -huge(mx); my = -huge(my); bad = .false.; wide_box = .false.
    rx = int(boxes(1)%x1, int64) + int(boxes(1)%x2, int64)
    ry = int(boxes(1)%y1, int64) + int(boxes(1)%y2, int64)
    g = 0
    ! the same pass fills the per-thread shape hash sets (see unique_shapes)
    nt = max(1, omp_get_max_threads())
    allocate(tab(0:K_SH_TAB - 1, 0:nt - 1))
    tab = -1_int64                     ! all columns: a region may run on fewer than nt threads
    overflow = .false.
    !$omp parallel private(i, j, wh, sx, sy, t, cnt, h, ovf) num_threads(nt) &
    !$omp reduction(min:ox,oy) reduction(max:mx,my) reduction(.or.:bad,wide_box,overflow)
    t = omp_get_thread_num()
    cnt = 0
    ovf = .false.
    j = 0
    !$omp do schedule(static)
    do i = 1, n
       if (boxes(i)%x2 < boxes(i)%x1 .or. boxes(i)%y2 < boxes(i)%y1) then
          bad = .true.
          cycle
       end if
       if (int(boxes(i)%x2, int64) - int(boxes(i)%x1, int64) > K_MAX_WH .or. &
           int(boxes(i)%y2, int64) - int(boxes(i)%y1, int64) > K_MAX_WH) then
          wide_box = .true.
          cycle
       end if
       if (.not. ovf) then
          wh = wh_key(boxes(i))
          h = iand(shiftr(wh * (-7046029254386353131_int64), 64 - K_SH_LG), K_SH_TAB - 1)
          do
             if (tab(h, t) == wh) exit
             if (tab(h, t) < 0) then
                tab(h, t) = wh
                cnt = cnt + 1
                if (2 * cnt > K_SH_TAB) ovf = .true.
                exit
             end if
             h = iand(h + 1, K_SH_TAB - 1)
          end do
       end if
       sx = int(boxes(i)%x1, int64) + int(boxes(i)%x2, int64)
       sy = int(boxes(i)%y1, int64) + int(boxes(i)%y2, int64)
       ox = min(ox, sx); oy = min(oy, sy)
       mx = max(mx, sx); my = max(my, sy)
       if (j /= 1_int64) then
          ! fast path: once j is the layer grid almost every offset is a multiple of it
          wh = abs(sx - rx)
          if (j == 0_int64) then
             j = wh
          else if (mod(wh, j) /= 0_int64) then
             j = gcd64(j, wh)
          end if
          wh = abs(sy - ry)
          if (j == 0_int64) then
             j = wh
          else if (mod(wh, j) /= 0_int64) then
             j = gcd64(j, wh)
          end if
       end if
    end do
    !$omp end do
    overflow = overflow .or. ovf
    !$omp critical (cl_gcd)
    g = gcd64(g, j)
    !$omp end critical (cl_gcd)
    !$omp end parallel
    if (bad) then
       status = 3
       call PhaseEnd('cl.scan', tp, n)
       return
    end if
    if (wide_box) then                 ! width/height does not fit the int32 shape table
       status = 2
       call PhaseEnd('cl.scan', tp, n)
       return
    end if
    if (g == 0) g = 1
    qmax = max((mx - ox) / g, (my - oy) / g)

    call PhaseEnd('cl.scan', tp, n)
    tp = PhaseBegin('cl.shapes')
    ! shape dictionary: the sorted unique (w,h) keys. Per-thread hash sets keep the transient
    ! at O(threads * shapes) instead of an 8 B/box key array; a layer with very many distinct
    ! shapes falls back to sorting all n keys. Same table either way.
    call unique_shapes(tab, overflow, boxes, n, whk, nshape)

    cl%cbits = max(1, bit_length(qmax))
    cl%sbits = bit_length(nshape - 1)
    if (cl%cbits > 31) then
       deallocate(whk)
       status = 2
       call PhaseEnd('cl.shapes', tp, n)
       return
    end if
    cl%wide = (2 * cl%cbits + cl%sbits > 62) .or. force_wide()   !> shape ids go to a separate stream
    cl%ox = ox; cl%oy = oy; cl%grid = g; cl%n_input = n
    allocate(cl%shape_w(nshape), cl%shape_h(nshape))
    do i = 1, nshape
       cl%shape_w(i) = int(shiftr(whk(i), 32), int32)
       cl%shape_h(i) = int(iand(whk(i), int(z'00000000FFFFFFFF', int64)), int32)
    end do

    call PhaseEnd('cl.shapes', tp, n)
    tp = PhaseBegin('cl.keys')
    ! keys
    allocate(cl%keys(n))
    if (cl%wide) allocate(cl%sid(n))
    !$omp parallel do private(wh, lo, hi, mid) schedule(static)
    do i = 1, n
       wh = wh_key(boxes(i))
       lo = 1; hi = int(nshape)
       do while (lo < hi)
          mid = (lo + hi) / 2
          if (whk(mid) < wh) then
             lo = mid + 1
          else
             hi = mid
          end if
       end do
       wh = ior(spread_bits((int(boxes(i)%x1, int64) + int(boxes(i)%x2, int64) - ox) / g), &
            shiftl(spread_bits((int(boxes(i)%y1, int64) + int(boxes(i)%y2, int64) - oy) / g), 1))
       if (cl%wide) then
          cl%keys(i) = wh
          cl%sid(i) = lo - 1
       else
          cl%keys(i) = ior(shiftl(wh, cl%sbits), int(lo - 1, int64))
       end if
    end do
    deallocate(whk)
    call PhaseEnd('cl.keys', tp, n)
    tp = PhaseBegin('cl.sort')
    if (cl%wide) then
       call sort_pairs(cl%keys, cl%sid, n)
    else
       call sort_u64(cl%keys, n)
    end if
    call PhaseEnd('cl.sort', tp, n)
    if (present(keep_dups)) then
       if (keep_dups) then
          cl%n = n
          return
       end if
    end if
    tp = PhaseBegin('cl.dedup_mbr')
    ! exact duplicates (identical boxes) carry no information for region operations
    call dedup_sorted(cl, n)
    call build_block_mbrs(cl)
    call PhaseEnd('cl.dedup_mbr', tp, cl%n)
  contains

    !> The whole encoding on the GPU. False: not done (no device, small, wide layout, no memory).
    logical function encode_on_device() result(done)
      integer(c_int64_t) :: meta(10)
      integer(c_int32_t) :: rc
      integer(kind=int64), allocatable, target :: shp(:)
      type(c_ptr) :: h
      logical :: cold
      integer(kind=int64) :: k
      done = .false.
      if (force_wide() .or. .not. is_contiguous(boxes)) return
      cold = .false.
      if (present(pack)) cold = pack
      tp = PhaseBegin('cl.gpu')
      h = compact_gpu_encode(c_loc(boxes(1)), n, K_CL_BLOCK, merge(1_c_int32_t, 0_c_int32_t, cold), meta, rc)
      if (rc /= 0) then
         call PhaseEnd('cl.gpu', tp, 0_int64)
         return
      end if
      status = int(meta(1))
      done = .true.
      if (status == 0) then
         cl%ox = meta(2); cl%oy = meta(3); cl%grid = meta(4)
         cl%cbits = int(meta(5), int32); cl%sbits = int(meta(6), int32)
         cl%n = meta(8); cl%n_input = n; cl%nblk = meta(9)
         allocate(shp(meta(7)), cl%shape_w(meta(7)), cl%shape_h(meta(7)), cl%blk_mbr(cl%nblk))
         if (cold) then
            allocate(cl%blk_base(cl%nblk), cl%blk_bitoff(cl%nblk + 1), cl%blk_width(cl%nblk), cl%packed(meta(10)))
            rc = compact_gpu_fetch(h, c_loc(shp), mbr_address(cl%blk_mbr), c_null_ptr, address(cl%blk_base), &
                 address(cl%blk_bitoff), address8(cl%blk_width), address(cl%packed))
         else
            allocate(cl%keys(cl%n))
            rc = compact_gpu_fetch(h, c_loc(shp), mbr_address(cl%blk_mbr), address(cl%keys), c_null_ptr, c_null_ptr, &
                 c_null_ptr, c_null_ptr)
         end if
         if (rc /= 0) then                   ! the copy failed: start again on the CPU
            call CompactRelease(cl)
            done = .false.
         else
            do k = 1, meta(7)
               cl%shape_w(k) = int(shiftr(shp(k), 32), int32)
               cl%shape_h(k) = int(iand(shp(k), int(z'00000000FFFFFFFF', int64)), int32)
            end do
         end if
      end if
      call PhaseEnd('cl.gpu', tp, n)
    end function encode_on_device
  end subroutine CompactEncode

  !> Encode the multiset boxes(1:n) as sets by multiplicity: lv(1) holds every distinct box,
  !> lv(2) the second copies, ... (nlev levels, each a valid de-duplicated compact layer). One
  !> key computation and one sort serve all levels: the levels share the origin, grid and shape
  !> table of the whole input and take the r-th member of each run of equal keys as level r.
  !> status as CompactEncode; additionally 4 = wide layout (shape ids in a separate stream,
  !> where equal keys need not be adjacent per shape), which the caller handles another way.
  subroutine CompactEncodeLevels(boxes, n, lv, nlev, status)
    type(Box), intent(in) :: boxes(:)
    integer(kind=int64), intent(in) :: n
    type(CompactLayer), allocatable, intent(inout) :: lv(:)
    integer, intent(out) :: nlev
    integer, intent(out) :: status
    type(CompactLayer) :: full
    integer(kind=int64), allocatable :: allk(:), cnt(:), pos(:)
    integer(kind=int64) :: i, run
    integer :: L
    real(kind=real64) :: tp
    nlev = 0
    if (allocated(lv)) deallocate(lv)
    call CompactEncode(boxes, n, full, status, keep_dups=.true.)
    if (status /= 0) then
       call CompactRelease(full)
       return
    end if
    if (full%wide) then
       call CompactRelease(full)
       status = 4
       return
    end if
    tp = PhaseBegin('cl.levels')
    call move_alloc(full%keys, allk)
    ! level count = longest run of equal keys
    run = 1; nlev = 1
    do i = 2, n
       if (allk(i) == allk(i - 1)) then
          run = run + 1
          nlev = max(nlev, int(run))
       else
          run = 1
       end if
    end do
    allocate(cnt(nlev), pos(nlev))
    cnt = 0; run = 0
    do i = 1, n
       if (i > 1) then
          if (allk(i) == allk(i - 1)) then
             run = run + 1
          else
             run = 1
          end if
       else
          run = 1
       end if
       cnt(run) = cnt(run) + 1
    end do
    allocate(lv(nlev))
    full%n = 0; full%n_input = 0
    do L = 1, nlev
       lv(L) = full                       ! parameters and shape table only (keys moved out)
       allocate(lv(L)%keys(cnt(L)))
       lv(L)%n = cnt(L); lv(L)%n_input = cnt(L)
    end do
    pos = 0; run = 0
    do i = 1, n
       if (i > 1) then
          if (allk(i) == allk(i - 1)) then
             run = run + 1
          else
             run = 1
          end if
       else
          run = 1
       end if
       pos(run) = pos(run) + 1
       lv(run)%keys(pos(run)) = allk(i)
    end do
    deallocate(allk)
    call CompactRelease(full)
    do L = 1, nlev
       call build_block_mbrs(lv(L))
    end do
    call PhaseEnd('cl.levels', tp, n)
  end subroutine CompactEncodeLevels

  !> Drop repeated (key[, sid]) entries of the sorted hot form; sets cl%n.
  subroutine dedup_sorted(cl, n)
    type(CompactLayer), intent(inout) :: cl
    integer(kind=int64), intent(in) :: n
    integer(kind=int64) :: i, nu, ndup
    ! most layers have no duplicates: count them in parallel and skip the serial compaction
    ndup = 0
    !$omp parallel do reduction(+:ndup) schedule(static)
    do i = 2, n
       if (cl%keys(i) /= cl%keys(i - 1)) cycle
       if (cl%wide) then
          if (cl%sid(i) /= cl%sid(i - 1)) cycle
       end if
       ndup = ndup + 1
    end do
    if (ndup == 0) then
       cl%n = n
       return
    end if
    nu = min(n, 1_int64)
    do i = 2, n
       if (cl%wide) then
          if (cl%keys(i) == cl%keys(nu) .and. cl%sid(i) == cl%sid(nu)) cycle
       else
          if (cl%keys(i) == cl%keys(nu)) cycle
       end if
       nu = nu + 1
       cl%keys(nu) = cl%keys(i)
       if (cl%wide) cl%sid(nu) = cl%sid(i)
    end do
    ! The arrays are not shrunk to nu: a shrinking copy would cost another 8 B/box while the
    ! caller's input boxes are still alive. Only keys(1:n) / sid(1:n) are the hot form; the
    ! tail is dropped by CompactPack (the hot arrays are released there).
    cl%n = nu
  end subroutine dedup_sorted

  !> Sorted unique (w,h) shape keys of boxes(1:n) -> whk(1:nshape) (whk may be longer).
  !> tab(:, t) are the per-thread hash sets CompactEncode's scan pass filled (one table allocated
  !> up front, no per-thread growth). When a set overflowed (more than K_SH_TAB/2 shapes in one
  !> thread's range), chunks of K_SH_CHUNK keys are sorted and merged into the running unique
  !> list instead. No n-sized key array is built either way. tab is released.
  subroutine unique_shapes(tab, overflow, boxes, n, whk, nshape)
    integer(kind=int64), allocatable, intent(inout) :: tab(:,:)
    logical, intent(in) :: overflow
    type(Box), intent(in) :: boxes(:)
    integer(kind=int64), intent(in) :: n
    integer(kind=int64), allocatable, intent(out) :: whk(:)
    integer(kind=int64), intent(out) :: nshape
    integer(kind=int64), parameter :: K_SH_CHUNK = 4194304
    integer(kind=int64), allocatable :: uk(:), ck(:), mg(:)
    integer(kind=int64) :: i, j, wh, nu, c0, c1, m, a, b
    integer :: t
    if (.not. overflow) then
       nu = count(tab >= 0)
       allocate(uk(max(nu, 1_int64)))
       nu = 0
       do t = 0, size(tab, 2) - 1
          do i = 0, K_SH_TAB - 1
             if (tab(i, t) >= 0) then
                nu = nu + 1
                uk(nu) = tab(i, t)
             end if
          end do
       end do
       deallocate(tab)
       call sort_u64(uk, nu)
       call unique_inplace(uk, nu)
    else
       deallocate(tab)
       allocate(uk(0), ck(min(n, K_SH_CHUNK)))
       nu = 0
       do c0 = 1, n, K_SH_CHUNK
          c1 = min(n, c0 + K_SH_CHUNK - 1)
          m = c1 - c0 + 1
          !$omp parallel do schedule(static)
          do i = 1, m
             ck(i) = wh_key(boxes(c0 + i - 1))
          end do
          call sort_u64(ck, m)
          call unique_inplace(ck, m)
          ! merge the sorted unique lists uk(1:nu) and ck(1:m)
          allocate(mg(nu + m))
          a = 1; b = 1; j = 0
          do while (a <= nu .or. b <= m)
             if (b > m) then
                wh = uk(a); a = a + 1
             else if (a > nu) then
                wh = ck(b); b = b + 1
             else if (uk(a) < ck(b)) then
                wh = uk(a); a = a + 1
             else if (ck(b) < uk(a)) then
                wh = ck(b); b = b + 1
             else
                wh = uk(a); a = a + 1; b = b + 1
             end if
             j = j + 1
             mg(j) = wh
          end do
          nu = j
          call move_alloc(mg, uk)
       end do
       deallocate(ck)
    end if
    nshape = nu
    call move_alloc(uk, whk)
  end subroutine unique_shapes

  !> Sorted a(1:m) -> its distinct values in a(1:m) (m updated).
  subroutine unique_inplace(a, m)
    integer(kind=int64), intent(inout) :: a(:)
    integer(kind=int64), intent(inout) :: m
    integer(kind=int64) :: i, k
    if (m <= 1) return
    k = 1
    do i = 2, m
       if (a(i) /= a(k)) then
          k = k + 1
          a(k) = a(i)
       end if
    end do
    m = k
  end subroutine unique_inplace

  !> Decode key -> box (exact).
  pure subroutine decode_key(key, sbits, smask, ox, oy, g, sw, sh, b)
    integer(kind=int64), intent(in) :: key, smask, ox, oy, g
    integer(kind=int32), intent(in) :: sbits
    integer(kind=int32), intent(in) :: sw(:), sh(:)
    type(Box), intent(out) :: b
    call decode_ms(shiftr(key, sbits), iand(key, smask), ox, oy, g, sw, sh, b)
  end subroutine decode_key

  !> Morton code m + 0-based shape id -> box (exact).
  pure subroutine decode_ms(m, sid0, ox, oy, g, sw, sh, b)
    integer(kind=int64), intent(in) :: m, sid0, ox, oy, g
    integer(kind=int32), intent(in) :: sw(:), sh(:)
    type(Box), intent(out) :: b
    integer(kind=int64) :: sx, sy, w, h
    integer :: sid
    sid = int(sid0) + 1
    sx = compact_bits(m) * g + ox
    sy = compact_bits(shiftr(m, 1)) * g + oy
    w = sw(sid); h = sh(sid)
    b%x1 = int((sx - w) / 2, K_COORDINATE_KIND); b%x2 = int((sx - w) / 2 + w, K_COORDINATE_KIND)
    b%y1 = int((sy - h) / 2, K_COORDINATE_KIND); b%y2 = int((sy - h) / 2 + h, K_COORDINATE_KIND)
  end subroutine decode_ms

  subroutine build_block_mbrs(cl)
    type(CompactLayer), intent(inout) :: cl
    integer(kind=int64) :: k, i, i0, i1, smask
    type(Box) :: b, m
    cl%nblk = (cl%n + K_CL_BLOCK - 1) / K_CL_BLOCK
    if (allocated(cl%blk_mbr)) deallocate(cl%blk_mbr)
    allocate(cl%blk_mbr(cl%nblk))
    smask = shiftl(1_int64, cl%sbits) - 1_int64
    !$omp parallel do private(i, i0, i1, b, m) schedule(static)
    do k = 1, cl%nblk
       i0 = (k - 1) * K_CL_BLOCK + 1
       i1 = min(cl%n, k * K_CL_BLOCK)
       call decode_at(cl, cl%keys(i0), i0, m)
       do i = i0 + 1, i1
          call decode_at(cl, cl%keys(i), i, b)
          m%x1 = min(m%x1, b%x1); m%y1 = min(m%y1, b%y1)
          m%x2 = max(m%x2, b%x2); m%y2 = max(m%y2, b%y2)
       end do
       cl%blk_mbr(k) = m
    end do
  end subroutine build_block_mbrs

  !------------------------------------------------------------------ decode
  !> Hot form -> Box array (Morton order = R-tree packing order).
  subroutine CompactDecode(cl, boxes)
    type(CompactLayer), intent(in) :: cl
    type(Box), allocatable, intent(inout) :: boxes(:)
    integer(kind=int64) :: i, smask
    if (.not. allocated(cl%keys)) error stop "CompactDecode: hot form not present (call CompactUnpack)"
    if (allocated(boxes)) deallocate(boxes)
    allocate(boxes(cl%n))
    smask = shiftl(1_int64, cl%sbits) - 1_int64
    !$omp parallel do schedule(static)
    do i = 1, cl%n
       call decode_at(cl, cl%keys(i), i, boxes(i))
    end do
  end subroutine CompactDecode

  !------------------------------------------------------------------ cold form
  !> Hot -> cold: per block, base key + fixed-width deltas. Drops the hot keys.
  subroutine CompactPack(cl)
    type(CompactLayer), intent(inout) :: cl
    integer(kind=int64) :: k, i, i0, i1, nbits, pos, dmax
    type(GeomBlock) :: blk
    if (.not. allocated(cl%keys)) return
    if (allocated(cl%blk_base)) deallocate(cl%blk_base)
    if (allocated(cl%blk_bitoff)) deallocate(cl%blk_bitoff)
    if (allocated(cl%blk_width)) deallocate(cl%blk_width)
    if (allocated(cl%packed)) deallocate(cl%packed)
    call gb_require_plain(cl%scheme, 'CompactPack')
    allocate(cl%blk_base(cl%nblk), cl%blk_bitoff(cl%nblk + 1), cl%blk_width(cl%nblk))
    ! pass 1, per block: base key and delta width only (the max delta, exactly the width
    ! gb_encode_block computes); the block is encoded once, in pass 2, into its final offset.
    !$omp parallel do private(i0, i1, i, dmax) schedule(static)
    do k = 1, cl%nblk
       i0 = (k - 1) * K_CL_BLOCK + 1
       i1 = min(cl%n, k * K_CL_BLOCK)
       dmax = 0
       do i = i0 + 1, i1
          dmax = max(dmax, cl%keys(i) - cl%keys(i - 1))
       end do
       cl%blk_base(k) = cl%keys(i0)
       cl%blk_width(k) = int(gb_bit_length(dmax), int8)
    end do
    cl%blk_bitoff(1) = 0
    do k = 1, cl%nblk
       i0 = (k - 1) * K_CL_BLOCK + 1
       i1 = min(cl%n, k * K_CL_BLOCK)
       cl%blk_bitoff(k + 1) = cl%blk_bitoff(k) + int(cl%blk_width(k), int64) * (i1 - i0)
    end do
    nbits = cl%blk_bitoff(cl%nblk + 1)
    allocate(cl%packed(nbits / 64 + 2))
    cl%packed = 0
    ! blocks start at arbitrary bit offsets, so neighbouring blocks may share a word:
    ! write each block's first and last (shared) words atomically, interior words directly.
    !$omp parallel do private(i0, i1, blk) schedule(static)
    do k = 1, cl%nblk
       i0 = (k - 1) * K_CL_BLOCK + 1
       i1 = min(cl%n, k * K_CL_BLOCK)
       call gb_encode_block(cl%keys(i0:i1), i1 - i0 + 1, blk)
       call gb_pack_payload(blk, cl%packed, cl%blk_bitoff(k))
    end do
    deallocate(cl%keys)
    if (cl%wide) then
       if (allocated(cl%sidpack)) deallocate(cl%sidpack)
       allocate(cl%sidpack(max(1_int64, (cl%n * int(cl%sbits, int64) + 63_int64) / 64_int64 + 1_int64)))
       cl%sidpack = 0_int64
       if (cl%sbits > 0 .and. cl%n > 0) then
          block
            integer(kind=int64) :: lbuf(66), bit0, total_bits, w0, w1, lw, rel, kw
            integer(kind=int32) :: sw, nw, off
            sw = cl%sbits
            !$omp parallel do private(i0, i1, i, lbuf, bit0, total_bits, w0, w1, nw, pos, lw, off, kw, rel) schedule(static)
            do k = 1, cl%nblk
               i0 = (k - 1_int64) * K_CL_BLOCK + 1_int64
               i1 = min(cl%n, k * K_CL_BLOCK)
               bit0 = (i0 - 1_int64) * int(sw, int64)
               total_bits = (i1 - i0 + 1_int64) * int(sw, int64)
               w0 = bit0 / 64_int64 + 1_int64
               w1 = (bit0 + total_bits - 1_int64) / 64_int64 + 1_int64
               nw = int(w1 - w0 + 1_int64, int32)
               lbuf(1:nw) = 0_int64
               pos = bit0 - (w0 - 1_int64) * 64_int64
               do i = i0, i1
                  lw = pos / 64_int64 + 1_int64
                  off = int(iand(pos, 63_int64), int32)
                  rel = int(cl%sid(i), int64)
                  lbuf(lw) = ior(lbuf(lw), shiftl(rel, off))
                  if (off + sw > 64) then
                     lbuf(lw + 1_int64) = ior(lbuf(lw + 1_int64), shiftr(rel, 64 - off))
                  end if
                  pos = pos + int(sw, int64)
               end do
               !$omp atomic update
               cl%sidpack(w0) = ior(cl%sidpack(w0), lbuf(1))
               if (nw > 1) then
                  do kw = 2, nw - 1
                     cl%sidpack(w0 + kw - 1_int64) = lbuf(kw)
                  end do
                  !$omp atomic update
                  cl%sidpack(w1) = ior(cl%sidpack(w1), lbuf(nw))
               end if
            end do
            !$omp end parallel do
          end block
       end if
       deallocate(cl%sid)
    end if
  end subroutine CompactPack

  !> Cold -> hot (keeps the cold form unless drop_cold).
  subroutine CompactUnpack(cl, drop_cold)
    type(CompactLayer), intent(inout) :: cl
    logical, intent(in), optional :: drop_cold
    integer(kind=int64) :: k, i, i0, i1
    if (allocated(cl%keys)) return
    if (cl%frozen) error stop "CompactUnpack: layer is in the at-rest entropy form (thaw first)"
    if (.not. allocated(cl%blk_base)) error stop "CompactUnpack: no cold form"
    call gb_require_plain(cl%scheme, 'CompactUnpack')
    allocate(cl%keys(cl%n))
    !$omp parallel do private(i0, i1) schedule(static)
    do k = 1, cl%nblk
       i0 = (k - 1) * K_CL_BLOCK + 1
       i1 = min(cl%n, k * K_CL_BLOCK)
       call gb_unpack_payload(cl%packed, cl%blk_bitoff(k), int(cl%blk_width(k), int32), &
            cl%blk_base(k), i1 - i0 + 1, cl%keys(i0:i1))
    end do
    if (cl%wide) then
       allocate(cl%sid(cl%n))
       !$omp parallel do schedule(static)
       do i = 1, cl%n
          cl%sid(i) = int(get_field(cl%sidpack, i, cl%sbits), int32)
       end do
    end if
    if (present(drop_cold)) then
       if (drop_cold) then
          deallocate(cl%blk_base, cl%blk_bitoff, cl%blk_width, cl%packed)
          if (allocated(cl%sidpack)) deallocate(cl%sidpack)
       end if
    end if
  end subroutine CompactUnpack

  !> Decode blocks kb0..kb1 (1-based, 128 keys each) into boxes(1:nout), from the hot form
  !> when present, else straight from the cold bit-packed form. Read-only on cl: safe to
  !> call concurrently (MAGVIEWER chunk cache, per-chunk parallel builds).
  subroutine CompactDecodeBlocks(cl, kb0, kb1, boxes, nout)
    type(CompactLayer), intent(in) :: cl
    integer(kind=int64), intent(in) :: kb0, kb1
    type(Box), intent(inout) :: boxes(:)
    integer(kind=int64), intent(out) :: nout
    integer(kind=int64) :: k, i, i0, i1, smask
    integer(kind=int64) :: kt(K_GB_LANES)
    nout = 0
    if (kb0 > kb1 .or. kb0 < 1 .or. kb1 > cl%nblk) return
    if (cl%frozen) error stop "CompactDecodeBlocks: layer is in the at-rest entropy form (thaw first)"
    if (cl%scheme /= K_SCHEME_PLAIN) call gb_require_plain(cl%scheme, 'CompactDecodeBlocks')
    smask = shiftl(1_int64, cl%sbits) - 1_int64
    if (allocated(cl%keys)) then
       i0 = (kb0 - 1) * K_CL_BLOCK + 1
       i1 = min(cl%n, kb1 * K_CL_BLOCK)
       do i = i0, i1
          nout = nout + 1
          call decode_at(cl, cl%keys(i), i, boxes(nout))
       end do
       return
    end if
    do k = kb0, kb1
       i0 = (k - 1) * K_CL_BLOCK + 1
       i1 = min(cl%n, k * K_CL_BLOCK)
       call gb_unpack_payload(cl%packed, cl%blk_bitoff(k), int(cl%blk_width(k), int32), &
            cl%blk_base(k), i1 - i0 + 1, kt)
       do i = i0, i1
          nout = nout + 1
          call decode_at(cl, kt(i - i0 + 1), i, boxes(nout))
       end do
    end do
  end subroutine CompactDecodeBlocks

  !> Cold form -> Box array, in parallel over 64-block groups, without building the
  !> 8 B/box hot key array. The cold form is left intact.
  subroutine CompactDecodeCold(cl, boxes)
    type(CompactLayer), intent(in) :: cl
    type(Box), allocatable, intent(inout) :: boxes(:)
    integer(kind=int64), parameter :: G = 64
    integer(kind=int64) :: ig, ng, kb0, kb1, nout
    if (allocated(boxes)) deallocate(boxes)
    allocate(boxes(max(cl%n, 1_int64)))
    if (cl%n <= 0) return
    ng = (cl%nblk + G - 1) / G
    !$omp parallel do private(kb0, kb1, nout) schedule(dynamic, 4)
    do ig = 1, ng
       kb0 = (ig - 1) * G + 1
       kb1 = min(ig * G, cl%nblk)
       call CompactDecodeBlocks(cl, kb0, kb1, boxes((kb0 - 1) * K_CL_BLOCK + 1:), nout)
    end do
  end subroutine CompactDecodeCold

  !> Cold (or hot) form -> boxes(1:cl%n) of a caller-provided array (multi-part expand).
  subroutine CompactDecodeColdInto(cl, boxes)
    type(CompactLayer), intent(in) :: cl
    type(Box), intent(inout) :: boxes(:)
    integer(kind=int64), parameter :: KG = 64
    integer(kind=int64) :: ig, ng, kb0, kb1, nout
    if (cl%n <= 0) return
    ng = (cl%nblk + KG - 1) / KG
    !$omp parallel do private(kb0, kb1, nout) schedule(dynamic, 4)
    do ig = 1, ng
       kb0 = (ig - 1) * KG + 1
       kb1 = min(ig * KG, cl%nblk)
       call CompactDecodeBlocks(cl, kb0, kb1, boxes((kb0 - 1) * K_CL_BLOCK + 1:), nout)
    end do
  end subroutine CompactDecodeColdInto

  !> Order-independent 64-bit content hash of a box set (sum of mixed per-box hashes).
  integer(kind=int64) function BoxSetHash(boxes, n) result(h)
    type(Box), intent(in) :: boxes(:)
    integer(kind=int64), intent(in) :: n
    integer(kind=int64) :: i, z
    h = 0
    !$omp parallel do private(z) reduction(+:h) schedule(static)
    do i = 1, n
       z = ieor(shiftl(int(boxes(i)%x1, int64), 32), iand(int(boxes(i)%y1, int64), 4294967295_int64))
       z = ieor(z * (-7046029254386353131_int64), &
            ieor(shiftl(int(boxes(i)%x2, int64), 32), iand(int(boxes(i)%y2, int64), 4294967295_int64)))
       z = ieor(z, shiftr(z, 31)) * (-4658895280553007687_int64)
       z = ieor(z, shiftr(z, 29)) * (-7723592293110705685_int64)
       h = h + ieor(z, shiftr(z, 32))
    end do
  end function BoxSetHash

  !> Public sort of int64 keys (Thrust on the GPU build, std::sort otherwise).
  subroutine CompactSortU64(a, n)
    integer(kind=int64), intent(inout), target :: a(:)
    integer(kind=int64), intent(in) :: n
    call sort_u64(a, n)
  end subroutine CompactSortU64

  !> Public sort of unsigned int64 keys with an int32 payload (Thrust / std::sort).
  subroutine CompactSortPairs(a, v, n)
    integer(kind=int64), intent(inout), target :: a(:)
    integer(kind=int32), intent(inout), target :: v(:)
    integer(kind=int64), intent(in) :: n
    call sort_pairs(a, v, n)
  end subroutine CompactSortPairs

  !> Merge independently encoded compact layers (e.g. per-band outputs) into one, without
  !> materialising the boxes: global origin = min origin, grid = gcd of the part grids and
  !> origin offsets, shape table = union of the part tables; every part's blocks are decoded
  !> in parallel straight into the global key array, which is then sorted and de-duplicated.
  !> Peak memory is the 8 B/box key array plus the parts (plus a 4 B/box shape-id array only
  !> when the part headers cannot rule out the wide layout). Parts are released.
  !> status: 0 ok, 1 empty, 2 keys exceed 62 bits (parts left intact for the caller).
  subroutine CompactMergeParts(parts, np, out, status)
    type(CompactLayer), intent(inout) :: parts(:)
    integer, intent(in) :: np
    type(CompactLayer), intent(inout) :: out
    integer, intent(out) :: status
    integer(kind=int64), parameter :: KG = 64
    integer(kind=int64) :: ntot, ox, oy, g, nsh, nshape, qmax, it, nit, kb0, kb1, nout, j, wh, qx, qy, qb
    integer(kind=int64), allocatable :: whk(:), off(:), item_p(:), item_kb(:)
    logical :: direct
    type(Box), allocatable :: buf(:)
    integer :: p, lo, hi, mid
    real(kind=real64) :: tp

    call CompactRelease(out)
    status = 0
    ntot = 0
    do p = 1, np
       ntot = ntot + parts(p)%n
    end do
    if (ntot <= 0) then
       status = 1
       return
    end if
    tp = PhaseBegin('cl.merge')
    ox = huge(ox); oy = huge(oy)
    do p = 1, np
       if (parts(p)%n <= 0) cycle
       ox = min(ox, parts(p)%ox); oy = min(oy, parts(p)%oy)
    end do
    g = 0; nsh = 0
    do p = 1, np
       if (parts(p)%n <= 0) cycle
       g = gcd64(g, parts(p)%grid)
       g = gcd64(g, parts(p)%ox - ox)
       g = gcd64(g, parts(p)%oy - oy)
       nsh = nsh + size(parts(p)%shape_w)
    end do
    if (g == 0) g = 1
    allocate(whk(nsh))
    nsh = 0
    do p = 1, np
       if (parts(p)%n <= 0) cycle
       do j = 1, size(parts(p)%shape_w)
          nsh = nsh + 1
          whk(nsh) = ior(shiftl(int(parts(p)%shape_w(j), int64), 32), int(parts(p)%shape_h(j), int64))
       end do
    end do
    call sort_u64(whk, nsh)
    nshape = 1
    do j = 2, nsh
       if (whk(j) /= whk(nshape)) then
          nshape = nshape + 1
          whk(nshape) = whk(j)
       end if
    end do
    out%sbits = bit_length(nshape - 1)
    allocate(out%shape_w(nshape), out%shape_h(nshape))
    do j = 1, nshape
       out%shape_w(j) = int(shiftr(whk(j), 32), int32)
       out%shape_h(j) = int(iand(whk(j), int(z'00000000FFFFFFFF', int64)), int32)
    end do

    ! work items: (part, 64-block group) with the key offset of the group's first box
    nit = 0
    do p = 1, np
       if (parts(p)%n > 0) nit = nit + (parts(p)%nblk + KG - 1) / KG
    end do
    allocate(item_p(nit), item_kb(nit), off(nit))
    nit = 0; j = 0
    do p = 1, np
       if (parts(p)%n <= 0) cycle
       do kb0 = 1, parts(p)%nblk, KG
          nit = nit + 1
          item_p(nit) = p; item_kb(nit) = kb0; off(nit) = j + (kb0 - 1) * K_CL_BLOCK
       end do
       j = j + parts(p)%n
    end do

    ! Upper bound of the merged centre index from the part headers (a part's index is below
    ! 2**cbits in its own frame). If even the bound gives a narrow layout, the final layout is
    ! narrow (cbits only shrinks) and the keys are written in final form, without the 4 B/box
    ! shape-id array. Otherwise (or forced wide) Morton codes and ids are kept apart until the
    ! exact cbits is known, as before.
    qb = 0
    do p = 1, np
       if (parts(p)%n <= 0) cycle
       qb = max(qb, ((shiftl(1_int64, parts(p)%cbits) - 1) * parts(p)%grid + parts(p)%ox - ox) / g, &
                    ((shiftl(1_int64, parts(p)%cbits) - 1) * parts(p)%grid + parts(p)%oy - oy) / g)
    end do
    direct = (2 * max(1, bit_length(qb)) + out%sbits <= 62) .and. .not. force_wide()
    allocate(out%keys(ntot))                   !> Morton codes (+ shape ids when direct)
    if (.not. direct) allocate(out%sid(ntot))
    qmax = 0
    !$omp parallel private(it, p, kb0, kb1, nout, j, wh, qx, qy, lo, hi, mid, buf) reduction(max:qmax)
    allocate(buf(KG * K_CL_BLOCK))
    !$omp do schedule(dynamic, 4)
    do it = 1, nit
       p = int(item_p(it)); kb0 = item_kb(it); kb1 = min(kb0 + KG - 1, parts(p)%nblk)
       call CompactDecodeBlocks(parts(p), kb0, kb1, buf, nout)
       do j = 1, nout
          wh = wh_key(buf(j))
          lo = 1; hi = int(nshape)
          do while (lo < hi)
             mid = (lo + hi) / 2
             if (whk(mid) < wh) then
                lo = mid + 1
             else
                hi = mid
             end if
          end do
          qx = (int(buf(j)%x1, int64) + int(buf(j)%x2, int64) - ox) / g
          qy = (int(buf(j)%y1, int64) + int(buf(j)%y2, int64) - oy) / g
          qmax = max(qmax, qx, qy)
          if (direct) then
             out%keys(off(it) + j) = ior(shiftl(ior(spread_bits(qx), shiftl(spread_bits(qy), 1)), out%sbits), &
                  int(lo - 1, int64))
          else
             out%keys(off(it) + j) = ior(spread_bits(qx), shiftl(spread_bits(qy), 1))
             out%sid(off(it) + j) = lo - 1
          end if
       end do
    end do
    !$omp end do
    deallocate(buf)
    !$omp end parallel
    deallocate(whk, item_p, item_kb, off)

    out%cbits = max(1, bit_length(qmax))
    if (out%cbits > 31) then
       call CompactRelease(out)
       status = 2
       call PhaseEnd('cl.merge', tp, 0_int64)
       return
    end if
    out%ox = ox; out%oy = oy; out%grid = g
    out%n_input = 0
    do p = 1, np
       out%n_input = out%n_input + parts(p)%n_input
       call CompactRelease(parts(p))
    end do
    out%wide = (2 * out%cbits + out%sbits > 62) .or. force_wide()
    if (direct) then
       call sort_u64(out%keys, ntot)
    else if (out%wide) then
       call sort_pairs(out%keys, out%sid, ntot)
    else
       !$omp parallel do schedule(static)
       do j = 1, ntot
          out%keys(j) = ior(shiftl(out%keys(j), out%sbits), int(out%sid(j), int64))
       end do
       deallocate(out%sid)
       call sort_u64(out%keys, ntot)
    end if
    call dedup_sorted(out, ntot)
    call build_block_mbrs(out)
    call PhaseEnd('cl.merge', tp, out%n)
  end subroutine CompactMergeParts

  !> Check a CompactLayer that came from outside the process (CLW1 wire buffer, file) before
  !> any decode: header ranges, array sizes, shape table, that every decoded box fits the
  !> coordinate kind, block bit offsets and widths against the packed array, and that every key
  !> is non-negative, sorted, inside 2*cbits(+sbits) bits and names an existing shape. Keys are
  !> rebuilt one at a time with a range check before the next addition, so a hostile payload
  !> cannot overflow. On success the per-block MBR index is rebuilt (it is not transmitted).
  !> status: 0 ok, 1 invalid header, 2 invalid arrays/offsets, 3 invalid key or shape id.
  !> why: short reason when status /= 0.
  subroutine CompactValidate(cl, status, why)
    type(CompactLayer), intent(inout) :: cl
    integer, intent(out) :: status
    character(len=*), intent(out) :: why
    integer(kind=int64), parameter :: K_LIM_COORD = 4294967296_int64       ! 2**32
    integer(kind=int64) :: nshape, kbits, klim, smask, qx_max, qy_max, k, i, i0, i1, cnt
    integer(kind=int64) :: nbits, npk, pos, word, off, v, mask, key, prev, sid, need
    integer(kind=int64) :: mkey, qx, qy, sx, sy, sw, sh
    integer(kind=int32) :: w
    logical :: hot
    status = 1
    why = ''
    if (cl%frozen) then
       why = 'frozen layer'; return
    end if
    if (cl%scheme /= K_SCHEME_PLAIN) then
       why = 'block scheme not supported by this binary'; return
    end if
    if (cl%n < 1) then
       why = 'n < 1'; return
    end if
    if (cl%nblk /= (cl%n + K_CL_BLOCK - 1) / K_CL_BLOCK) then
       why = 'block count does not match n'; return
    end if
    if (cl%cbits < 1 .or. cl%cbits > 31 .or. cl%sbits < 0 .or. cl%sbits > 31) then
       why = 'cbits/sbits out of range'; return
    end if
    if (.not. cl%wide .and. 2 * cl%cbits + cl%sbits > 62) then
       why = 'narrow key wider than 62 bits'; return
    end if
    if (.not. allocated(cl%shape_w) .or. .not. allocated(cl%shape_h)) then
       why = 'missing shape table'; return
    end if
    nshape = size(cl%shape_w, kind=int64)
    if (nshape < 1 .or. size(cl%shape_h, kind=int64) /= nshape .or. nshape > shiftl(1_int64, cl%sbits)) then
       why = 'shape table size'; return
    end if
    if (any(cl%shape_w < 0) .or. any(cl%shape_h < 0)) then
       why = 'negative shape'; return
    end if
    ! every decoded coordinate must fit the 32-bit coordinate kind (and no int64 overflow):
    ! centre sums lie in [-2**32, 2**32 - 2]; x1 = (sx - w)/2, x2 = x1 + w.
    if (cl%grid < 1 .or. cl%grid > 2_int64 * K_LIM_COORD) then
       why = 'grid out of range'; return
    end if
    if (cl%ox > K_LIM_COORD - 2_int64 .or. cl%ox < -K_LIM_COORD .or. &
        cl%oy > K_LIM_COORD - 2_int64 .or. cl%oy < -K_LIM_COORD) then
       why = 'origin out of range'; return
    end if
    qx_max = (K_LIM_COORD - 2_int64 - cl%ox) / cl%grid
    qy_max = (K_LIM_COORD - 2_int64 - cl%oy) / cl%grid

    status = 2
    kbits = 2 * cl%cbits
    if (.not. cl%wide) kbits = kbits + cl%sbits
    klim = shiftl(1_int64, int(kbits))            ! keys < 2**kbits <= 2**62
    smask = shiftl(1_int64, cl%sbits) - 1_int64
    hot = allocated(cl%keys)
    if (hot) then
       if (size(cl%keys, kind=int64) < cl%n) then
          why = 'key array too short'; return
       end if
       if (cl%wide) then
          if (.not. allocated(cl%sid)) then
             why = 'missing shape-id array'; return
          end if
          if (size(cl%sid, kind=int64) < cl%n) then
             why = 'shape-id array too short'; return
          end if
       end if
    else
       if (.not. (allocated(cl%blk_base) .and. allocated(cl%blk_bitoff) .and. allocated(cl%blk_width) &
            .and. allocated(cl%packed))) then
          why = 'missing cold-form arrays'; return
       end if
       if (size(cl%blk_base, kind=int64) < cl%nblk .or. size(cl%blk_bitoff, kind=int64) < cl%nblk + 1 .or. &
           size(cl%blk_width, kind=int64) < cl%nblk) then
          why = 'cold-form block arrays too short'; return
       end if
       npk = size(cl%packed, kind=int64)
       if (cl%blk_bitoff(1) /= 0) then
          why = 'first block bit offset is not 0'; return
       end if
       do k = 1, cl%nblk
          if (cl%blk_width(k) < 0 .or. cl%blk_width(k) > 62) then
             why = 'block width out of range'; return
          end if
          cnt = min(cl%n, k * K_CL_BLOCK) - (k - 1) * K_CL_BLOCK
          need = cl%blk_bitoff(k) + int(cl%blk_width(k), int64) * (cnt - 1)
          if (cl%blk_bitoff(k + 1) /= need .or. need > 64_int64 * npk) then
             why = 'block bit offsets inconsistent with widths or the packed array'; return
          end if
       end do
       nbits = cl%blk_bitoff(cl%nblk + 1)
       if (npk < nbits / 64 + 2) then          ! the unpacker reads one word past each field
          why = 'packed array too short'; return
       end if
       if (cl%wide) then
          if (.not. allocated(cl%sidpack)) then
             why = 'missing shape-id stream'; return
          end if
          if (size(cl%sidpack, kind=int64) < max(1_int64, (cl%n * int(cl%sbits, int64) + 63) / 64)) then
             why = 'shape-id stream too short'; return
          end if
       end if
    end if

    status = 3
    prev = 0
    do k = 1, cl%nblk
       i0 = (k - 1) * K_CL_BLOCK + 1
       i1 = min(cl%n, k * K_CL_BLOCK)
       if (.not. hot) then
          w = int(cl%blk_width(k), int32)
          mask = shiftl(1_int64, w) - 1_int64
          pos = cl%blk_bitoff(k)
          key = cl%blk_base(k)
       end if
       do i = i0, i1
          if (hot) then
             key = cl%keys(i)
          else if (i > i0) then
             word = pos / 64 + 1
             off = iand(pos, 63_int64)
             v = ior(shiftr(cl%packed(word), int(off)), shiftl(shiftl(cl%packed(word + 1), 1), int(63 - off)))
             key = key + iand(v, mask)          ! key < 2**62 and delta < 2**62: no overflow
             pos = pos + w
          end if
          if (key < prev .or. key >= klim) then
             why = 'key out of order or out of range'; return
          end if
          prev = key
          if (cl%wide) then
             sid = sid_of(cl, i)
             mkey = key
          else
             sid = iand(key, smask)
             mkey = shiftr(key, cl%sbits)
          end if
          if (sid < 0 .or. sid >= nshape) then
             why = 'shape id out of range'; return
          end if
          qx = compact_bits(mkey); qy = compact_bits(shiftr(mkey, 1))
          if (qx > qx_max .or. qy > qy_max) then
             why = 'decoded boxes exceed 32-bit coordinates'; return
          end if
          sx = cl%ox + qx * cl%grid; sy = cl%oy + qy * cl%grid
          sw = int(cl%shape_w(int(sid) + 1), int64); sh = int(cl%shape_h(int(sid) + 1), int64)
          if (sx - sw < -K_LIM_COORD .or. sx + sw > K_LIM_COORD - 2_int64 .or. &
              sy - sh < -K_LIM_COORD .or. sy + sh > K_LIM_COORD - 2_int64) then
             why = 'decoded boxes exceed 32-bit coordinates'; return
          end if
       end do
    end do
    status = 0
    call build_block_mbrs_any(cl)
  end subroutine CompactValidate

  !> Per-block MBRs from either form (hot keys or cold blocks).
  subroutine build_block_mbrs_any(cl)
    type(CompactLayer), intent(inout) :: cl
    integer(kind=int64) :: k, i, nout
    type(Box) :: buf(K_CL_BLOCK), m
    if (allocated(cl%keys)) then
       call build_block_mbrs(cl)
       return
    end if
    if (allocated(cl%blk_mbr)) deallocate(cl%blk_mbr)
    allocate(cl%blk_mbr(cl%nblk))
    !$omp parallel do private(i, nout, buf, m) schedule(static)
    do k = 1, cl%nblk
       call CompactDecodeBlocks(cl, k, k, buf, nout)
       m = buf(1)
       do i = 2, nout
          m%x1 = min(m%x1, buf(i)%x1); m%y1 = min(m%y1, buf(i)%y1)
          m%x2 = max(m%x2, buf(i)%x2); m%y2 = max(m%y2, buf(i)%y2)
       end do
       cl%blk_mbr(k) = m
    end do
  end subroutine build_block_mbrs_any

  !> Move src into dst without copying the arrays; src is left empty.
  subroutine CompactMove(src, dst)
    type(CompactLayer), intent(inout) :: src, dst
    call CompactRelease(dst)
    dst%n = src%n; dst%n_input = src%n_input; dst%ox = src%ox; dst%oy = src%oy
    dst%grid = src%grid; dst%cbits = src%cbits; dst%sbits = src%sbits; dst%nblk = src%nblk
    if (allocated(src%shape_w)) call move_alloc(src%shape_w, dst%shape_w)
    if (allocated(src%shape_h)) call move_alloc(src%shape_h, dst%shape_h)
    if (allocated(src%keys)) call move_alloc(src%keys, dst%keys)
    if (allocated(src%blk_base)) call move_alloc(src%blk_base, dst%blk_base)
    if (allocated(src%blk_bitoff)) call move_alloc(src%blk_bitoff, dst%blk_bitoff)
    if (allocated(src%blk_width)) call move_alloc(src%blk_width, dst%blk_width)
    if (allocated(src%packed)) call move_alloc(src%packed, dst%packed)
    if (allocated(src%blk_mbr)) call move_alloc(src%blk_mbr, dst%blk_mbr)
    dst%wide = src%wide
    if (allocated(src%sid)) call move_alloc(src%sid, dst%sid)
    if (allocated(src%sidpack)) call move_alloc(src%sidpack, dst%sidpack)
    dst%scheme = src%scheme; dst%frozen = src%frozen; dst%zpage = src%zpage; dst%npacked = src%npacked
    if (allocated(src%zoff)) call move_alloc(src%zoff, dst%zoff)
    if (allocated(src%zraw)) call move_alloc(src%zraw, dst%zraw)
    if (allocated(src%zbuf)) call move_alloc(src%zbuf, dst%zbuf)
    call CompactRelease(src)
  end subroutine CompactMove

  subroutine CompactRelease(cl)
    type(CompactLayer), intent(inout) :: cl
    if (allocated(cl%shape_w)) deallocate(cl%shape_w)
    if (allocated(cl%shape_h)) deallocate(cl%shape_h)
    if (allocated(cl%keys)) deallocate(cl%keys)
    if (allocated(cl%blk_base)) deallocate(cl%blk_base)
    if (allocated(cl%blk_bitoff)) deallocate(cl%blk_bitoff)
    if (allocated(cl%blk_width)) deallocate(cl%blk_width)
    if (allocated(cl%packed)) deallocate(cl%packed)
    if (allocated(cl%blk_mbr)) deallocate(cl%blk_mbr)
    if (allocated(cl%sid)) deallocate(cl%sid)
    if (allocated(cl%sidpack)) deallocate(cl%sidpack)
    if (allocated(cl%zoff)) deallocate(cl%zoff)
    if (allocated(cl%zraw)) deallocate(cl%zraw)
    if (allocated(cl%zbuf)) deallocate(cl%zbuf)
    cl%n = 0; cl%n_input = 0; cl%nblk = 0; cl%grid = 1; cl%cbits = 0; cl%sbits = 0; cl%wide = .false.
    cl%scheme = K_SCHEME_PLAIN; cl%frozen = .false.; cl%zpage = 0; cl%npacked = 0
  end subroutine CompactRelease

  !> Bytes held (hot + cold + index + shape table).
  pure integer(kind=int64) function CompactBytes(cl) result(nb)
    type(CompactLayer), intent(in) :: cl
    nb = 64
    if (allocated(cl%keys)) nb = nb + 8 * size(cl%keys, kind=int64)
    if (allocated(cl%packed)) nb = nb + 8 * size(cl%packed, kind=int64)
    if (allocated(cl%blk_base)) nb = nb + 17 * size(cl%blk_base, kind=int64)
    if (allocated(cl%blk_mbr)) nb = nb + 16 * size(cl%blk_mbr, kind=int64)
    if (allocated(cl%shape_w)) nb = nb + 8 * size(cl%shape_w, kind=int64)
    if (allocated(cl%sid)) nb = nb + 4 * size(cl%sid, kind=int64)
    if (allocated(cl%sidpack)) nb = nb + 8 * size(cl%sidpack, kind=int64)
    if (allocated(cl%zbuf)) nb = nb + size(cl%zbuf, kind=int64) + 16 * size(cl%zoff, kind=int64)
  end function CompactBytes

  subroutine CompactPrintStats(cl, label)
    type(CompactLayer), intent(in) :: cl
    character(len=*), intent(in) :: label
    real(kind=real64) :: bpb
    integer(kind=int64) :: nshapes
    nshapes = 0_int64
    if (allocated(cl%shape_w)) nshapes = size(cl%shape_w, kind=int64)
    bpb = real(CompactBytes(cl), real64) / real(max(cl%n, 1_int64), real64)
    write(*,'(A,A,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,A,F6.2,A,F6.1,A)') 'COMPACT ', trim(label), ' n=', cl%n, &
         ' (in ', cl%n_input, ') grid=', cl%grid, ' shapes=', nshapes, ' cbits=', cl%cbits, &
         ' sbits=', cl%sbits, merge(' (wide)', '       ', cl%wide), ' bytes/box=', bpb, ' (', 16.0_real64 * real(cl%n_input, real64) / &
         real(max(CompactBytes(cl), 1_int64), real64), 'x vs Box)'
  end subroutine CompactPrintStats

end module CompactLayerModule
