! File   : geom_backend.f90
! Author : Sandeep Koranne (C) 2026
! Purpose: Geometry codec / compute backend: the one place that knows how a block of the
!          canonical computable form is represented and how lane operations run on it.
!
!  Two layers, kept apart (see COMPRESSED_GEOMETRY.md, sect. 6):
!   (a) Computable block form (this module). A block is K_GB_LANES = 128 fixed-width integer
!       lanes plus a header (scheme, count, width, base; the store adds an MBR). Every
!       compressed-domain operation is written against this form: decode/encode of the FOR
!       payload of a compact layer, lane-wise add/sub/compare/select/min/max, translation of
!       Morton keys (orbit placement), and the merge network that joins sorted blocks.
!   (b) At-rest entropy layer (compact_entropy.f90): variable-length varint + zstd over whole
!       pages of blocks, for storage/spill/transfer only. Nothing computes on it; it is turned
!       back into (a) before any op reads the layer.
!
!  Scheme tag. Every block, store and wire header carries a scheme id. K_SCHEME_PLAIN = 0 is
!  the only backend built today; the FHE ids are reserved so that encrypted blocks can sit in
!  the same containers (CompactLayer, TrapDedup, CLW1 wire header, band index). A scheme's
!  backend replaces the bodies below (lanes become ciphertext slot vectors, one block = one
!  ciphertext) without changing the store layouts or the callers. Calling an op on a block
!  whose scheme has no backend linked stops with a clear message instead of misreading data.
!
!  Data-obliviousness. Lane kernels here have trip counts that depend only on public header
!  fields (count, width), and use masks / select instead of branches on lane values, so the
!  same code shape is expressible as an arithmetic circuit. Header fields (count, width, base,
!  MBR) are public metadata in this design; an FHE scheme that must hide them pads count to
!  K_GB_LANES and width to the scheme's slot width. Dispatch is on an integer tag (select
!  case), not on class(...): OpenMP hot paths stay free of polymorphism (AGENTS.md).
module GeomBackendModule
  use, intrinsic :: iso_fortran_env, only: int8, int32, int64
  implicit none
  private

  !> scheme ids (header field; stored in CompactLayer%scheme, TrapDedup%scheme, CLW1 flags)
  integer(int32), parameter, public :: K_SCHEME_PLAIN    = 0   !< plaintext, this backend
  integer(int32), parameter, public :: K_SCHEME_FHE_BFV  = 1   !< reserved: BFV (exact integer SIMD slots)
  integer(int32), parameter, public :: K_SCHEME_FHE_BGV  = 2   !< reserved: BGV (exact integer SIMD slots)
  integer(int32), parameter, public :: K_SCHEME_FHE_TFHE = 3   !< reserved: TFHE (radix integers, PBS compare)
  integer(int32), parameter, public :: K_SCHEME_MAX      = 3

  !> lanes per block; equal to the compact store's block size K_CL_BLOCK
  integer(int64), parameter, public :: K_GB_LANES = 128_int64

  !> One block of the computable form. Lanes hold either deltas (FOR form: lane 1 = 0,
  !> lane i = key(i) - key(i-1)) or absolute keys / coordinates, as the op states.
  type, public :: GeomBlock
     integer(int32) :: scheme = K_SCHEME_PLAIN
     integer(int32) :: count = 0                 !< valid lanes (public)
     integer(int32) :: width = 0                 !< delta width in bits (public)
     integer(int64) :: base = 0                  !< first key
     integer(int64) :: lanes(K_GB_LANES) = 0
  end type GeomBlock

  public :: gb_scheme_name, gb_scheme_known, gb_require_plain
  public :: gb_encode_block, gb_decode_block
  public :: gb_pack_payload, gb_unpack_payload, gb_put_bits, gb_bit_length
  public :: gb_add, gb_sub, gb_lt_mask, gb_select, gb_min, gb_max
  public :: gb_translate_keys, gb_merge_sorted

contains

  !------------------------------------------------------------------ scheme tag
  pure function gb_scheme_name(s) result(nm)
    integer(int32), intent(in) :: s
    character(len=8) :: nm
    select case (s)
    case (K_SCHEME_PLAIN);    nm = 'plain'
    case (K_SCHEME_FHE_BFV);  nm = 'fhe_bfv'
    case (K_SCHEME_FHE_BGV);  nm = 'fhe_bgv'
    case (K_SCHEME_FHE_TFHE); nm = 'fhe_tfhe'
    case default;             nm = 'unknown'
    end select
  end function gb_scheme_name

  pure logical function gb_scheme_known(s)
    integer(int32), intent(in) :: s
    gb_scheme_known = s >= 0 .and. s <= K_SCHEME_MAX
  end function gb_scheme_known

  !> Stop unless the plaintext backend can serve scheme s (the only one linked today).
  subroutine gb_require_plain(s, where)
    integer(int32), intent(in) :: s
    character(len=*), intent(in) :: where
    if (s == K_SCHEME_PLAIN) return
    write(*,'(A,A,A,A,A)') 'ERROR: ', where, ': blocks of scheme ', trim(gb_scheme_name(s)), &
         ' need that backend, which is not built into this binary'
    error stop 'geometry backend: scheme not available'
  end subroutine gb_require_plain

  pure integer(int32) function gb_bit_length(v) result(nb)
    integer(int64), intent(in) :: v
    nb = 0
    if (v > 0_int64) nb = 64 - leadz(v)
  end function gb_bit_length

  !------------------------------------------------------------------ block <-> keys
  !> Sorted keys(1:cnt) (cnt <= K_GB_LANES) -> block in delta form. Fixed trip count; lanes
  !> past cnt are zero (masked, no branch on key values).
  pure subroutine gb_encode_block(keys, cnt, blk)
    integer(int64), intent(in) :: keys(:)
    integer(int64), intent(in) :: cnt
    type(GeomBlock), intent(inout) :: blk
    integer(int64) :: i, j, jm, m, dmax
    blk%scheme = K_SCHEME_PLAIN
    blk%count = int(cnt, int32)
    blk%base = keys(1)
    dmax = 0
    do i = 1, K_GB_LANES
       j = min(i, cnt); jm = max(j - 1_int64, 1_int64)
       m = -merge(1_int64, 0_int64, i <= cnt)                ! all ones for valid lanes
       blk%lanes(i) = iand(keys(j) - keys(jm), m)
       dmax = max(dmax, blk%lanes(i))
    end do
    blk%width = gb_bit_length(dmax)
  end subroutine gb_encode_block

  !> Block (delta form) -> absolute keys(1:K_GB_LANES) by a fixed-length prefix sum; entries
  !> past count repeat the last key.
  pure subroutine gb_decode_block(blk, keys)
    type(GeomBlock), intent(in) :: blk
    integer(int64), intent(out) :: keys(K_GB_LANES)
    integer(int64) :: i, acc
    acc = blk%base
    do i = 1, K_GB_LANES
       acc = acc + blk%lanes(i)
       keys(i) = acc
    end do
  end subroutine gb_decode_block

  !------------------------------------------------------------------ FOR payload (plain)
  !> OR v (w bits) into the bit stream at word/off; the first and last words of a block may be
  !> shared with neighbouring blocks, so the writes are atomic.
  subroutine gb_put_bits(buf, word, off, v, w)
    integer(int64), intent(inout) :: buf(:)
    integer(int64), intent(in) :: word, off, v
    integer(int32), intent(in) :: w
    integer(int64) :: lo, hi
    lo = shiftl(v, int(off))
    !$omp atomic update
    buf(word) = ior(buf(word), lo)
    if (off + w > 64) then
       hi = shiftr(v, int(64 - off))
       !$omp atomic update
       buf(word + 1) = ior(buf(word + 1), hi)
    end if
  end subroutine gb_put_bits

  !> Write the count-1 deltas (lanes 2..count) of blk, width bits each, at bit offset bitoff.
  !> Packs into a small stack-local word buffer so only the (at most two) boundary words
  !> shared with neighbouring blocks need atomic OR updates.
  subroutine gb_pack_payload(blk, buf, bitoff)
    type(GeomBlock), intent(in) :: blk
    integer(int64), intent(inout) :: buf(:)
    integer(int64), intent(in) :: bitoff
    integer(int64) :: lbuf(K_GB_LANES + 2)
    integer(int64) :: i, pos, total_bits, w0, w1, rel, lw, k
    integer(int32) :: w, nw, off
    w = blk%width
    if (w <= 0 .or. blk%count <= 1) return
    total_bits = int(blk%count - 1, int64) * int(w, int64)
    w0 = bitoff / 64_int64 + 1_int64
    w1 = (bitoff + total_bits - 1_int64) / 64_int64 + 1_int64
    nw = int(w1 - w0 + 1_int64, int32)
    lbuf(1:nw) = 0_int64
    pos = bitoff - (w0 - 1_int64) * 64_int64
    do i = 2, blk%count
       lw = pos / 64_int64 + 1_int64
       off = int(iand(pos, 63_int64), int32)
       lbuf(lw) = ior(lbuf(lw), shiftl(blk%lanes(i), off))
       if (off + w > 64) then
          lbuf(lw + 1_int64) = ior(lbuf(lw + 1_int64), shiftr(blk%lanes(i), 64 - off))
       end if
       pos = pos + int(w, int64)
    end do
    !$omp atomic update
    buf(w0) = ior(buf(w0), lbuf(1))
    if (nw > 1) then
       do k = 2, nw - 1
          buf(w0 + k - 1_int64) = lbuf(k)
       end do
       !$omp atomic update
       buf(w1) = ior(buf(w1), lbuf(nw))
    end if
  end subroutine gb_pack_payload

  !> FOR payload -> absolute keys(1:cnt). Branch-free per lane: the high part is taken with a
  !> double shift (never a shift by 64) and the width mask removes it when the field does not
  !> straddle a word; width 0 gives mask 0. buf must hold one word past the last field (the
  !> store allocates nbits/64 + 2 words).
  pure subroutine gb_unpack_payload(buf, bitoff, width, base, cnt, keys)
    integer(int64), intent(in) :: buf(:)
    integer(int64), intent(in) :: bitoff, base, cnt
    integer(int32), intent(in) :: width
    integer(int64), intent(out) :: keys(:)
    integer(int64) :: i, pos, word, off, v, mask, key
    if (width <= 0) then
       mask = 0_int64
    else if (width >= 64) then
       mask = -1_int64
    else
       mask = shiftr(-1_int64, 64 - width)
    end if
    pos = bitoff
    key = base
    keys(1) = key
    do i = 2, cnt
       word = pos / 64 + 1
       off = iand(pos, 63_int64)
       v = ior(shiftr(buf(word), int(off)), shiftl(shiftl(buf(word + 1), 1), int(63 - off)))
       key = key + iand(v, mask)
       keys(i) = key
       pos = pos + width
    end do
  end subroutine gb_unpack_payload

  !------------------------------------------------------------------ lane arithmetic
  pure subroutine gb_add(a, b, c)
    type(GeomBlock), intent(in) :: a, b
    type(GeomBlock), intent(inout) :: c
    c%lanes = a%lanes + b%lanes
    c%count = max(a%count, b%count); c%scheme = a%scheme
  end subroutine gb_add

  pure subroutine gb_sub(a, b, c)
    type(GeomBlock), intent(in) :: a, b
    type(GeomBlock), intent(inout) :: c
    c%lanes = a%lanes - b%lanes
    c%count = max(a%count, b%count); c%scheme = a%scheme
  end subroutine gb_sub

  !> m%lanes(i) = -1 where a < b, else 0 (sign of the difference; lanes are < 2**62).
  pure subroutine gb_lt_mask(a, b, m)
    type(GeomBlock), intent(in) :: a, b
    type(GeomBlock), intent(inout) :: m
    m%lanes = -iand(shiftr(a%lanes - b%lanes, 63), 1_int64)
    m%count = max(a%count, b%count); m%scheme = a%scheme
  end subroutine gb_lt_mask

  !> c = m ? a : b, lane-wise, with m lanes all ones / all zeros.
  pure subroutine gb_select(m, a, b, c)
    type(GeomBlock), intent(in) :: m, a, b
    type(GeomBlock), intent(inout) :: c
    c%lanes = ior(iand(m%lanes, a%lanes), iand(not(m%lanes), b%lanes))
    c%count = max(a%count, b%count); c%scheme = a%scheme
  end subroutine gb_select

  pure subroutine gb_min(a, b, c)
    type(GeomBlock), intent(in) :: a, b
    type(GeomBlock), intent(inout) :: c
    type(GeomBlock) :: m
    call gb_lt_mask(a, b, m)
    call gb_select(m, a, b, c)
  end subroutine gb_min

  pure subroutine gb_max(a, b, c)
    type(GeomBlock), intent(in) :: a, b
    type(GeomBlock), intent(inout) :: c
    type(GeomBlock) :: m
    call gb_lt_mask(a, b, m)
    call gb_select(m, b, a, c)
  end subroutine gb_max

  !------------------------------------------------------------------ orbit placement
  !> Translate absolute keys (key = morton(qx, qy) << sbits | shape id) by (dqx, dqy) quantised
  !> centre-sum units, without decoding: dilated-integer addition on the interleaved fields
  !> (x on even, y on odd Morton bits above sbits). Lane-wise and branch-free. The caller
  !> guarantees the translated centres stay in range (non-negative, inside cbits); the result
  !> is the translated set but generally not in sorted order (Morton order is not translation
  !> invariant): a store re-sorts it (a data-dependent step; see gb_merge_sorted).
  pure subroutine gb_translate_keys(keys, n, dqx, dqy, sbits)
    integer(int64), intent(inout) :: keys(:)
    integer(int64), intent(in) :: n, dqx, dqy
    integer(int32), intent(in) :: sbits
    integer(int64) :: mx, my, dx, dy, i, kx, ky, kr
    logical :: negx, negy
    mx = shiftl(int(z'1555555555555555', int64), sbits)
    my = shiftl(int(z'2AAAAAAAAAAAAAAA', int64), sbits)
    negx = dqx < 0; negy = dqy < 0
    dx = shiftl(dilate_bits(abs(dqx)), sbits)
    dy = shiftl(shiftl(dilate_bits(abs(dqy)), 1), sbits)
    do i = 1, n
       kx = iand(keys(i), mx); ky = iand(keys(i), my)
       kr = iand(keys(i), not(ior(mx, my)))
       ! dilated add: ((k | ~mask) + d) & mask ; dilated subtract: (k - d) & mask
       kx = merge(iand(kx - dx, mx), iand(ior(kx, not(mx)) + dx, mx), negx)
       ky = merge(iand(ky - dy, my), iand(ior(ky, not(my)) + dy, my), negy)
       keys(i) = ior(ior(kx, ky), kr)
    end do
  contains
    pure integer(int64) function dilate_bits(v) result(r)
      integer(int64), intent(in) :: v
      r = iand(v, int(z'00000000FFFFFFFF', int64))
      r = iand(ior(r, shiftl(r, 16)), int(z'0000FFFF0000FFFF', int64))
      r = iand(ior(r, shiftl(r, 8)),  int(z'00FF00FF00FF00FF', int64))
      r = iand(ior(r, shiftl(r, 4)),  int(z'0F0F0F0F0F0F0F0F', int64))
      r = iand(ior(r, shiftl(r, 2)),  int(z'3333333333333333', int64))
      r = iand(ior(r, shiftl(r, 1)),  int(z'5555555555555555', int64))
    end function dilate_bits
  end subroutine gb_translate_keys

  !------------------------------------------------------------------ band merge network
  !> Merge two ascending key blocks a(1:K_GB_LANES), b(1:K_GB_LANES) into ascending
  !> out(1:2*K_GB_LANES) with a bitonic merge network: a fixed sequence of compare-exchange
  !> steps (min/max, no data-dependent control flow), the FHE-expressible form of joining
  !> the sorted parts of two bands. Pad short blocks with huge(0_int64).
  pure subroutine gb_merge_sorted(a, b, out)
    integer(int64), intent(in) :: a(K_GB_LANES), b(K_GB_LANES)
    integer(int64), intent(out) :: out(2 * K_GB_LANES)
    integer(int64) :: n, half, i, j, lo, hi
    n = 2 * K_GB_LANES
    out(1:K_GB_LANES) = a
    out(K_GB_LANES + 1:n) = b(K_GB_LANES:1:-1)         ! a ascending + b descending = bitonic
    half = n / 2
    do while (half >= 1)
       do i = 0, n - 1
          if (iand(i, half) /= 0) cycle                ! fixed index pattern, not data
          j = i + half
          lo = min(out(i + 1), out(j + 1)); hi = max(out(i + 1), out(j + 1))
          out(i + 1) = lo; out(j + 1) = hi
       end do
       half = half / 2
    end do
  end subroutine gb_merge_sorted

end module GeomBackendModule
