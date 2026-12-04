! File   : compact_entropy.f90
! Author : Sandeep Koranne (C) 2026
! Purpose: At-rest entropy layer of the compact store (layer (b) of COMPRESSED_GEOMETRY.md
!          sect. 6). A frozen CompactLayer keeps every header resident (n, blk_base,
!          blk_bitoff, blk_width, blk_mbr, shape table: band planning, extents, counts and
!          LAYER_DIGEST counts need no thaw) and replaces the fixed-width FOR payload packed(:)
!          by pages of whole blocks, each page = zstd( varint(delta) for every key delta of its
!          blocks ). Varints and zstd are variable-length, so no operation reads this form:
!          CompactThaw rebuilds packed(:) bit for bit before the layer is used (the decoders
!          stop if handed a frozen layer).
!
!  Freeze/thaw go through the geometry backend (gb_unpack_payload / gb_encode_block /
!  gb_pack_payload): the page codec sees computable blocks, never the bit layout, so an
!  encrypted scheme would serialise its ciphertext blocks here instead (scheme tag checked).
!  Pages are independent: freeze and thaw run in parallel over pages.
!
!  Knobs: MAGPARSER_ENTROPY_LEVEL (zstd level, default 3), MAGPARSER_ENTROPY_PAGE (blocks
!  per page, default 256 = 32768 keys).
module CompactEntropyModule
  use iso_fortran_env, only: int8, int32, int64, real64
  use iso_c_binding, only: c_size_t, c_int, c_loc, c_ptr
  use CompactLayerModule, only: CompactLayer, K_CL_BLOCK
  use GeomBackendModule, only: GeomBlock, K_GB_LANES, gb_unpack_payload, gb_encode_block, &
       gb_pack_payload, gb_require_plain
  use ProfilerModule, only: PhaseBegin, PhaseEnd
  implicit none
  private
  public :: CompactFreeze, CompactThaw, CompactPayloadBytes

  interface
     function zstd_c(dst, dcap, src, slen, lvl) result(r) bind(c, name='ZSTD_compress')
       import :: c_size_t, c_int, c_ptr
       type(c_ptr), value :: dst, src
       integer(c_size_t), value :: dcap, slen
       integer(c_int), value :: lvl
       integer(c_size_t) :: r
     end function zstd_c
     function zstd_d(dst, dcap, src, slen) result(r) bind(c, name='ZSTD_decompress')
       import :: c_size_t, c_ptr
       type(c_ptr), value :: dst, src
       integer(c_size_t), value :: dcap, slen
       integer(c_size_t) :: r
     end function zstd_d
     function zstd_bound(slen) result(r) bind(c, name='ZSTD_compressBound')
       import :: c_size_t
       integer(c_size_t), value :: slen
       integer(c_size_t) :: r
     end function zstd_bound
     function zstd_iserr(code) result(r) bind(c, name='ZSTD_isError')
       import :: c_size_t, c_int
       integer(c_size_t), value :: code
       integer(c_int) :: r
     end function zstd_iserr
  end interface

  type :: Bytes
     integer(int8), allocatable :: b(:)
  end type Bytes

contains

  integer function env_int(name, dflt) result(v)
    character(len=*), intent(in) :: name
    integer, intent(in) :: dflt
    character(len=32) :: ev
    integer :: evlen, evstat, ios
    v = dflt
    call get_environment_variable(name, ev, evlen, evstat)
    if (evstat == 0 .and. evlen > 0) then
       read(ev, *, iostat=ios) v
       if (ios /= 0) v = dflt
    end if
  end function env_int

  !> Bytes of the payload that freezing replaces (packed) or holds (zbuf).
  pure integer(int64) function CompactPayloadBytes(cl) result(nb)
    type(CompactLayer), intent(in) :: cl
    nb = 0
    if (allocated(cl%packed)) nb = nb + 8 * size(cl%packed, kind=int64)
    if (allocated(cl%zbuf)) nb = nb + size(cl%zbuf, kind=int64)
  end function CompactPayloadBytes

  !> Cold, plain, unfrozen layer -> frozen. Layers with a hot key array, or nothing to gain,
  !> are left as they are (frozen stays .false.).
  subroutine CompactFreeze(cl)
    type(CompactLayer), intent(inout), target :: cl
    integer(int64) :: kp, np, ip, k0, k1, k, i0, i1, cnt, i, r, nb, tot
    integer(int64) :: kt(K_GB_LANES)
    integer(int8), allocatable, target :: raw(:)
    integer(int8), allocatable :: tmp(:)
    integer(c_size_t) :: zr
    type(Bytes), allocatable, target :: pg(:)
    integer(int64), allocatable :: rawsz(:)
    integer(c_int) :: lvl
    real(real64) :: tp
    logical :: bad
    if (cl%frozen .or. cl%n <= 0 .or. allocated(cl%keys) .or. .not. allocated(cl%packed)) return
    call gb_require_plain(cl%scheme, 'CompactFreeze')
    tp = PhaseBegin('entropy.freeze')
    lvl = int(env_int('MAGPARSER_ENTROPY_LEVEL', 3), c_int)
    kp = max(1, env_int('MAGPARSER_ENTROPY_PAGE', 256))
    np = (cl%nblk + kp - 1) / kp
    allocate(pg(np), rawsz(np))
    bad = .false.
    !$omp parallel do private(k0, k1, k, i0, i1, cnt, i, r, raw, tmp, kt, zr, nb) schedule(dynamic, 1) reduction(.or.:bad)
    do ip = 1, np
       k0 = (ip - 1) * kp + 1
       k1 = min(cl%nblk, ip * kp)
       allocate(raw(max(1_int64, (k1 - k0 + 1) * K_CL_BLOCK * 9)))
       r = 0
       do k = k0, k1
          i0 = (k - 1) * K_CL_BLOCK + 1
          i1 = min(cl%n, k * K_CL_BLOCK)
          cnt = i1 - i0 + 1
          if (cl%blk_width(k) == 0) cycle                 ! all-zero deltas: nothing stored
          call gb_unpack_payload(cl%packed, cl%blk_bitoff(k), int(cl%blk_width(k), int32), &
               cl%blk_base(k), cnt, kt)
          do i = 2, cnt
             call put_varint(raw, r, kt(i) - kt(i - 1))
          end do
       end do
       rawsz(ip) = r
       nb = int(zstd_bound(int(max(r, 1_int64), c_size_t)), int64)
       allocate(pg(ip)%b(nb))
       zr = zstd_c(c_loc(pg(ip)%b), int(nb, c_size_t), c_loc(raw), int(r, c_size_t), lvl)
       if (zstd_iserr(zr) /= 0) then
          bad = .true.
       else
          allocate(tmp(int(zr, int64)))                   ! shrink to the compressed size
          tmp = pg(ip)%b(1:int(zr, int64))                 ! (explicit copy: no self-assignment)
          call move_alloc(tmp, pg(ip)%b)
       end if
       deallocate(raw)
    end do
    if (bad) then
       call PhaseEnd('entropy.freeze', tp, 0_int64)
       return                                             ! keep the plain payload
    end if
    tot = 0
    do ip = 1, np
       tot = tot + size(pg(ip)%b, kind=int64)
    end do
    if (tot >= 8 * size(cl%packed, kind=int64)) then      ! no gain: stay unfrozen
       call PhaseEnd('entropy.freeze', tp, 0_int64)
       return
    end if
    allocate(cl%zoff(np + 1), cl%zbuf(max(1_int64, tot)))
    call move_alloc(rawsz, cl%zraw)
    cl%zoff(1) = 0
    do ip = 1, np
       cl%zoff(ip + 1) = cl%zoff(ip) + size(pg(ip)%b, kind=int64)
    end do
    !$omp parallel do schedule(dynamic, 1)
    do ip = 1, np
       if (cl%zoff(ip + 1) > cl%zoff(ip)) cl%zbuf(cl%zoff(ip) + 1:cl%zoff(ip + 1)) = pg(ip)%b
       deallocate(pg(ip)%b)
    end do
    cl%zpage = kp
    cl%npacked = size(cl%packed, kind=int64)
    deallocate(cl%packed)
    cl%frozen = .true.
    call PhaseEnd('entropy.freeze', tp, cl%n)
  end subroutine CompactFreeze

  !> Frozen -> plain cold form; packed(:) is rebuilt bit for bit.
  subroutine CompactThaw(cl)
    type(CompactLayer), intent(inout), target :: cl
    integer(int64) :: np, ip, k0, k1, k, i0, i1, cnt, i, r, rc
    integer(int8), allocatable, target :: raw(:)
    integer(c_size_t) :: zr
    type(GeomBlock) :: blk
    integer(int64) :: kt(K_GB_LANES)
    real(real64) :: tp
    logical :: bad
    if (.not. cl%frozen) return
    call gb_require_plain(cl%scheme, 'CompactThaw')
    tp = PhaseBegin('entropy.thaw')
    allocate(cl%packed(cl%npacked))
    cl%packed = 0
    np = size(cl%zraw, kind=int64)
    bad = .false.
    !$omp parallel do private(k0, k1, k, i0, i1, cnt, i, r, rc, raw, zr, blk, kt) schedule(dynamic, 1) reduction(.or.:bad)
    do ip = 1, np
       k0 = (ip - 1) * cl%zpage + 1
       k1 = min(cl%nblk, ip * cl%zpage)
       allocate(raw(max(1_int64, cl%zraw(ip))))
       rc = cl%zoff(ip + 1) - cl%zoff(ip)
       zr = zstd_d(c_loc(raw), int(cl%zraw(ip), c_size_t), c_loc(cl%zbuf(cl%zoff(ip) + 1)), int(rc, c_size_t))
       if (zstd_iserr(zr) /= 0 .or. int(zr, int64) /= cl%zraw(ip)) then
          bad = .true.
          deallocate(raw)
          cycle
       end if
       r = 0
       do k = k0, k1
          if (cl%blk_width(k) == 0) cycle
          i0 = (k - 1) * K_CL_BLOCK + 1
          i1 = min(cl%n, k * K_CL_BLOCK)
          cnt = i1 - i0 + 1
          kt(1) = cl%blk_base(k)
          do i = 2, cnt
             kt(i) = kt(i - 1) + get_varint(raw, r)
          end do
          call gb_encode_block(kt, cnt, blk)
          blk%width = int(cl%blk_width(k), int32)          ! the stored width (same value)
          call gb_pack_payload(blk, cl%packed, cl%blk_bitoff(k))
       end do
       deallocate(raw)
    end do
    if (bad) error stop 'CompactThaw: corrupt entropy page'
    deallocate(cl%zbuf, cl%zoff, cl%zraw)
    cl%frozen = .false.
    cl%zpage = 0
    call PhaseEnd('entropy.thaw', tp, cl%n)
  end subroutine CompactThaw

  pure subroutine put_varint(buf, p, v0)
    integer(int8), intent(inout) :: buf(:)
    integer(int64), intent(inout) :: p
    integer(int64), intent(in) :: v0
    integer(int64) :: v
    v = v0
    do while (v >= 128_int64)
       p = p + 1
       buf(p) = int(ior(iand(v, 127_int64), 128_int64) - 256_int64, int8)   ! byte 128..255
       v = shiftr(v, 7)
    end do
    p = p + 1
    buf(p) = int(v, int8)
  end subroutine put_varint

  integer(int64) function get_varint(buf, p) result(v)
    integer(int8), intent(in) :: buf(:)
    integer(int64), intent(inout) :: p
    integer(int64) :: b
    integer :: sh
    v = 0; sh = 0
    do
       p = p + 1
       b = iand(int(buf(p), int64), 255_int64)
       v = ior(v, shiftl(iand(b, 127_int64), sh))
       if (b < 128_int64) exit
       sh = sh + 7
    end do
  end function get_varint

end module CompactEntropyModule
