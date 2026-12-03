! File   : test_geom_backend.f90
! Purpose: Unit test of the geometry backend (geom_backend.f90) and the at-rest entropy layer
!   (compact_entropy.f90).
!   test_geom_backend.exe [file1.bin ...]
! Synthetic: block encode/decode, FOR payload vs a reference (branching) unpacker, lane
! add/sub/compare/select/min/max, Morton translation vs re-encoding, the bitonic merge network.
! Per KLBIN file (and a synthetic layer): CompactEncode + Pack, then freeze -> thaw must give
! packed(:) bit for bit and identical decoded boxes; prints B/box per form and timings of
! the branch-free vs reference decode, freeze and thaw. Exit status = number of failures.
program test_geom_backend
  use iso_fortran_env, only: int32, int64, real64
  use GeometryModule, only: Box
  use KLDataModule, only: LoadKLBin
  use CompactLayerModule
  use CompactEntropyModule
  use GeomBackendModule
  use omp_lib
  implicit none
  integer :: nfail, ia
  character(len=1024) :: fname
  type(Box), allocatable :: boxes(:)
  nfail = 0
  call test_blocks()
  call test_lanes()
  call test_translate()
  call test_merge()
  call synthetic_layer(boxes, 3000000_int64)
  call test_layer(boxes, 'synthetic 3M')
  do ia = 1, command_argument_count()
     call get_command_argument(ia, fname)
     call LoadKLBin(trim(fname), boxes)
     call test_layer(boxes, trim(fname))
  end do
  if (nfail == 0) then
     write(*,'(A)') 'test_geom_backend: PASS'
  else
     write(*,'(A,I0,A)') 'test_geom_backend: ', nfail, ' FAILURE(S)'
  end if
  call exit(nfail)

contains

  subroutine check(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
       nfail = nfail + 1
       write(*,'(A,A)') 'FAIL: ', what
    end if
  end subroutine check

  real(real64) function urand()
    call random_number(urand)
  end function urand

  integer(int64) function morton(qx, qy, sbits, sid)
    integer(int64), intent(in) :: qx, qy, sid
    integer(int32), intent(in) :: sbits
    integer :: b
    morton = 0
    do b = 0, 29
       if (btest(qx, b)) morton = ibset(morton, 2 * b)
       if (btest(qy, b)) morton = ibset(morton, 2 * b + 1)
    end do
    morton = ior(shiftl(morton, sbits), sid)
  end function morton

  subroutine test_blocks()
    integer(int64) :: keys(K_GB_LANES), out(K_GB_LANES), buf(256), ref(K_GB_LANES)
    type(GeomBlock) :: blk
    integer(int64) :: cnt, i, t, off
    integer :: wmax
    do t = 1, 2000
       cnt = 1 + int(urand() * K_GB_LANES, int64)
       wmax = int(urand() * 40)
       keys(1) = int(urand() * 1.0d12, int64)
       do i = 2, cnt
          keys(i) = keys(i - 1) + int(urand() * 2.0d0**wmax, int64)
       end do
       call gb_encode_block(keys, cnt, blk)
       call gb_decode_block(blk, out)
       call check(all(out(1:cnt) == keys(1:cnt)), 'encode/decode block')
       off = int(urand() * 64, int64)                       ! arbitrary start bit
       buf = 0
       call gb_pack_payload(blk, buf, off)
       call gb_unpack_payload(buf, off, blk%width, blk%base, cnt, out)
       call check(all(out(1:cnt) == keys(1:cnt)), 'pack/unpack payload')
       call ref_unpack(buf, off, blk%width, blk%base, cnt, ref)
       call check(all(ref(1:cnt) == keys(1:cnt)), 'reference unpack')
    end do
  end subroutine test_blocks

  !> the pre-backend (branching) unpacker, for bit identity and timing
  subroutine ref_unpack(buf, bitoff, w, base, cnt, keys)
    integer(int64), intent(in) :: buf(:), bitoff, base, cnt
    integer(int32), intent(in) :: w
    integer(int64), intent(out) :: keys(:)
    integer(int64) :: i, pos, word, off, v, mask
    mask = shiftl(1_int64, w) - 1_int64
    pos = bitoff
    keys(1) = base
    do i = 2, cnt
       if (w == 0) then
          v = 0
       else
          word = pos / 64 + 1
          off = mod(pos, 64_int64)
          v = shiftr(buf(word), int(off))
          if (off + w > 64) v = ior(v, shiftl(buf(word + 1), int(64 - off)))
          v = iand(v, mask)
       end if
       keys(i) = keys(i - 1) + v
       pos = pos + w
    end do
  end subroutine ref_unpack

  subroutine test_lanes()
    type(GeomBlock) :: a, b, c, m
    integer(int64) :: i
    do i = 1, K_GB_LANES
       a%lanes(i) = int((urand() - 0.5d0) * 2.0d0**61, int64)
       b%lanes(i) = int((urand() - 0.5d0) * 2.0d0**61, int64)
    end do
    a%count = int(K_GB_LANES, int32); b%count = a%count
    call gb_add(a, b, c);      call check(all(c%lanes == a%lanes + b%lanes), 'gb_add')
    call gb_sub(a, b, c);      call check(all(c%lanes == a%lanes - b%lanes), 'gb_sub')
    call gb_lt_mask(a, b, m)
    call check(all((m%lanes == -1_int64) .eqv. (a%lanes < b%lanes)), 'gb_lt_mask')
    call gb_select(m, a, b, c); call check(all(c%lanes == merge(a%lanes, b%lanes, a%lanes < b%lanes)), 'gb_select')
    call gb_min(a, b, c);      call check(all(c%lanes == min(a%lanes, b%lanes)), 'gb_min')
    call gb_max(a, b, c);      call check(all(c%lanes == max(a%lanes, b%lanes)), 'gb_max')
  end subroutine test_lanes

  subroutine test_translate()
    integer(int64) :: keys(1000), want(1000), qx(1000), qy(1000), sid(1000), dx, dy, i
    integer(int32) :: sbits
    integer :: t
    do t = 1, 50
       sbits = int(urand() * 8, int32)
       dx = int((urand() - 0.5d0) * 2.0d5, int64); dy = int((urand() - 0.5d0) * 2.0d5, int64)
       do i = 1, 1000
          qx(i) = 200000 + int(urand() * 1.0d6, int64); qy(i) = 200000 + int(urand() * 1.0d6, int64)
          sid(i) = int(urand() * 2.0d0**sbits, int64)
          keys(i) = morton(qx(i), qy(i), sbits, sid(i))
          want(i) = morton(qx(i) + dx, qy(i) + dy, sbits, sid(i))
       end do
       call gb_translate_keys(keys, 1000_int64, dx, dy, sbits)
       call check(all(keys == want), 'gb_translate_keys')
    end do
  end subroutine test_translate

  subroutine test_merge()
    integer(int64) :: a(K_GB_LANES), b(K_GB_LANES), o(2 * K_GB_LANES), r(2 * K_GB_LANES), x
    integer :: t, i, j
    do t = 1, 200
       do i = 1, int(K_GB_LANES)
          a(i) = int(urand() * 1.0d9, int64); b(i) = int(urand() * 1.0d9, int64)
       end do
       call isort(a); call isort(b)
       call gb_merge_sorted(a, b, o)
       r(1:K_GB_LANES) = a; r(K_GB_LANES + 1:) = b
       do i = 2, size(r)                                  ! insertion sort reference
          x = r(i); j = i - 1
          do while (j >= 1)
             if (r(j) <= x) exit
             r(j + 1) = r(j); j = j - 1
          end do
          r(j + 1) = x
       end do
       call check(all(o == r), 'gb_merge_sorted')
    end do
  end subroutine test_merge

  subroutine isort(v)
    integer(int64), intent(inout) :: v(:)
    integer :: i, j
    integer(int64) :: x
    do i = 2, size(v)
       x = v(i); j = i - 1
       do while (j >= 1)
          if (v(j) <= x) exit
          v(j + 1) = v(j); j = j - 1
       end do
       v(j + 1) = x
    end do
  end subroutine isort

  !> clustered boxes on a 5-unit grid, a few shapes, like a standard-cell layer
  subroutine synthetic_layer(b, n)
    type(Box), allocatable, intent(out) :: b(:)
    integer(int64), intent(in) :: n
    integer(int64) :: i, cx, cy, w, h
    allocate(b(n))
    do i = 1, n
       cx = 5 * int(urand() * 2.0d6, int64); cy = 5 * int(urand() * 2.0d6, int64)
       w = 10 * (1 + int(urand() * 8, int64)); h = 10 * (1 + int(urand() * 4, int64))
       b(i)%x1 = int(cx, kind(b(i)%x1)); b(i)%x2 = int(cx + w, kind(b(i)%x1))
       b(i)%y1 = int(cy, kind(b(i)%y1)); b(i)%y2 = int(cy + h, kind(b(i)%y1))
    end do
  end subroutine synthetic_layer

  subroutine test_layer(b, label)
    type(Box), intent(in) :: b(:)
    character(len=*), intent(in) :: label
    type(CompactLayer) :: cl
    type(Box), allocatable :: d0(:), d1(:)
    integer(int64), allocatable :: pk(:), kt(:)
    integer(int64) :: n, k, i0, i1, s0, s1
    integer :: st, r
    real(real64) :: t0, t_new, t_ref, t_fr, t_th, bp, bz
    n = size(b, kind=int64)
    call CompactEncode(b, n, cl, st)
    if (st /= 0) then
       write(*,'(A,A,A,I0)') 'skip ', label, ': encode status ', st
       return
    end if
    call CompactPack(cl)
    call CompactDecodeCold(cl, d0)
    allocate(pk, source=cl%packed)
    allocate(kt(cl%n))
    ! decode timing: backend (branch-free) vs reference unpack of all blocks, best of 3
    t_new = huge(1.0d0); t_ref = huge(1.0d0); s0 = 0; s1 = 0
    do r = 1, 3
       t0 = omp_get_wtime()
       !$omp parallel do private(i0, i1) schedule(static)
       do k = 1, cl%nblk
          i0 = (k - 1) * K_CL_BLOCK + 1; i1 = min(cl%n, k * K_CL_BLOCK)
          call gb_unpack_payload(cl%packed, cl%blk_bitoff(k), int(cl%blk_width(k), int32), cl%blk_base(k), &
               i1 - i0 + 1, kt(i0:i1))
       end do
       t_new = min(t_new, omp_get_wtime() - t0); s0 = sum(kt(1:cl%n:997))
       t0 = omp_get_wtime()
       !$omp parallel do private(i0, i1) schedule(static)
       do k = 1, cl%nblk
          i0 = (k - 1) * K_CL_BLOCK + 1; i1 = min(cl%n, k * K_CL_BLOCK)
          call ref_unpack(cl%packed, cl%blk_bitoff(k), int(cl%blk_width(k), int32), cl%blk_base(k), &
               i1 - i0 + 1, kt(i0:i1))
       end do
       t_ref = min(t_ref, omp_get_wtime() - t0); s1 = sum(kt(1:cl%n:997))
    end do
    call check(s0 == s1, 'branch-free vs reference decode ('//label//')')
    bp = real(CompactBytes(cl), real64) / real(cl%n, real64)
    t0 = omp_get_wtime(); call CompactFreeze(cl); t_fr = omp_get_wtime() - t0
    if (.not. cl%frozen) then          ! incompressible payload: freezing must leave it untouched
       call check(all(cl%packed == pk), 'unfrozen payload untouched ('//label//')')
       write(*,'(A,A,F6.3,A)') trim(label), ': not frozen (entropy coding gains nothing), B/box ', bp, ''
       call CompactRelease(cl)
       return
    end if
    bz = real(CompactBytes(cl), real64) / real(cl%n, real64)
    t0 = omp_get_wtime(); call CompactThaw(cl); t_th = omp_get_wtime() - t0
    call check(.not. cl%frozen, 'layer thawed ('//label//')')
    call check(size(cl%packed) == size(pk), 'packed size after thaw ('//label//')')
    if (size(cl%packed) == size(pk)) call check(all(cl%packed == pk), 'packed bits after thaw ('//label//')')
    call CompactDecodeCold(cl, d1)
    call check(all(d1(1:cl%n)%x1 == d0(1:cl%n)%x1) .and. all(d1(1:cl%n)%y1 == d0(1:cl%n)%y1) .and. &
         all(d1(1:cl%n)%x2 == d0(1:cl%n)%x2) .and. all(d1(1:cl%n)%y2 == d0(1:cl%n)%y2), 'boxes after thaw ('//label//')')
    write(*,'(A,A,I0,A,F6.3,A,F6.3,A,F7.4,A,F7.4,A,F7.4,A,F7.4,A)') trim(label), ': n=', cl%n, &
         ' B/box computable=', bp, ' at-rest=', bz, ' | decode s: branch-free=', t_new, ' ref=', t_ref, &
         ' | freeze ', t_fr, ' s, thaw ', t_th, ' s'
    call CompactRelease(cl)
  end subroutine test_layer

end program test_geom_backend
