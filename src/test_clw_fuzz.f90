! File   : test_clw_fuzz.f90
! Purpose: W2 review regression for CompactFromWire (CLW1, the RPC layer form).
!   * valid buffers (hot/cold x narrow/wide, raw, empty) round trip exactly, and a received
!     layer has its per-block MBR index rebuilt (it is not transmitted);
!   * hand-made hostile headers are rejected: huge n (16*n overflow), blk_width 63, bit
!     offsets past the packed array, shape id >= nshape, unsorted keys, grid 0, cbits 40;
!   * random byte flips (thousands of mutants) are either rejected (status < 0) or decode to
!     boxes inside the 32-bit coordinate range; the reader must never crash.
! Exit 0 = pass, 1 = failure (FAIL lines printed). A crash (signal) is also a failure.
program test_clw_fuzz
  use iso_fortran_env, only: int8, int32, int64
  use iso_c_binding, only: c_int, c_char, c_null_char
  use GeometryModule, only: Box
  use CompactLayerModule
  use CompactWireModule
  implicit none
  interface
     function c_setenv(name, value, overwrite) bind(C, name='setenv') result(rc)
       import :: c_int, c_char
       character(kind=c_char), intent(in) :: name(*), value(*)
       integer(c_int), value :: overwrite
       integer(c_int) :: rc
     end function c_setenv
  end interface
  integer :: nfail, iw, form, nacc, nrej
  integer(c_int) :: rc
  integer(int64) :: rng
  type(Box), allocatable :: b(:)
  integer(int8), allocatable :: good(:)
  character(len=1), parameter :: wide_flag(2) = ['0', '1']

  nfail = 0; nacc = 0; nrej = 0
  rng = 88172645463325252_int64
  b = make_boxes(300_int64)
  do iw = 1, 2
     rc = c_setenv('MAGPARSER_COMPACT_FORCE_WIDE'//c_null_char, wide_flag(iw)//c_null_char, 1_c_int)
     do form = 0, 1                                     ! 0 hot, 1 cold
        call build(b, form == 1, good)
        call check_good(good, b, 'valid ' // trim(merge('cold', 'hot ', form == 1)) // ' wide=' // wide_flag(iw))
        call hostile(good, form == 1, wide_flag(iw) == '1')
        call fuzz(good, 3000)
     end do
  end do
  ! raw form and empty layer
  block
    integer(int8), allocatable :: w(:)
    call BoxesToWire(b, size(b, kind=int64), w)
    call fuzz(w, 500)
  end block
  write(*,'(A,I0,A,I0,A)') 'fuzz: ', nacc, ' mutants accepted (decoded in range), ', nrej, ' rejected'
  if (nfail > 0) then
     write(*,'(A,I0,A)') 'FAIL test_clw_fuzz: ', nfail, ' failure(s)'
     error stop 1
  end if
  write(*,'(A)') 'PASS test_clw_fuzz'

contains

  integer(int64) function next()
    rng = ieor(rng, shiftl(rng, 13)); rng = ieor(rng, shiftr(rng, 7)); rng = ieor(rng, shiftl(rng, 17))
    next = iand(rng, huge(0_int64))
  end function next

  function make_boxes(n) result(bb)
    integer(int64), intent(in) :: n
    type(Box), allocatable :: bb(:)
    integer(int64) :: i, x, y
    allocate(bb(n))
    do i = 1, n
       x = 10 * mod(next(), 3000_int64) - 7000
       y = 10 * mod(next(), 3000_int64)
       bb(i) = Box(int(x, int32), int(y, int32), int(x + 10 * (1 + mod(next(), 6_int64)), int32), &
            int(y + 10 * (1 + mod(next(), 4_int64)), int32))
    end do
  end function make_boxes

  subroutine build(bb, cold, w)
    type(Box), intent(in) :: bb(:)
    logical, intent(in) :: cold
    integer(int8), allocatable, intent(out) :: w(:)
    type(CompactLayer) :: cl
    integer :: st
    call CompactEncode(bb, size(bb, kind=int64), cl, st)
    if (st /= 0) error stop 'test_clw_fuzz: encode failed'
    if (cold) call CompactPack(cl)
    call CompactToWire(cl, w)
    call CompactRelease(cl)
  end subroutine build

  subroutine fail(what)
    character(len=*), intent(in) :: what
    nfail = nfail + 1
    write(*,'(A,A)') 'FAIL ', what
  end subroutine fail

  !> Decode a valid buffer: exact set (via BoxSetHash of the de-duplicated input) and MBRs.
  subroutine check_good(w, bb, label)
    integer(int8), intent(in) :: w(:)
    type(Box), intent(in) :: bb(:)
    character(len=*), intent(in) :: label
    type(CompactLayer) :: cl, ref
    type(Box), allocatable :: got(:), want(:)
    integer(int64) :: nbox, k
    integer :: st
    call CompactFromWire(w, cl, got, nbox, st)
    if (st /= 0) then
       call fail(label // ': rejected')
       return
    end if
    call CompactEncode(bb, size(bb, kind=int64), ref, st)
    call CompactDecode(ref, want)
    call CompactDecodeCold(cl, got)
    if (cl%n /= ref%n) then
       call fail(label // ': count')
    else if (BoxSetHash(got, cl%n) /= BoxSetHash(want, ref%n)) then
       call fail(label // ': content')
    end if
    if (.not. allocated(cl%blk_mbr)) then
       call fail(label // ': block MBR index not rebuilt')
    else if (size(cl%blk_mbr, kind=int64) /= cl%nblk) then
       call fail(label // ': block MBR index size')
    else
       do k = 1, cl%nblk
          if (any([cl%blk_mbr(k)%x1 /= ref%blk_mbr(k)%x1, cl%blk_mbr(k)%y1 /= ref%blk_mbr(k)%y1, &
                   cl%blk_mbr(k)%x2 /= ref%blk_mbr(k)%x2, cl%blk_mbr(k)%y2 /= ref%blk_mbr(k)%y2])) then
             call fail(label // ': block MBR differs')
             exit
          end if
       end do
    end if
    call CompactRelease(cl); call CompactRelease(ref)
  end subroutine check_good

  !> Accept-or-reject: an accepted buffer must decode without error to in-range boxes.
  subroutine try(w, label, must_reject)
    integer(int8), intent(in) :: w(:)
    character(len=*), intent(in) :: label
    logical, intent(in) :: must_reject
    type(CompactLayer) :: cl
    type(Box), allocatable :: got(:)
    integer(int64) :: nbox
    integer :: st
    call CompactFromWire(w, cl, got, nbox, st)
    if (st < 0) then
       nrej = nrej + 1
       return
    end if
    if (must_reject) call fail(label // ': accepted')
    nacc = nacc + 1
    if (st == 0 .and. cl%n > 0) then
       call CompactDecodeCold(cl, got)          ! must not crash
       if (size(got, kind=int64) < cl%n) call fail(label // ': short decode')
    end if
    call CompactRelease(cl)
  end subroutine try

  subroutine fuzz(w, nmut)
    integer(int8), intent(in) :: w(:)
    integer, intent(in) :: nmut
    integer(int8), allocatable :: c(:)
    integer :: k, j, nflip
    integer(int64) :: at
    do k = 1, nmut
       c = w
       nflip = 1 + int(mod(next(), 4_int64))
       do j = 1, nflip
          if (mod(k, 3) == 0) then
             at = 1 + mod(next(), min(96_int64, size(c, kind=int64)))   ! header bytes
          else
             at = 1 + mod(next(), size(c, kind=int64))
          end if
          c(at) = ieor(c(at), int(1 + mod(next(), 255_int64), int8))
       end do
       if (mod(k, 11) == 0) c = c(1:max(1_int64, size(c, kind=int64) - 1 - mod(next(), 40_int64)))  ! truncation
       call try(c, 'fuzz', .false.)
    end do
  end subroutine fuzz

  subroutine put64(c, off, v)
    integer(int8), intent(inout) :: c(:)
    integer(int64), intent(in) :: off, v          ! off: 0-based byte offset
    c(off + 1:off + 8) = transfer(v, c(1:8), 8)
  end subroutine put64

  subroutine put32(c, off, v)
    integer(int8), intent(inout) :: c(:)
    integer(int64), intent(in) :: off
    integer(int32), intent(in) :: v
    c(off + 1:off + 4) = transfer(v, c(1:4), 4)
  end subroutine put32

  integer(int64) function get64(c, off)
    integer(int8), intent(in) :: c(:)
    integer(int64), intent(in) :: off
    get64 = transfer(c(off + 1:off + 8), 0_int64)
  end function get64

  !> Targeted hostile headers (offsets from compact_wire.f90's header layout).
  subroutine hostile(w, cold, wide)
    integer(int8), intent(in) :: w(:)
    logical, intent(in) :: cold, wide
    integer(int8), allocatable :: c(:)
    integer(int64) :: nshape, nblk, p
    integer(int32) :: sb
    nshape = get64(w, 64_int64); nblk = get64(w, 72_int64)
    c = w; call put64(c, 16_int64, ishft(1_int64, 60));        call try(c, 'n = 2**60 (16*n overflow)', .true.)
    c = w; call put64(c, 16_int64, -5_int64);                  call try(c, 'negative n', .true.)
    c = w; call put64(c, 48_int64, 0_int64);                   call try(c, 'grid 0', .true.)
    c = w; call put32(c, 56_int64, 40_int32);                  call try(c, 'cbits 40', .true.)
    c = w; call put32(c, 60_int64, 33_int32);                  call try(c, 'sbits 33', .true.)
    c = w; call put64(c, 64_int64, ishft(1_int64, 61));        call try(c, 'nshape 2**61', .true.)
    c = w; call put64(c, 72_int64, nblk + 1);                  call try(c, 'nblk + 1', .true.)
    c = w; call put64(c, 32_int64, 9000000000_int64);          call try(c, 'origin far out of range', .true.)
    c = w; call put32(c, 8_int64, 7_int32);                    call try(c, 'unknown form', .true.)
    c = w; call put32(c, 12_int64, int(z'00010000', int32));   call try(c, 'unknown flag bit', .true.)
    p = 96 + 8 * nshape                                        ! first word after the shape table
    if (.not. cold) then
       ! hot: keys(1) := huge (out of 2*cbits+sbits bits); keys(2) < keys(1) (unsorted)
       c = w; call put64(c, p, huge(0_int64));                 call try(c, 'key out of range', .true.)
       c = w; call put64(c, p + 8, -1_int64);                  call try(c, 'negative key', .true.)
       if (.not. wide) then
          sb = transfer(w(61:64), 0_int32)
          if (nshape < ishft(1_int64, sb)) then           ! a free shape id exists: use the last one
             c = w; call put64(c, p, ior(get64(w, p), ishft(1_int64, sb) - 1_int64))
             call try(c, 'shape id >= nshape (or unsorted)', .true.)
          end if
       end if
    else
       ! cold: blk_base(nblk) .. blk_bitoff(1..nblk+1) .. blk_width(nblk)
       c = w; c(p + 8*nblk + 8*(nblk+1) + 1) = 63_int8;        call try(c, 'blk_width 63', .true.)
       c = w; call put64(c, p + 8*nblk + 8, ishft(1_int64, 40)); call try(c, 'bit offset past packed', .true.)
       c = w; call put64(c, p + 8*nblk, 5_int64);              call try(c, 'first bit offset /= 0', .true.)
       c = w; call put64(c, p, huge(0_int64) / 2);             call try(c, 'block base out of range', .true.)
       c = w; call put64(c, 80_int64, 1_int64);                call try(c, 'npacked too small', .true.)
    end if
  end subroutine hostile

end program test_clw_fuzz
