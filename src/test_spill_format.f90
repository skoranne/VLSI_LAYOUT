! File   : test_spill_format.f90
! Purpose: W2 review regression for the snap/spill file format and KLBIN I/O.
!   * round trip with snappy, zlib and zstd, with and without a PNUM table whose length differs
!     from the box count (the table must survive, the PNUM bit only with keep_pnum; without a
!     table the bit must be cleared);
!   * corrupt files (bad magic, truncated, chunk raw size that disagrees with the compressed
!     header, compressed size past the end of file) must be rejected: the reader exits nonzero
!     with a message, never succeeds and never crashes (checked in a child process);
!   * random byte flips in the compressed payload must never crash the reader;
!   * KLBIN: a truncated file and an unwritable path must give a nonzero exit (the old code
!     read a short array / used `stop`, exit 0), and writes leave no temporary file behind.
! Usage: test_spill_format.exe [workdir]   (exit 0 = all pass; prints FAIL lines otherwise)
! Child modes (used internally): restore FILE | klbin FILE | writebad PATH | savebad PATH
program test_spill_format
  use iso_fortran_env, only: int8, int32, int64
  use GeometryModule, only: Box
  use BoxCodecModule
  use SerializationModule
  use KLDataModule, only: LoadKLBin, WriteKLBin
  implicit none
  character(len=1024) :: mode, arg, self, wd
  integer :: nfail

  call get_command_argument(0, self)
  call get_command_argument(1, mode)
  call get_command_argument(2, arg)
  select case (trim(mode))
  case ('restore')
     call child_restore(trim(arg))
  case ('klbin')
     call child_klbin(trim(arg))
  case ('writebad')
     call child_writebad(trim(arg))
  case ('savebad')
     call child_savebad(trim(arg))
  case default
     wd = '.'
     if (len_trim(mode) > 0) wd = mode
     nfail = 0
     call run_all(trim(wd))
     if (nfail > 0) then
        write(*,'(A,I0,A)') 'FAIL test_spill_format: ', nfail, ' failure(s)'
        error stop 1
     end if
     write(*,'(A)') 'PASS test_spill_format'
  end select

contains

  function make_boxes(n) result(b)
    integer(int64), intent(in) :: n
    type(Box), allocatable :: b(:)
    integer(int64) :: i
    integer :: s, x, y
    allocate(b(n))
    s = 4242
    do i = 1, n
       s = int(mod(int(s, int64) * 1103515_int64 + 12345_int64, 2147483_int64))
       x = 5 * mod(s, 200000) - 300000
       s = int(mod(int(s, int64) * 1103515_int64 + 12345_int64, 2147483_int64))
       y = 5 * mod(s, 200000)
       b(i) = Box(x, y, x + 5 * (1 + mod(s, 9)), y + 5 * (1 + mod(s, 13)))
    end do
  end function make_boxes

  subroutine run_all(wd)
    character(len=*), intent(in) :: wd
    type(Box), allocatable :: b(:), got(:)
    type(CompressedStream) :: s, r
    integer(int64), allocatable, target :: pnum(:)
    integer(int64) :: n, i
    integer :: m, k
    character(len=:), allocatable :: f
    character(len=16) :: ms
    integer(int8), allocatable :: raw(:)

    n = 70000_int64                                   ! two chunks
    b = make_boxes(n)
    allocate(pnum(37))
    pnum = [(i * 3_int64, i = 1, 37)]
    do m = 1, 3
       write(ms, '(I0)') m
       ! --- with a PNUM table shorter than the box count
       f = wd // '/w2_spill_' // trim(ms) // '.snap'
       if (allocated(s%chunks)) deallocate(s%chunks)
       call CompressBoxesToStream(b, s, m)
       s%layer_properties = 4 + 2                     ! PNUM | SORT
       s%arr => pnum
       call SaveCompressedStreamToDisk(f, s)
       call RestoreCompressedStreamFromDisk(f, r)
       call DecompressStreamToBoxes(r, got)
       if (.not. same(got, b)) call fail('round trip boxes, method ' // trim(ms))
       if (.not. associated(r%arr)) then
          call fail('PNUM table lost, method ' // trim(ms))
       else if (size(r%arr) /= 37) then
          call fail('PNUM table length, method ' // trim(ms))
       else if (any(r%arr /= pnum)) then
          call fail('PNUM table values, method ' // trim(ms))
       end if
       ! the PNUM bit is only kept by a caller that installs the table (keep_pnum)
       if (iand(r%layer_properties, 4) /= 0) call fail('PNUM bit kept without keep_pnum, method ' // trim(ms))
       call RestoreCompressedStreamFromDisk(f, r, keep_pnum=.true.)
       if (iand(r%layer_properties, 4) == 0) call fail('PNUM bit lost with keep_pnum, method ' // trim(ms))
       ! --- PNUM bit claimed but no table: the bit must not survive
       nullify(s%arr)
       call SaveCompressedStreamToDisk(f // '.nop', s)
       call RestoreCompressedStreamFromDisk(f // '.nop', r)
       call DecompressStreamToBoxes(r, got)
       if (.not. same(got, b)) call fail('round trip without table, method ' // trim(ms))
       if (iand(r%layer_properties, 4) /= 0) call fail('PNUM bit restored without a table, method ' // trim(ms))
       ! --- corruptions (snappy file is enough for the header ones)
       call read_file(f, raw)
       call expect_reject(wd, 'bad magic', raw, 1_int64, 1_int8)
       call expect_reject(wd, 'truncated', raw(1:size(raw) / 2))
       ! chunk 1 header starts after the 56-byte file header and the PNUM table
       call expect_reject(wd, 'raw size minus one', poke64(raw, 56_int64 + 8_int64 * 37 + 8, &
            peek64(raw, 56_int64 + 8_int64 * 37 + 8) - 1_int64))
       call expect_reject(wd, 'compressed size past EOF', poke64(raw, 56_int64 + 8_int64 * 37 + 16, &
            int(size(raw), int64) * 4))
       call expect_reject(wd, 'chunk count', poke64(raw, 36_int64, 3_int64))   ! header: magic 0, versions 8..23, props 24, n 28, chunks 36
       ! random payload flips: may decode or be rejected, must never crash
       do k = 1, 12
          call expect_no_crash(wd, 'payload flip', raw, 56_int64 + 8_int64 * 37 + 24 + &
               mod(int(k, int64) * 7919_int64, 4000_int64), int(17 * k, int8))
       end do
    end do

    ! --- KLBIN
    f = wd // '/w2_klbin.bin'
    call WriteKLBin(f, b, 100_int64)
    call LoadKLBin(f, got)
    if (.not. same(got, b(1:100))) call fail('KLBIN round trip')
    call read_file(f, raw)
    call write_file(wd // '/w2_klbin_short.bin', raw(1:size(raw) - 3))
    call expect_child(trim(self) // ' klbin ' // wd // '/w2_klbin_short.bin', .true., 'KLBIN truncated by 3 bytes')
    call expect_child(trim(self) // ' writebad ' // wd // '/no_such_dir/x.bin', .true., 'KLBIN write to a missing directory')
    call expect_child(trim(self) // ' savebad ' // wd // '/no_such_dir/x.snap', .true., 'spill write to a missing directory')
    call expect_child('ls ' // wd // '/w2_klbin.bin.tmp.* > /dev/null 2>&1', .true., 'temporary file left behind')
  end subroutine run_all

  logical function same(p, q)
    type(Box), intent(in) :: p(:), q(:)
    integer(int64) :: i
    same = size(p, kind=int64) == size(q, kind=int64)
    if (.not. same) return
    do i = 1, size(p, kind=int64)
       if (p(i)%x1 /= q(i)%x1 .or. p(i)%y1 /= q(i)%y1 .or. p(i)%x2 /= q(i)%x2 .or. p(i)%y2 /= q(i)%y2) then
          same = .false.
          return
       end if
    end do
  end function same

  subroutine fail(what)
    character(len=*), intent(in) :: what
    nfail = nfail + 1
    write(*,'(A,A)') 'FAIL ', what
  end subroutine fail

  subroutine read_file(f, raw)
    character(len=*), intent(in) :: f
    integer(int8), allocatable, intent(out) :: raw(:)
    integer(int64) :: sz
    integer :: u
    inquire(file=f, size=sz)
    allocate(raw(sz))
    open(newunit=u, file=f, access='stream', form='unformatted', status='old', action='read')
    read(u) raw
    close(u)
  end subroutine read_file

  subroutine write_file(f, raw)
    character(len=*), intent(in) :: f
    integer(int8), intent(in) :: raw(:)
    integer :: u
    open(newunit=u, file=f, access='stream', form='unformatted', status='replace', action='write')
    write(u) raw
    close(u)
  end subroutine write_file

  integer(int64) function peek64(raw, off) result(v)       ! off: 0-based byte offset
    integer(int8), intent(in) :: raw(:)
    integer(int64), intent(in) :: off
    v = transfer(raw(off + 1:off + 8), 0_int64)
  end function peek64

  function poke64(raw, off, v) result(c)
    integer(int8), intent(in) :: raw(:)
    integer(int64), intent(in) :: off, v
    integer(int8), allocatable :: c(:)
    c = raw
    c(off + 1:off + 8) = transfer(v, c(1:8), 8)
  end function poke64

  !> Write a corrupted copy (optionally xor byte `at` with `x`) and expect the reader to refuse it.
  subroutine expect_reject(wd, what, raw, at, x)
    character(len=*), intent(in) :: wd, what
    integer(int8), intent(in) :: raw(:)
    integer(int64), intent(in), optional :: at
    integer(int8), intent(in), optional :: x
    integer(int8), allocatable :: c(:)
    c = raw
    if (present(at)) c(at) = ieor(c(at), x)
    call write_file(wd // '/w2_bad.snap', c)
    call expect_child(trim(self) // ' restore ' // wd // '/w2_bad.snap', .true., 'spill: ' // what)
  end subroutine expect_reject

  subroutine expect_no_crash(wd, what, raw, at, x)
    character(len=*), intent(in) :: wd, what
    integer(int8), intent(in) :: raw(:)
    integer(int64), intent(in) :: at
    integer(int8), intent(in) :: x
    integer(int8), allocatable :: c(:)
    c = raw
    c(at + 1) = ieor(c(at + 1), x)
    call write_file(wd // '/w2_bad.snap', c)
    call expect_child(trim(self) // ' restore ' // wd // '/w2_bad.snap', .false., 'spill: ' // what)
  end subroutine expect_no_crash

  !> Run a child; must_fail: exit status must be a clean failure (1..127), otherwise any
  !> status up to 128 is fine (ifx: error stop "message" exits with 128). 129+ (signal: segfault, abort) is always a failure.
  subroutine expect_child(cmd, must_fail, what)
    character(len=*), intent(in) :: cmd, what
    logical, intent(in) :: must_fail
    integer :: es, cs
    call execute_command_line(cmd // ' > /dev/null 2>&1', exitstat=es, cmdstat=cs)
    if (cs /= 0) then
       call fail(what // ' (could not run the child)')
    else if (es > 128) then
       call fail(what // ' (crashed)')
    else if (must_fail .and. es == 0) then
       call fail(what // ' (accepted)')
    end if
  end subroutine expect_child

  subroutine child_restore(f)
    character(len=*), intent(in) :: f
    type(CompressedStream) :: r
    type(Box), allocatable :: got(:)
    call RestoreCompressedStreamFromDisk(f, r)
    call DecompressStreamToBoxes(r, got)
    write(*,*) 'restored ', size(got)
  end subroutine child_restore

  subroutine child_klbin(f)
    character(len=*), intent(in) :: f
    type(Box), allocatable :: got(:)
    call LoadKLBin(f, got)
    write(*,*) 'loaded ', size(got)
  end subroutine child_klbin

  subroutine child_writebad(f)
    character(len=*), intent(in) :: f
    type(Box), allocatable :: b(:)
    b = make_boxes(10_int64)
    call WriteKLBin(f, b, 10_int64)
  end subroutine child_writebad

  subroutine child_savebad(f)
    character(len=*), intent(in) :: f
    type(CompressedStream) :: s
    type(Box), allocatable :: b(:)
    b = make_boxes(10_int64)
    call CompressBoxesToStream(b, s, 1)
    call SaveCompressedStreamToDisk(f, s)
  end subroutine child_savebad

end program test_spill_format
