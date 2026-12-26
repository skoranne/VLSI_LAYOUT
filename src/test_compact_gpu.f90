! File   : test_compact_gpu.f90
! Purpose: CompactEncode on the device against the CPU code: every array of the hot and of the cold
!          form must be equal, bit for bit. Random layers: one shape, few, very many; duplicates;
!          grids 1..40; negative and extreme coordinates; block remainders; layers it must refuse.
!   test_compact_gpu.exe [n]     ENV MAGPARSER_GPU_SORT_MIN=1 is set by the test itself.
program test_compact_gpu
  use iso_fortran_env, only: int32, int64, real64
  use iso_c_binding, only: c_int, c_char, c_null_char
  use GeometryModule, only: Box
  use CommonModule, only: K_COORDINATE_KIND
  use CompactLayerModule
  use omp_lib
  implicit none
  interface
     integer(c_int) function setenv(name, val, over) bind(c, name='setenv')
       import :: c_int, c_char
       character(kind=c_char), intent(in) :: name(*), val(*)
       integer(c_int), value :: over
     end function setenv
     integer(c_int32_t) function allowed(n) bind(c, name='magparser_gpu_sort_allowed')
       use iso_c_binding, only: c_int32_t, c_int64_t
       integer(c_int64_t), value :: n
     end function allowed
  end interface
  integer(kind=int64) :: big, n
  integer :: k, nfail, ndev, seed(64)
  character(len=32) :: arg
  integer(c_int) :: rc
  rc = setenv('MAGPARSER_GPU_SORT_MIN'//c_null_char, '1'//c_null_char, 1_c_int)
  big = 3000000
  if (command_argument_count() > 0) then
     call get_command_argument(1, arg); read(arg, *) big
  end if
  seed = 4711; call random_seed(put=seed)
  nfail = 0; ndev = 0
  do k = 1, 60
     select case (mod(k, 6))
     case (0); n = k / 6                       ! 1 .. 10 boxes
     case (1); n = 128_int64 * k               ! whole blocks
     case (2); n = 128_int64 * k + 1
     case (3); n = 100000 + k
     case default; n = 1000 * k + 7
     end select
     call one(k, n)
  end do
  call one(3, big)
  call one(4, big)
  if (allowed(1000000_int64) /= 0 .and. ndev < 40) then
     write(*,*) 'FAIL: only ', ndev, ' layers were encoded on the device'
     nfail = nfail + 1
  end if
  write(*,'(A,I0,A,I0)') 'test_compact_gpu: layers encoded on the device ', ndev, ', failures ', nfail
  if (nfail > 0) error stop 1
contains
  subroutine one(k, n)
    integer, intent(in) :: k
    integer(kind=int64), intent(in) :: n
    type(Box), allocatable :: b(:)
    type(CompactLayer) :: c, g, p
    real(kind=real64) :: u(4), t0, t1, t2
    integer(kind=int64) :: i, ns, grid, span, w, h
    integer :: sc, sg, sp
    allocate(b(n))
    ns = 1; if (mod(k, 3) == 1) ns = 37; if (mod(k, 3) == 2) ns = 4000        ! ns**2 shapes at most
    grid = 1 + mod(k, 4) * 13; if (mod(k, 5) == 0) grid = 5
    span = 200000 / grid; if (mod(k, 7) == 0) span = 300 / grid + 1           ! many duplicates
    if (mod(k, 11) == 0) span = 2000000000_int64 / grid
    do i = 1, n
       call random_number(u)
       w = 2 * grid * (1 + int(u(3) * ns, int64)); h = 2 * grid * (1 + int(u(4) * ns, int64))
       b(i)%x1 = int(int((u(1) - 0.5_real64) * span, int64) * grid, K_COORDINATE_KIND)
       b(i)%y1 = int(int((u(2) - 0.5_real64) * span, int64) * grid, K_COORDINATE_KIND)
       b(i)%x2 = int(b(i)%x1 + w, K_COORDINATE_KIND); b(i)%y2 = int(b(i)%y1 + h, K_COORDINATE_KIND)
    end do
    if (k == 20) b(n)%x2 = b(n)%x1 - 1                                        ! inverted
    if (k == 21) then                                                        ! wider than 2**31 - 1
       b(n)%x1 = -1500000000; b(n)%x2 = 1500000000
    end if
    t0 = omp_get_wtime()
    call CompactEncode(b, n, g, sg); t1 = omp_get_wtime()
    call CompactEncode(b, n, p, sp, pack=.true.)
    if (sp == 0) then
       if (.not. allocated(p%keys)) ndev = ndev + 1
       call CompactPack(p)
    end if
    t2 = omp_get_wtime()
    if (n == big) write(*,'(A,I0,A,F7.3,A,F7.3)') '  n=', n, ' device hot ', t1 - t0, ' s, cold ', t2 - t1
    t0 = omp_get_wtime()
    call CompactEncode(b, n, c, sc, keep_dups=.false.)                       ! keep_dups given: CPU
    if (n == big) write(*,'(A,F7.3,A)') '  CPU keys, GPU sort ', omp_get_wtime() - t0, ' s'
    if (sc /= sg .or. sc /= sp) then
       write(*,*) 'FAIL: case ', k, ' status ', sc, sg, sp
       nfail = nfail + 1; return
    end if
    if (k == 20 .and. sc /= 3 .or. k == 21 .and. sc /= 2) then
       write(*,*) 'FAIL: case ', k, ' must be refused, status ', sc
       nfail = nfail + 1
    end if
    if (sc /= 0) return
    if (.not. same_head(c, g) .or. .not. same_head(c, p)) then
       write(*,*) 'FAIL: case ', k, ' parameters, shapes or block boxes differ'
       nfail = nfail + 1; return
    end if
    if (any(c%keys(1:c%n) /= g%keys(1:g%n))) then
       write(*,*) 'FAIL: case ', k, ' keys differ'
       nfail = nfail + 1
    end if
    call CompactPack(c)
    if (any(c%blk_base /= p%blk_base) .or. any(c%blk_width /= p%blk_width) .or. any(c%blk_bitoff /= p%blk_bitoff) .or. &
         size(c%packed) /= size(p%packed)) then
       write(*,*) 'FAIL: case ', k, ' block headers differ'
       nfail = nfail + 1; return
    end if
    if (any(c%packed /= p%packed)) then
       write(*,*) 'FAIL: case ', k, ' payload differs'
       nfail = nfail + 1
    end if
  end subroutine one

  logical function same_head(a, b) result(ok)
    type(CompactLayer), intent(in) :: a, b
    ok = a%n == b%n .and. a%n_input == b%n_input .and. a%ox == b%ox .and. a%oy == b%oy .and. a%grid == b%grid .and. &
         a%cbits == b%cbits .and. a%sbits == b%sbits .and. a%nblk == b%nblk .and. (a%wide .eqv. b%wide)
    if (.not. ok) return
    ok = size(a%shape_w) == size(b%shape_w) .and. size(a%blk_mbr) == size(b%blk_mbr)
    if (.not. ok) return
    ok = all(a%shape_w == b%shape_w) .and. all(a%shape_h == b%shape_h) .and. all(a%blk_mbr%x1 == b%blk_mbr%x1) .and. &
         all(a%blk_mbr%y1 == b%blk_mbr%y1) .and. all(a%blk_mbr%x2 == b%blk_mbr%x2) .and. all(a%blk_mbr%y2 == b%blk_mbr%y2)
  end function same_head
end program test_compact_gpu
