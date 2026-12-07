! File   : test_compact_roundtrip.f90
! Purpose: W2 review regression. CompactEncode -> (hot decode) -> CompactPack -> cold decode ->
!          CompactUnpack -> hot decode, and CompactMergeParts, on adversarial inputs:
!          n = 1, 128, 129, 257; negative coordinates; forced wide mode; a box wider than
!          2**31 (must be refused with status 2, not encoded with a wrapped width); parts with
!          different grids and origins. Every decoded set must equal the de-duplicated input
!          set exactly. Exits 1 on the first mismatch (prints FAIL), 0 when all pass.
program test_compact_roundtrip
  use iso_fortran_env, only: int32, int64
  use iso_c_binding, only: c_int, c_char, c_null_char
  use GeometryModule, only: Box
  use CompactLayerModule
  implicit none
  interface
     function c_setenv(name, value, overwrite) bind(C, name='setenv') result(rc)
       import :: c_int, c_char
       character(kind=c_char), intent(in) :: name(*), value(*)
       integer(c_int), value :: overwrite
       integer(c_int) :: rc
     end function c_setenv
  end interface
  integer :: nfail, iw, k
  integer(c_int) :: rc
  integer(int64), parameter :: sizes(5) = [1_int64, 128_int64, 129_int64, 257_int64, 1000_int64]
  character(len=1), parameter :: wide_flag(2) = ['0', '1']

  nfail = 0
  do iw = 1, 2
     rc = c_setenv('MAGPARSER_COMPACT_FORCE_WIDE'//c_null_char, wide_flag(iw)//c_null_char, 1_c_int)
     do k = 1, size(sizes)
        call check_set('grid10', make_set(sizes(k), 10, 0, 0, k), wide_flag(iw))
        call check_set('negative', make_set(sizes(k), 4, -100000, -73001, k + 7), wide_flag(iw))
        call check_set('dups', dup_set(sizes(k)), wide_flag(iw))
     end do
     call check_set('extreme', extreme_set(), wide_flag(iw))
     call check_merge(wide_flag(iw))
  end do
  call check_too_wide()

  if (nfail > 0) then
     write(*,'(A,I0,A)') 'FAIL test_compact_roundtrip: ', nfail, ' failure(s)'
     error stop 1
  end if
  write(*,'(A)') 'PASS test_compact_roundtrip'

contains

  !> n boxes on a grid g with origin (ox, oy) (centre sums then share gcd g), shapes varied.
  function make_set(n, g, ox, oy, seed) result(b)
    integer(int64), intent(in) :: n
    integer, intent(in) :: g, ox, oy, seed
    type(Box), allocatable :: b(:)
    integer(int64) :: i
    integer :: s, x, y, w, h
    allocate(b(n))
    s = 12345 + 977 * seed
    do i = 1, n
       s = int(mod(int(s, int64) * 1103515_int64 + 12345_int64, 2147483_int64))
       x = ox + g * mod(s, 5000)
       s = int(mod(int(s, int64) * 1103515_int64 + 12345_int64, 2147483_int64))
       y = oy + g * mod(s, 5000)
       s = int(mod(int(s, int64) * 1103515_int64 + 12345_int64, 2147483_int64))
       w = g * (1 + mod(s, 37))
       s = int(mod(int(s, int64) * 1103515_int64 + 12345_int64, 2147483_int64))
       h = g * (1 + mod(s, 23))
       b(i) = Box(x, y, x + w, y + h)
    end do
  end function make_set

  !> n boxes with many exact duplicates (de-duplication must keep each once).
  function dup_set(n) result(b)
    integer(int64), intent(in) :: n
    type(Box), allocatable :: b(:)
    integer(int64) :: i
    allocate(b(n))
    do i = 1, n
       b(i) = Box(int(mod(i, 7_int64) * 3, int32), -5, int(mod(i, 7_int64) * 3 + 2, int32), 9)
    end do
  end function dup_set

  !> Large coordinates of both signs and a near-2**30 height (widths still < 2**31).
  function extreme_set() result(b)
    type(Box), allocatable :: b(:)
    allocate(b(4))
    ! centre-sum span just under 2**31 with grid 1: cbits = 31, so narrow keys do not fit
    ! and the encoder must switch to the wide layout on its own
    b(1) = Box(-400000000, -400000000, -399999990, 400000000)
    b(2) = Box(300000000, -7, 900000000, 7)
    b(3) = Box(-600000000, 0, -100000000, 1)
    b(4) = Box(0, 0, 1, 1)
  end function extreme_set

  !> Encode, decode hot, pack, decode cold, unpack, decode hot again; all must equal the
  !> de-duplicated input.
  subroutine check_set(label, b, wf)
    character(len=*), intent(in) :: label, wf
    type(Box), intent(in) :: b(:)
    type(CompactLayer) :: cl
    type(Box), allocatable :: ref(:), got(:)
    integer :: st
    integer(int64) :: n, nref
    n = size(b, kind=int64)
    call sorted_unique(b, ref, nref)
    call CompactEncode(b, n, cl, st)
    if (st /= 0) then
       call fail(label, wf, n, 'encode status /= 0')
       return
    end if
    if (cl%n /= nref) then
       call fail(label, wf, n, 'unique count')
       return
    end if
    call CompactDecode(cl, got)
    if (.not. same_set(got, cl%n, ref, nref)) call fail(label, wf, n, 'hot decode')
    call CompactPack(cl)
    call CompactDecodeCold(cl, got)
    if (.not. same_set(got, cl%n, ref, nref)) call fail(label, wf, n, 'cold decode')
    call CompactUnpack(cl)
    call CompactDecode(cl, got)
    if (.not. same_set(got, cl%n, ref, nref)) call fail(label, wf, n, 'unpack decode')
    call CompactRelease(cl)
  end subroutine check_set

  !> Three parts encoded separately (different grids 10, 4, 6 and origins), merged.
  subroutine check_merge(wf)
    character(len=*), intent(in) :: wf
    type(CompactLayer) :: parts(3), out
    type(Box), allocatable :: a(:), b(:), c(:), all(:), ref(:), got(:)
    integer :: st, p
    integer(int64) :: nref
    a = make_set(129_int64, 10, 5, 3, 1)
    b = make_set(128_int64, 4, -333, 1001, 2)
    c = make_set(1_int64, 6, 77777, -9999, 3)
    all = [a, b, c, a(1:10)]                      ! a(1:10) repeated across parts
    call CompactEncode(a, size(a, kind=int64), parts(1), st)
    if (st == 0) call CompactEncode([b, a(1:10)], size(b, kind=int64) + 10, parts(2), st)
    if (st == 0) call CompactEncode(c, size(c, kind=int64), parts(3), st)
    if (st /= 0) then
       call fail('merge', wf, 0_int64, 'part encode')
       return
    end if
    do p = 1, 3
       call CompactPack(parts(p))
    end do
    call CompactMergeParts(parts, 3, out, st)
    if (st /= 0) then
       call fail('merge', wf, 0_int64, 'merge status')
       return
    end if
    call sorted_unique(all, ref, nref)
    call CompactDecode(out, got)
    if (.not. same_set(got, out%n, ref, nref)) call fail('merge', wf, nref, 'merged set')
    call CompactPack(out)
    call CompactDecodeCold(out, got)
    if (.not. same_set(got, out%n, ref, nref)) call fail('merge', wf, nref, 'merged cold set')
    call CompactRelease(out)
  end subroutine check_merge

  !> A box wider than 2**31 - 1 cannot be held by the int32 shape table: CompactEncode must
  !> refuse it (status 2), never encode a wrapped width.
  subroutine check_too_wide()
    type(CompactLayer) :: cl
    type(Box), allocatable :: b(:), got(:)
    integer :: st
    allocate(b(2))
    b(1) = Box(-2000000000, 0, 2000000000, 10)
    b(2) = Box(0, -2000000000, 10, 2000000000)
    call CompactEncode(b, 2_int64, cl, st)
    if (st == 0) then
       call CompactDecode(cl, got)
       if (same_set(got, cl%n, b, 2_int64)) return       ! exact would also be acceptable
       call fail('too_wide', '-', 2_int64, 'encoded a >2**31 width without error (wrong boxes)')
    else if (st /= 2) then
       call fail('too_wide', '-', 2_int64, 'unexpected status')
    end if
    call CompactRelease(cl)
  end subroutine check_too_wide

  subroutine fail(label, wf, n, what)
    character(len=*), intent(in) :: label, wf, what
    integer(int64), intent(in) :: n
    nfail = nfail + 1
    write(*,'(A,A,A,A,A,I0,A,A)') 'FAIL ', label, ' wide=', wf, ' n=', n, ': ', what
  end subroutine fail

  logical function less(p, q)
    type(Box), intent(in) :: p, q
    if (p%x1 /= q%x1) then
       less = p%x1 < q%x1
    else if (p%y1 /= q%y1) then
       less = p%y1 < q%y1
    else if (p%x2 /= q%x2) then
       less = p%x2 < q%x2
    else
       less = p%y2 < q%y2
    end if
  end function less

  logical function eq(p, q)
    type(Box), intent(in) :: p, q
    eq = p%x1 == q%x1 .and. p%y1 == q%y1 .and. p%x2 == q%x2 .and. p%y2 == q%y2
  end function eq

  subroutine sort_boxes(b, n)
    type(Box), intent(inout) :: b(:)
    integer(int64), intent(in) :: n
    integer(int64) :: i, j
    type(Box) :: t
    do i = 2, n                       ! insertion sort: test sets are small
       t = b(i)
       j = i - 1
       do while (j >= 1)
          if (.not. less(t, b(j))) exit
          b(j + 1) = b(j)
          j = j - 1
       end do
       b(j + 1) = t
    end do
  end subroutine sort_boxes

  subroutine sorted_unique(b, u, nu)
    type(Box), intent(in) :: b(:)
    type(Box), allocatable, intent(out) :: u(:)
    integer(int64), intent(out) :: nu
    integer(int64) :: i, n
    n = size(b, kind=int64)
    u = b
    call sort_boxes(u, n)
    nu = min(n, 1_int64)
    do i = 2, n
       if (eq(u(i), u(nu))) cycle
       nu = nu + 1
       u(nu) = u(i)
    end do
  end subroutine sorted_unique

  logical function same_set(got, ngot, ref, nref)
    type(Box), intent(in) :: got(:), ref(:)
    integer(int64), intent(in) :: ngot, nref
    type(Box), allocatable :: g(:)
    integer(int64) :: i
    same_set = .false.
    if (ngot /= nref) return
    g = got(1:ngot)
    call sort_boxes(g, ngot)
    do i = 1, ngot
       if (.not. eq(g(i), ref(i))) return
    end do
    same_set = .true.
  end function same_set

end program test_compact_roundtrip
