! File   : test_placement_lambda.f90
! Purpose: Unit test of the placement-lambda codec: exact round trip (int32 / int64 extremes, odd and
!          negative values), one byte for small deltas, and -1 for a short output or damaged input.
program test_placement_lambda
  use, intrinsic :: iso_fortran_env, only: int8, int32, int64
  use placement_lambda_codec
  implicit none
  integer, parameter :: NB = 1000
  integer(int32), parameter :: I4 = huge(1_int32)
  type(qbox_t) :: a(NB), b(NB)
  type(placement_t) :: p(5), q(5)
  integer(int8) :: buf(40 * NB + 10)
  integer(int32) :: n, m, i, nfail
  real :: u(4)
  nfail = 0
  do i = 1, NB
     call random_number(u)
     a(i) = qbox_t(nint((u(1) - 0.5) * 1.0e6), nint((u(2) - 0.5) * 1.0e6), nint(u(3) * 1.0e9), -nint(u(4) * 1.0e9))
  end do
  a(1) = qbox_t(-I4 - 1, I4, I4, -I4 - 1)
  a(2) = qbox_t(I4, -I4 - 1, -1, 1)
  call encode_boxes(a, NB, buf, n)
  call decode_boxes(buf, n, b, m)
  call check(m == NB .and. n > 0, 'box counts')
  call check(all(a%x1 == b%x1 .and. a%y1 == b%y1 .and. a%x2 == b%x2 .and. a%y2 == b%y2), 'box round trip')
  call decode_boxes(buf, n - 1, b, m);   call check(m == -1, 'truncated input')
  call decode_boxes(buf, n, b(:NB-1), m); call check(m == -1, 'short box array')
  call encode_boxes(a, NB, buf(:n-1), m); call check(m == -1, 'short output')
  a(1:3) = qbox_t(-1, 1, -1, 1)
  call encode_boxes(a, 3, buf, n);       call check(n == 13, 'one byte per small delta')
  do i = 1, 5
     p(i) = placement_t(i, 2 * i, -i, 1_int64, -3_int64)
  end do
  p(3)%ox = huge(1_int64) / 2;  p(4)%oy = -huge(1_int64) / 2
  call encode_placements(p, 5, buf, n)
  call decode_placements(buf, n, q, m)
  call check(m == 5, 'placement count')
  call check(all(p%ox == q%ox .and. p%oy == q%oy .and. p%cell_id == q%cell_id .and. &
       p%layer_id == q%layer_id .and. p%place_id == q%place_id), 'placement round trip')
  if (nfail > 0) error stop 'FAIL test_placement_lambda'
  write(*,'(A)') 'PASS test_placement_lambda'
contains
  subroutine check(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (ok) return
    nfail = nfail + 1
    write(*,'(2A)') 'FAIL ', what
  end subroutine check
end program test_placement_lambda
