!> Regression tests for the accuracy audit (2026-11): exact fraction accumulation of slope
!> remainders (trap_area2 / trap_pnum) and saturating int64 box growth.
program test_accuracy
  use, intrinsic :: iso_fortran_env, only: int32, int64, real64
  use TrapezoidModule, only: frac_acc_add, frac_acc_final
  use GeometryModule, only: Box, box_grow, sat_coord32, calculate_polygon_union_area
  implicit none
  integer :: nfail = 0
  call test_frac()
  call test_grow()
  call test_union_area()
  if (nfail > 0) then
     print '(A,I0,A)', 'FAIL: ', nfail, ' check(s) failed'
     error stop 1
  end if
  print '(A)', 'PASS test_accuracy'
contains
  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(*), intent(in) :: what
    if (.not. ok) then
       nfail = nfail + 1; print '(2A)', 'FAIL ', what
    end if
  end subroutine expect

  subroutine test_frac()
    integer(int64) :: ip, nm, dn, q
    real(real64) :: fs
    logical :: ex, isint
    ! 1/3 + 2/3 = 1 exactly
    ip = 0; nm = 0; dn = 1; fs = 0; ex = .true.
    call frac_acc_add(1_int64, 3_int64, ip, nm, dn, fs, ex)
    call frac_acc_add(2_int64, 3_int64, ip, nm, dn, fs, ex)
    call frac_acc_final(ip, nm, dn, fs, ex, q, isint)
    call expect(ex .and. isint .and. q == 1, 'frac 1/3+2/3')
    ! 1/(2**31-1): the old real64 + 1e-6 test called this an integer
    ip = 0; nm = 0; dn = 1; fs = 0; ex = .true.
    call frac_acc_add(1_int64, 2147483647_int64, ip, nm, dn, fs, ex)
    call frac_acc_final(ip, nm, dn, fs, ex, q, isint)
    call expect(ex .and. .not. isint .and. q == 0, 'frac 1/(2^31-1) is not an integer')
    ! halves round up: 1/2 + 1/4 + 1/4 + 1/2 = 3/2 -> 2
    ip = 0; nm = 0; dn = 1; fs = 0; ex = .true.
    call frac_acc_add(1_int64, 2_int64, ip, nm, dn, fs, ex)
    call frac_acc_add(1_int64, 4_int64, ip, nm, dn, fs, ex)
    call frac_acc_add(1_int64, 4_int64, ip, nm, dn, fs, ex)
    call frac_acc_add(1_int64, 2_int64, ip, nm, dn, fs, ex)
    call frac_acc_final(ip, nm, dn, fs, ex, q, isint)
    call expect(ex .and. .not. isint .and. q == 2, 'frac 3/2 rounds half up')
    ! coprime large denominators overflow the lcm bound -> graceful real64 fallback
    ip = 0; nm = 0; dn = 1; fs = 0; ex = .true.
    call frac_acc_add(1_int64, 2147483647_int64, ip, nm, dn, fs, ex)
    call frac_acc_add(1_int64, 2147483629_int64, ip, nm, dn, fs, ex)
    call frac_acc_add(1_int64, 2147483587_int64, ip, nm, dn, fs, ex)
    call frac_acc_final(ip, nm, dn, fs, ex, q, isint)
    call expect(.not. ex .and. q == 0, 'frac lcm overflow falls back')
  end subroutine test_frac

  subroutine test_grow()
    type(Box) :: b
    b%x1 = huge(0_int32) - 10; b%y1 = 0; b%x2 = huge(0_int32) - 5; b%y2 = 10
    call box_grow(b, 100, 1)
    call expect(b%x2 == huge(0_int32) .and. b%x1 == huge(0_int32) - 110, 'grow saturates at +huge')
    call expect(b%x2 > b%x1, 'grown box not inside-out')
    call expect(sat_coord32(-5000000000_int64) == -huge(0_int32), 'sat_coord32 low')
  end subroutine test_grow

  subroutine test_union_area()
    ! 100000 x 100000 square: X*Y products exceed int32 beyond 46340 (old code wrapped)
    integer(int32) :: X(5), Y(5), ps(1), pe(1)
    integer(int64) :: a
    X = [0, 100000, 100000, 0, 0]; Y = [0, 0, 100000, 100000, 0]
    ps = 1; pe = 5
    a = calculate_polygon_union_area(X, Y, ps, pe)
    call expect(a == 10000000000_int64, 'union area 1e10 with |c| > 46340')
  end subroutine test_union_area
end program test_accuracy
