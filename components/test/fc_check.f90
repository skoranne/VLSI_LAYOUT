!> Smallest useful test support: named checks, a summary, exit status = number of failures.
module fc_check
  use fc_kinds, only: dp
  implicit none
  private
  public :: check, check_close, finish
  integer, save :: n_run = 0, n_fail = 0
contains
  subroutine check(name, ok)
    character(len=*), intent(in) :: name
    logical, intent(in) :: ok
    n_run = n_run + 1
    if (.not. ok) n_fail = n_fail + 1
    write(*, '(A,1X,A)') merge('PASS', 'FAIL', ok), name
  end subroutine check
  !> |got - want| <= tol (absolute)
  subroutine check_close(name, got, want, tol)
    character(len=*), intent(in) :: name
    real(dp), intent(in) :: got, want, tol
    call check(name, abs(got - want) <= tol)
    if (.not. abs(got - want) <= tol) write(*, '(3(A,ES23.15))') '     got ', got, ' want ', want, ' tol ', tol
  end subroutine check_close
  subroutine finish()
    write(*, '(I0,A,I0,A)') n_run, ' checks, ', n_fail, ' failed'
    if (n_fail > 0) error stop 1
  end subroutine finish
end module fc_check
