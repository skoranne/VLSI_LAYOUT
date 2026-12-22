!> Preconditioned conjugate gradients for symmetric positive definite operators.
module fc_krylov
  use fc_kinds, only: dp, FC_OK, FC_BAD_ARGUMENT, FC_NOT_CONVERGED, FC_BREAKDOWN
  use fc_operator, only: linear_operator
  implicit none
  private
  public :: cg_solve

  type, public :: solve_report
     integer  :: status = FC_OK
     integer  :: iterations = 0
     real(dp) :: relative_residual = 0.0_dp     !< ||b - A x|| / ||b||, recomputed at the end
  end type solve_report

contains

  !> Solve A x = b from the guess in x. diagonal: diag(A), used as Jacobi preconditioner.
  !> An operator that is not positive definite is reported (FC_BREAKDOWN), not iterated on.
  subroutine cg_solve(a, b, x, report, diagonal, tolerance, max_iterations)
    class(linear_operator), intent(in) :: a
    real(dp), contiguous, intent(in)    :: b(:)
    real(dp), contiguous, intent(inout) :: x(:)
    type(solve_report), intent(out) :: report
    real(dp), intent(in), optional :: diagonal(:), tolerance
    integer, intent(in), optional  :: max_iterations
    real(dp), allocatable :: r(:), z(:), p(:), ap(:), minv(:)
    real(dp) :: tol, bnorm, rz, rz_old, pap, alpha
    integer :: n, i, it, limit
    n = size(b)
    if (size(x) /= n) then
       report%status = FC_BAD_ARGUMENT; return
    end if
    tol = 1.0e-10_dp;  if (present(tolerance)) tol = tolerance
    limit = max(100, 10*n);  if (present(max_iterations)) limit = max_iterations
    allocate(r(n), z(n), p(n), ap(n), minv(n))
    minv = 1.0_dp
    if (present(diagonal)) then
       if (size(diagonal) /= n) then
          report%status = FC_BAD_ARGUMENT; return
       else if (any(diagonal <= 0.0_dp)) then
          report%status = FC_BREAKDOWN; return
       end if
       minv = 1.0_dp/diagonal
    end if
    bnorm = norm2(b)
    if (bnorm == 0.0_dp) then
       x = 0.0_dp; return
    end if
    call a%apply(x, ap)
    r = b - ap
    p = minv*r
    rz = dot_product(r, p)
    report%status = FC_NOT_CONVERGED
    do it = 0, limit
       if (norm2(r) <= tol*bnorm) then
          report%status = FC_OK; exit
       end if
       if (it == limit) exit
       call a%apply(p, ap)
       pap = dot_product(p, ap)
       if (.not. pap > 0.0_dp) then              ! also catches NaN
          report%status = FC_BREAKDOWN; exit
       end if
       alpha = rz/pap
       !$omp parallel do simd schedule(static) if(n >= 16384)
       do i = 1, n
          x(i) = x(i) + alpha*p(i)
          r(i) = r(i) - alpha*ap(i)
          z(i) = minv(i)*r(i)
       end do
       rz_old = rz
       rz = dot_product(r, z)
       p = z + (rz/rz_old)*p
       report%iterations = it + 1
    end do
    call a%apply(x, ap)
    report%relative_residual = norm2(b - ap)/bnorm
  end subroutine cg_solve
end module fc_krylov
