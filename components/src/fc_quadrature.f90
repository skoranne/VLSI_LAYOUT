!> Quadrature on the reference interval [-1,1], square [-1,1]^2 and triangle (0,0)(1,0)(0,1).
module fc_quadrature
  use fc_kinds, only: dp, PI
  implicit none
  private
  public :: gauss_legendre, square_rule, triangle_rule

  type, public :: rule2d
     real(dp), allocatable :: xi(:,:)       !< 2 x n points
     real(dp), allocatable :: w(:)
  end type rule2d

contains

  !> n-point Gauss-Legendre rule (exact to degree 2n-1); Newton on P_n from Chebyshev guesses.
  pure subroutine gauss_legendre(n, x, w)
    integer, intent(in)   :: n
    real(dp), intent(out) :: x(n), w(n)
    real(dp) :: z, dz, p0, p1, p2, dp1
    integer :: i, k, it
    do i = 1, n
       z = -cos(PI*(i - 0.25_dp)/(n + 0.5_dp))
       do it = 1, 100
          p0 = 1.0_dp; p1 = z
          do k = 2, n
             p2 = ((2*k - 1)*z*p1 - (k - 1)*p0)/k
             p0 = p1; p1 = p2
          end do
          dp1 = n*(z*p1 - p0)/(z*z - 1.0_dp)
          dz = p1/dp1
          z = z - dz
          if (abs(dz) <= 2.0_dp*epsilon(1.0_dp)) exit
       end do
       x(i) = z
       w(i) = 2.0_dp/((1.0_dp - z*z)*dp1*dp1)
    end do
  end subroutine gauss_legendre

  pure function square_rule(n) result(q)
    integer, intent(in) :: n
    type(rule2d) :: q
    real(dp) :: x(n), w(n)
    integer :: i, j
    call gauss_legendre(n, x, w)
    allocate(q%xi(2, n*n), q%w(n*n))
    do j = 1, n
       do i = 1, n
          q%xi(:, (j-1)*n + i) = [x(i), x(j)]
          q%w((j-1)*n + i) = w(i)*w(j)
       end do
    end do
  end function square_rule

  !> Collapsed (Duffy) product rule: exact for total degree 2n-2, positive weights, any n.
  pure function triangle_rule(n) result(q)
    integer, intent(in) :: n
    type(rule2d) :: q
    integer :: k
    real(dp) :: a, b
    q = square_rule(n)
    do k = 1, size(q%w)
       a = 0.5_dp*(1.0_dp + q%xi(1,k)); b = 0.5_dp*(1.0_dp + q%xi(2,k))
       q%xi(:,k) = [a, b*(1.0_dp - a)]
       q%w(k) = 0.25_dp*q%w(k)*(1.0_dp - a)
    end do
  end function triangle_rule
end module fc_quadrature
