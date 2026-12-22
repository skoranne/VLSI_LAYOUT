!> Capacitance of conductors in a 2D cross-section with piecewise constant permittivity.
!> Cell-centred finite volumes: harmonic face permittivity, conductor surfaces on cell faces,
!> zero normal field on the outer boundary. Matrix-free operator, solved by fc_krylov.
module fc_electrostatics
  use fc_kinds, only: dp, FC_OK, FC_BAD_ARGUMENT
  use fc_operator, only: linear_operator
  use fc_krylov, only: cg_solve, solve_report
  implicit none
  private
  public :: capacitance_matrix

  type, extends(linear_operator) :: laplace_fv
     integer :: nx = 0, ny = 0
     real(dp), allocatable :: gx(:,:)    !< (0:nx, ny) conductance of the face between i and i+1
     real(dp), allocatable :: gy(:,:)    !< (nx, 0:ny)
     real(dp), allocatable :: diag(:,:)  !< 1 in conductor cells, whose rows are the identity
     real(dp), allocatable :: free(:,:)  !< 1 in dielectric cells, 0 in conductors
   contains
     procedure :: apply => laplace_apply
  end type laplace_fv

contains

  !> c(i,j) = charge on conductor i per unit length and vacuum permittivity, with conductor j at
  !> 1 V and all others at 0. Multiply by eps0 = 8.8541878128e-12 F/m.
  !> conductor(i,j): 0 = dielectric with relative permittivity eps(i,j), k > 0 = conductor k.
  subroutine capacitance_matrix(eps, conductor, dx, dy, c, report, tolerance)
    real(dp), intent(in) :: eps(:,:)
    integer, intent(in)  :: conductor(:,:)
    real(dp), intent(in) :: dx, dy
    real(dp), allocatable, intent(out) :: c(:,:)
    type(solve_report), intent(out) :: report       !< of the hardest of the solves
    real(dp), intent(in), optional :: tolerance
    type(laplace_fv) :: op
    type(solve_report) :: one
    real(dp), allocatable :: volt(:,:), v(:), b(:)
    integer :: nx, ny, nc, k, m
    nx = size(eps, 1); ny = size(eps, 2)
    report%status = FC_BAD_ARGUMENT
    if (any(shape(conductor) /= shape(eps)) .or. nx < 1 .or. ny < 1 .or. dx <= 0.0_dp .or. dy <= 0.0_dp) return
    if (any(conductor < 0) .or. any(conductor == 0 .and. .not. eps > 0.0_dp)) return
    report%status = FC_OK
    nc = maxval(conductor)
    allocate(c(nc, nc), source=0.0_dp)
    if (nc == 0) return
    op = make_operator(eps, conductor == 0, dx, dy)
    allocate(volt(nx, ny), v(nx*ny), b(nx*ny))
    do k = 1, nc
       volt = merge(1.0_dp, 0.0_dp, conductor == k)
       b = reshape(op%free*neighbour_sum(op, volt), [nx*ny])
       v = 0.0_dp
       call cg_solve(op, b, v, one, reshape(op%diag, [nx*ny]), tolerance)
       report%status = max(report%status, one%status)
       report%iterations = max(report%iterations, one%iterations)
       report%relative_residual = max(report%relative_residual, one%relative_residual)
       volt = volt + reshape(v, [nx, ny])
       do m = 1, nc
          c(m, k) = conductor_charge(op, volt, conductor == m)
       end do
    end do
  end subroutine capacitance_matrix

  pure function make_operator(eps, free, dx, dy) result(op)
    real(dp), intent(in) :: eps(:,:), dx, dy
    logical, intent(in)  :: free(:,:)
    type(laplace_fv) :: op
    integer :: nx, ny
    nx = size(eps, 1); ny = size(eps, 2)
    op%nx = nx; op%ny = ny
    allocate(op%gx(0:nx, ny), op%gy(nx, 0:ny), source=0.0_dp)
    op%gx(1:nx-1,:) = face(eps(1:nx-1,:), eps(2:nx,:), free(1:nx-1,:), free(2:nx,:))*dy/dx
    op%gy(:,1:ny-1) = face(eps(:,1:ny-1), eps(:,2:ny), free(:,1:ny-1), free(:,2:ny))*dx/dy
    op%free = merge(1.0_dp, 0.0_dp, free)
    op%diag = merge(op%gx(0:nx-1,:) + op%gx(1:nx,:) + op%gy(:,0:ny-1) + op%gy(:,1:ny), 1.0_dp, free)
    !> a dielectric region sealed off from every neighbour has no equation: hold it at 0
    where (op%diag == 0.0_dp) op%diag = 1.0_dp
  end function make_operator

  !> Two half cells in series; a conductor half has no resistance; no field between conductors
  !> that touch is computed (their capacitance would be infinite).
  elemental function face(e1, e2, f1, f2) result(g)
    real(dp), intent(in) :: e1, e2
    logical, intent(in)  :: f1, f2
    real(dp) :: g
    if (f1 .and. f2) then
       g = 2.0_dp*e1*e2/(e1 + e2)
    else if (f1) then
       g = 2.0_dp*e1
    else if (f2) then
       g = 2.0_dp*e2
    else
       g = 0.0_dp
    end if
  end function face

  subroutine laplace_apply(self, x, y)
    class(laplace_fv), intent(in) :: self
    real(dp), contiguous, intent(in)  :: x(:)
    real(dp), contiguous, intent(out) :: y(:)
    call stencil(self%nx, self%ny, self%gx, self%gy, self%diag, self%free, x, y)
  end subroutine laplace_apply

  subroutine stencil(nx, ny, gx, gy, diag, free, x, y)
    integer, intent(in)   :: nx, ny
    real(dp), intent(in)  :: gx(0:nx, ny), gy(nx, 0:ny), diag(nx, ny), free(nx, ny), x(nx, ny)
    real(dp), intent(out) :: y(nx, ny)
    integer :: i, j
    !$omp parallel do schedule(static) if(nx*ny >= 16384)
    do j = 1, ny
       !$omp simd
       do i = 1, nx
          y(i,j) = diag(i,j)*x(i,j)
       end do
       !$omp simd
       do i = 2, nx
          y(i,j) = y(i,j) - free(i,j)*gx(i-1,j)*free(i-1,j)*x(i-1,j)
       end do
       !$omp simd
       do i = 1, nx - 1
          y(i,j) = y(i,j) - free(i,j)*gx(i,j)*free(i+1,j)*x(i+1,j)
       end do
       if (j > 1)  y(:,j) = y(:,j) - free(:,j)*gy(:,j-1)*free(:,j-1)*x(:,j-1)
       if (j < ny) y(:,j) = y(:,j) - free(:,j)*gy(:,j)*free(:,j+1)*x(:,j+1)
    end do
  end subroutine stencil

  !> sum over faces of g * v(neighbour)
  pure function neighbour_sum(op, v) result(s)
    type(laplace_fv), intent(in) :: op
    real(dp), intent(in) :: v(:,:)
    real(dp), allocatable :: s(:,:)
    integer :: nx, ny
    nx = op%nx; ny = op%ny
    allocate(s(nx, ny), source=0.0_dp)
    s(1:nx-1,:) = s(1:nx-1,:) + op%gx(1:nx-1,:)*v(2:nx,:)
    s(2:nx,:)   = s(2:nx,:)   + op%gx(1:nx-1,:)*v(1:nx-1,:)
    s(:,1:ny-1) = s(:,1:ny-1) + op%gy(:,1:ny-1)*v(:,2:ny)
    s(:,2:ny)   = s(:,2:ny)   + op%gy(:,1:ny-1)*v(:,1:ny-1)
  end function neighbour_sum

  !> Flux leaving the cells of mask (Gauss).
  pure function conductor_charge(op, v, mask) result(q)
    type(laplace_fv), intent(in) :: op
    real(dp), intent(in) :: v(:,:)
    logical, intent(in)  :: mask(:,:)
    real(dp) :: q
    real(dp), allocatable :: g(:,:)
    integer :: nx, ny
    nx = op%nx; ny = op%ny
    g = op%gx(0:nx-1,:) + op%gx(1:nx,:) + op%gy(:,0:ny-1) + op%gy(:,1:ny)
    q = sum(g*v - neighbour_sum(op, v), mask=mask)
  end function conductor_charge
end module fc_electrostatics
