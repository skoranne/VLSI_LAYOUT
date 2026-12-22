!> 2D FDTD (Yee, second order) for the E_z, H_x, H_y polarisation, with convolutional PML.
!> Units: c = eps0 = mu0 = 1. The outer boundary is a perfect conductor behind the PML.
module fc_fdtd2d
  use fc_kinds, only: dp, FC_OK, FC_BAD_ARGUMENT
  implicit none
  private
  public :: fdtd_create, fdtd_start_from_rest, fdtd_step, fdtd_energy

  !> CPML recursion psi <- b psi + a dF along one axis, at integer (e) and half (h) points.
  type :: cpml_axis
     real(dp), allocatable :: be(:), ae(:), bh(:), ah(:)
  end type cpml_axis

  type, public :: fdtd2d
     integer  :: nx = 0, ny = 0
     real(dp) :: dx = 0.0_dp, dy = 0.0_dp, dt = 0.0_dp, time = 0.0_dp
     real(dp), allocatable :: ez(:,:)       !< (nx,ny) at nodes, time = %time
     real(dp), allocatable :: hx(:,:)       !< (nx,ny-1) at (i, j+1/2), time - dt/2
     real(dp), allocatable :: hy(:,:)       !< (nx-1,ny) at (i+1/2, j), time - dt/2
     real(dp), allocatable :: inv_eps(:,:)
     type(cpml_axis), private :: px, py
     real(dp), allocatable, private :: psi_hx(:,:), psi_hy(:,:), psi_ezx(:,:), psi_ezy(:,:)
  end type fdtd2d

contains

  !> eps: relative permittivity at the nodes. courant <= 1 is the fraction of the stability limit.
  subroutine fdtd_create(eps, dx, dy, s, status, courant, n_pml)
    real(dp), intent(in)  :: eps(:,:), dx, dy
    type(fdtd2d), intent(out) :: s
    integer, intent(out)  :: status
    real(dp), intent(in), optional :: courant
    integer, intent(in), optional  :: n_pml
    real(dp) :: cfl
    integer :: np
    cfl = 0.9_dp;  if (present(courant)) cfl = courant
    np = 0;        if (present(n_pml)) np = n_pml
    status = FC_BAD_ARGUMENT
    if (min(dx, dy, cfl) <= 0.0_dp .or. cfl > 1.0_dp .or. np < 0) return
    if (min(size(eps,1), size(eps,2)) < 2*np + 3) return
    if (.not. all(eps >= 1.0_dp)) return
    status = FC_OK
    s%nx = size(eps, 1); s%ny = size(eps, 2)
    s%dx = dx; s%dy = dy
    s%dt = cfl/sqrt(1.0_dp/dx**2 + 1.0_dp/dy**2)
    s%inv_eps = 1.0_dp/eps
    allocate(s%ez(s%nx, s%ny), s%psi_ezx(s%nx, s%ny), s%psi_ezy(s%nx, s%ny), source=0.0_dp)
    allocate(s%hx(s%nx, s%ny-1), s%psi_hx(s%nx, s%ny-1), source=0.0_dp)
    allocate(s%hy(s%nx-1, s%ny), s%psi_hy(s%nx-1, s%ny), source=0.0_dp)
    s%px = make_cpml(s%nx, np, dx, s%dt)
    s%py = make_cpml(s%ny, np, dy, s%dt)
  end subroutine fdtd_create

  !> Cubic conductivity grading for a normal-incidence reflection of 1e-8 (kappa = 1) and a
  !> linear complex-frequency shift alpha for evanescent and late-time fields.
  pure function make_cpml(n, np, h, dt) result(p)
    integer, intent(in)  :: n, np
    real(dp), intent(in) :: h, dt
    type(cpml_axis) :: p
    integer :: i
    allocate(p%be(n), p%ae(n), p%bh(n-1), p%ah(n-1), source=0.0_dp)
    if (np == 0) return
    do i = 1, n
       call coefficients(depth(real(i, dp)), p%be(i), p%ae(i))
    end do
    do i = 1, n - 1
       call coefficients(depth(i + 0.5_dp), p%bh(i), p%ah(i))
    end do
  contains
    pure real(dp) function depth(pos)       !< 0 at the inner face of the PML, 1 at the wall
      real(dp), intent(in) :: pos
      depth = max(0.0_dp, np + 1 - pos, pos - (n - np))/np
    end function depth
    pure subroutine coefficients(d, b, a)
      real(dp), intent(in)  :: d
      real(dp), intent(out) :: b, a
      real(dp) :: sigma, alpha
      real(dp), parameter :: REFLECTION = 1.0e-8_dp, ALPHA_MAX = 0.05_dp
      b = 0.0_dp; a = 0.0_dp
      if (d <= 0.0_dp) return
      sigma = -2.0_dp*log(REFLECTION)/(np*h)*d**3
      alpha = ALPHA_MAX*(1.0_dp - d)/h
      b = exp(-(sigma + alpha)*dt)
      a = sigma/(sigma + alpha)*(b - 1.0_dp)
    end subroutine coefficients
  end function make_cpml

  !> Take %ez as the field at t = 0 with H(0) = 0: H is set half a step back (H(-t) = -H(t)).
  subroutine fdtd_start_from_rest(s)
    type(fdtd2d), intent(inout) :: s
    s%hx =  0.5_dp*s%dt/s%dy*(s%ez(:,2:) - s%ez(:,:s%ny-1))
    s%hy = -0.5_dp*s%dt/s%dx*(s%ez(2:,:) - s%ez(:s%nx-1,:))
    s%time = 0.0_dp
  end subroutine fdtd_start_from_rest

  !> One time step. A soft source adds to E_z at one node: dE = source_value (optional).
  subroutine fdtd_step(s, source_node, source_value)
    type(fdtd2d), intent(inout) :: s
    integer, intent(in), optional  :: source_node(2)
    real(dp), intent(in), optional :: source_value
    call update_h(s%nx, s%ny, s%dt, 1.0_dp/s%dx, 1.0_dp/s%dy, s%px%bh, s%px%ah, s%py%bh, s%py%ah, &
         s%ez, s%hx, s%hy, s%psi_hx, s%psi_hy)
    call update_e(s%nx, s%ny, s%dt, 1.0_dp/s%dx, 1.0_dp/s%dy, s%px%be, s%px%ae, s%py%be, s%py%ae, &
         s%inv_eps, s%hx, s%hy, s%ez, s%psi_ezx, s%psi_ezy)
    if (present(source_node) .and. present(source_value)) &
         s%ez(source_node(1), source_node(2)) = s%ez(source_node(1), source_node(2)) + source_value
    s%time = s%time + s%dt
  end subroutine fdtd_step

  !> Explicit-shape kernels: all iterations of a loop nest are independent. OpenMP rather than
  !> `do concurrent`: gfortran does not thread the latter, and ifx 2025.0 aborts on it here (ICE 5623
  !> with -g -qopenmp).
  subroutine update_h(nx, ny, dt, rdx, rdy, bx, ax, by, ay, ez, hx, hy, psi_hx, psi_hy)
    integer, intent(in)     :: nx, ny
    real(dp), intent(in)    :: dt, rdx, rdy, bx(nx-1), ax(nx-1), by(ny-1), ay(ny-1), ez(nx,ny)
    real(dp), intent(inout) :: hx(nx,ny-1), hy(nx-1,ny), psi_hx(nx,ny-1), psi_hy(nx-1,ny)
    integer :: i, j
    !$omp parallel do schedule(static) if(nx*ny >= 16384)
    do j = 1, ny-1
       !$omp simd
       do i = 1, nx
          psi_hx(i,j) = by(j)*psi_hx(i,j) + ay(j)*rdy*(ez(i,j+1) - ez(i,j))
          hx(i,j) = hx(i,j) - dt*(rdy*(ez(i,j+1) - ez(i,j)) + psi_hx(i,j))
       end do
    end do
    !$omp parallel do schedule(static) if(nx*ny >= 16384)
    do j = 1, ny
       !$omp simd
       do i = 1, nx-1
          psi_hy(i,j) = bx(i)*psi_hy(i,j) + ax(i)*rdx*(ez(i+1,j) - ez(i,j))
          hy(i,j) = hy(i,j) + dt*(rdx*(ez(i+1,j) - ez(i,j)) + psi_hy(i,j))
       end do
    end do
  end subroutine update_h

  subroutine update_e(nx, ny, dt, rdx, rdy, bx, ax, by, ay, inv_eps, hx, hy, ez, psi_x, psi_y)
    integer, intent(in)     :: nx, ny
    real(dp), intent(in)    :: dt, rdx, rdy, bx(nx), ax(nx), by(ny), ay(ny)
    real(dp), intent(in)    :: inv_eps(nx,ny), hx(nx,ny-1), hy(nx-1,ny)
    real(dp), intent(inout) :: ez(nx,ny), psi_x(nx,ny), psi_y(nx,ny)
    integer :: i, j
    !$omp parallel do schedule(static) if(nx*ny >= 16384)
    do j = 2, ny-1
       !$omp simd
       do i = 2, nx-1
          psi_x(i,j) = bx(i)*psi_x(i,j) + ax(i)*rdx*(hy(i,j) - hy(i-1,j))
          psi_y(i,j) = by(j)*psi_y(i,j) + ay(j)*rdy*(hx(i,j) - hx(i,j-1))
          ez(i,j) = ez(i,j) + dt*inv_eps(i,j)*(rdx*(hy(i,j) - hy(i-1,j)) + psi_x(i,j) &
                                             - rdy*(hx(i,j) - hx(i,j-1)) - psi_y(i,j))
       end do
    end do
  end subroutine update_e

  !> Field energy (E at time, H half a step earlier: constant up to O(dt) without a PML).
  pure function fdtd_energy(s) result(w)
    type(fdtd2d), intent(in) :: s
    real(dp) :: w
    w = 0.5_dp*s%dx*s%dy*(sum(s%ez**2/s%inv_eps) + sum(s%hx**2) + sum(s%hy**2))
  end function fdtd_energy
end module fc_fdtd2d
