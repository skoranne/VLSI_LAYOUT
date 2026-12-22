program test_fem
  use fc_kinds
  use fc_mesh
  use fc_fem
  use fc_sparse
  use fc_krylov
  use fc_check
  implicit none
  call poisson_order(.true., 'triangles'); call poisson_order(.false., 'quadrilaterals')
  call patch_test(.true., 'triangles'); call patch_test(.false., 'quadrilaterals')
  call bad_mesh()
  call finish()
contains
  pure function load(x) result(f)
    real(dp), intent(in) :: x(2)
    real(dp) :: f
    f = 2*PI**2*sin(PI*x(1))*sin(PI*x(2))
  end function load

  !> -Laplace u = f, u = sin(pi x) sin(pi y): halving h must divide the nodal error by 4.
  subroutine poisson_order(tri, name)
    logical, intent(in) :: tri
    character(len=*), intent(in) :: name
    real(dp) :: err(3)
    integer :: k
    do k = 1, 3
       err(k) = poisson_error(8*2**(k-1), tri)
    end do
    call check('poisson, '//name//': second order', all(abs(err(1:2)/err(2:3) - 4.0_dp) < 0.2_dp) .and. err(3) < 2.5e-3_dp)
  end subroutine poisson_order

  function poisson_error(n, tri) result(err)
    integer, intent(in) :: n
    logical, intent(in) :: tri
    real(dp) :: err
    type(mesh2d) :: m
    type(csr_matrix) :: a
    type(solve_report) :: rep
    real(dp), allocatable :: b(:), u(:), k(:)
    integer :: st(2)
    m = rectangle_mesh(n, n, 1.0_dp, 1.0_dp, tri)
    allocate(k(size(m%node, 2)), u(size(m%x, 2)))
    k = 1.0_dp; u = 0.0_dp
    call assemble_diffusion(m, k, a, st(1))
    call assemble_load(m, load, b, st(2))
    call csr_impose_dirichlet(a, b, m%boundary, u)
    call cg_solve(a, b, u, rep, csr_diagonal(a), 1e-12_dp)
    err = huge(err)
    if (all(st == FC_OK) .and. rep%status == FC_OK) &
         err = maxval(abs(u - sin(PI*m%x(1,:))*sin(PI*m%x(2,:))))
  end function poisson_error

  !> Any linear displacement must be reproduced exactly on a distorted mesh.
  subroutine patch_test(tri, name)
    logical, intent(in) :: tri
    character(len=*), intent(in) :: name
    type(mesh2d) :: m
    type(csr_matrix) :: a
    type(solve_report) :: rep
    real(dp), allocatable :: b(:), u(:), exact(:), noise(:,:)
    logical, allocatable :: fixed(:)
    integer :: st, n
    m = rectangle_mesh(6, 5, 2.0_dp, 1.0_dp, tri)
    n = size(m%x, 2)
    allocate(noise(2, n), exact(2*n), fixed(2*n), b(2*n), u(2*n))
    call random_number(noise)
    where (spread(.not. m%boundary, 1, 2)) m%x = m%x + 0.08_dp*(noise - 0.5_dp)
    exact(1::2) = 1e-3_dp*(1 + 2*m%x(1,:) - 3*m%x(2,:))
    exact(2::2) = 1e-3_dp*(-2 + 0.5_dp*m%x(1,:) + m%x(2,:))
    fixed(1::2) = m%boundary; fixed(2::2) = m%boundary
    b = 0.0_dp; u = 0.0_dp
    call assemble_elasticity(m, plane_strain(200.0_dp, 0.3_dp), a, st)
    call a%apply(exact, u)
    call check('elasticity, '//name//': interior equilibrium', st == FC_OK .and. maxval(abs(u), mask=.not. fixed) < 1e-13_dp)
    u = 0.0_dp
    call csr_impose_dirichlet(a, b, fixed, exact)
    call cg_solve(a, b, u, rep, csr_diagonal(a), 1e-14_dp)
    call check('elasticity, '//name//': patch test', rep%status == FC_OK .and. maxval(abs(u - exact)) < 1e-14_dp)
  end subroutine patch_test

  subroutine bad_mesh()
    type(mesh2d) :: m
    type(csr_matrix) :: a
    integer :: st
    m = rectangle_mesh(1, 1, 1.0_dp, 1.0_dp, .false.)
    m%node(:,1) = m%node(4:1:-1, 1)
    call assemble_diffusion(m, [1.0_dp], a, st)
    call check('fem: a clockwise element is reported', st == FC_BAD_ARGUMENT)
  end subroutine bad_mesh
end program test_fem
