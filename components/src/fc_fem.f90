!> Isoparametric finite elements on mesh2d. Two bilinear forms share the mapping, quadrature and
!> assembly: scalar diffusion (heat, electrostatics, ...) and plane elasticity.
module fc_fem
  use fc_kinds, only: dp, i4, FC_OK, FC_BAD_ARGUMENT
  use fc_mesh, only: mesh2d
  use fc_quadrature, only: rule2d, square_rule, triangle_rule
  use fc_sparse, only: csr_matrix, csr_from_triplets
  implicit none
  private
  public :: assemble_diffusion, assemble_elasticity, assemble_load, plane_stress, plane_strain

  abstract interface
     pure function scalar_field(x) result(f)
       import :: dp
       real(dp), intent(in) :: x(2)
       real(dp) :: f
     end function scalar_field
  end interface

contains

  !> Shape functions and reference gradients of the 3-node triangle or 4-node quadrilateral.
  pure subroutine shape(npe, xi, n, dn)
    integer, intent(in)   :: npe
    real(dp), intent(in)  :: xi(2)
    real(dp), intent(out) :: n(npe), dn(2, npe)
    real(dp), parameter :: SX(4) = [-1, 1, 1, -1], SY(4) = [-1, -1, 1, 1]
    if (npe == 3) then
       n = [1.0_dp - xi(1) - xi(2), xi(1), xi(2)]
       dn = reshape([-1.0_dp, -1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [2, 3])
    else
       n = 0.25_dp*(1.0_dp + SX*xi(1))*(1.0_dp + SY*xi(2))
       dn(1,:) = 0.25_dp*SX*(1.0_dp + SY*xi(2))
       dn(2,:) = 0.25_dp*SY*(1.0_dp + SX*xi(1))
    end if
  end subroutine shape

  !> Physical gradients g and the weight det(J)*w at one quadrature point.
  pure subroutine map_point(npe, xe, xi, w, n, g, dv)
    integer, intent(in)   :: npe
    real(dp), intent(in)  :: xe(2, npe), xi(2), w
    real(dp), intent(out) :: n(npe), g(2, npe), dv
    real(dp) :: dn(2, npe), jac(2,2), det
    call shape(npe, xi, n, dn)
    jac = matmul(dn, transpose(xe))
    det = jac(1,1)*jac(2,2) - jac(1,2)*jac(2,1)
    g(1,:) = ( jac(2,2)*dn(1,:) - jac(1,2)*dn(2,:))/det
    g(2,:) = (-jac(2,1)*dn(1,:) + jac(1,1)*dn(2,:))/det
    dv = det*w
  end subroutine map_point

  pure function rule_for(npe) result(q)
    integer, intent(in) :: npe
    type(rule2d) :: q
    if (npe == 3) then
       q = triangle_rule(2)
    else
       q = square_rule(2)
    end if
  end function rule_for

  !> Elements must be counter-clockwise with a positive Jacobian at every quadrature point.
  pure logical function valid_mesh(m, q)
    type(mesh2d), intent(in) :: m
    type(rule2d), intent(in) :: q
    real(dp) :: n(size(m%node,1)), g(2, size(m%node,1)), dn(2, size(m%node,1)), jac(2,2)
    integer :: e, k, npe
    npe = size(m%node, 1)
    valid_mesh = npe == 3 .or. npe == 4
    if (.not. valid_mesh) return
    if (size(m%node) == 0) return
    valid_mesh = minval(m%node) >= 1 .and. maxval(m%node) <= size(m%x, 2)
    if (.not. valid_mesh) return
    g = 0.0_dp
    do e = 1, size(m%node, 2)
       do k = 1, size(q%w)
          call shape(npe, q%xi(:,k), n, dn)
          jac = matmul(dn, transpose(m%x(:, m%node(:,e))))
          if (.not. jac(1,1)*jac(2,2) - jac(1,2)*jac(2,1) > 0.0_dp) valid_mesh = .false.
       end do
    end do
  end function valid_mesh

  !> a(u,v) = integral k grad u . grad v,  k constant per element.
  subroutine assemble_diffusion(m, k_elem, a, status)
    type(mesh2d), intent(in) :: m
    real(dp), intent(in)     :: k_elem(:)
    type(csr_matrix), intent(out) :: a
    integer, intent(out) :: status
    real(dp), allocatable :: ke(:,:,:)
    type(rule2d) :: q
    real(dp) :: n(size(m%node,1)), g(2, size(m%node,1)), dv
    integer :: e, p, npe, ne
    npe = size(m%node, 1); ne = size(m%node, 2)
    q = rule_for(npe)
    status = FC_BAD_ARGUMENT
    if (size(k_elem) /= ne) return
    if (.not. valid_mesh(m, q)) return
    allocate(ke(npe, npe, ne), source=0.0_dp)
    !$omp parallel do private(p, n, g, dv) schedule(static) if(ne >= 1024)
    do e = 1, ne
       do p = 1, size(q%w)
          call map_point(npe, m%x(:, m%node(:,e)), q%xi(:,p), q%w(p), n, g, dv)
          ke(:,:,e) = ke(:,:,e) + k_elem(e)*dv*matmul(transpose(g), g)
       end do
    end do
    call assemble(m, 1, ke, a, status)
  end subroutine assemble_diffusion

  !> a(u,v) = integral eps(v) : D eps(u), unit thickness; dof 2*node-1 = u_x, 2*node = u_y.
  subroutine assemble_elasticity(m, d, a, status)
    type(mesh2d), intent(in) :: m
    real(dp), intent(in)     :: d(3,3)        !< Voigt (xx, yy, engineering xy)
    type(csr_matrix), intent(out) :: a
    integer, intent(out) :: status
    real(dp), allocatable :: ke(:,:,:)
    type(rule2d) :: q
    real(dp) :: n(size(m%node,1)), g(2, size(m%node,1)), b(3, 2*size(m%node,1)), dv
    integer :: e, p, npe, ne
    npe = size(m%node, 1); ne = size(m%node, 2)
    q = rule_for(npe)
    status = FC_BAD_ARGUMENT
    if (.not. valid_mesh(m, q)) return
    allocate(ke(2*npe, 2*npe, ne), source=0.0_dp)
    !$omp parallel do private(p, n, g, b, dv) schedule(static) if(ne >= 1024)
    do e = 1, ne
       do p = 1, size(q%w)
          call map_point(npe, m%x(:, m%node(:,e)), q%xi(:,p), q%w(p), n, g, dv)
          b = 0.0_dp
          b(1, 1::2) = g(1,:);  b(2, 2::2) = g(2,:)
          b(3, 1::2) = g(2,:);  b(3, 2::2) = g(1,:)
          ke(:,:,e) = ke(:,:,e) + dv*matmul(transpose(b), matmul(d, b))
       end do
    end do
    call assemble(m, 2, ke, a, status)
  end subroutine assemble_elasticity

  !> b(i) = integral f N_i.
  subroutine assemble_load(m, f, b, status)
    type(mesh2d), intent(in) :: m
    procedure(scalar_field)  :: f
    real(dp), allocatable, intent(out) :: b(:)
    integer, intent(out) :: status
    type(rule2d) :: q
    real(dp) :: n(size(m%node,1)), g(2, size(m%node,1)), dv
    integer :: e, p, npe
    npe = size(m%node, 1)
    q = rule_for(npe)
    allocate(b(size(m%x, 2)), source=0.0_dp)
    status = merge(FC_OK, FC_BAD_ARGUMENT, valid_mesh(m, q))
    if (status /= FC_OK) return
    do e = 1, size(m%node, 2)
       do p = 1, size(q%w)
          call map_point(npe, m%x(:, m%node(:,e)), q%xi(:,p), q%w(p), n, g, dv)
          b(m%node(:,e)) = b(m%node(:,e)) + dv*f(matmul(m%x(:, m%node(:,e)), n))*n
       end do
    end do
  end subroutine assemble_load

  !> Scatter element matrices with ndof unknowns per node.
  subroutine assemble(m, ndof, ke, a, status)
    type(mesh2d), intent(in) :: m
    integer, intent(in)      :: ndof
    real(dp), intent(in)     :: ke(:,:,:)
    type(csr_matrix), intent(out) :: a
    integer, intent(out) :: status
    integer(i4), allocatable :: i(:), j(:)
    real(dp), allocatable :: v(:)
    integer(i4) :: dof(size(ke,1))
    integer :: e, p, r, nd, k
    nd = size(ke, 1)
    allocate(i(size(ke)), j(size(ke)), v(size(ke)))
    k = 0
    do e = 1, size(ke, 3)
       do p = 1, ndof
          dof(p::ndof) = ndof*(m%node(:,e) - 1) + p
       end do
       do r = 1, nd
          i(k+1:k+nd) = dof; j(k+1:k+nd) = dof(r); v(k+1:k+nd) = ke(:, r, e)
          k = k + nd
       end do
    end do
    call csr_from_triplets(ndof*size(m%x,2), ndof*size(m%x,2), i, j, v, a, status)
  end subroutine assemble

  pure function plane_stress(young, poisson) result(d)
    real(dp), intent(in) :: young, poisson
    real(dp) :: d(3,3)
    d = young/(1.0_dp - poisson**2)*reshape([1.0_dp, poisson, 0.0_dp, poisson, 1.0_dp, 0.0_dp, &
         0.0_dp, 0.0_dp, 0.5_dp*(1.0_dp - poisson)], [3, 3])
  end function plane_stress

  pure function plane_strain(young, poisson) result(d)
    real(dp), intent(in) :: young, poisson
    real(dp) :: d(3,3)
    d = plane_stress(young/(1.0_dp - poisson**2), poisson/(1.0_dp - poisson))
  end function plane_strain
end module fc_fem
