!> Planar meshes of one element type (3-node triangles or 4-node quadrilaterals).
module fc_mesh
  use fc_kinds, only: dp, i4
  implicit none
  private
  public :: rectangle_mesh

  type, public :: mesh2d
     real(dp), allocatable    :: x(:,:)       !< 2 x n_node
     integer(i4), allocatable :: node(:,:)    !< nodes per element x n_elem, counter-clockwise
     logical, allocatable     :: boundary(:)  !< node lies on the outer boundary
  end type mesh2d

contains

  !> [0,lx] x [0,ly] in nx x ny cells: quadrilaterals, or two triangles per cell.
  pure function rectangle_mesh(nx, ny, lx, ly, triangles) result(m)
    integer, intent(in)  :: nx, ny
    real(dp), intent(in) :: lx, ly
    logical, intent(in)  :: triangles
    type(mesh2d) :: m
    integer :: i, j, e, k
    integer(i4) :: c(4)
    allocate(m%x(2, (nx+1)*(ny+1)), m%boundary((nx+1)*(ny+1)))
    allocate(m%node(merge(3, 4, triangles), nx*ny*merge(2, 1, triangles)))
    do concurrent (j = 0:ny, i = 0:nx)
       m%x(1, j*(nx+1) + i + 1) = lx*i/nx
       m%x(2, j*(nx+1) + i + 1) = ly*j/ny
       m%boundary(j*(nx+1) + i + 1) = i == 0 .or. i == nx .or. j == 0 .or. j == ny
    end do
    e = 0
    do j = 0, ny - 1
       do i = 1, nx
          k = j*(nx+1) + i
          c = int([k, k + 1, k + nx + 2, k + nx + 1], i4)
          if (triangles) then
             m%node(:, e+1) = c([1, 2, 3]); m%node(:, e+2) = c([1, 3, 4]); e = e + 2
          else
             m%node(:, e+1) = c; e = e + 1
          end if
       end do
    end do
  end function rectangle_mesh
end module fc_mesh
