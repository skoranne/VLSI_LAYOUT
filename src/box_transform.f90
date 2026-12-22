!> Exact affine maps of axis-aligned integer boxes: the lattice group D4 x Z^2 (rotations by
!> multiples of 90 degrees, mirrors, translations) and origin scaling with rounding.
!> Everything is elemental, works in int64 and reports (never wraps) results that leave the
!> coordinate range.
module BoxTransformModule
  use, intrinsic :: iso_fortran_env, only: int64, real64
  use CommonModule, only: K_COORDINATE_KIND
  use GeometryModule, only: Box
  implicit none
  private
  public :: LatticeTransform, lattice_transform_of, transform_box, scale_box, grow_box

  integer(int64), parameter :: K_LIM = int( huge(0_K_COORDINATE_KIND), int64 )

  !> x' = m(1,1) x + m(1,2) y + d(1),  y' = m(2,1) x + m(2,2) y + d(2),  m a signed permutation
  type :: LatticeTransform
     integer        :: m(2,2) = reshape( [1, 0, 0, 1], [2, 2] )
     integer(int64) :: d(2)   = 0_int64
  end type LatticeTransform

contains

  !> Mirror first (mirror_x: x -> -x, mirror_y: y -> -y), then rotate by quarter_turns * 90 degrees
  !> counter-clockwise, then translate.
  pure function lattice_transform_of( quarter_turns, mirror_x, mirror_y, dx, dy ) result(t)
    integer, intent(in), optional        :: quarter_turns
    logical, intent(in), optional        :: mirror_x, mirror_y
    integer(int64), intent(in), optional :: dx, dy
    type(LatticeTransform) :: t
    integer, parameter :: ROT90(2,2) = reshape( [0, 1, -1, 0], [2, 2] )
    integer :: k
    if( present(mirror_x) ) then
       if( mirror_x ) t%m(1,1) = -1
    end if
    if( present(mirror_y) ) then
       if( mirror_y ) t%m(2,2) = -1
    end if
    if( present(quarter_turns) ) then
       do k = 1, modulo( quarter_turns, 4 )
          t%m = matmul( ROT90, t%m )
       end do
    end if
    if( present(dx) ) t%d(1) = dx
    if( present(dy) ) t%d(2) = dy
  end function lattice_transform_of

  elemental subroutine transform_box( t, b, r, in_range )
    type(LatticeTransform), intent(in) :: t
    type(Box), intent(in)  :: b
    type(Box), intent(out) :: r
    logical, intent(out)   :: in_range
    integer(int64) :: xa, ya, xb, yb
    xa = t%m(1,1)*int(b%x1,int64) + t%m(1,2)*int(b%y1,int64) + t%d(1)
    ya = t%m(2,1)*int(b%x1,int64) + t%m(2,2)*int(b%y1,int64) + t%d(2)
    xb = t%m(1,1)*int(b%x2,int64) + t%m(1,2)*int(b%y2,int64) + t%d(1)
    yb = t%m(2,1)*int(b%x2,int64) + t%m(2,2)*int(b%y2,int64) + t%d(2)
    call pack_box( min(xa,xb), min(ya,yb), max(xa,xb), max(ya,yb), r, in_range )
  end subroutine transform_box

  !> Scale about the origin; a box may collapse to zero width (the caller drops it).
  elemental subroutine scale_box( sx, sy, b, r, in_range )
    real(real64), intent(in) :: sx, sy
    type(Box), intent(in)    :: b
    type(Box), intent(out)   :: r
    logical, intent(out)     :: in_range
    real(real64) :: v(4)
    v = [ real(b%x1,real64)*sx, real(b%y1,real64)*sy, real(b%x2,real64)*sx, real(b%y2,real64)*sy ]
    in_range = all( abs(v) < real(K_LIM, real64) )
    if( .not. in_range ) v = 0.0_real64
    call pack_box( nint(min(v(1),v(3)),int64), nint(min(v(2),v(4)),int64), &
                   nint(max(v(1),v(3)),int64), nint(max(v(2),v(4)),int64), r )
  end subroutine scale_box

  !> Move the four sides outward by e/n/w/s (negative: inward).
  elemental subroutine grow_box( e, n, w, s, b, r, in_range )
    integer(int64), intent(in) :: e, n, w, s
    type(Box), intent(in)  :: b
    type(Box), intent(out) :: r
    logical, intent(out)   :: in_range
    call pack_box( int(b%x1,int64)-w, int(b%y1,int64)-s, int(b%x2,int64)+e, int(b%y2,int64)+n, r, in_range )
  end subroutine grow_box

  !> Store int64 corners, clamped to the coordinate range.
  elemental subroutine pack_box( x1, y1, x2, y2, r, in_range )
    integer(int64), intent(in) :: x1, y1, x2, y2
    type(Box), intent(out) :: r
    logical, intent(out), optional :: in_range
    if( present(in_range) ) in_range = min(x1,y1,x2,y2) >= -K_LIM .and. max(x1,y1,x2,y2) <= K_LIM
    r%x1 = int( max(-K_LIM, min(K_LIM, x1)), K_COORDINATE_KIND )
    r%y1 = int( max(-K_LIM, min(K_LIM, y1)), K_COORDINATE_KIND )
    r%x2 = int( max(-K_LIM, min(K_LIM, x2)), K_COORDINATE_KIND )
    r%y2 = int( max(-K_LIM, min(K_LIM, y2)), K_COORDINATE_KIND )
  end subroutine pack_box
end module BoxTransformModule
