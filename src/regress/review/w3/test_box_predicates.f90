! File   : test_box_predicates.f90
! Purpose: pin the touch semantics of the box predicates (geometry.f90):
!   box_overlap      : interiors intersect (positive-area intersection)
!   box_interact     : overlap OR a shared edge segment of positive length (corner contact: no)
!   box_not_interact : exactly .not. box_interact
!   box_not_overlap  : exactly .not. box_overlap
! Exit status 0 = pass. Prints one line per failed check.
program test_box_predicates
  use iso_fortran_env, only: int32, int64
  use GeometryModule
  implicit none
  integer :: nfail
  type(Box) :: a, b
  integer :: i, j, k, l, p, q, r, s
  nfail = 0

  a = mk(0, 0, 10, 10)
  ! name, b, overlap, interact
  call chk('disjoint',       mk(20, 20, 30, 30), .false., .false.)
  call chk('corner touch',   mk(10, 10, 20, 20), .false., .false.)
  call chk('edge touch',     mk(10, 0, 20, 10),  .false., .true.)
  call chk('partial edge',   mk(10, 5, 20, 30),  .false., .true.)
  call chk('overlap',        mk(5, 5, 15, 15),   .true.,  .true.)
  call chk('contained',      mk(2, 2, 3, 3),     .true.,  .true.)
  call chk('identical',      mk(0, 0, 10, 10),   .true.,  .true.)
  call chk('gap of 1',       mk(11, 0, 20, 10),  .false., .false.)

  ! exhaustive: every pair of boxes on a 4x4 grid of coordinates
  do i = 0, 3
   do j = 0, 3
    do k = i+1, 4
     do l = j+1, 4
      a = mk(i, j, k, l)
      do p = 0, 3
       do q = 0, 3
        do r = p+1, 4
         do s = q+1, 4
          b = mk(p, q, r, s)
          if( box_not_interact(a, b) .neqv. (.not. box_interact(a, b)) ) then
             nfail = nfail + 1
             if( nfail < 10 ) write(*,'(A,8I3)') 'FAIL: not_interact /= .not. interact for ', i,j,k,l, p,q,r,s
          end if
          if( box_not_overlap(a, b) .neqv. (.not. box_overlap(a, b)) ) then
             nfail = nfail + 1
             if( nfail < 10 ) write(*,'(A,8I3)') 'FAIL: not_overlap /= .not. overlap for ', i,j,k,l, p,q,r,s
          end if
          if( box_interact(a, b) .neqv. box_interact(b, a) ) then
             nfail = nfail + 1
             if( nfail < 10 ) write(*,'(A,8I3)') 'FAIL: interact not symmetric ', i,j,k,l, p,q,r,s
          end if
          if( box_overlap(a, b) .and. .not. box_interact(a, b) ) then
             nfail = nfail + 1
             if( nfail < 10 ) write(*,'(A,8I3)') 'FAIL: overlap but not interact ', i,j,k,l, p,q,r,s
          end if
         end do
        end do
       end do
      end do
     end do
    end do
   end do
  end do

  if( nfail == 0 ) then
     write(*,'(A)') 'test_box_predicates: PASS'
  else
     write(*,'(A,I0,A)') 'test_box_predicates: FAIL (', nfail, ' checks)'
     error stop 1
  end if
contains
  type(Box) function mk(x1, y1, x2, y2)
    integer, intent(in) :: x1, y1, x2, y2
    mk%x1 = x1; mk%y1 = y1; mk%x2 = x2; mk%y2 = y2
  end function mk
  subroutine chk(name, bb, ov, it)
    character(len=*), intent(in) :: name
    type(Box), intent(in) :: bb
    logical, intent(in) :: ov, it
    if( box_overlap(a, bb) .neqv. ov ) call bad(name//': box_overlap')
    if( box_not_overlap(a, bb) .neqv. (.not. ov) ) call bad(name//': box_not_overlap')
    if( box_interact(a, bb) .neqv. it ) call bad(name//': box_interact')
    if( box_not_interact(a, bb) .neqv. (.not. it) ) call bad(name//': box_not_interact')
  end subroutine chk
  subroutine bad(msg)
    character(len=*), intent(in) :: msg
    nfail = nfail + 1
    write(*,'(A,A)') 'FAIL: ', msg
  end subroutine bad
end program test_box_predicates
