! =========================================================================
! TEST PROGRAM
! =========================================================================
program test_ScanBox_merge
  use GeometryModule
  use BoxMergeModule
  use, intrinsic :: iso_fortran_env, only: int32
  implicit none

  type(ScanBox), allocatable :: my_ScanBoxes(:)

  ! Setup 5 test cases
  allocate(my_ScanBoxes(6))

  ! Case 1: Two horizontally touching ScanBoxes forming a rectangle
  my_ScanBoxes(1) = ScanBox(Box(0, 0, 2, 2), .true.)
  my_ScanBoxes(2) = ScanBox(Box(2, 0, 4, 2), .true.)

  ! (merge_all_boxes requires non-overlapping input: "THIS CODE ASSUMES NON-OVLP")
  ! Case 2: Two vertically touching ScanBoxes forming a rectangle
  my_ScanBoxes(3) = ScanBox(Box(10, 10, 20, 15), .true.)
  my_ScanBoxes(4) = ScanBox(Box(10, 15, 20, 20), .true.)

  ! Case 3: Two touching ScanBoxes of different heights forming an 'L-Shape' (Should NOT merge)
  my_ScanBoxes(5) = ScanBox(Box(30, 30, 40, 40), .true.)
  my_ScanBoxes(6) = ScanBox(Box(40, 30, 50, 35), .true.)

  call print_ScanBoxes(my_ScanBoxes, "Before Merge")

  ! Execute Scanline Merge
  call merge_all_boxes(my_ScanBoxes)

  call print_ScanBoxes(my_ScanBoxes, "After Merge")

  ! Expected: case 1 -> (0,0,4,2); case 2 -> (10,10,20,20); case 3 -> both boxes (no merge).
  if (count(my_ScanBoxes%active) /= 4) error stop 'test_boxmerge: expected 4 boxes after the merge'
  call expect(Box(0, 0, 4, 2))
  call expect(Box(10, 10, 20, 20))
  call expect(Box(30, 30, 40, 40))
  call expect(Box(40, 30, 50, 35))
  print *, 'test_boxmerge: PASS'

  deallocate(my_ScanBoxes)
contains
  subroutine expect(b)
    type(Box), intent(in) :: b
    integer :: k
    do k = 1, size(my_ScanBoxes)
       if (my_ScanBoxes(k)%active .and. my_ScanBoxes(k)%pbox%x1 == b%x1 .and. my_ScanBoxes(k)%pbox%y1 == b%y1 &
           .and. my_ScanBoxes(k)%pbox%x2 == b%x2 .and. my_ScanBoxes(k)%pbox%y2 == b%y2) return
    end do
    print *, 'missing box ', b%x1, b%y1, b%x2, b%y2
    error stop 'test_boxmerge: an expected box is missing after the merge'
  end subroutine expect
end program test_ScanBox_merge
