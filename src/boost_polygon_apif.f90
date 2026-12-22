! File   : boost_polygon_api.f90
! Author : Sandeep Koranne (C) 2026.
! Purpose: Use Boost Polygon library in Fortran
!
! Error handling: the C entry points never throw (boost_polygon_api.cpp catches every C++
! exception) and report failure through a status code. The wrappers below return that status
! (0 = ok, BOOSTPOLY_ENOMEM/EXCEPTION/EINVAL = 1/2/3, 4 = Fortran allocation of the result
! failed) with an empty result; when the caller does not pass `status` a failure prints the
! message and stops the run (it must never return a silently empty result).

module BoostPolygonAPIModule
  use CommonModule
  use GeometryModule
  use iso_fortran_env, only: int32, int64
  use, intrinsic :: iso_c_binding
  implicit none
  private
  public :: MergeBoxesUsingBoostPolygon, OperateBoxesUsingBoostPolygon, BoostPolygonErrorMessage
  integer, parameter, public :: K_BOOSTPOLY_OK = 0, K_BOOSTPOLY_ENOMEM = 1, K_BOOSTPOLY_EXCEPTION = 2, &
       K_BOOSTPOLY_EINVAL = 3, K_BOOSTPOLY_FALLOC = 4
  interface
     ! Exact-sized allocating C bindings (no caller pre-allocation or buffer overflow)
     function PerformBoostPolygonMergeAlloc(input, N, outN, status) result(res_ptr) bind(c, name="PerformBoostPolygonMergeAlloc")
       import :: c_long, c_ptr, c_int, Box
       implicit none
#ifdef __GFORTRAN__
       !> gfortran: Box has type-bound procedures, so it is not C interoperable (not even as
       !> type(*)); pass the address of the contiguous box array (4 x int32 per box).
       type(c_ptr), value :: input
#else
       type(Box), dimension(*), intent(in) :: input
#endif
       integer(c_long), value, intent(in) :: N
       integer(c_long), intent(out) :: outN
       integer(c_int), intent(out) :: status
       type(c_ptr) :: res_ptr
     end function PerformBoostPolygonMergeAlloc

     function PerformBoostPolygonOperationAlloc(input_A, AN, input_B, BN, outN, control_parameter, control_value, &
          status) result(res_ptr) bind(c, name="PerformBoostPolygonOperationAlloc")
       import :: c_long, c_ptr, c_int, Box
       implicit none
#ifdef __GFORTRAN__
       type(c_ptr), value :: input_A, input_B
#else
       type(Box), dimension(*), intent(in) :: input_A, input_B
#endif
       integer(c_long), value, intent(in) :: AN, BN, control_parameter, control_value
       integer(c_long), intent(out) :: outN
       integer(c_int), intent(out) :: status
       type(c_ptr) :: res_ptr
     end function PerformBoostPolygonOperationAlloc

     subroutine FreeBoostPolygonBuffer(ptr) bind(c, name="FreeBoostPolygonBuffer")
       import :: c_ptr
       implicit none
       type(c_ptr), value, intent(in) :: ptr
     end subroutine FreeBoostPolygonBuffer

     function BoostPolygonLastError() result(msg) bind(c, name="BoostPolygonLastError")
       import :: c_ptr
       implicit none
       type(c_ptr) :: msg
     end function BoostPolygonLastError
  end interface

contains

  !> Message of the last Boost.Polygon failure on this thread.
  function BoostPolygonErrorMessage() result(msg)
    character(len=:), allocatable :: msg
    type(c_ptr) :: p
    character(kind=c_char), pointer :: cs(:)
    integer :: n
    p = BoostPolygonLastError()
    msg = ''
    if (.not. c_associated(p)) return
    call c_f_pointer(p, cs, [256])
    n = 0
    do while (n < 256)
       if (cs(n+1) == c_null_char) exit
       n = n + 1
    end do
    deallocate(msg)
    allocate(character(len=n) :: msg)
    do while (n > 0)
       msg(n:n) = cs(n)
       n = n - 1
    end do
  end function BoostPolygonErrorMessage

  !> Report a failure: set status when present, otherwise print and stop the run.
  subroutine boost_fail(where, code, status)
    character(len=*), intent(in) :: where
    integer, intent(in) :: code
    integer, intent(out), optional :: status
    write(*,'(A,A,A,I0,A,A)') 'ERROR: ', where, ': Boost.Polygon failed (status ', code, '): ', &
         BoostPolygonErrorMessage()
    if (present(status)) then
       status = code
    else
       error stop "ERROR: Boost.Polygon operation failed"
    end if
  end subroutine boost_fail

  subroutine OperateBoxesUsingBoostPolygon(input_boxes_A, input_boxes_B, merged_boxes, control_parameter, control_value, &
       status)
#ifdef __GFORTRAN__
    type(Box), dimension(:), intent(in), contiguous, target :: input_boxes_A, input_boxes_B
    type(Box), target :: dummy_box(1)
#else
    type(Box), dimension(:), intent(in) :: input_boxes_A, input_boxes_B
    type(Box) :: dummy_box(1)
#endif
    type(Box), dimension(:), allocatable, intent(out) :: merged_boxes
    integer(c_long), intent(in) :: control_parameter, control_value
    integer, intent(out), optional :: status
    integer(c_long) :: AN, BN, outN
    integer(c_int) :: cstat
    integer :: alloc_status
    type(c_ptr) :: c_out_ptr
    type(Box), pointer :: f_out_ptr(:)

    if (present(status)) status = K_BOOSTPOLY_OK
    AN = size(input_boxes_A, kind=c_long)
    BN = size(input_boxes_B, kind=c_long)
    if ( (AN == 0) .and. (BN == 0) ) then
       allocate(merged_boxes(0))
       return
    end if

    outN = 0_c_long
    cstat = 0_c_int
#ifdef __GFORTRAN__
    if (AN > 0 .and. BN > 0) then
       c_out_ptr = PerformBoostPolygonOperationAlloc(c_loc(input_boxes_A), AN, c_loc(input_boxes_B), BN, outN, &
            control_parameter, control_value, cstat)
    else if (AN > 0) then
       c_out_ptr = PerformBoostPolygonOperationAlloc(c_loc(input_boxes_A), AN, c_loc(dummy_box), 0_c_long, outN, &
            control_parameter, control_value, cstat)
    else
       c_out_ptr = PerformBoostPolygonOperationAlloc(c_loc(dummy_box), 0_c_long, c_loc(input_boxes_B), BN, outN, &
            control_parameter, control_value, cstat)
    end if
#else
    if (AN > 0 .and. BN > 0) then
       c_out_ptr = PerformBoostPolygonOperationAlloc(input_boxes_A, AN, input_boxes_B, BN, outN, control_parameter, &
            control_value, cstat)
    else if (AN > 0) then
       c_out_ptr = PerformBoostPolygonOperationAlloc(input_boxes_A, AN, dummy_box, 0_c_long, outN, control_parameter, &
            control_value, cstat)
    else
       c_out_ptr = PerformBoostPolygonOperationAlloc(dummy_box, 0_c_long, input_boxes_B, BN, outN, control_parameter, &
            control_value, cstat)
    end if
#endif

    if (cstat /= 0_c_int) then
       if (c_associated(c_out_ptr)) call FreeBoostPolygonBuffer(c_out_ptr)
       allocate(merged_boxes(0))
       call boost_fail('OperateBoxesUsingBoostPolygon', int(cstat), status)
       return
    end if
    if (outN == 0) then
       if (c_associated(c_out_ptr)) call FreeBoostPolygonBuffer(c_out_ptr)
       allocate(merged_boxes(0))
       return
    end if
    if (.not. c_associated(c_out_ptr)) then
       allocate(merged_boxes(0))
       call boost_fail('OperateBoxesUsingBoostPolygon', K_BOOSTPOLY_ENOMEM, status)
       return
    end if

    allocate(merged_boxes(outN), stat=alloc_status)
    if (alloc_status /= 0) then
       call FreeBoostPolygonBuffer(c_out_ptr)
       write(*,*) 'ERROR: Requested memory: ', outN, ' from ', AN, ' ', BN
       allocate(merged_boxes(0))
       call boost_fail('OperateBoxesUsingBoostPolygon', K_BOOSTPOLY_FALLOC, status)
       return
    end if
    call c_f_pointer(c_out_ptr, f_out_ptr, [outN])
    merged_boxes(1:outN) = f_out_ptr(1:outN)
    call FreeBoostPolygonBuffer(c_out_ptr)
  end subroutine OperateBoxesUsingBoostPolygon

  subroutine MergeBoxesUsingBoostPolygon(input_boxes, merged_boxes, status)
#ifdef __GFORTRAN__
    type(Box), dimension(:), intent(in), contiguous, target :: input_boxes
#else
    type(Box), dimension(:), intent(in) :: input_boxes
#endif
    type(Box), dimension(:), allocatable, intent(out) :: merged_boxes
    integer, intent(out), optional :: status
    integer(c_long) :: N, outN
    integer(c_int) :: cstat
    integer :: alloc_status
    type(c_ptr) :: c_out_ptr
    type(Box), pointer :: f_out_ptr(:)

    if (present(status)) status = K_BOOSTPOLY_OK
    N = size(input_boxes, kind=c_long)
    if (N == 0) then
       allocate(merged_boxes(0))
       return
    end if

    outN = 0_c_long
    cstat = 0_c_int
#ifdef __GFORTRAN__
    c_out_ptr = PerformBoostPolygonMergeAlloc(c_loc(input_boxes), N, outN, cstat)
#else
    c_out_ptr = PerformBoostPolygonMergeAlloc(input_boxes, N, outN, cstat)
#endif
    if (cstat /= 0_c_int) then
       if (c_associated(c_out_ptr)) call FreeBoostPolygonBuffer(c_out_ptr)
       allocate(merged_boxes(0))
       call boost_fail('MergeBoxesUsingBoostPolygon', int(cstat), status)
       return
    end if
    if (outN == 0) then
       if (c_associated(c_out_ptr)) call FreeBoostPolygonBuffer(c_out_ptr)
       allocate(merged_boxes(0))
       return
    end if
    if (.not. c_associated(c_out_ptr)) then
       allocate(merged_boxes(0))
       call boost_fail('MergeBoxesUsingBoostPolygon', K_BOOSTPOLY_ENOMEM, status)
       return
    end if

    allocate(merged_boxes(outN), stat=alloc_status)
    if (alloc_status /= 0) then
       call FreeBoostPolygonBuffer(c_out_ptr)
       write(*,*) 'ERROR: Requested memory: ', outN
       allocate(merged_boxes(0))
       call boost_fail('MergeBoxesUsingBoostPolygon', K_BOOSTPOLY_FALLOC, status)
       return
    end if
    call c_f_pointer(c_out_ptr, f_out_ptr, [outN])
    merged_boxes(1:outN) = f_out_ptr(1:outN)
    call FreeBoostPolygonBuffer(c_out_ptr)
  end subroutine MergeBoxesUsingBoostPolygon

end module BoostPolygonAPIModule
