!=====================================================================
! File   : kldata.f90
! Author : Sandeep Koranne (C) All rights reserved
! Purpose: KLBIN files (raw little-endian int32 x1,y1,x2,y2 per box, no header; written by
!          the KLayout Python scripts and by MAGPARSER's .bin spill path), plus the small
!          atomic-write helpers shared by the spill writers (serialization.f90).
!
! Error handling: every open/read/write checks iostat. Without the optional `status`
! argument an error ends the run with `error stop` (nonzero exit); with it, the routine
! returns status /= 0 and leaves the caller to decide. Writers go through a temporary file
! <name>.tmp.<pid> that is renamed over <name> only after a complete, closed write, so a
! crash or a full disk never leaves a truncated file under the final name.
!=====================================================================
module KLDataModule
  use iso_fortran_env,only: int32, int64
  use iso_c_binding, only: c_int, c_char, c_null_char
  use GeometryModule
  implicit none
  private
  public :: LoadKLBin, WriteKLBin
  public :: TempPathFor, CommitTempFile, DiscardTempFile

  integer, parameter :: BOX_SIZE_BYTES = 16 ! 4 coordinates * 4 bytes

  interface
     function c_rename(old, new) bind(C, name='rename') result(rc)
       import :: c_int, c_char
       character(kind=c_char), intent(in) :: old(*), new(*)
       integer(c_int) :: rc
     end function c_rename
     function c_remove(path) bind(C, name='remove') result(rc)
       import :: c_int, c_char
       character(kind=c_char), intent(in) :: path(*)
       integer(c_int) :: rc
     end function c_remove
     function c_getpid() bind(C, name='getpid') result(pid)
       import :: c_int
       integer(c_int) :: pid
     end function c_getpid
  end interface

contains

  !> Temporary name used while writing `fileName`: <fileName>.tmp.<pid>
  function TempPathFor(fileName) result(tmp)
    character(len=*), intent(in) :: fileName
    character(len=:), allocatable :: tmp
    character(len=16) :: pidstr
    write(pidstr, '(I0)') c_getpid()
    tmp = trim(fileName) // '.tmp.' // trim(pidstr)
  end function TempPathFor

  !> Rename the finished temporary file over the final name (atomic on POSIX file systems).
  !> ok = .false. (and the temporary removed) if the rename fails.
  subroutine CommitTempFile(tmp, fileName, ok)
    character(len=*), intent(in) :: tmp, fileName
    logical, intent(out) :: ok
    ok = c_rename(trim(tmp)//c_null_char, trim(fileName)//c_null_char) == 0
    if (.not. ok) call DiscardTempFile(tmp)
  end subroutine CommitTempFile

  subroutine DiscardTempFile(tmp)
    character(len=*), intent(in) :: tmp
    integer(c_int) :: rc
    rc = c_remove(trim(tmp)//c_null_char)
  end subroutine DiscardTempFile

  !> status (optional): 0 ok, 1 missing/empty, 2 size not a multiple of 16 (truncated or not
  !> KLBIN), 3 open failed, 4 read failed (short read), 5 invalid (inverted/empty) box.
  subroutine LoadKLBin(fileName, boxes, status)
    character(len=*), intent(in)  :: filename
    type(Box), allocatable,intent(out) :: boxes(:)
    integer, intent(out), optional :: status
    integer(kind=int64) :: file_bytes, total_boxes, i
    integer :: file_unit, io_status, st
    character(len=256) :: msg
    logical :: exists

    st = 0
    inquire(file=trim(filename), exist=exists, size=file_bytes)
    if (.not. exists .or. file_bytes <= 0) then
       write(*,*) 'ERROR: KLBIN file ', trim(filename), ' is empty or does not exist.'
       st = 1
    else if (mod(file_bytes, int(BOX_SIZE_BYTES, int64)) /= 0) then
       write(*,'(A,A,A,I0,A)') 'ERROR: KLBIN file ', trim(filename), ' has ', file_bytes, &
            ' bytes, not a multiple of 16 (truncated or not a KLBIN file).'
       st = 2
    end if
    if (st == 0) then
       total_boxes = file_bytes / BOX_SIZE_BYTES
       allocate(boxes(total_boxes))
       open(newunit=file_unit, file=trim(filename), access='stream', form='unformatted', &
            status='old', action='read', iostat=io_status, iomsg=msg)
       if (io_status /= 0) then
          write(*,*) 'ERROR: could not open KLBIN file ', trim(filename), ': ', trim(msg)
          st = 3
       else
          read(file_unit, iostat=io_status, iomsg=msg) boxes
          if (io_status /= 0) then
             write(*,*) 'ERROR: short read of KLBIN file ', trim(filename), ': ', trim(msg)
             st = 4
          end if
          close(file_unit)
       end if
    end if
    if (st == 0) then
       do i = 1, total_boxes
          if (.not. boxes(i)%is_valid()) then
             write(*,'(A,I0,A,A)') 'ERROR: invalid box #', i, ' in KLBIN file ', trim(filename)
             st = 5
             exit
          end if
       end do
    end if
    if (st /= 0) then
       if (allocated(boxes)) deallocate(boxes)
       allocate(boxes(0))
    end if
    if (present(status)) then
       status = st
    else if (st /= 0) then
       error stop 'LoadKLBin: cannot load KLBIN file'
    end if
  end subroutine LoadKLBin

  !> Write boxes(1:total_boxes) as KLBIN, atomically (temporary file + rename).
  !> status (optional): 0 ok, 1 invalid box, 2 open failed, 3 write failed, 4 rename failed.
  subroutine WriteKLBin(fileName, boxes, total_boxes, status)
    character(len=*), intent(in) :: filename
    type(Box), intent(in)        :: boxes(:)
    integer(kind=int64),intent(in) :: total_boxes
    integer, intent(out), optional :: status
    integer(kind=int64)          :: i
    integer                      :: file_unit, io_status, st
    character(len=:), allocatable :: tmp
    character(len=256) :: msg
    logical :: ok
    st = 0
    do i=1,total_boxes
       if( .not. boxes(i)%is_valid() ) then
          write(*,*) 'Box: ', i, ' ', boxes(i), ' WRONG.'
          st = 1
          exit
       end if
    end do
    if (st == 0) then
       tmp = TempPathFor(fileName)
       open(newunit=file_unit, file=tmp, access='stream', form='unformatted', &
            status='replace', action='write', iostat=io_status, iomsg=msg)
       if (io_status /= 0) then
          write(*,*) 'ERROR: could not open ', tmp, ' for writing: ', trim(msg)
          st = 2
       else
          write(file_unit, iostat=io_status, iomsg=msg) boxes(1:total_boxes)
          if (io_status /= 0) then
             write(*,*) 'ERROR: write to ', tmp, ' failed: ', trim(msg)
             st = 3
          end if
          close(file_unit, iostat=io_status)
          if (st == 0 .and. io_status /= 0) st = 3
          if (st /= 0) then
             call DiscardTempFile(tmp)
          else
             call CommitTempFile(tmp, fileName, ok)
             if (.not. ok) then
                write(*,*) 'ERROR: cannot rename ', tmp, ' to ', trim(fileName)
                st = 4
             end if
          end if
       end if
    end if
    if (present(status)) then
       status = st
    else if (st /= 0) then
       error stop 'WriteKLBin: cannot write KLBIN file'
    end if
  end subroutine WriteKLBin
end module KLDataModule
