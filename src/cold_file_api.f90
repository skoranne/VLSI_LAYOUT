! File   : cold_file_api.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: interfaces of cold_file.c (packed geometry on disk) and the outline and trapezoid
!          coders (contour_codec.cpp, trap_codec.cpp).
module ColdFileModule
  use, intrinsic :: iso_fortran_env, only: int8, int32, int64
  use, intrinsic :: iso_c_binding, only: c_int, c_int64_t, c_char, c_null_char
  use TrapezoidModule, only: Trapezoid
  implicit none
  private
  public :: ColdPut, ColdGet, ColdSize, ColdShare, ColdDrop, ColdWanted, ColdFileBytes, ColdFileDir
  public :: contour_encode, contour_decode, trap_encode, trap_decode, trap_check
  public :: ColdCoder, ColdFreeMemory

  interface
     !> Bytes the system can still give without swapping.
     function ColdFreeMemory() bind(c, name='cold_free_memory') result(n)
       import :: c_int64_t
       integer(c_int64_t) :: n
     end function ColdFreeMemory
     function cold_put(b, n) bind(c, name='cold_put') result(id)
       import :: int8, c_int64_t
       integer(int8), intent(in) :: b(*)
       integer(c_int64_t), value :: n
       integer(c_int64_t) :: id
     end function cold_put
     function cold_get(id, b, n) bind(c, name='cold_get') result(st)
       import :: int8, c_int64_t, c_int
       integer(c_int64_t), value :: id, n
       integer(int8), intent(inout) :: b(*)
       integer(c_int) :: st
     end function cold_get
     function cold_size(id) bind(c, name='cold_size') result(n)
       import :: c_int64_t
       integer(c_int64_t), value :: id
       integer(c_int64_t) :: n
     end function cold_size
     subroutine cold_share(id) bind(c, name='cold_share')
       import :: c_int64_t
       integer(c_int64_t), value :: id
     end subroutine cold_share
     subroutine cold_drop(id) bind(c, name='cold_drop')
       import :: c_int64_t
       integer(c_int64_t), value :: id
     end subroutine cold_drop
     function cold_wanted() bind(c, name='cold_wanted') result(w)
       import :: c_int
       integer(c_int) :: w
     end function cold_wanted
     subroutine cold_file_bytes(now, most) bind(c, name='cold_file_bytes')
       import :: c_int64_t
       integer(c_int64_t), intent(out) :: now, most
     end subroutine cold_file_bytes
     subroutine cold_file_dir(p) bind(c, name='cold_file_dir')
       import :: c_char
       character(kind=c_char), intent(in) :: p(*)
     end subroutine cold_file_dir
     !> np polygons of n(i) vertices, xy(1:2, vertices): bytes written to dst, -1: cap is too small
     function contour_encode(np, n, xy, dst, cap) bind(c, name='contour_encode') result(nb)
       import :: int8, int32, c_int64_t
       integer(c_int64_t), value :: np, cap
       integer(int32), intent(in) :: n(*), xy(*)
       integer(int8), intent(inout) :: dst(*)
       integer(c_int64_t) :: nb
     end function contour_encode
     function contour_decode(b, len, np, nv, n, xy) bind(c, name='contour_decode') result(st)
       import :: int8, int32, c_int64_t, c_int
       integer(int8), intent(in) :: b(*)
       integer(c_int64_t), value :: len, np, nv
       integer(int32), intent(inout) :: n(*), xy(*)
       integer(c_int) :: st
     end function contour_decode
     !> n trapezoids: bytes written to dst, 0: not well-formed, -1: cap is too small
     function trap_encode(n, t, dst, cap) bind(c, name='trap_encode') result(nb)
       import :: int8, c_int64_t, Trapezoid
       integer(c_int64_t), value :: n, cap
       type(Trapezoid), intent(in) :: t(*)
       integer(int8), intent(inout) :: dst(*)
       integer(c_int64_t) :: nb
     end function trap_encode
     !> by rows, but not in the order within a row they had; 0 ok
     function trap_decode(b, len, n, t) bind(c, name='trap_decode') result(st)
       import :: int8, c_int64_t, c_int, Trapezoid
       integer(int8), intent(in) :: b(*)
       integer(c_int64_t), value :: len, n
       type(Trapezoid), intent(inout) :: t(*)
       integer(c_int) :: st
     end function trap_decode
     !> 0: t is, order included, what was encoded as b
     function trap_check(b, n, t) bind(c, name='trap_check') result(st)
       import :: int8, c_int64_t, c_int, Trapezoid
       integer(int8), intent(in) :: b(*)
       integer(c_int64_t), value :: n
       type(Trapezoid), intent(in) :: t(*)
       integer(c_int) :: st
     end function trap_check
  end interface

  integer, save :: coder = -1

contains

  !> MAGPARSER_COLD_CODER=1: the coders of the disk blocks for blocks in memory too (smaller, slower).
  logical function ColdCoder()
    character(len=8) :: v
    integer :: ln, ist, c
    !$omp atomic read
    c = coder
    if (c < 0) then
       call get_environment_variable('MAGPARSER_COLD_CODER', v, ln, ist)
       c = 0
       if (ist == 0 .and. ln > 0) c = merge(1, 0, v(1:1) /= '0')
       !$omp atomic write
       coder = c
    end if
    ColdCoder = c == 1
  end function ColdCoder

  !> New packed blocks belong on disk now (memory over budget, cold_file.c).
  logical function ColdWanted()
    ColdWanted = cold_wanted() /= 0
  end function ColdWanted

  !> b to disk: id > 0 and b is released. When it cannot be written, id = 0 and b is kept.
  subroutine ColdPut(b, id)
    integer(int8), allocatable, intent(inout) :: b(:)
    integer(int64), intent(out) :: id
    id = cold_put(b, size(b, kind=c_int64_t))
    if (id > 0) deallocate(b)
  end subroutine ColdPut

  !> Block id in b. status 0 ok.
  subroutine ColdGet(id, b, status)
    integer(int64), intent(in) :: id
    integer(int8), allocatable, intent(out) :: b(:)
    integer, intent(out) :: status
    allocate(b(cold_size(id)))
    status = cold_get(id, b, size(b, kind=c_int64_t))
    if (status /= 0) write(*, '(A,I0,A,I0)') 'ERROR: cold file: block ', id, ' cannot be read, status=', status
  end subroutine ColdGet

  integer(int64) function ColdSize(id)
    integer(int64), intent(in) :: id
    ColdSize = cold_size(id)
  end function ColdSize

  subroutine ColdShare(id)
    integer(int64), intent(in) :: id
    call cold_share(id)
  end subroutine ColdShare

  !> One owner of block id less; id = 0 afterwards.
  subroutine ColdDrop(id)
    integer(int64), intent(inout) :: id
    if (id > 0) call cold_drop(id)
    id = 0
  end subroutine ColdDrop

  subroutine ColdFileBytes(now, most)
    integer(int64), intent(out) :: now, most
    call cold_file_bytes(now, most)
  end subroutine ColdFileBytes

  subroutine ColdFileDir(path)
    character(len=*), intent(in) :: path
    character(kind=c_char) :: p(len_trim(path) + 1)
    integer :: i
    do i = 1, len_trim(path)
       p(i) = path(i:i)
    end do
    p(len_trim(path) + 1) = c_null_char
    call cold_file_dir(p)
  end subroutine ColdFileDir

end module ColdFileModule
