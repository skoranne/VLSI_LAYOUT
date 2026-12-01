! File   : trap_compact.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: lossless cold (compressed) form of a trapezoid set, the any-angle counterpart of the
!          compact box layers: idle trapezoid layers are encoded when the expanded working set
!          exceeds MAGPARSER_COMPACT_BUDGET_GB and decoded on next use.
!
! Encoding, per chunk of K_TC_CHUNK trapezoids (chunks are independent -> OpenMP parallel):
!   10 int32 columns  dy1 = y1 - y1(prev), h = y2 - y1, dlax = l%ax - l%ax(prev), l%k, l%dx, l%dy,
!                     w = r%ax - l%ax, r%k, r%dx, r%dy        (zigzag mapped)
!   byte-plane shuffle (4 planes per column) and zstd (level MAGPARSER_TC_LEVEL, default 1).
! Canonical trapezoid sets come out of the sweep in y order with shared side lines, so the
! deltas and repeated slopes compress well. Round trip is bit exact.
module TrapCompactModule
  use iso_fortran_env, only: int8, int32, int64, real64
  use iso_c_binding
  use TrapezoidModule, only: Trapezoid
  implicit none
  private

  integer(int64), parameter :: K_TC_CHUNK = 262144_int64
  integer, parameter :: K_TC_COLS = 10

  !> Compressed trapezoid set: chunk c occupies buf(off(c)+1 : off(c+1)).
  type, public :: TrapCold
     integer(int64) :: n = 0, nch = 0
     integer(int64), allocatable :: off(:)
     integer(int8), allocatable :: buf(:)
  end type TrapCold

  public :: TrapColdEncode, TrapColdDecode, TrapColdRelease, TrapColdBytes

  interface
     function ZSTD_compressBound(n) bind(c, name='ZSTD_compressBound')
       import :: c_size_t
       integer(c_size_t), value :: n
       integer(c_size_t) :: ZSTD_compressBound
     end function ZSTD_compressBound
     function ZSTD_compress(dst, cap, src, n, lev) bind(c, name='ZSTD_compress')
       import :: c_ptr, c_size_t, c_int
       type(c_ptr), value :: dst, src
       integer(c_size_t), value :: cap, n
       integer(c_int), value :: lev
       integer(c_size_t) :: ZSTD_compress
     end function ZSTD_compress
     function ZSTD_decompress(dst, cap, src, n) bind(c, name='ZSTD_decompress')
       import :: c_ptr, c_size_t
       type(c_ptr), value :: dst, src
       integer(c_size_t), value :: cap, n
       integer(c_size_t) :: ZSTD_decompress
     end function ZSTD_decompress
     function ZSTD_isError(code) bind(c, name='ZSTD_isError')
       import :: c_size_t, c_int
       integer(c_size_t), value :: code
       integer(c_int) :: ZSTD_isError
     end function ZSTD_isError
  end interface

contains

  pure elemental integer(int32) function zz(v)
    integer(int32), intent(in) :: v
    zz = ieor(ishft(v, 1), ishft(v, -31) * (-1_int32))   ! (v << 1) ^ (v >> 31), arithmetic
  end function zz

  pure elemental integer(int32) function unzz(u)
    integer(int32), intent(in) :: u
    unzz = ieor(ishft(u, -1), -iand(u, 1_int32))
  end function unzz

  integer(int64) function TrapColdBytes(C)
    type(TrapCold), intent(in) :: C
    TrapColdBytes = 0
    if (allocated(C%buf)) TrapColdBytes = size(C%buf, kind=int64)
  end function TrapColdBytes

  subroutine TrapColdRelease(C)
    type(TrapCold), intent(inout) :: C
    if (allocated(C%off)) deallocate(C%off)
    if (allocated(C%buf)) deallocate(C%buf)
    C%n = 0; C%nch = 0
  end subroutine TrapColdRelease

  integer function tc_level()
    character(len=8) :: v
    integer :: ln, ist, lv
    tc_level = 1
    call get_environment_variable('MAGPARSER_TC_LEVEL', v, ln, ist)
    if (ist == 0 .and. ln > 0) then
       read(v, *, iostat=ist) lv
       if (ist == 0) tc_level = max(1, min(19, lv))
    end if
  end function tc_level

  !> status: 0 ok, 1 zstd error (C released).
  subroutine TrapColdEncode(t, n, C, status)
    type(Trapezoid), intent(in) :: t(:)
    integer(int64), intent(in) :: n
    type(TrapCold), intent(inout) :: C
    integer, intent(out) :: status
    integer(int64) :: nch, c0, i, m, j, k
    integer(int64), allocatable :: csz(:)
    type(c_ptr), allocatable :: tmp(:)
    integer(int8), allocatable, target :: plane(:), cbuf(:)
    integer(int32), allocatable :: col(:)
    integer(c_size_t) :: cap, r
    integer :: lev, st
    call TrapColdRelease(C)
    status = 0
    C%n = n
    nch = (n + K_TC_CHUNK - 1) / K_TC_CHUNK
    C%nch = nch
    allocate(C%off(nch + 1), csz(nch))
    lev = tc_level()
    ! pass 1: compress each chunk into a private buffer, pass 2: concatenate
    allocate(tmp(nch))
    block
      type :: ByteBuf
         integer(int8), allocatable :: b(:)
      end type ByteBuf
      type(ByteBuf), allocatable :: out(:)
      allocate(out(nch))
      st = 0
      !$omp parallel do schedule(dynamic, 1) private(c0, m, col, plane, cbuf, cap, r, i, j, k) reduction(max:st)
      do j = 1, nch
         c0 = (j - 1) * K_TC_CHUNK
         m = min(K_TC_CHUNK, n - c0)
         allocate(col(m * K_TC_COLS), plane(4 * m * K_TC_COLS))
         do i = 1, m
            k = c0 + i
            if (i == 1) then
               col(i) = zz(t(k)%y1); col(2*m + i) = zz(t(k)%l%ax)
            else
               col(i) = zz(t(k)%y1 - t(k - 1)%y1); col(2*m + i) = zz(t(k)%l%ax - t(k - 1)%l%ax)
            end if
            col(m + i) = zz(t(k)%y2 - t(k)%y1)
            col(3*m + i) = zz(t(k)%l%k); col(4*m + i) = zz(t(k)%l%dx); col(5*m + i) = zz(t(k)%l%dy)
            col(6*m + i) = zz(t(k)%r%ax - t(k)%l%ax)
            col(7*m + i) = zz(t(k)%r%k); col(8*m + i) = zz(t(k)%r%dx); col(9*m + i) = zz(t(k)%r%dy)
         end do
         call shuffle(col, plane, m * K_TC_COLS)
         cap = ZSTD_compressBound(int(size(plane), c_size_t))
         allocate(cbuf(cap))
         r = ZSTD_compress(c_loc(cbuf), cap, c_loc(plane), int(size(plane), c_size_t), int(lev, c_int))
         if (ZSTD_isError(r) /= 0) then
            st = 1
            allocate(out(j)%b(0))
         else
            allocate(out(j)%b(r)); out(j)%b(1:r) = cbuf(1:r)
         end if
         csz(j) = size(out(j)%b, kind=int64)
         deallocate(col, plane, cbuf)
      end do
      !$omp end parallel do
      if (st /= 0) then
         status = 1
         call TrapColdRelease(C)
         return
      end if
      C%off(1) = 0
      do j = 1, nch
         C%off(j + 1) = C%off(j) + csz(j)
      end do
      allocate(C%buf(max(1_int64, C%off(nch + 1))))
      !$omp parallel do schedule(dynamic, 1)
      do j = 1, nch
         C%buf(C%off(j) + 1:C%off(j + 1)) = out(j)%b
      end do
      !$omp end parallel do
    end block
  end subroutine TrapColdEncode

  !> t is (re)allocated to C%n. status: 0 ok, 1 zstd error / size mismatch.
  subroutine TrapColdDecode(C, t, status)
    type(TrapCold), intent(in), target :: C
    type(Trapezoid), allocatable, intent(inout) :: t(:)
    integer, intent(out) :: status
    integer(int64) :: j, c0, m, i, k
    integer(int32), allocatable :: col(:)
    integer(int8), allocatable, target :: plane(:)
    integer(c_size_t) :: r
    integer :: st
    status = 0
    if (allocated(t)) deallocate(t)
    allocate(t(max(1_int64, C%n)))
    st = 0
    !$omp parallel do schedule(dynamic, 1) private(c0, m, col, plane, r, i, k) reduction(max:st)
    do j = 1, C%nch
       c0 = (j - 1) * K_TC_CHUNK
       m = min(K_TC_CHUNK, C%n - c0)
       allocate(col(m * K_TC_COLS), plane(4 * m * K_TC_COLS))
       r = ZSTD_decompress(c_loc(plane), int(size(plane), c_size_t), c_loc(C%buf(C%off(j) + 1)), &
                           int(C%off(j + 1) - C%off(j), c_size_t))
       if (ZSTD_isError(r) /= 0 .or. r /= int(size(plane), c_size_t)) then
          st = 1
       else
          call unshuffle(plane, col, m * K_TC_COLS)
          do i = 1, m
             k = c0 + i
             if (i == 1) then
                t(k)%y1 = unzz(col(i)); t(k)%l%ax = unzz(col(2*m + i))
             else
                t(k)%y1 = t(k - 1)%y1 + unzz(col(i)); t(k)%l%ax = t(k - 1)%l%ax + unzz(col(2*m + i))
             end if
             t(k)%y2 = t(k)%y1 + unzz(col(m + i))
             t(k)%l%k = unzz(col(3*m + i)); t(k)%l%dx = unzz(col(4*m + i)); t(k)%l%dy = unzz(col(5*m + i))
             t(k)%r%ax = t(k)%l%ax + unzz(col(6*m + i))
             t(k)%r%k = unzz(col(7*m + i)); t(k)%r%dx = unzz(col(8*m + i)); t(k)%r%dy = unzz(col(9*m + i))
          end do
       end if
       deallocate(col, plane)
    end do
    !$omp end parallel do
    status = st
  end subroutine TrapColdDecode

  !> int32 words -> 4 byte planes (little endian byte b of word i at plane(b*n + i))
  subroutine shuffle(w, p, n)
    integer(int64), intent(in) :: n
    integer(int32), intent(in) :: w(n)
    integer(int8), intent(out) :: p(4 * n)
    integer(int64) :: i
    do i = 1, n
       p(i)         = int(iand(w(i), 255_int32) - merge(256, 0, iand(w(i), 255_int32) > 127), int8)
       p(n + i)     = int(iand(ishft(w(i), -8), 255_int32) - merge(256, 0, iand(ishft(w(i), -8), 255_int32) > 127), int8)
       p(2*n + i)   = int(iand(ishft(w(i), -16), 255_int32) - merge(256, 0, iand(ishft(w(i), -16), 255_int32) > 127), int8)
       p(3*n + i)   = int(iand(ishft(w(i), -24), 255_int32) - merge(256, 0, iand(ishft(w(i), -24), 255_int32) > 127), int8)
    end do
  end subroutine shuffle

  subroutine unshuffle(p, w, n)
    integer(int64), intent(in) :: n
    integer(int8), intent(in) :: p(4 * n)
    integer(int32), intent(out) :: w(n)
    integer(int64) :: i
    do i = 1, n
       w(i) = ior(ior(iand(int(p(i), int32), 255_int32), ishft(iand(int(p(n + i), int32), 255_int32), 8)), &
                  ior(ishft(iand(int(p(2*n + i), int32), 255_int32), 16), ishft(int(p(3*n + i), int32), 24)))
    end do
  end subroutine unshuffle

end module TrapCompactModule
