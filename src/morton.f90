!=====================================================================
!  morton_sort.f90
!  Demo: compute Morton codes for the centre of a rectangular box,
!        store (mortonCode, boxId) pairs and sort them.
!=====================================================================
module MortonSortModule
  use GeometryModule
  use iso_fortran_env, only: int32, int64
  implicit none
  private
  public :: Box, BoxWithMortonCode, morton_sort_boxes, MortonSort, MortonKeyBox, morton2D


  !-----------------------------------------------------------------
  !  Auxiliary type that will be sorted.
  !    mortonCode – ‑order code of the box centre
  !    boxId      – 32‑bit index of the box in the original array
  !-----------------------------------------------------------------
  type :: BoxWithMortonCode
     integer(kind=int64) :: mortonCode
     integer(kind=int32) :: boxId
  end type BoxWithMortonCode

contains
  !=================================================================
  !  PUBLIC INTERFACE
  !=================================================================
  subroutine MortonSort(boxes)
    type(Box),allocatable,   intent(inout)  :: boxes(:)
    type(BoxWithMortonCode), allocatable    :: sorted_aux(:)
    type(Box), allocatable                  :: temp_boxes(:)
    integer(kind=int64)                     :: i,n
    allocate(sorted_aux(size(boxes)))
    call morton_sort_boxes( boxes, sorted_aux )
    allocate(temp_boxes(size(boxes)))
    ! 3. The "Gather" step using vector subscripts
    !temp_boxes = boxes(sorted_aux(:)%boxId)
    n = size(boxes, kind=int64)
    !$omp parallel do default(none) shared(temp_boxes, boxes, sorted_aux, n) private(i)
    do i = 1_int64, n
       ! sorted_aux(i)%boxId is the original 1-based index of the box that
       ! must appear at position i in the sorted order.
       temp_boxes(i) = boxes( sorted_aux(i)%boxId )
    end do
    !$omp end parallel do
    ! 4. The "Move" step (transfers allocation status and data instantly)
    call move_alloc(from=temp_boxes, to=boxes)
  end subroutine MortonSort


  subroutine morton_sort_boxes(boxes, sorted_aux)
    type(Box),               intent(in)  :: boxes(:)
    type(BoxWithMortonCode), intent(out) :: sorted_aux(:)

    integer :: n

    n = size(boxes)
    if (size(sorted_aux) /= n) then
       stop 'morton_sort_boxes: size mismatch between input and output arrays'
    end if

    call build_aux_array(boxes, sorted_aux)
    call quicksort(sorted_aux, 1, n)      ! in‑place sort by mortonCode
  end subroutine morton_sort_boxes

  !=================================================================
  !  PRIVATE HELPERS
  !=================================================================

  !-----------------------------------------------------------------
  !  Build the auxiliary array: compute centre → morton code → store.
  !-----------------------------------------------------------------
  subroutine build_aux_array(boxes, aux)
    type(Box),               intent(in)  :: boxes(:)
    type(BoxWithMortonCode), intent(out) :: aux(:)

    integer :: i, n_boxes
    integer(kind=int64) :: mc

    n_boxes = size(boxes)
    !$omp parallel do default(none) shared(boxes, aux, n_boxes) private(i, mc)
    do i = 1, n_boxes
       mc = MortonKeyBox(boxes(i))
       aux(i)%mortonCode = mc
       aux(i)%boxId      = i
    end do
    !$omp end parallel do
  end subroutine build_aux_array

  !> The Morton key of a box, the same order as the C++/Thrust key (gpu_morton.cu morton_key):
  !>   c = (x1 + x2) / 2 in int64 (the int32 sum overflowed), truncated toward zero;
  !>   u = c XOR 2**31 (signed -> monotone unsigned 32-bit), interleaved with y in the odd bits.
  !> The C++ key is an unsigned 64-bit integer; Fortran compares signed int64, so the key is
  !> returned with its top bit flipped (key XOR 2**63), which maps unsigned order onto signed
  !> order. Ties (equal centres) may come out in a different order than the stable C++ radix sort.
  pure function MortonKeyBox(b) result(key)
    type(Box), intent(in) :: b
    integer(kind=int64) :: key
    integer(kind=int64) :: cx, cy
    cx = ieor( (int(b%x1, int64) + b%x2) / 2_int64, int(z'80000000', int64) )
    cy = ieor( (int(b%y1, int64) + b%y2) / 2_int64, int(z'80000000', int64) )
    cx = iand( cx, int(z'FFFFFFFF', int64) )
    cy = iand( cy, int(z'FFFFFFFF', int64) )
    key = ieor( morton2D_u32(cx, cy), ishft(1_int64, 63) )
  end function MortonKeyBox

  !> Interleave two 32-bit unsigned values (held in the low 32 bits of int64).
  pure function morton2D_u32(xx_in, yy_in) result(code)
    integer(kind=int64), intent(in) :: xx_in, yy_in
    integer(kind=int64) :: code, xx, yy
    xx = xx_in; yy = yy_in
    xx = IAND( IOR( xx, SHIFTL(xx, 16) ), int(z'0000FFFF0000FFFF', kind=int64) )
    xx = IAND( IOR( xx, SHIFTL(xx, 8) ),  int(z'00FF00FF00FF00FF', kind=int64) )
    xx = IAND( IOR( xx, SHIFTL(xx, 4) ),  int(z'0F0F0F0F0F0F0F0F', kind=int64) )
    xx = IAND( IOR( xx, SHIFTL(xx, 2) ),  int(z'3333333333333333', kind=int64) )
    xx = IAND( IOR( xx, SHIFTL(xx, 1) ),  int(z'5555555555555555', kind=int64) )
    yy = IAND( IOR( yy, SHIFTL(yy, 16) ), int(z'0000FFFF0000FFFF', kind=int64) )
    yy = IAND( IOR( yy, SHIFTL(yy, 8) ),  int(z'00FF00FF00FF00FF', kind=int64) )
    yy = IAND( IOR( yy, SHIFTL(yy, 4) ),  int(z'0F0F0F0F0F0F0F0F', kind=int64) )
    yy = IAND( IOR( yy, SHIFTL(yy, 2) ),  int(z'3333333333333333', kind=int64) )
    yy = IAND( IOR( yy, SHIFTL(yy, 1) ),  int(z'5555555555555555', kind=int64) )
    code = IOR( xx, SHIFTL(yy, 1) )
  end function morton2D_u32

     !--------------------------------------------------------------------
   !  2‑D Morton (Z‑order) code – interleaves the bits of x and y.
   !  Input  : x, y  – 32‑bit unsigned coordinates (stored in signed int32)
   !  Result : 64‑bit Morton code
   !--------------------------------------------------------------------
   !  (Raw interleave of two non-negative int32 values; a negative input sign-extends and
   !  scrambles the high bits: boxes are keyed with MortonKeyBox, which biases by 2**31.)
   pure function morton2D (x, y) result (code)
      integer(kind=int32), intent(in) :: x, y
      integer(kind=int64)             :: code
      integer(kind=int64) :: xx, yy, inter

      ! promote to 64‑bit first (low 32 bits: a negative value no longer sign-extends)
      xx = iand( int(x, kind=int64), int(z'FFFFFFFF', int64) )
      yy = iand( int(y, kind=int64), int(z'FFFFFFFF', int64) )

      ! ----- spread the bits of xx -------------------------------------------------
      xx = IOR( xx, SHIFTL(xx, 16) )
      xx = IAND( xx, int(z'0000FFFF0000FFFF', kind=int64) )
      xx = IOR( xx, SHIFTL(xx, 8) )
      xx = IAND( xx, int(z'00FF00FF00FF00FF', kind=int64) )
      xx = IOR( xx, SHIFTL(xx, 4) )
      xx = IAND( xx, int(z'0F0F0F0F0F0F0F0F', kind=int64) )
      xx = IOR( xx, SHIFTL(xx, 2) )
      xx = IAND( xx, int(z'3333333333333333', kind=int64) )
      xx = IOR( xx, SHIFTL(xx, 1) )
      xx = IAND( xx, int(z'5555555555555555', kind=int64) )

      ! ----- spread the bits of yy -------------------------------------------------
      yy = IOR( yy, SHIFTL(yy, 16) )
      yy = IAND( yy, int(z'0000FFFF0000FFFF', kind=int64) )
      yy = IOR( yy, SHIFTL(yy, 8) )
      yy = IAND( yy, int(z'00FF00FF00FF00FF', kind=int64) )
      yy = IOR( yy, SHIFTL(yy, 4) )
      yy = IAND( yy, int(z'0F0F0F0F0F0F0F0F', kind=int64) )
      yy = IOR( yy, SHIFTL(yy, 2) )
      yy = IAND( yy, int(z'3333333333333333', kind=int64) )
      yy = IOR( yy, SHIFTL(yy, 1) )
      yy = IAND( yy, int(z'5555555555555555', kind=int64) )

      ! ----- interleave – x‑bits go to even positions, y‑bits to odd positions -----
      inter = IOR( xx, SHIFTL(yy, 1) )
      code  = inter
    end function morton2D
  !-----------------------------------------------------------------
  !  Simple in‑place quicksort for an array of BoxWithMortonCode.
  !  It sorts by the mortonCode component (ascending).
  !-----------------------------------------------------------------
  recursive subroutine quicksort(a, lo, hi)
    type(BoxWithMortonCode), intent(inout) :: a(:)
    integer,                  intent(in)    :: lo, hi
    integer :: i, j
    integer(kind=int64) :: pivot

    if (lo >= hi) return

    i = lo
    j = hi
    pivot = a((lo+hi)/2)%mortonCode

    do
       do while (a(i)%mortonCode < pivot)
          i = i + 1
       end do
       do while (a(j)%mortonCode > pivot)
          j = j - 1
       end do
       if (i <= j) then
          call swap(a(i), a(j))
          i = i + 1
          j = j - 1
       end if
       if (i > j) exit
    end do

    if (lo < j) call quicksort(a, lo, j)
    if (i   < hi) call quicksort(a, i , hi)
  end subroutine quicksort

  !-----------------------------------------------------------------
  !  Swap two elements of the auxiliary array.
  !-----------------------------------------------------------------
  pure subroutine swap(x, y)
    type(BoxWithMortonCode), intent(inout) :: x, y
    type(BoxWithMortonCode)                :: tmp
    tmp = x
    x   = y
    y   = tmp
  end subroutine swap

end module MortonSortModule

