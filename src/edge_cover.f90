!> Exact classification of one edge of a box of A against the union of the boxes of B, shared by
!> the CPU and the GPU edge selectors (INSIDE_EDGE ... COINCIDENT_OUTSIDE_EDGE).
!>
!> Walk the edge from one end to the other. At a position p the two sides of the edge are each
!> covered by B or not; both stay so up to the next breakpoint (the end of a box that covers p, or
!> the start of the next one). One tree query per breakpoint, no storage that grows with the edge.
!>
!>   inside       both sides covered along the whole edge (seams between boxes of B do not count)
!>   outside      no point of the closed edge touches B
!>   coinc_in     somewhere, over a positive length, only the side of A's interior is covered
!>   coinc_out    somewhere, over a positive length, only the other side is covered
module EdgeCoverModule
  use, intrinsic :: iso_fortran_env, only: int32, int64
  use CommonModule, only: K_COORDINATE_KIND
  use GeometryModule, only: Box
  use RTreeBuilder, only: RTreeNode
  implicit none
  private
#include "omp_requires.inc"
  public :: classify_edge

  !> depth-first stack: above the largest use on a tree built by RTreeBuilder (226)
  integer(int32), parameter :: K_STACK = 256_int32

contains

  !> e: 1 bottom, 2 top, 3 left, 4 right edge of a. overflow is set, never cleared.
  subroutine classify_edge(a, e, nodes, nnode, boxes, nbox, root, inside, outside, coinc_in, coinc_out, overflow)
    !$omp declare target
    type(Box), intent(in) :: a
    integer, intent(in) :: e
    integer(int64), intent(in) :: nnode, nbox, root
    type(RTreeNode), intent(in) :: nodes(nnode)
    type(Box), intent(in) :: boxes(nbox)
    logical, intent(out) :: inside, outside, coinc_in, coinc_out
    integer(int32), intent(inout) :: overflow
    integer(K_COORDINATE_KIND) :: c, lo, hi, p, next, upper, lower
    logical :: horizontal, touched, up, down, interior_up
    horizontal = e <= 2
    interior_up = e == 1 .or. e == 3            ! A lies above its bottom edge, right of its left edge
    if (horizontal) then
       lo = a%x1; hi = a%x2; c = merge(a%y1, a%y2, e == 1)
    else
       lo = a%y1; hi = a%y2; c = merge(a%x1, a%x2, e == 3)
    end if
    inside = .true.; outside = .true.; coinc_in = .false.; coinc_out = .false.
    p = lo
    do while (p < hi)
       call query(nodes, nnode, boxes, nbox, root, horizontal, c, p, hi, next, upper, lower, touched, overflow)
       if (touched) outside = .false.
       up = upper > p; down = lower > p
       if (.not. (up .and. down)) inside = .false.
       if (up .neqv. down) then
          if (up .eqv. interior_up) then
             coinc_in = .true.
          else
             coinc_out = .true.
          end if
       end if
       if (coinc_in .and. coinc_out) exit       ! nothing can change any more
       if (up) next = min(next, upper)
       if (down) next = min(next, lower)
       p = next
    end do
  end subroutine classify_edge

  !> Boxes of B that touch the line `c` within [p, hi]. upper / lower: how far a box covering the
  !> upper (right) / lower (left) side at p reaches; next: start of the next box, at most hi.
  subroutine query(nodes, nnode, boxes, nbox, root, horizontal, c, p, hi, next, upper, lower, touched, overflow)
    !$omp declare target
    integer(int64), intent(in) :: nnode, nbox, root
    type(RTreeNode), intent(in) :: nodes(nnode)
    type(Box), intent(in) :: boxes(nbox)
    logical, intent(in) :: horizontal
    integer(K_COORDINATE_KIND), intent(in) :: c, p, hi
    integer(K_COORDINATE_KIND), intent(out) :: next, upper, lower
    logical, intent(out) :: touched
    integer(int32), intent(inout) :: overflow
    integer(int32) :: stack(K_STACK), sp
    integer(int64) :: node, k, last
    integer(K_COORDINATE_KIND) :: s1, s2, c1, c2
    next = hi; upper = p; lower = p; touched = .false.
    sp = 1; stack(1) = int(root, int32)
    do while (sp > 0)
       node = stack(sp); sp = sp - 1
       call along(nodes(node)%mbr, horizontal, s1, s2, c1, c2)
       if (c < c1 .or. c > c2 .or. s2 < p .or. s1 > next) cycle
       last = nodes(node)%ChildStart + int(nodes(node)%NumChildren, int64) - 1
       if (nodes(node)%IsLeaf) then
          do k = nodes(node)%ChildStart, min(last, nbox)
             call along(boxes(k), horizontal, s1, s2, c1, c2)
             if (c < c1 .or. c > c2 .or. s2 < p .or. s1 > hi) cycle
             touched = .true.
             if (s1 > p) then
                next = min(next, s1)
             else
                if (c < c2) upper = max(upper, s2)
                if (c > c1) lower = max(lower, s2)
             end if
          end do
       else
          do k = nodes(node)%ChildStart, last
             if (sp >= K_STACK) then
                !$omp atomic write
                overflow = 1_int32
                return
             end if
             sp = sp + 1; stack(sp) = int(k, int32)
          end do
       end if
    end do
  end subroutine query

  pure subroutine along(b, horizontal, s1, s2, c1, c2)
    !$omp declare target
    type(Box), intent(in) :: b
    logical, intent(in) :: horizontal
    integer(K_COORDINATE_KIND), intent(out) :: s1, s2, c1, c2
    if (horizontal) then
       s1 = b%x1; s2 = b%x2; c1 = b%y1; c2 = b%y2
    else
       s1 = b%y1; s2 = b%y2; c1 = b%x1; c2 = b%x2
    end if
  end subroutine along
end module EdgeCoverModule
