! File   : test_edge_select.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: the eight *_EDGE selectors against a raster of B: every unit piece of every edge of A is
!          classified by the unit cells next to it. Random boxes on a small grid.
program test_edge_select
  use, intrinsic :: iso_fortran_env, only: int32, int64
  use CommonModule
  use GeometryModule
  use DataStructuresModule
  use DesignModule
  implicit none
  integer, parameter :: W = 40
  integer(int64), parameter :: OPS(8) = [K_TOPO_INSIDE_EDGE, K_TOPO_NOT_INSIDE_EDGE, K_TOPO_OUTSIDE_EDGE, &
       K_TOPO_NOT_OUTSIDE_EDGE, K_TOPO_COINCIDENT_INSIDE_EDGE, K_TOPO_NOT_COINCIDENT_INSIDE_EDGE, &
       K_TOPO_COINCIDENT_OUTSIDE_EDGE, K_TOPO_NOT_COINCIDENT_OUTSIDE_EDGE]
  logical :: cell(-1:W + 20, -1:W + 20)
  type(Layer) :: A, B, C
  integer(int64) :: want(8), total(8)
  integer :: seed, i, k, e, nfail, u, x, y, lo, hi, line
  integer(int64) :: state
  logical :: f(4), in1, in2, touch
  type(Box) :: q
  nfail = 0; total = 0
  do seed = 1, 60
     state = 100 + 37*seed
     call random_layer(B, 10 + mod(seed, 30))
     cell = .false.
     do i = 1, int(B%n_used)
        q = B%layer_boxes(i)
        cell(q%x1:q%x2 - 1, q%y1:q%y2 - 1) = .true.
     end do
     call random_layer(A, 12)
     want = 0
     do i = 1, int(A%n_used)
        q = A%layer_boxes(i)
        do e = 1, 4                                     ! bottom, top, left, right
           if (e <= 2) then
              lo = q%x1; hi = q%x2; line = merge(q%y1, q%y2, e == 1)
           else
              lo = q%y1; hi = q%y2; line = merge(q%x1, q%x2, e == 3)
           end if
           f = [.true., .false., .false., .false.]      ! inside, touches, coincident in / out
           do u = lo - 1, hi                            ! the cells beyond the ends: only for touching
              if (e <= 2) then
                 in1 = cell(u, line); in2 = cell(u, line - 1)
              else
                 in1 = cell(line, u); in2 = cell(line - 1, u)
              end if
              touch = in1 .or. in2
              f(2) = f(2) .or. touch
              if (u < lo .or. u == hi) cycle
              if (e == 2 .or. e == 4) then              ! in1: the side of A
                 touch = in1; in1 = in2; in2 = touch
              end if
              f(1) = f(1) .and. in1 .and. in2
              f(3) = f(3) .or. (in1 .and. .not. in2)
              f(4) = f(4) .or. (in2 .and. .not. in1)
           end do
           do k = 1, 4
              if (k == 2) f(2) = .not. f(2)             ! outside
              if (f(k)) want(2*k - 1) = want(2*k - 1) + 1
              if (.not. f(k)) want(2*k) = want(2*k) + 1
           end do
        end do
     end do
     do k = 1, 8
        call CalculateTopologicalSelect(A, B, C, OPS(k))
        if (C%n_used /= want(k)) then
           write(*, '(a,3(1x,i0))') 'FAIL seed, op, got: ', seed, OPS(k), C%n_used
           write(*, '(a,i0)') '     expected ', want(k)
           nfail = nfail + 1
        end if
        total(k) = total(k) + want(k)
        call ClearLayer(C)
     end do
     call ClearLayer(A); call ClearLayer(B)
  end do
  write(*, '(a,8(1x,i0))') 'edges selected per op:', total
  if (nfail > 0 .or. any(total == 0)) error stop 1
  write(*, '(a)') 'test_edge_select: PASS'
contains
  integer function rnd(m)
    integer, intent(in) :: m
    state = mod(state*48271_int64, 2147483647_int64)
    rnd = int(mod(state/7, int(m, int64)))
  end function rnd

  subroutine random_layer(L, n)
    type(Layer), intent(inout) :: L
    integer, intent(in) :: n
    integer :: j
    do j = 1, n
       x = rnd(W); y = rnd(W)
       call push_box(Box(x1=x, y1=y, x2=x + 1 + rnd(18), y2=y + 1 + rnd(18)), L)
    end do
    call PreprocessLayer(L)
  end subroutine random_layer
end program test_edge_select
