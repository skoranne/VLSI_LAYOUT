! File    : test_datastructures.f90
! Author  : Sandeep Koranne (C) All rights reserved.
! Purpose : Test of the UnionFind of DataStructuresModule (self-checking: error stop on a
!           wrong result). The RingBuffer this program also exercised is no longer part of
!           the module.
program test_datastructures
  use, intrinsic :: iso_fortran_env, only: int64
  use DataStructuresModule
  implicit none

  type(UnionFind) :: uf
  integer(int64) :: i, root_i

  write(*,*) '----------------------UNION FIND TEST CASE----------------------------------'
  call uf%init(8_int64)
  do i = 1, 7
     call uf%insert(i)
  end do
  write(*,'(8I2)') uf%arr
  if (uf%root(1_int64) == uf%root(5_int64)) error stop 'test_datastructures: singletons share a root'

  !  Two sets: {1,2,3,4} and {5,6,7}
  call uf%merge(1_int64, 2_int64)
  call uf%merge(2_int64, 3_int64)
  call uf%merge(3_int64, 4_int64)
  call uf%merge(5_int64, 6_int64)
  call uf%merge(6_int64, 7_int64)
  write(*,'(8I2)') uf%arr
  print *, 'root(1) =', uf%root(1_int64), ' root(5) =', uf%root(5_int64)
  if (uf%root(1_int64) /= uf%root(4_int64) .or. uf%root(2_int64) /= uf%root(3_int64)) &
     error stop 'test_datastructures: {1..4} not one set'
  if (uf%root(5_int64) /= uf%root(7_int64) .or. uf%root(6_int64) /= uf%root(5_int64)) &
     error stop 'test_datastructures: {5..7} not one set'
  if (uf%root(1_int64) == uf%root(5_int64)) error stop 'test_datastructures: sets merged too early'

  !  Path compression keeps the root
  root_i = uf%root(4_int64)
  call uf%reduce(4_int64)
  if (uf%root(4_int64) /= root_i) error stop 'test_datastructures: reduce changed the root'

  !  Join the two sets
  call uf%merge(4_int64, 6_int64)
  do i = 1, 8
     call uf%reduce(i)
  end do
  write(*,'(8I2)') uf%arr
  root_i = uf%root(1_int64)
  do i = 2, 7
     if (uf%root(i) /= root_i) error stop 'test_datastructures: 1..7 not one set after merge(4,6)'
  end do
  print *, 'test_datastructures: PASS'
end program test_datastructures
