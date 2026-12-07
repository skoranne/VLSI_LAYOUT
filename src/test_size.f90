program main
  integer, allocatable :: x(:)
  allocate (x(10))
  write(*,*) 'Size of x = ', size(x)
  if (size(x) /= 10) error stop 'test_size: size(x) /= 10'
  deallocate(x)
  allocate(x(20))
  write(*,*) 'Size of x = ', size(x)  
  if (size(x) /= 20) error stop 'test_size: size(x) /= 20'
  print *, 'test_size: PASS'
end program main
