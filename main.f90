program main
  use iso_fortran_env, only: real64
  use peng_robinson
  implicit none
  real(real64), allocatable :: input(:), output(:,:)
  real(real64) :: T
  integer :: n, mode, i

  read *, n, mode, T
  allocate(input(1:n), output(1:6,1:n))
  do i=1,n
    read *, input(i)
  enddo

  call solvePfromTV(n, T, input, output)

  print "(I0, 1X, I0)", n, mode
  do i=1,n
    print "(6F12.5)", output(1,i), output(2,i), output(3,i), output(4,i), output(5,i), output(6,i)
  enddo

end program main