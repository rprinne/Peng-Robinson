program main
  use iso_fortran_env, only: real64
  use peng_robinson
  implicit none
  real(real64), allocatable :: input(:), output(:)
  real(real64)              :: T, Tc, Pc, w, V1, V2, Psat
  complex(real64)           :: roots(4)
  integer                   :: n, mode, i

  read *, n, mode, T, Tc, Pc, w
  allocate(input(1:n), output(1:n))
  do i=1,n
    read *, input(i)
  enddo

  call solvePfromTV(n, output, input, T, V1, V2, Psat, roots, Tc, Pc, w)

  print "(I0, 1X, I0, 4F12.5)", n, mode, T, Tc, Pc, w
  print "(3F12.5)", V1, V2, Psat
  print "(4('(', ES12.5, ',',1X, ES12.5, ')', 1X))", roots(1), roots(2), roots(3), roots(4)
  do i=1,n
    print "(2F12.5)", input(i), output(i)
  enddo

end program main