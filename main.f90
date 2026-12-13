program main
  use iso_fortran_env, only: real64
  use peng_robinson
  implicit none
  integer, parameter        :: isotherm = 1
  integer, parameter        :: PfromTV = 2
  integer, parameter        :: VfromPT = 3
  integer, parameter        :: TfromPV = 4
  real(real64), allocatable :: input(:), output(:)
  real(real64)              :: T,V,P, Tc, Pc, omega, V1, V2, Psat
  complex(real64)           :: roots(4)
  integer                   :: n, mode, i

  print *, "mode: 1=isotermit, 2= P from (V,T), 3= V from (T,P), 4=T from (P,V)"
  read *, mode
  select case (mode)
  case (isotherm)
    read *, n, T, Tc, Pc, omega
    allocate(input(1:n), output(1:n))
    do i=1,n
      read *, input(i)
    enddo
    call solvePfromTV(n, output, input, T, V1, V2, Psat, roots, Tc, Pc, omega)
    print "(I0, 4F12.5)", n, T, Tc, Pc, omega
    print "(3F12.5)", V1, V2, Psat
    print "(4('(', ES12.5, ',',1X, ES12.5, ')', 1X))", roots(1), roots(2), roots(3), roots(4)
    do i=1,n
      print "(2F12.5)", input(i), output(i)
    enddo

  case (PfromTV)
    allocate(input(1:1), output(1:1))
    read *, T, V, Tc, Pc, omega
    input(1) = V
    call solvePfromTV(1, output, input, T, V1, V2, Psat, roots, Tc, Pc, omega)
    if (V1 > 0.0_dp .and. V2 > 0.0_dp .and. V > V1 .and. V < V2) then
      P = Psat
    else
      P = output(1)
    endif
    print "(3F12.5)", P, V, T
    print "(4F20.5)", V1, V2, Psat, output(1)
    print "(4('(', ES12.5, ',',1X, ES12.5, ')', 1X))", roots
  
  case (VfromPT)
    read *, P, T, Tc, Pc, omega
    call solveVfromPT(P, T, V1, V2, roots, Tc, Pc, omega)
    print *, P, T, V1, V2
    print "(4('(', ES12.5, ',',1X, ES12.5, ')', 1X))", roots
  
  case (TfromPV)
    read *, P, V, Tc, Pc, omega
    call solveTfromPV(P, V, T, Tc, Pc, omega)
    print *, P, V, T
  end select
  
end program main