module constants
  use iso_fortran_env
  implicit none
  integer, parameter :: dp = real64
  real(dp), parameter :: R = 8.31446261815324_dp
  real(dp), parameter :: Tc = 304.128_dp
  real(dp), parameter :: Pc = 7.3773_dp
  real(dp), parameter :: omega = 0.224_dp
end module constants