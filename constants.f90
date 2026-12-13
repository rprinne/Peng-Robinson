module constants
  use iso_fortran_env
  implicit none
  integer, parameter  :: dp = real64
  real(dp), parameter :: sqr2plus1 = sqrt(2.0_dp)+1.0_dp
  real(dp), parameter :: sqr2minus1 = sqrt(2.0_dp)-1.0_dp
  real(dp), parameter :: twosqr2 = 2.0_dp*sqrt(2.0_dp)
  real(dp), parameter :: R = 8.31446261815324_dp
  real(dp), parameter :: Zc = 0.307401_dp
  ! CO2
  !real(dp), parameter :: Tc = 304.128_dp
  !real(dp), parameter :: Pc = 7.3773_dp
  !real(dp), parameter :: omega = 0.224_dp
end module constants