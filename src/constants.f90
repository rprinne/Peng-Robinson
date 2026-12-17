module constants
  use iso_fortran_env
  implicit none
  integer, parameter  :: dp = real64
  
  type :: fluidParam
    real(dp)  :: Tc
    real(dp)  :: Pc
    real(dp)  :: omega
    real(dp)  :: a_crit
    real(dp)  :: b_crit
    real(dp)  :: kappa
  end type fluidParam

  real(dp), parameter :: fugTolerance = 1.0e-8_dp

  real(dp), parameter :: R = 8.31446261815324_dp
  real(dp), parameter :: Zc = 0.307401_dp
  ! CO2
  !real(dp), parameter :: Tc = 304.128_dp
  !real(dp), parameter :: Pc = 7.3773_dp
  !real(dp), parameter :: omega = 0.224_dp
end module constants