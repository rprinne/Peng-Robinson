program pr
  use iso_fortran_env
  use cubicSolver
  use constants
  implicit none
  integer :: i
  complex(dp) :: m3, m2, m1, m0
  complex(dp) :: roots(4)
  real(dp) :: a_crit, b_crit, aT, kappa, T, P, Ap, Bp, v
  real(dp) :: roots_real(3), Vpoints(361), Tpoints(361)

  read *, Vpoints
  T = 284.019_dp
  P = 4.6_dp
  a_crit = 0.45724_dp*R**2*Tc**2/Pc
  b_crit = 0.0778_dp*R*Tc/Pc
  kappa = 0.37464_dp+1.54226_dp*omega-0.26992_dp*omega**2
  aT = a_crit*(1+kappa*(1.0_dp-sqrt(T/Tc)))**2
  Ap = aT*P / (R**2 * T**2)
  Bp = b_crit*P / (R*T)

  m3 = cmplx(1.0_dp, 0.0, kind=dp)
  m2 = cmplx(-(1.0_dp-Bp), 0.0, kind=dp)
  m1 = cmplx(Ap-3.0_dp*Bp**2-2.0_dp*Bp, 0.0, kind=dp)
  m0 = cmplx(-(Ap*Bp-Bp**2-Bp**3), 0.0, kind=dp)
  roots = cubic(m3,m2,m1,m0)

  do i=1,3
    if (aimag(roots(i)) < 1.0e-15_dp) then
      roots_real(i) = real(roots(i))
    else
      roots_real(i) = 0.0_dp
    end if
  end do

  do i=1,361
    v = vpoints(i)
    tpoints(i) = R*T/(v-b_crit) - aT/(v**2+2.0_dp*b_crit*v-b_crit**2)
    print '(F0.5)',  tpoints(i)
  enddo
  
end program pr