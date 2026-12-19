module pr_iterator
  use constants
  use pr_functions
  use cubicSolver
  implicit none
contains
  pure real(dp) function LeeKesler(Pc, Tr, omega) result(Psat)
    ! Laskee kylläisen höyryn höyrynpaineen Psat(T)
    ! Peng-Robinsonin kaasukohtaisista parametreista Pc, Tc ja ω
    ! Lähde: https://en.wikipedia.org/wiki/Lee%E2%80%93Kesler_method
    real(dp), intent(in) :: Pc, Tr, omega
    real(dp)             :: f0, f1
    f0 = 5.92714_dp-6.09648_dp/Tr-1.28862_dp*log(Tr)+0.169347_dp*Tr**6
    f1 = 15.2518_dp-15.6875_dp/Tr-13.4721_dp*log(Tr)+0.43577_dp*Tr**6
    Psat = Pc*exp(f0+omega*f1)
  end function LeeKesler
  
  pure subroutine iteratePR(P, T, V1, V2, roots, fluid, mode)
    ! Iteroidaan Peng-Robinsonin polynomia Z^3 - (1-B)Z^2 + (A-3B^2-2B)Z - (AB-B^2-B^3),
    ! jossa A = aP/(R^2T^2), B = bP/(RT), Z = VP/(RT),
    ! jotta löydetään sellaiset juuret Z1 ja Z2 ja fugasiteetit F1 ja F2, että F1 = F2. Tämä on tasapainotila
    ! Iteroidaan joko Psat(T) kun T on vakio tai Tsat(P) kun P on vakio. Tämä valitaan mode-argumentilla.
    integer, intent(in)     :: mode ! mode = 1 iteroidaan P; mode = 2 iteroidaan T
    type(fluidParam), intent(in):: fluid
    real(dp), intent(inout) :: P, T
    real(dp), intent(out)   :: V1, V2
    complex(dp), intent(out):: roots(4)
    real(dp)                :: roots_real(3)
    complex(dp)             :: m3, m2, m1, m0 ! PR-polynomin kertoimet
    real(dp)                :: aT, Ap, Bp ! PR:n iteraatiossa päivittyvät kertoimet
    real(dp)                :: Z1, Z2, F1, F2 ! Juuret ja fugasiteetit
    real(dp)                :: low, high ! Iterointirajat
    integer                 :: i, nroots

    select case (mode)
    case(1)
      ! Alkuarvaus LeeKeslerillä
      P = LeeKesler(fluid%Pc, T/fluid%Tc, fluid%omega)
      low = 0.0_dp
      high = fluid%Pc
    case(2)
      low = 0.0_dp
      high = fluid%Tc
      T = (high + low)/2.0_dp
    case default
      return
    end select

    Iteration: do i=1,1000
      aT = fluid%a_crit*(1.0_dp+fluid%kappa*(1.0_dp-sqrt(T/fluid%Tc)))**2
      Ap = aT*P / (R**2 * T**2)
      Bp = fluid%b_crit*P / (R*T)
      m3 = cmplx( 1.0_dp,                     0.0, kind=dp)
      m2 = cmplx( -(1.0_dp - Bp),             0.0, kind=dp)
      m1 = cmplx(Ap -3.0_dp*Bp**2 -2.0_dp*Bp, 0.0, kind=dp)
      m0 = cmplx( -(Ap*Bp - Bp**2 - Bp**3),   0.0, kind=dp)
      roots = cubic(m3,m2,m1,m0)

      call getPhysicalRoots(roots(1:3), roots_real, nroots, Bp)

      if (nroots > 1) then
        ! 2 tai 3 juurta, tarkistetaan fugasiteetit
        Z1 = roots_real(1)
        Z2 = roots_real(3)
        F1 = fugacity(P, Z1, Ap, Bp)
        F2 = fugacity(P, Z2, Ap, Bp)
        if (abs(F1 - F2) < fugTolerance) then
          V1 = Z1*R*T/P
          V2 = Z2*R*T/P
          exit
        endif
        select case (mode)
        case(1)
          P = (F1/F2)*P
        case(2)
          if (F1 < F2) low = T
          if (F1 >= F2) high = T
          T = (high + low)/2.0_dp
        end select
      elseif (nroots == 1) then
        ! Vain yksi juuri, mentiin kaksifaasialueen ulkopuolelle
        Z1 = roots_real(1)
        select case (mode)
        case(1)
          if (Z1 < Zc) high = P
          if (Z1 >= Zc) low = P
          P = (low+high)/2.0_dp
        case(2)
          if (Z1 < Zc) low = T
          if (Z1 >= Zc) high = T
          T = (high + low)/2.0_dp
        end select
      end if
    enddo Iteration
  end subroutine iteratePR
end module pr_iterator