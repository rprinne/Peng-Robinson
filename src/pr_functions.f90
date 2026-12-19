module pr_functions
  use constants
  implicit none
contains
  pure subroutine createFluid(fluid, Tc, Pc, omega)
    ! Siistitään koodia ja pakataan nämä muuttujat yhteen
    real(dp), intent(in)          :: Tc, Pc, omega
    type(fluidParam), intent(out) :: fluid
    fluid%Tc = Tc
    fluid%Pc = Pc
    fluid%omega = omega
    fluid%a_crit = 0.45724_dp*R**2*Tc**2/Pc
    fluid%b_crit = 0.0778_dp*R*Tc/Pc
    fluid%kappa = 0.37464_dp+1.54226_dp*omega-0.26992_dp*omega**2
  end subroutine

  pure real(dp) function fugacity(P, Z, A, B) result(F)
    ! Fugasiteettikaava
    real(dp), parameter :: sqr2plus1 = sqrt(2.0_dp)+1.0_dp
    real(dp), parameter :: sqr2minus1 = sqrt(2.0_dp)-1.0_dp
    real(dp), parameter :: twosqr2 = 2.0_dp*sqrt(2.0_dp)
    real(dp), intent(in) :: P, Z, A, B
    F = P*exp(Z - 1.0_dp - log(Z-B) - &
        A/(twosqr2*B) * log((Z + sqr2plus1*B)/(Z-sqr2minus1*B)))
  end function fugacity

  pure subroutine getPhysicalRoots(cmplxroots, realroots, n, root_min)
    ! Valitaan kompleksisista juurista reaaliset ja fysikaalisesti mahdolliset:
    ! Fysikaalisille juurille pätee: V > b > 0 => VP/(RT) > bP/(RT) => Z > B > 0
    ! cmplxroots = vektori, joka sisältää polynomin kaikki juuret kompleksilukuina
    ! realroots = reaaliset ja suuremmat kuin root_min, suuruusjärjestyksessä, muut nollia
    ! n = fysikaalisten juurten lukumäärä, n \in {0, 1, 2, 3}
    ! Reaalikertoimisella 3. asteen polynomilla on vähintään yksi reaalijuuri, joten n ei pitäisi olla koskaan nolla
    real(dp), parameter :: minImag = 1.0e-14_dp
    complex(dp), intent(in)  :: cmplxroots(3)
    real(dp), intent(in)     :: root_min
    integer, intent(out)     :: n
    real(dp), intent(out)    :: realroots(3)
    real(dp)                 :: minReal, maxReal, midReal
    logical                  :: realRootMask(3)
    integer                  :: minlocreal, maxlocreal

    realRootMask = abs(aimag(cmplxroots)) < minImag .and. real(cmplxroots) > root_min
    n = count(realRootMask)

    realroots = real(cmplxroots)
    minlocreal = minloc(realroots, dim=1, mask=realRootMask)
    maxlocreal = maxloc(realroots, dim=1, mask=realRootMask, back=.true.)
    
    select case (n)
    case (3)
      minReal = realroots(minlocreal)
      midReal = realroots(6-minlocreal-maxlocreal)
      maxReal = realroots(maxlocreal)
      realroots(1) = minReal
      realroots(2) = midReal
      realroots(3) = maxReal
    case (2)
      minReal = realroots(minlocreal)
      maxReal = realroots(maxlocreal)
      realroots(1) = minReal
      realroots(2) = 0.0_dp
      realroots(3) = maxReal
    case (1)
      minReal = realroots(minlocreal)
      realroots(1) = minReal
      realroots(2) = 0.0_dp
      realroots(3) = 0.0_dp
    case (0)
      realroots = 0.0_dp
    end select
  end subroutine getPhysicalRoots
end module pr_functions