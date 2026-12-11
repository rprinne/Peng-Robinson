module peng_robinson
  use cubicSolver
  use constants
  implicit none
contains

  pure real(dp) function LeeKesler(Pc, Tr, omega) result(Psat)
    ! Laskee kylläisen höyryn höyrynpaineen Psat
    ! kriittisestä paineesta Pc, redusoidusta lämpötilasta Tr = T/Tc
    ! ja asentrisesta tekijästä omega
    ! Lähde: https://en.wikipedia.org/wiki/Lee%E2%80%93Kesler_method
    real(dp), intent(in) :: Pc, Tr, omega
    real(dp)             :: f0, f1
    f0 = 5.92714_dp-6.09648_dp/Tr-1.28862_dp*log(Tr)+0.169347_dp*Tr**6
    f1 = 15.2518_dp-15.6875_dp/Tr-13.4721_dp*log(Tr)+0.43577_dp*Tr**6
    Psat = Pc*exp(f0+omega*f1)
  end function LeeKesler
  
  pure subroutine getRealPositiveRoots(cmplxroots, realroots, n)
    ! Aliohjelma valitsee 3. asteen polynomin juurista reaaliset ja positiiviset
    ! complxroots = vektori, joka sisältää polynomin kaikki juuret kompleksilukuina
    ! realroots = vain reaaliset ja positiiviset juuret, suuruusjärjestyksessä, muut nollia
    ! n = reaalisten ja positiivisten juurien lukumäärä
    real(dp), parameter      :: minImag = 1.0e-15_dp
    complex(dp), intent(in)  :: cmplxroots(3)
    integer, intent(out)     :: n
    real(dp), intent(out)    :: realroots(3)
    real(dp)                 :: minReal, maxReal, midReal
    logical                  :: realRootMask(3)
    integer                  :: minlocreal, maxlocreal

    realRootMask = abs(aimag(cmplxroots)) < minImag .and. real(cmplxroots) > 0.0_dp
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
      realroots(2) = maxReal
      realroots(3) = 0.0_dp
    case (1)
      minReal = realroots(minlocreal)
      realroots(1) = minReal
      realroots(2) = 0.0_dp
      realroots(3) = 0.0_dp
    case (0)
      realroots = 0.0_dp
    end select
  end subroutine getRealPositiveRoots
  
  pure subroutine iteratePsat(T, V1, V2, Psat)
    ! Ratkaistaan saturaatiohöyrynpaine Psat iteroimalla
    ! Iteraation alkuarvo Psat_1 saadaan Lee-Keslerin yhtälöstä
    ! Ratkaistaa Peng-Robinsonin polynomin Z^3 - (1-B)Z^2 + (A-3B^2-2B)Z - (AB-B^2-B^3) juuret
    ! F1, F2 ovat fugasiteetit. Tasapainotilassa F1 = F2
    real(dp), intent(in)  :: T
    real(dp), intent(out) :: V1, V2, Psat
    integer               :: i, nroots
    complex(dp)           :: m3, m2, m1, m0
    complex(dp)           :: roots(4)
    real(dp)              :: a_crit, b_crit, aT, kappa, Phigh, Plow, Ap, Bp, Z1, Z2, F1, F2
    real(dp)              :: roots_real(3)

    a_crit = 0.45724_dp*R**2*Tc**2/Pc
    b_crit = 0.0778_dp*R*Tc/Pc
    kappa = 0.37464_dp+1.54226_dp*omega-0.26992_dp*omega**2
    aT = a_crit*(1+kappa*(1.0_dp-sqrt(T/Tc)))**2

    Psat = LeeKesler(Pc, T/Tc, omega)
    Plow = 0.0_dp
    Phigh = Pc

    PsatIteration: do i=1,1000
      Ap = aT*Psat / (R**2 * T**2)
      Bp = b_crit*Psat / (R*T)
      m3 = cmplx(1.0_dp, 0.0, kind=dp)
      m2 = cmplx(-(1.0_dp-Bp), 0.0, kind=dp)
      m1 = cmplx(Ap-3.0_dp*Bp**2-2.0_dp*Bp, 0.0, kind=dp)
      m0 = cmplx(-(Ap*Bp-Bp**2-Bp**3), 0.0, kind=dp)
      roots = cubic(m3,m2,m1,m0)

      call getRealPositiveRoots(roots, roots_real, nroots)

      rootcases: select case (nroots) 
      case (3)
        Z1 = roots_real(1)
        Z2 = roots_real(3)
        F1 = Psat*exp(Z1 - 1.0_dp - log(Z1-Bp) - Ap/(twosqr2*Bp) * log((Z1 + sqr2plus1*Bp)/(Z1-sqr2minus1*Bp)))
        F2 = Psat*exp(Z2 - 1.0_dp - log(Z2-Bp) - Ap/(twosqr2*Bp) * log((Z2 + sqr2plus1*Bp)/(Z2-sqr2minus1*Bp)))
        if (abs(F1 - F2) < 1.0e-8) then
          V1 = Z1*R*T/Psat
          V2 = Z2*R*T/Psat
          exit
        else
          Psat = (F1/F2)*Psat
        endif
      case (2)
        V1 = roots_real(1)*R*T/Psat
        V2 = roots_real(2)*R*T/Psat
        exit
      case (1)
        Z1 = roots_real(1)
        if (Z1 < Zc) then
          Plow = Psat
          Psat = (Plow+Phigh)/2.0_dp
        else
          Phigh = Psat
          Psat = (Plow+Phigh)/2.0_dp
        endif
      case default
        V1 = -1.0_dp
        V2 = -1.0_dp
        exit
      end select rootcases
    enddo PsatIteration

    if (nroots==3 .or. nroots==2) then
      Psat = R*T/(V1-b_crit) - aT/(V1**2+2.0_dp*b_crit*V1-b_crit**2)
    else
      Psat = -1.0_dp
    endif
  end subroutine iteratePsat
  
  subroutine solvePfromTV(n, T, Vpoints, res)
    ! Ratkaistaan paine P kun lämpötila T ja V on annettu
    ! tulos res(6) sisältää (P, V, T, V1, V2, Psat)
    ! P paine Mpa, T lämpötila K, V moolitilavuus cm^3/mol
    ! a_crit, b_crit, aT ovat Peng-Robinsonin yhtälön parametreja
    ! Jos P on kriittisen pisteen alapuolella, ratkaistaan myös Peng-Robinsonin
    ! polynomiyhtälön juuret: Z^3 - (1-B)Z^2 + (A-3B^2-2B)Z - (AB-B^2-B^3) = 0
    ! Juurista saadaan neste- ja kaasufaasien rajapisteet (V1, Psat) ja (V2, Psat)
    real(dp), intent(in)  :: Vpoints(:)
    real(dp), intent(out) :: res(:,:)
    real(dp), intent(in)  :: T
    integer, intent(in)   :: n
    integer               :: i
    real(dp)              :: a_crit, b_crit, aT, kappa, Psat, V, V1, V2

    a_crit = 0.45724_dp*R**2*Tc**2/Pc
    b_crit = 0.0778_dp*R*Tc/Pc
    kappa = 0.37464_dp+1.54226_dp*omega-0.26992_dp*omega**2
    aT = a_crit*(1+kappa*(1.0_dp-sqrt(T/Tc)))**2
    !T = 284.019_dp
    V1 = -1.0_dp
    V2 = -1.0_dp
    Psat = -1.0_dp
    if (T < Tc) then
      call iteratePsat(T, V1, V2, Psat)
    endif
    result: do i=1,n
      V = vpoints(i)
      res(1,i) = R*T/(V-b_crit) - aT/(V**2 +2.0_dp*b_crit*V- b_crit**2)
      res(2,i) = V
      res(3,i) = T
      res(4,i) = V1
      res(5,i) = V2
      res(6,i) = Psat
    enddo result
  end subroutine solvePfromTV
  
end module peng_robinson