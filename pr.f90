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
  
  pure subroutine getPhysicalRoots(cmplxroots, realroots, n, root_min)
    ! Valitaan juurista fysikaalisesti mielekkään: reaaliset ja kerrointa B suuremmat
    ! Aliohjelma valitsee 3. asteen polynomin juurista reaaliset ja suuremmat kuin root_min
    ! complxroots = vektori, joka sisältää polynomin kaikki juuret kompleksilukuina
    ! realroots = vain reaaliset ja suuremmat kuin root_min juuret, suuruusjärjestyksessä, muut nollia
    ! n = reaalisten ja positiivisten juurien lukumäärä
    real(dp), parameter      :: minImag = 1.0e-15_dp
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
  end subroutine getPhysicalRoots
  
  pure subroutine iteratePsat(T, Pc, b_crit, aT, V1, V2, roots, Psat)
    ! Tarkennetaan saturaatiohöyrynpainetta Psat iteroimalla
    ! Ratkaistaa Peng-Robinsonin polynomin Z^3 - (1-B)Z^2 + (A-3B^2-2B)Z - (AB-B^2-B^3) juuret,
    ! jossa A = aP/(R^2T^2), B = bP/(RT), Z = VP/(RT)
    ! Juurista Z1 ja Z2 saadaan fugasiteetit F1 ja F2. Tasapainotilassa F1 = F2
    real(dp), intent(in)    :: T, Pc, b_crit, aT
    real(dp), intent(inout) :: Psat
    real(dp), intent(out)   :: V1, V2
    complex(dp), intent(out):: roots(4)
    integer                 :: i, nroots
    complex(dp)             :: m3, m2, m1, m0
    real(dp)                :: P_low, P_high, Ap, Bp, Z1, Z2, F1, F2
    real(dp)                :: roots_real(3)

    P_low = 0.0_dp
    P_high = Pc
    PsatIteration: do i=1,1000
      Ap = aT*Psat / (R**2 * T**2)
      Bp = b_crit*Psat / (R*T)
      m3 = cmplx( 1.0_dp,                     0.0, kind=dp)
      m2 = cmplx( -(1.0_dp - Bp),             0.0, kind=dp)
      m1 = cmplx(Ap -3.0_dp*Bp**2 -2.0_dp*Bp, 0.0, kind=dp)
      m0 = cmplx( -(Ap*Bp - Bp**2 - Bp**3),   0.0, kind=dp)
      roots = cubic(m3,m2,m1,m0)

      call getPhysicalRoots(roots(1:3), roots_real, nroots, Bp)

      numberOfRoots: select case (nroots) 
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
          P_low = Psat
          Psat = (P_low+P_high)/2.0_dp
        else
          P_high = Psat
          Psat = (P_low+P_high)/2.0_dp
        endif
      case default
        V1 = -1.0_dp
        V2 = -1.0_dp
        exit
      end select numberOfRoots
    enddo PsatIteration

    if (nroots==3 .or. nroots==2) then
      Psat = R*T/(V1-b_crit) - aT/(V1**2+2.0_dp*b_crit*V1-b_crit**2)
    else
      Psat = -1.0_dp
    endif
  end subroutine iteratePsat
  
  pure subroutine solvePfromTV(n, Ppoints, Vpoints, T, V1, V2, Psat, roots, Tc, Pc, omega)
    ! Ratkaistaan paine P kun lämpötila T ja V on annettu
    ! tulos sisältää (P, V1, V2, Psat)
    ! P paine Mpa, T lämpötila K, V moolitilavuus cm^3/mol
    ! a_crit, b_crit, aT ovat Peng-Robinsonin yhtälön parametreja
    ! Jos P on kriittisen pisteen alapuolella, ratkaistaan myös Peng-Robinsonin
    ! polynomiyhtälön juuret: Z^3 - (1-B)Z^2 + (A-3B^2-2B)Z - (AB-B^2-B^3) = 0
    ! Juurista saadaan neste- ja kaasufaasien rajapisteet (V1, Psat) ja (V2, Psat)
    real(dp), intent(in)  :: T, Tc, Pc, omega, Vpoints(:)
    real(dp), intent(out) :: Ppoints(:), V1, V2, Psat
    complex(dp), intent(out):: roots(4)
    integer, intent(in)   :: n
    integer               :: i
    real(dp)              :: a_crit, b_crit, aT, kappa, V

    a_crit = 0.45724_dp*R**2*Tc**2/Pc
    b_crit = 0.0778_dp*R*Tc/Pc
    kappa = 0.37464_dp+1.54226_dp*omega-0.26992_dp*omega**2
    aT = a_crit*(1.0_dp+kappa*(1.0_dp-sqrt(T/Tc)))**2

    if (T < Tc) then
      Psat = LeeKesler(Pc, T/Tc, omega)
      call iteratePsat(T, Pc, b_crit, aT, V1, V2, roots, Psat)
    else
      roots = (0.0_dp, 0.0_dp)
      V1 = -1.0_dp
      V2 = -1.0_dp
      Psat = -1.0_dp
    endif
    do i=1,n
      V = vpoints(i)
      Ppoints(i) = R*T/(V-b_crit) - aT/(V**2 + 2.0_dp*b_crit*V - b_crit**2)
    enddo
  end subroutine solvePfromTV

  pure subroutine solveVfromPT(P, T, V1, V2, roots, Tc, Pc, omega)
    real(dp), intent(in)    :: P, T, Tc, Pc, omega
    real(dp), intent(out)   :: V1, V2
    complex(dp), intent(out):: roots(4)
    integer                 :: nroots
    complex(dp)             :: m3, m2, m1, m0
    real(dp)                :: aT, a_crit, b_crit, kappa, Ap, Bp, Z1, Z2
    real(dp)                :: roots_real(3)

    a_crit = 0.45724_dp*R**2*Tc**2/Pc
    b_crit = 0.0778_dp*R*Tc/Pc
    kappa = 0.37464_dp+1.54226_dp*omega-0.26992_dp*omega**2
    aT = a_crit*(1.0_dp+kappa*(1.0_dp-sqrt(T/Tc)))**2
    
    Ap = aT*P / (R**2 * T**2)
    Bp = b_crit*P / (R*T)
    m3 = cmplx( 1.0_dp,                     0.0, kind=dp)
    m2 = cmplx( -(1.0_dp - Bp),             0.0, kind=dp)
    m1 = cmplx(Ap -3.0_dp*Bp**2 -2.0_dp*Bp, 0.0, kind=dp)
    m0 = cmplx( -(Ap*Bp - Bp**2 - Bp**3),   0.0, kind=dp)
    roots = cubic(m3,m2,m1,m0)

    call getPhysicalRoots(roots(1:3), roots_real, nroots, Bp)
    if (nroots == 3) then
      Z1 = roots_real(1)
      Z2 = roots_real(3)
    elseif (nroots == 2) then
      Z1 = roots_real(1)
      Z2 = roots_real(2)
    else
      Z1 = roots_real(1)
      Z2 = Z1
    endif
    V1 = Z1*R*T/P
    V2 = Z2*R*T/P
  end subroutine solveVfromPT

  pure subroutine solveTfromPV(P, V, T, Tc, Pc, omega)
    real(dp), intent(in)    :: P, V, Tc, Pc, omega
    real(dp), intent(out)   :: T
    integer                 :: i
    real(dp)                :: aT, a_crit, b_crit, kappa
    real(dp)                :: f, T_low, T_high

    a_crit = 0.45724_dp*R**2*Tc**2/Pc
    b_crit = 0.0778_dp*R*Tc/Pc
    kappa = 0.37464_dp+1.54226_dp*omega-0.26992_dp*omega**2

    T_low = 0.0_dp
    T_high = 100.0_dp*P*V/R
    iterateT: do i=1,1000
      T = (T_low + T_high)/2.0_dp
      aT = a_crit*(1.0_dp+kappa*(1.0_dp-sqrt(T/Tc)))**2
      f = R*T/(V-b_crit) - aT/(V**2 + 2.0_dp*b_crit*V - b_crit**2) - P
      if (abs(f) < 1.0E-12_dp) then
        exit iterateT
      else
        if (f < 0.0_dp) then
          T_low = T
        else
          T_high = T
        endif
        if (T_high - T_low < 1.0E-12_dp) then
          exit iterateT
        endif
      endif
    enddo iterateT
  end subroutine solveTfromPV
end module peng_robinson

! program testV
!   use peng_robinson
!   implicit none
!   real(dp)  :: P, T, V1, V2, Tc, Pc, omega
!   complex(dp):: roots(4)

!   read *, P, T, Tc, Pc, omega
!   call solveVfromPT(P, T, V1, V2, roots, Tc, Pc, omega)
!   print *, P, T, V1, V2
!   print *, roots
! end program testV

! program testT
!   use peng_robinson
!   implicit none
!   real(dp)  :: P, T, V, Tc, Pc, omega

!   read *, P, V, Tc, Pc, omega
!   call solveTfromPV(P, V, T, Tc, Pc, omega)
!   print *, P, V, T

! end program testT