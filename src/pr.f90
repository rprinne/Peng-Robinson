module peng_robinson
  use constants
  use pr_iterator
  implicit none
contains
    ! P paine (Mpa), T lämpötila (K), V moolitilavuus (cm^3/mol)
    ! Psat(T) (Mpa) kylläisen höyryn höyrynpaine, lämpötilan funktio
    ! Tsat(P) (Mpa) lämpötila jossa P = Psat
    ! Tc, Pc, omega, kriittinen lämpötila ja paine sekä asentrisuuskerroin
    ! a_crit, b_crit, aT, kappa Peng-Robinsonin yhtälön parametreja
    !
    ! Peng-Robinsonin yhtälö:
    ! P = RT/(V-b_ctit) - aT/(V^2 + abV -b^2)
    ! Polynomimuoto
    ! Z^3 - (1-B)Z^2 + (A-3B^2-2B)Z - (AB-B^2-B^3) = 0,
    ! jossa A = aP/(R^2T^2), B = bP/(RT), Z = VP/(RT)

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

  subroutine solvePfromTV(n, Ppoints, Vpoints, T, V1, V2, Psat, roots, Tc, Pc, omega)
    ! Ratkaistaan (T, V) -> P
    ! 
    ! Jos Tc < T, isotermi on monotonisesti vähenevä ja P saadaan T-isotermin pisteestä (V, P)
    ! Töllöin vain yksi faasi on mahdollinen: ylikriittinen jos Pc < P ja tiivistymätön kaasu jos P < Pc
    ! Jos T < Tc, niin useampi faasi on mahdollien. Ratkaistaan PR-polynomiyhtälöstä juuret:
    ! 1 juuri => vain yksi faasi mahdollinen, P saadaan T-isotermin pisteestä (V, P)
    ! 2 juurta => kaksi juurta yhdistyy spinodaalilla, käsitellään kuten 3 juurta
    ! 3 juurta => kaksi mahdollista faasia kun V \in [V1, V2], niin P = Psat
    real(dp), intent(in)    :: T, Tc, Pc, omega, Vpoints(:)
    real(dp), intent(out)   :: Ppoints(:), V1, V2, Psat
    complex(dp),intent(out) :: roots(4)
    integer, intent(in)     :: n
    integer                 :: i
    real(dp)                :: T_copy, aT, V
    type(fluidParam)        :: fluid

    call createFluid(fluid, Tc, Pc, omega)
    aT = fluid%a_crit*(1.0_dp+fluid%kappa*(1.0_dp-sqrt(T/fluid%Tc)))**2

    if (T < Tc) then
      T_copy = T
      call iteratePR(Psat, T_copy, V1, V2, roots, fluid, 1)
    else
      roots = (0.0_dp, 0.0_dp)
      V1 = -1.0_dp
      V2 = -1.0_dp
      Psat = -1.0_dp
    endif
    do i=1,n
      V = vpoints(i)
      Ppoints(i) = R*T/(V-fluid%b_crit) - aT/(V**2 + 2.0_dp*fluid%b_crit*V - fluid%b_crit**2)
    enddo
  end subroutine solvePfromTV

  pure subroutine solveVfromPT(P, V, T, V1, V2, roots, Tc, Pc, omega)
    ! Ratkaistaan (P, T) -> V
    ! Ratkaistaan juuret Z^3 - (1-B)Z^2 + (A-3B^2-2B)Z - (AB-B^2-B^3) = 0
    ! 1 juuri => vain yksi faasi mahdollinen, lasketaav V1 = ZRT/P
    ! 2 juurta => kaksi juurta yhdistyy spinodaalilla, käsitellään kuten 3 juurta
    ! 3 juurta => kaksi mahdollista faasia, keskijuuri epävakaa, lasketaan fugasiteetit
    ! Jos F1 = F2, niin neste ja kaasu ovat tasapainossa.
    ! Tällöin Psat = P ja V \in [V1, V2]. V:llä ei yksiselitteistä ratkaisua, joten palautetaan V = -1 ja V1 ja V2.
    ! Jos F1 =/= F2, niin vakaa faasi on se kumman fugasiteetti on pienempi
    ! valitaan siis V = arg min{F(V1), F(V2)}
    real(dp), intent(in)    :: P, T, Tc, Pc, omega
    real(dp), intent(out)   :: V, V1, V2
    complex(dp),intent(out) :: roots(4)
    complex(dp)             :: m3, m2, m1, m0
    real(dp)                :: aT, Ap, Bp, Z1, Z2, F1, F2
    real(dp)                :: roots_real(3)
    integer                 :: nroots
    type(fluidParam)        :: fluid

    call createFluid(fluid, Tc, Pc, omega)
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
      ! Ratkaistaan fugasiteeteilla V \in {V1, V2, [V1, V2]}
      Z1 = roots_real(1)
      Z2 = roots_real(3)
      V1 = Z1*R*T/P
      V2 = Z2*R*T/P
      F1 = fugacity(P, Z1, Ap, Bp)
      F2 = fugacity(P, Z2, Ap, Bp)
      if (abs(F1-F2)<fugTolerance) then
        V = -1.0_dp
      else
        if (F1 < F2) V = V1
        if (F1 >= F2) V = V2
      endif

    elseif (nroots == 1) then
      ! Jos vain yksi juuri, niin V = ZRT/P yksikäsitteisesti
      ! V1 = V2 = Psat = -1
      Z1 = roots_real(1)
      V = Z1*R*T/P
      V1 = -1.0_dp
      V2 = -1.0_dp
    endif
  end subroutine solveVfromPT

  subroutine solveTfromPV(P, V, T, V1, V2, Tc, Pc, omega)
    ! Ratkaistaan (P, V) -> T
    ! Jos Pc < P, niin isotermit ovat aidosti monotonisia, joten T saadaan ratkaistua suoraan
    ! Peng-Robinsonin yhtälöstä. Tämä täytyy kuitenkin ratkaista iteroimalla, koska T:tä ei voi ratkaista
    ! analyyttisesti. Käytetään tässä yksinkertaista puolitusta, jossa 0 < 0 < 100*PV/R
    ! Jos P < Pc, niin useampi faasi mahdollinen.
    ! Ratkaistaan kyllästymislämpötila Tsat, eli se lämpötila, jossa annettu paine P = Psat.
    ! Ratkaistaan samalla myös V1, V2, ja jos annettu V \in [V1, V2], niin T = Tsat.
    ! Jos V \not\in [V1, V2], niin piste on yhden faasin alueella.
    ! Tällöin T saadaan ratkaisemalla Peng-Robinsonin yhtälö samoin jos Pc < P
    real(dp), intent(in)    :: P, V, Tc, Pc, omega
    real(dp), intent(out)   :: T, V1, V2
    complex(dp)             :: roots(4)
    integer                 :: i
    real(dp)                :: aT
    real(dp)                :: P_copy, f, T_low, T_high, Tsat
    type(fluidParam)        :: fluid

    call createFluid(fluid, Tc, Pc, omega)

    V1 = -1.0_dp
    V2 = -1.0_dp
    Tsat = -1.0_dp
    if (P<Pc) then
      P_copy = P
      call iteratePR(P_copy, Tsat, V1, V2, roots, fluid, 2)
      if (V1 <= V .and. V <= V2) then
        T = Tsat
        return
      end if
    endif

    T_low = 0.0_dp
    T_high = 100.0_dp*P*V/R
    iterateT: do i=1,1000
      T = (T_low + T_high)/2.0_dp
      aT = fluid%a_crit*(1.0_dp+fluid%kappa*(1.0_dp-sqrt(T/Tc)))**2
      f = R*T/(V-fluid%b_crit) - aT/(V**2 + 2.0_dp*fluid%b_crit*V - fluid%b_crit**2) - P
      if (abs(f) < 1.0E-12_dp) exit iterateT
      if (f < 0.0_dp) T_low = T
      if (f >= 0.0_dp) T_high = T
      if (T_high - T_low < 1.0E-12_dp) exit iterateT
    enddo iterateT
  end subroutine solveTfromPV
end module peng_robinson