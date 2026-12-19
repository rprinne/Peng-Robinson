module cubicSolver
  use iso_fortran_env
  implicit none
contains
  pure function quad_real(a,b,c) result(quad)
    ! Ei käytössä. Korvattu funktilla quad
    real(real64) :: quad(2)
    real(real64), intent(in) :: a, b, c
    real(real64) :: delta, r
    if (b == 0 .and. c == 0) then
      quad(1) = 0
      quad(2) = 0
      return
    end if
    delta = b**2-4.0_real64*a*c
    r = 0.5_real64*(-b + sign(sqrt(delta), -b))
    quad(1) = r / a
    quad(2) = c / r
  end function quad_real

  pure function quad(a,b,c)
    ! Ratkaisee polynomin ax^2 + bx + c = 0, a =/= 0 juuret
    ! Kertoimet ja juuret ovat kompleksilukuja
    ! Jos c=0, niin polynomi on x(ax + b) ja juuret x1 = 0 ja x = -b/a,
    ! muussa tapauksessa käytetään 2. asteen ratkaisukaavaa:
    ! x = (-b ± s)/(2a), jossa s = sqrt(b^2 - 4ac)
    ! Reaalisessa tapauksessa ratkaistaan se kummassa -b ja ±s ovat samanmerkkiset.
    ! Kompleksilukuihin tämä yleistyy siten, että ratkaistaan se juuri, jossa
    ! Re(b* s) >= 0, jossa * komplekikonjugaattia:
    ! Re((a+bi)*(c+di)) = Re((a-bi)(c+di)) = ac+bd
    ! lähde: Kappale 5.6: NUMERICAL RECIPES: The Art of Scientific Computing
    ! Toinen juuri saadaan Vietan kaavalla:
    ! x1*x2 = c/a => x2 = c/(a*x1)
    ! https://en.wikipedia.org/wiki/Vieta%27s_formulas
    complex(real64), intent(in) :: a,b,c
    complex(real64)             :: quad(2)
    complex(real64)             :: s, r

    if (real(c)==0_real64 .and. aimag(c)==0_real64) then
      quad(1) = (0_real64,0_real64)
      quad(2) = -b/a
      return
    endif
    s = sqrt( b**2 - 4.0_real64*a*c )
    if (real(b)*real(s) + aimag(b)*aimag(s) >= 0.0_real64) then
      r = (-b+s)/(2.0_real64*a)
    else
      r = (-b-s)/(2.0_real64*a)
    end if
    quad(1) = r
    quad(2) = c/(a*r)
  end function quad

  pure function syndiv_real(a,b,c,d,p) result (syndiv)
    ! Ei käytössä, korvattu kompleksiversiolla sydiv
    implicit none
    real(real64) :: syndiv(4)
    real(real64), intent(in) :: a, b, c, d, p
    syndiv(1) = a
    syndiv(2) = b+p*syndiv(1)
    syndiv(3) = c+p*syndiv(2)
    syndiv(4) = d+p*syndiv(3)
  end function syndiv_real

  pure function syndiv(a,b,c,d,p)
    ! Polynomin P(x) = ax^3 + bx^2 + cx + d jako binomilla x-p,
    ! s.e. P(x) = (x-p)Q(x) + q, jossa Q(x) on toisen asteen polynomi
    ! Q(x) = αx^2 + βx + γ ja q on jakojäännös.
    ! Funktio palauttaa Q:n kertoimet ja jakojäännöksen:
    ! syndiv = (α, β, γ, q)
    ! Jos p on polynomin P(x) juuri, niin q = 0 (tekijälause)
    ! Lähde: https://en.wikipedia.org/wiki/Synthetic_division
    complex(real64), intent(in) :: a, b, c, d, p
    complex(real64)             :: syndiv(4)
    syndiv(1) = a
    syndiv(2) = b+p*syndiv(1)
    syndiv(3) = c+p*syndiv(2)
    syndiv(4) = d+p*syndiv(3)
  end function syndiv

  pure function cubic(a,b,c,d)
    ! Ratkaisee polynomin P(x) = ax^3 + bx^2 + cx + d juuret
    ! Etsitään ensimmäinen juuri r1 Newtonin-Rhapsonin iteraatiolla
    ! Tämän jälkeen voidaan esittää P(x) = (x-r1)Q(x),
    ! jossa Q(x) = αx^2 + βx + γ saadaan funktolla syndiv.
    ! Loput kaksi juurta saadaan funktiolla quad polynomista Q(x)
    ! Funktio palauttaa juuret r1, r2, r3 sekä jakojäännöksen
    integer(int16), parameter   :: iterMax = 10000
    complex(real64), intent(in) :: a, b, c, d
    complex(real64)             :: cubic(4)
    complex(real64)             :: x, f, df, qcoefs(4), qroots(2)
    integer(int16)              :: i

    ! Aloitetaan iteraatio pisteestä (0, 0.1i)
    x = (0.0_real64, 0.1_real64)
    iterateFirstRoot: do i=1, iterMax
      f = ((a*x + b)*x + c)*x + d
      df = (3.0_real64*a*x + 2.0_real64*b)*x + c

      x = x - f/df
      if (abs( ((a*x+b)*x + c)*x +d ) < 1.0e-25_real64) then
        exit iterateFirstRoot
      end if
    enddo iterateFirstRoot

    ! 3. asteen polynomin synteettinen jako ja näin saatavan 2. asteen
    ! polynomin juurien haku
    qcoefs = syndiv(a,b,c,d,x)
    qroots = quad(qcoefs(1), qcoefs(2), qcoefs(3))
    cubic(1) = x
    cubic(2:3) = qroots(1:2)
    cubic(4) = qcoefs(4)
  end function cubic
end module cubicSolver

!program test
!  ! Moduulin funktioiden testaukseen
!  use iso_fortran_env
!  use cubicSolver
!  implicit none
!  complex(real64) :: a,b,c,d,x
!  complex(real64) :: p(4)
!  integer         :: i
!  read *, a, b, c, d
!  p = cubic(a,b,c,d)
!  print *, p
!  do i=1,3
!    x = p(i)
!    print *, ((a*x+b)*x + c)*x +d
!  enddo
!end program test