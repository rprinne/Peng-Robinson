module cubicSolver
  use iso_fortran_env
  implicit none
contains
  pure function quad_real(a,b,c) result(quad)
    real(real64) :: quad(2)
    real(real64), intent(in) :: a, b, c
    real(real64) :: delta, q
    if (b == 0 .and. c == 0) then
      quad(1) = 0
      quad(2) = 0
      return
    end if
    delta = b**2-4.0_real64*a*c
    q = 0.5_real64*(-b + sign(sqrt(delta), -b))
    quad(1) = q / a
    quad(2) = c / q
  end function quad_real

  pure function quad(a,b,c)
    complex(real64) :: quad(2)
    complex(real64), intent(in) :: a, b, c
    complex(real64) :: delta, s, q

    delta = b**2-4.0_real64*a*c
    s = sqrt(delta)
    if (real(b)*real(s) + aimag(b)*aimag(s) >= 0.0_real64) then
      q = -0.5_real64*(b+s)
    else
      q = -0.5_real64*(b-s)
    end if
    quad(1) = q / a
    quad(2) = c / q
  end function quad

  pure function syndiv_real(a,b,c,d,q) result (syndiv)
    implicit none
    real(real64) :: syndiv(4)
    real(real64), intent(in) :: a, b, c, d, q
    syndiv(1) = a
    syndiv(2) = b+q*syndiv(1)
    syndiv(3) = c+q*syndiv(2)
    syndiv(4) = d+q*syndiv(3)
  end function syndiv_real

  pure function syndiv(a,b,c,d,q)
    complex(real64) :: syndiv(4)
    complex(real64), intent(in) :: a, b, c, d, q
    syndiv(1) = a
    syndiv(2) = b+q*syndiv(1)
    syndiv(3) = c+q*syndiv(2)
    syndiv(4) = d+q*syndiv(3)
  end function syndiv

  pure function cubic(a,b,c,d)
    complex(real64) :: cubic(4)
    complex(real64), intent(in) :: a, b, c, d
    complex(real64) :: x, xprev, f, df, qcoefs(4), qroots(2)
    real(real64) :: dx, dxprev
    integer(int16), parameter :: imax = 50
    integer(int16) :: i
    logical :: xinf_set

    ! Etsitään etsitään nollaa lähin juuri Newtonin-Rhapsonin iteraatiolla
    x = (0.0_real64, 0.1_real64)
    xprev = x
    dx = huge(1.0_real64)
    dxprev = 0
    xinf_set = .false.
    do i=1, 10000
      f = ((a*x + b)*x + c)*x + d
      df = (3.0_real64*a*x + 2.0_real64*b)*x + c
      
      xprev = x
      x = x - f/df
      dxprev = dx
      dx = abs(x - xprev)
      if (dx < 1.0e-3_real64 .and. dx > dxprev) then
        x = xprev
        exit
      end if
      !print *, i, x, dx, dxprev
    enddo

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
!  use iso_fortran_env
!  use mod
!  implicit none
!  complex(real64) :: a,b,c,d
!  complex(real64) :: p(4)
!  read *, a, b, c, d
!  p = cubic(a,b,c,d)
!  print *, p
!end program test