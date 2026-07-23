subroutine zetaJpole(xi,yi,zu,zv,zup,zvp)
    implicit none
    integer :: zj
    real*8,parameter :: sqpi = 1.7724538509055160D0 !=sqrt(\pi)
    real*8::xi,yi,zu,zv,zup,zvp
    complex*16 :: bzj(8),czj(8),ztmp,zi

    bzj(1) = dcmplx(-0.017340112270401D0, -0.046306439626294D0)
    bzj(2) = dcmplx(-0.739917811220052D0, 0.839518284620274D0)
    bzj(3) = dcmplx(5.840632105105495D0, 0.953602751322040D0)
    bzj(4) = dcmplx(-5.583374181615043D0, -11.208550459628098D0)
    czj(1) = dcmplx(2.237687725134293D0, -1.625941024120362D0)
    czj(2) = dcmplx(1.465234091939142D0, -1.789620299603315D0)
    czj(3) = dcmplx(0.839253966367922D0, -1.891995211531426D0)
    czj(4) = dcmplx(0.273936218055381D0, -1.941787037576095D0)

    bzj(5:8) = conjg(bzj(1:4))
    czj(5:8) = -conjg(czj(1:4))
    ztmp = dcmplx(0.0D0,0.0D0); zi = DCMPLX(xi,yi)

    if (yi>=0) then
        do zj = 1, 8
            ztmp = ztmp + bzj(zj) / (zi - czj(zj))
        end do
    else
        do zj = 1, 8
            ztmp = ztmp + CONJG(bzj(zj) / (CONJG(zi) - czj(zj)))
        end do
        ztmp = ztmp + 2.0D0*sqpi * DCMPLX(sin(2.0D0*xi*yi),cos(2.0D0*xi*yi)) &
            * exp(-xi**2+yi**2)
    endif

    ! The eight-pole fit is accurate for Re(Z) on the real axis, but its tiny
    ! imaginary tail is obtained by cancellation between pole terms.  For
    ! roughly 5 < |zeta| < 10 that cancellation changes sign in binary64 and
    ! turns a passive Maxwellian into an artificial active medium.  The exact
    ! Landau-contour value on the real axis is positive and is available
    ! without another special-function approximation.  Keep the fitted real
    ! part and replace only this cancellation-sensitive component.  Negative
    ! k_parallel is handled by find_kfc's existing -Z(-zeta) branch.
    if(yi==0.0d0)ztmp=dcmplx(real(ztmp,kind=8),sqpi*exp(-xi*xi))

    zu = real(ztmp)
    zv = imag(ztmp)
    zup = -2*(1+xi*zu-yi*zv)
    zvp = -2*(xi*zv+yi*zu)

end subroutine zetaJpole
