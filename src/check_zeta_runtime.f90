program check_zeta_runtime
    implicit none
    integer :: index
    real*8,parameter :: sqpi=1.7724538509055160d0
    real*8 :: xi,zu,zv,zup,zvp,expected,tolerance
    real*8 :: points(1:4)=(/0.0d0,3.0d0,6.0d0,10.0d0/)

    do index=1,size(points)
        xi=points(index)
        call zetaJpole(xi,0.0d0,zu,zv,zup,zvp)
        expected=sqpi*exp(-xi*xi)
        tolerance=max(8.0d0*epsilon(1.0d0)*abs(expected),8.0d0*tiny(1.0d0))
        if(zv<0.0d0 .or. abs(zv-expected)>tolerance)then
            write(*,*) 'FAIL production zetaJpole real-axis Im(Z)',xi,zv,expected,tolerance
            error stop 1
        endif
    enddo

    write(*,*) 'PASS production Fortran zetaJpole real-axis imaginary tail'
end program check_zeta_runtime
