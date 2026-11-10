! A closed type-11 winding with Jr=0 must satisfy im*Jtheta/r + Dz Jz=0.
! Keep the existing axial strip current and its peak-I normalisation; obtain
! the azimuthal winding/end-arc current on the actual staggered grid.
subroutine region9_compatible_antenna_source
    use the_whole_varibles,only: m,nr,nz,r,dz,i,ja_m_nor,iswitch_antenna_type, &
        solverType,quanboPhysicsLevel,iswitch_wall_expansion,quanboOpenBoundary
    implicit none
    integer :: rr,zz
    if(abs(m)/=1.or.iswitch_antenna_type/=11.or.solverType/=1.or.quanboPhysicsLevel/=0.or. &
       iswitch_wall_expansion/=0.or.quanboOpenBoundary/=0)then
        write(*,*)'FATAL: compatible source control supports closed cold straight |m|=1 type-11 only.'
        error stop 213
    endif
    if(maxval(abs(ja_m_nor(:,:,1)))>0d0)error stop 214
    ja_m_nor(:,:,2)=0d0
    do rr=1,nr
        do zz=2,nz-1
            ja_m_nor(rr,zz,2)=i*r(rr)/dble(m)*(ja_m_nor(rr,zz,3)-ja_m_nor(rr,zz-1,3))/dz
        enddo
    enddo
end subroutine region9_compatible_antenna_source
