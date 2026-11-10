subroutine region9_compatible_cold_A
    use the_whole_varibles, only: m,iswitch_wall_expansion,quanboOpenBoundary,iswitch_baffle, &
        switch_z_boundary,rs,solverType,quanboPhysicsLevel,fdfdConservativeInterface,nr,nz,nrp, &
        A_helicon,omc2,om,epson0,mu0,eq_b,dr,dz,r,i,ja_m_nor,ep,plasma_node_area,pi, &
        rf_e_mass,rf_e_free,rf_row_mass
    implicit none
    integer :: ir0,iz0,c0,row0,a,b,k,l,na,nb,ca(4),cb(4),cap
    integer :: cc(4),nc,ac(8),an,indices(2),np
    complex*16 :: cw(4),aw(8),wa(4),wb(4),pw(2),tensor(3,3),coef
    complex*16,allocatable :: brhs(:)
    real*8 :: rw,zw,wt,rm,rm0,wr
    if(abs(m)/=1.or.iswitch_wall_expansion/=0.or.quanboOpenBoundary/=0.or. &
       iswitch_baffle/=0.or.switch_z_boundary/=1.or.rs/=0d0.or. &
       solverType/=1.or.quanboPhysicsLevel/=0.or.fdfdConservativeInterface/=0)then
        write(*,*)'FATAL: compatible audit supports |m|=1 straight closed PEC cold only.'
        error stop 212
    endif
    cap=600*nr*nz
    if(size(A_helicon.row)<cap)then
        deallocate(A_helicon.row,A_helicon.col,A_helicon.val)
        allocate(A_helicon.row(cap),A_helicon.col(cap),A_helicon.val(cap))
    endif
    A_helicon.n=3*nr*nz;A_helicon.nzmax=0
    A_helicon.row=0;A_helicon.col=0;A_helicon.val=0d0
    allocate(brhs(3*nr*nz));brhs=0d0
    omc2=om*om*epson0*mu0
    ! Congruent elimination P^H[... ]P: fixed PEC, axis Etheta=i*m*Er_axis,
    ! and the zero-volume top Ez ghost reflected into its last physical edge.
    do ir0=1,nr
      do iz0=1,nz
        do c0=1,3
          row0=idx(ir0,iz0,c0)
          wt=rf_e_mass(ir0,iz0,c0)
          call proj(row0,np,indices,pw)
          if(wt>0d0.and.np>0)then
            do a=1,np
              brhs(indices(a))=brhs(indices(a))+conjg(pw(a))*wt*i*om*mu0*ja_m_nor(ir0,iz0,c0)
            enddo
            call outer(np,indices,pw,np,indices,pw,dcmplx(-omc2*wt,0d0))
          endif
          if(.not.free(row0))then
            call setTriplet(row0,row0,dcmplx(1d0/dr**2,0d0),A_helicon)
            do a=1,np
              call setTriplet(row0,indices(a),-pw(a)/dr**2,A_helicon)
            enddo
          endif
        enddo
      enddo
    enddo
    ! Br on radial nodes, axial edges. Axis uses the regular |m|=1 limit.
    do ir0=1,nr
      rw=(min(r(nr),r(ir0)+dr/2d0)**2-max(0d0,r(ir0)-dr/2d0)**2)/2d0
      do iz0=1,nz-1
        cc(1:2)=(/idx(ir0,iz0,2),idx(ir0,iz0+1,2)/)
        cw(1:2)=(/dcmplx(1d0/dz,0d0),dcmplx(-1d0/dz,0d0)/)
        nc=3
        if(ir0==1)then
          cc(3)=idx(2,iz0,3);cw(3)=i*dble(m)/dr
        else
          cc(3)=idx(ir0,iz0,3);cw(3)=i*dble(m)/r(ir0)
        endif
        call curl_form(nc,cc,cw,rw*dz)
      enddo
    enddo
    do ir0=1,nr-1
      rm=r(ir0)+dr/2d0
      do iz0=1,nz-1
        cc=(/idx(ir0,iz0,1),idx(ir0,iz0+1,1),idx(ir0,iz0,3),idx(ir0+1,iz0,3)/)
        cw=(/dcmplx(-1d0/dz,0d0),dcmplx(1d0/dz,0d0),dcmplx(1d0/dr,0d0),dcmplx(-1d0/dr,0d0)/)
        call curl_form(4,cc,cw,rm*dr*dz)
      enddo
      do iz0=1,nz
        zw=dz;if(iz0==1.or.iz0==nz)zw=dz/2d0
        cc(1:3)=(/idx(ir0,iz0,2),idx(ir0+1,iz0,2),idx(ir0,iz0,1)/)
        cw(1:3)=(/dcmplx(-r(ir0)/(rm*dr),0d0),dcmplx(r(ir0+1)/(rm*dr),0d0),-i*dble(m)/rm/)
        call curl_form(3,cc,cw,rm*dr*zw)
      enddo
    enddo
    ! Same point interpolation and physical volume as the independent J.E audit.
    ! Use ep-I so the saved ep=I diagnostic genuinely has zero material action.
    do ir0=1,nrp
      do iz0=1,nz
        zw=1d0;if(iz0==1.or.iz0==nz)zw=.5d0
        wt=plasma_node_area(ir0,iz0)*dz/(2d0*pi)*zw
        do a=1,3
          do b=1,3
            coef=ep(ir0,iz0,3*(a-1)+b)
            if(a==b)coef=coef-1d0
            if(abs(coef)==0d0)cycle
            call interp(ir0,iz0,a,na,ca,wa)
            call interp(ir0,iz0,b,nb,cb,wb)
            call outer(na,ca,wa,nb,cb,wb,-omc2*wt*coef)
          enddo
        enddo
      enddo
    enddo
    eq_b=brhs
    do row0=1,3*nr*nz
      if(free(row0))eq_b(row0)=eq_b(row0)/rf_row_mass(row0)
    enddo
    call findnzmax(A_helicon)
contains
    integer function idx(rr,zz,comp)
      integer,intent(in)::rr,zz,comp
      idx=3*((rr-1)*nz+zz)-3+comp
    end function
    logical function free(row)
      integer,intent(in)::row
      integer::rr,zz,comp,node
      node=(row-1)/3;rr=node/nz+1;zz=mod(node,nz)+1;comp=mod(row-1,3)+1
      free=rf_e_free(rr,zz,comp)
      if(comp==3.and.rr==1)free=.false.
    end function
    subroutine proj(row,n,cols,weights)
      integer,intent(in)::row
      integer,intent(out)::n,cols(2)
      complex*16,intent(out)::weights(2)
      integer::rr,zz,comp,node
      n=0;cols=0;weights=0d0
      node=(row-1)/3;rr=node/nz+1;zz=mod(node,nz)+1;comp=mod(row-1,3)+1
      if(free(row))then
        n=1;cols(1)=row;weights(1)=1d0
      elseif(comp==2.and.rr==1.and.zz>1.and.zz<nz)then
        n=2;cols=(/idx(1,zz,1),idx(2,zz,1)/)
        weights=(/1.5d0*i*dble(m),-.5d0*i*dble(m)/)
      elseif(comp==3.and.zz==nz.and.rr>1.and.rr<nr)then
        n=1;cols(1)=idx(rr,nz-1,3);weights(1)=1d0
      endif
    end subroutine
    subroutine expand(n,cols,weights,ne,ce,we)
      integer,intent(in)::n,cols(n)
      complex*16,intent(in)::weights(n)
      integer,intent(out)::ne,ce(*)
      complex*16,intent(out)::we(*)
      integer::j,t,nt,ct(2)
      complex*16::wtmp(2)
      ne=0
      do j=1,n
        call proj(cols(j),nt,ct,wtmp)
        do t=1,nt
          ne=ne+1;ce(ne)=ct(t);we(ne)=weights(j)*wtmp(t)
        enddo
      enddo
    end subroutine
    subroutine outer(nu,cu,wu,nv,cv,wv,factor)
      integer,intent(in)::nu,nv,cu(nu),cv(nv)
      complex*16,intent(in)::wu(nu),wv(nv),factor
      integer::u,v
      do u=1,nu
        do v=1,nv
          call setTriplet(cu(u),cv(v),factor*conjg(wu(u))*wv(v)/rf_row_mass(cu(u)),A_helicon)
        enddo
      enddo
    end subroutine
    subroutine curl_form(n,cols,weights,mass)
      integer,intent(in)::n,cols(n)
      complex*16,intent(in)::weights(n)
      real*8,intent(in)::mass
      integer::ne,ce(8)
      complex*16::we(8)
      call expand(n,cols,weights,ne,ce,we)
      call outer(ne,ce,we,ne,ce,we,dcmplx(mass,0d0))
    end subroutine
    subroutine interp(rr,zz,comp,n,cols,weights)
      integer,intent(in)::rr,zz,comp
      integer,intent(out)::n,cols(4)
      complex*16,intent(out)::weights(4)
      integer::n0,c(2)
      complex*16::w0(2)
      n0=2;w0=.5d0
      select case(comp)
      case(1)
        if(rr==1)then
          c=(/idx(1,zz,1),idx(2,zz,1)/);w0=(/dcmplx(1.5d0,0d0),dcmplx(-.5d0,0d0)/)
        else
          c=(/idx(rr,zz,1),idx(rr-1,zz,1)/)
        endif
      case(2)
        n0=1;c(1)=idx(rr,zz,2);w0(1)=1d0
      case(3)
        if(zz==1)then
          n0=1;c(1)=idx(rr,zz,3);w0(1)=1d0
        else
          c=(/idx(rr,zz,3),idx(rr,zz-1,3)/)
        endif
      end select
      call expand(n0,c,w0,n,cols,weights)
    end subroutine
end subroutine region9_compatible_cold_A
