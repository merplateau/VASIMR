! Restore the STRONG Region==10 equations from main 3f9c8d6.
! This is deliberately not a new Galerkin/natural boundary condition.
subroutine region9_restore_main_axis(A,rhs)
 use types,only:sparse_complex
 use the_whole_varibles,only:nr,nz,dr,m,i,region9CutCellInterface,switch_r_0_boundary,switch_boundary_half_variables
 implicit none
 type(sparse_complex),intent(inout)::A
 complex*16,intent(inout)::rhs(*)
 integer::k,nkeep,row,zz,comp,er,et,ez
 real*8::axis_bc_scale
 if(region9CutCellInterface/=8)return
 if(abs(m)/=1.or.switch_r_0_boundary/=1.or.switch_boundary_half_variables/=1) &
  error stop 'legacy axis requires the original |m|=1 mode-1 staggered boundary'
 axis_bc_scale=1d0/(dr*dr)
 nkeep=0
 do k=1,A.nzmax
  row=A.row(k)
  if(row>=1.and.row<=3*nz)then
   zz=(row-1)/3+1
   if(zz>1.and.zz<nz)cycle
  endif
  nkeep=nkeep+1
  A.row(nkeep)=A.row(k);A.col(nkeep)=A.col(k);A.val(nkeep)=A.val(k)
 enddo
 A.nzmax=nkeep
 do zz=2,nz-1
  er=3*zz-2;et=er+1;ez=er+2
  call setTriplet(er,er,dcmplx(axis_bc_scale,0d0),A)
  call setTriplet(er,er+3*nz,dcmplx(-axis_bc_scale,0d0),A)
  call setTriplet(et,et,axis_bc_scale*dble(m)*i,A)
  call setTriplet(et,er,dcmplx(1.5d0*axis_bc_scale,0d0),A)
  call setTriplet(et,er+3*nz,dcmplx(-.5d0*axis_bc_scale,0d0),A)
  call setTriplet(ez,ez,(1d0,0d0),A)
  rhs(er:ez)=0d0
 enddo
end subroutine
