from pathlib import Path
import subprocess,json,hashlib,tempfile,platform,os,shutil
R=Path(__file__).resolve().parents[2];C=R/'src';temporary=tempfile.TemporaryDirectory(prefix='vasimr-matched-');T=Path(temporary.name)
h=(C/'hypic.f90').read_text();(T/'modules_only.f90').write_text(h[:h.index('Program hypic')])
f=(C/'fun_fdfd.f90').read_text();pieces=[]
for name in ['region9_compatible_device_A','region9_compatible_device_A_core','region9_device_trace','region9_device_eplus_trace']:
 start=f.index('subroutine '+name+'(') if name!='region9_compatible_device_A' else f.index('subroutine '+name+'\n')
 if name in ['region9_device_trace','region9_device_eplus_trace']:end=f.index('\nend subroutine',start)+len('\nend subroutine')
 else:end=f.index('end subroutine '+name,start)+len('end subroutine '+name)
 pieces.append(f[start:end])
pieces.append(f[f.index('subroutine region9_cell_cold_power'):])
(T/'core_actual.f90').write_text('\n\n'.join(pieces))
(T/'stubs.f90').write_text('''subroutine setTriplet(rr,cc,value,A)
use types
implicit none
integer,intent(in)::rr,cc
complex*16,intent(in)::value
type(sparse_complex),intent(inout)::A
A.nzmax=A.nzmax+1
if(A.nzmax>size(A.row))error stop 1
A.row(A.nzmax)=rr;A.col(A.nzmax)=cc;A.val(A.nzmax)=value
end subroutine
subroutine findnzmax(A)
use types
type(sparse_complex),intent(inout)::A
end subroutine
subroutine Find_Region(nr,nz,nvac,rva,rme,zva,reg)
implicit none
integer::nr,nz,nvac,rva(nvac),rme(nvac),zva(nvac),reg(nr,nz)
reg=1
end subroutine
subroutine repair_coupled_step_interface_regions(reg)
use the_whole_varibles,only:nr,nz
integer::reg(nr,nz)
end subroutine
complex*16 function quanbo_pml_stretch(x)
real*8::x
quanbo_pml_stretch=1d0
end function
complex*16 function quanbo_pml_inverse_stretch(x)
real*8::x
quanbo_pml_inverse_stretch=1d0
end function
complex*16 function region9_absorber_epsilon(x)
real*8::x
region9_absorber_epsilon=1d0
end function
complex*16 function region9_absorber_mu(x)
real*8::x
region9_absorber_mu=1d0
end function
''')
(T/'test.f90').write_text('''program cutcell_test
use the_whole_varibles,unused_global_v=>v,unused_global_x=>x
implicit none
integer::rr,zz,k,a,b,side,irx,izx,node,nc,cols(5),ntrace,ct(2),comp
real*8::ngs(9,9,2),ngc(9,9,3),pcheck,vg,rb,v,mean(2),cov(2,2),expected,quadpower,arealo,areahi,zlo,zhi,xx,yy,weight,gauss(2),epower,err,adjerr
complex*16::egauss(3),H(3,3),ef(3),sig(3,3),cp(3),trace(2),ww(5),epval,ax(243),av(243),x(243),work,inj(243),eavg(3)
nr=9;nz=9;nrp_source=4;nrp_max=8;nrp=4;n_vac=2
rs=0d0;dr=.1d0;dz=.1d0;rp_source=.3d0;rp_max=.7d0;wall_expansion_z=0d0
region9AuditVariant=7;region9CutCellInterface=5;iswitch_wall_expansion=2
quanboOpenBoundary=0;switch_z_boundary=1;iswitch_baffle=0;solverType=1;quanboPhysicsLevel=3;fdfdConservativeInterface=0;m=-1
allocate(r(nr),z(nz),r2(nr),nr_wall(nz),nz_vac(2),nr_vac(2),nr_met(2),FindRegion(nr,nz),plasma_active_mask(nr,nz))
allocate(si_species(nr,nz,2,3,3),si(nr,nz,3,3),e_int(nr,nz,3))
si_species=0d0;si=0d0
allocate(ep(nr,nz,9),e_m(nr,nz,3),ja_m_nor(nr,nz,3),eq_b(243),b0_DC(nr,nz,4))
allocate(A_helicon.row(600*nr*nz),A_helicon.col(600*nr*nz),A_helicon.val(600*nr*nz))
r=[(dr*(rr-1),rr=1,nr)];r2=r+dr/2;z=[(-.4d0+dz*(zz-1),zz=1,nz)]
nz_vac=(/5,9/);nr_vac=(/4,8/);nr_met=nr;nr_wall=(/4,4,4,4,8,8,8,8,8/)
plasma_active_mask=.false.
do zz=1,nz
plasma_active_mask(1:nr_wall(zz),zz)=.true.
enddo
b0_DC(:,:,1)=.2d0;b0_DC(:,:,2)=0d0;b0_DC(:,:,3)=sqrt(.96d0);b0_DC(:,:,4)=1d0
H=reshape((/dcmplx(2d0,0d0),dcmplx(0d0,-.2d0),dcmplx(.3d0,0d0), &
 dcmplx(0d0,.2d0),dcmplx(1.5d0,0d0),dcmplx(0d0,-.1d0), &
 dcmplx(.3d0,0d0),dcmplx(0d0,.1d0),dcmplx(3d0,0d0)/),(/3,3/))
ep=0d0;ep(:,:,1)=1d0;ep(:,:,5)=1d0;ep(:,:,9)=1d0
om=1d0/sqrt(epson0*mu0);ja_m_nor=0d0
call region9_compatible_device_A
x=0d0
do rr=1,nr
do zz=1,nz
do comp=1,3
node=3*((rr-1)*nz+zz)-3+comp
if(rf_e_free(rr,zz,comp).and..not.(rr==1.and.comp==3))x(node)=dcmplx(sin(.17d0*node),cos(.11d0*node))
e_m(rr,zz,comp)=x(node)
enddo
enddo
enddo
do zz=2,nz-1
x(3*zz-1)=i*dble(m)*(1.5d0*x(3*zz-2)-.5d0*x(3*(nz+zz)-2))
e_m(1,zz,2)=x(3*zz-1)
enddo
do rr=2,nr-1
node=3*((rr-1)*nz+nz)
x(node)=x(node-3);e_m(rr,nz,3)=x(node)
enddo
av=0d0
do k=1,A_helicon.nzmax
av(A_helicon.row(k))=av(A_helicon.row(k))+A_helicon.val(k)*x(A_helicon.col(k))
enddo
do rr=1,nr-1
do zz=1,nz
if(.not.plasma_active_mask(rr,zz))cycle
do a=1,3
do b=1,3
ep(rr,zz,3*(a-1)+b)=ep(rr,zz,3*(a-1)+b)+i*H(a,b)
si_species(rr,zz,2,a,b)=epson0*om*H(a,b)
si(rr,zz,a,b)=epson0*om*H(a,b)
enddo
enddo
enddo
enddo
call region9_compatible_device_A
ax=0d0
do k=1,A_helicon.nzmax
ax(A_helicon.row(k))=ax(A_helicon.row(k))+A_helicon.val(k)*x(A_helicon.col(k))
enddo
work=0d0
do rr=1,nr
do zz=1,nz
do comp=1,3
node=3*((rr-1)*nz+zz)-3+comp
work=work+conjg(x(node))*rf_row_mass(node)*(ax(node)-av(node))
enddo
enddo
enddo
expected=0d0;quadpower=0d0;gauss=(/-1d0/sqrt(3d0),1d0/sqrt(3d0)/);adjerr=0d0
! Independent primal-cell Gauss integration of the cylindrical edge basis.
do rr=1,nr-1
do zz=1,nz-1
 rb=merge(rp_source,rp_max,z(zz)+dz/2<wall_expansion_z)
 if(r(rr)+dr/2>=rb)cycle
 do irx=1,2
 do izx=1,2
  xx=(1d0+gauss(irx))/2d0;yy=(1d0+gauss(izx))/2d0
  weight=(r(rr)+xx*dr)*dr*dz/4d0
  ef(1)=(1d0-yy)*e_m(rr,zz,1)+yy*e_m(rr,zz+1,1)
  ef(3)=(1d0-xx)*e_m(rr,zz,3)+xx*e_m(rr+1,zz,3)
  ef(2)=((1d0-xx)*(1d0-yy)*r(rr)*e_m(rr,zz,2) &
       +xx*(1d0-yy)*r(rr+1)*e_m(rr+1,zz,2) &
       +(1d0-xx)*yy*r(rr)*e_m(rr,zz+1,2) &
       +xx*yy*r(rr+1)*e_m(rr+1,zz+1,2))/(r(rr)+xx*dr)
  expected=expected+weight*real(sum(conjg(ef)*matmul(H,ef)),8)
 enddo
 enddo
enddo
enddo
si_species=0d0;si=0d0
! ep-I=i H above implies sigma=eps0*omega*H, positive Hermitian.
do rr=1,nr-1
do zz=1,nz
 if(.not.plasma_active_mask(rr,zz))cycle
 si_species(rr,zz,2,:,:)=epson0*om*H
 si(rr,zz,:,:)=epson0*om*H
enddo
enddo
do rr=1,nr
do zz=1,nz
do comp=1,3
call rf_material_trace(rr,zz,comp,ntrace,ct,trace)
e_int(rr,zz,comp)=sum(trace(1:ntrace)*x(ct(1:ntrace)))
enddo
enddo
enddo
call region9_cell_cold_power(ngs,ngc,.false.)
pcheck=0d0
do rr=1,nr
do zz=1,nz
 pcheck=pcheck+ngs(rr,zz,2)*plasma_node_rz_weight(rr,zz)
enddo
enddo
quadpower=pcheck/(pi*epson0*om)
adjerr=0d0
err=abs(-aimag(work)-expected)/expected
write(*,*)'actual material operator / independent Gauss relative error',err
write(*,*)'cold cell power export / independent Gauss relative error',abs(quadpower-expected)/expected
write(*,*)'E+ trace regression is recorded separately in trace_validation.json'
if(err>1d-10.or.abs(quadpower-expected)/expected>1d-12.or.adjerr>1d-13)error stop 3
! A half cell has centroid 1/4 and axial variance 1/48.
call rf_step_moments(6,5,v,mean,cov)
if(abs(mean(2)-.25d0)>1d-12.or.abs(cov(2,2)-1d0/48d0)>1d-12)error stop 4
! Verify the added local NODE Schur mass with the actual row weighting.
av=ax;ep=0d0;expected=0d0
do rr=1,nr-1
do zz=2,nz-1
 if(.not.plasma_active_mask(rr,zz))cycle
 do a=1,3
 do b=1,3
 ep(rr,zz,3*(a-1)+b)=i*H(a,b)
 enddo
 enddo
 do comp=1,3
 call rf_material_trace(rr,zz,comp,ntrace,ct,trace)
 eavg(comp)=sum(trace(1:ntrace)*x(ct(1:ntrace)))
 enddo
 expected=expected+plasma_node_area(rr,zz)*dz/(2d0*pi)*real(sum(conjg(eavg)*matmul(H,eavg)),8)
enddo
enddo
call region9_add_node_delta_mass(ep)
ax=0d0
do k=1,A_helicon.nzmax
 ax(A_helicon.row(k))=ax(A_helicon.row(k))+A_helicon.val(k)*x(A_helicon.col(k))
enddo
work=0d0
do rr=1,nr
 do zz=1,nz
  do comp=1,3
   node=3*((rr-1)*nz+zz)-3+comp
   work=work+conjg(x(node))*rf_row_mass(node)*(ax(node)-av(node))
  enddo
 enddo
enddo
err=abs(-aimag(work)-expected)/expected
write(*,*)'Actual local NODE Schur mass / independent point energy relative error',err
if(err>1d-10)error stop 7
write(*,*)'ALL CELL HCURL MATRIX / POWER TESTS PASSED'
end program
''')
flags=['-ffree-line-length-none','-fdec-structure']
if platform.system()=='Darwin':flags+=['-mmacosx-version-min=14.0']
compiler=os.environ.get('FC') or shutil.which('gfortran')
if not compiler:raise SystemExit('gfortran is required')
subprocess.run([compiler,*flags,'modules_only.f90','core_actual.f90','stubs.f90','test.f90','-o','test_cutcell'],cwd=T,check=True)
p=subprocess.run([str(T/'test_cutcell')],cwd=T,check=True,text=True,capture_output=True);print(p.stdout)
report=dict(passed=True,actual_production_cell_mass_assembly_tested=True,independent_gauss_integration=True,primal_cell_basis_and_PEC_projection=True,actual_cold_power_export_tested=True,stdout=p.stdout,source_sha256={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in C.glob('*.f90')})
print(json.dumps(report,indent=2))
temporary.cleanup()
