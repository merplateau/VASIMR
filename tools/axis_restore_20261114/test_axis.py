from pathlib import Path
import subprocess,numpy as np,json,hashlib
R=Path(__file__).resolve().parents[2];C=R/'data/vasimr_axis_restore_20261114/candidate';D=C.parent/'unit';D.mkdir(exist_ok=True);O=R/'output/vasimr_axis_restore_20261114';old=(R/'data/vasimr_axis_history_20261114/3f9c8d6/src/fun_fdfd.f90').read_text();h=(C/'hypic.f90').read_text();(D/'modules.f90').write_text(h[:h.index('Program hypic')])
body=old.split('elseif(Region==10)then',1)[1].split('elseif(Region==11)then',1)[0]
ref='subroutine old_axis_reference\nuse the_whole_varibles\nimplicit none\ninteger::lcount\nreal*8::axis_bc_scale\naxis_bc_scale=1d0/dr22\nir=1\ndo iz=2,nz-1\n'+body+'\nenddo\nend subroutine\n'
start=old.index('subroutine set(');end=old.index('end subroutine setTriplet',start)+len('end subroutine setTriplet');ref+=old[start:end]
new=(C/'fun_fdfd.f90').read_text();start=new.index('subroutine region9_restore_main_axis(');part=new[start:]
(D/'actual.f90').write_text(ref+'\n'+part)
(D/'driver.f90').write_text('''program test_axis
use the_whole_varibles
implicit none
integer::k,u,mm
complex*16,allocatable::rhs(:)
character*16::name
nr=5;nz=7;dr=.025d0;dz=.03d0;dr22=dr*dr;dz22=dz*dz
switch_r_0_boundary=1;switch_boundary_half_variables=1
allocate(A_helicon.row(20000),A_helicon.col(20000),A_helicon.val(20000))
allocate(A_quanbo.row(20000),A_quanbo.col(20000),A_quanbo.val(20000))
A_quanbo.n=75*nr*nz;A_helicon.n=3*nr*nz;allocate(rhs(A_quanbo.n))
do mm=-1,1,2
m=mm;m_real=dble(m);im=i*dble(m);region9CutCellInterface=8
A_helicon.nzmax=0;call old_axis_reference
A_quanbo.nzmax=0;rhs=(3d0,2d0)
do k=1,A_quanbo.n
call setTriplet(k,k,(2d0,1d0),A_quanbo)
call setTriplet(k,mod(k,A_quanbo.n)+1,(-.3d0,.2d0),A_quanbo)
enddo
call region9_restore_main_axis(A_quanbo,rhs)
call region9_restore_main_axis(A_quanbo,rhs)
write(name,'(a,i0,a)')'axis',mm,'.bin'
open(newunit=u,file=trim(name),access='stream',form='unformatted',status='replace')
write(u)A_quanbo.n,A_helicon.nzmax,A_quanbo.nzmax
write(u)A_helicon.row(:A_helicon.nzmax),A_helicon.col(:A_helicon.nzmax),A_helicon.val(:A_helicon.nzmax)
write(u)A_quanbo.row(:A_quanbo.nzmax),A_quanbo.col(:A_quanbo.nzmax),A_quanbo.val(:A_quanbo.nzmax),rhs
close(u)
enddo
! Every historical option must leave even arbitrary matrix rows untouched.
do k=0,7
region9CutCellInterface=k
A_helicon.nzmax=1;A_helicon.row(1)=7;A_helicon.col(1)=12;A_helicon.val(1)=(4d0,5d0);rhs=1d0
call region9_restore_main_axis(A_helicon,rhs)
if(A_helicon.nzmax/=1.or.A_helicon.row(1)/=7.or.A_helicon.col(1)/=12.or.A_helicon.val(1)/=(4d0,5d0).or.any(rhs/=1d0))error stop 1
enddo
end program
''')
flags=['-mmacosx-version-min=14.0','-ffree-line-length-none','-fdec-structure'];subprocess.run(['/opt/homebrew/bin/gfortran',*flags,'modules.f90','actual.f90','driver.f90','-o','test'],cwd=D,check=True);subprocess.run([str(D/'test')],cwd=D,check=True)
for m in [-1,1]:
 with (D/f'axis{m}.bin').open('rb') as f:
  n,na,nb=np.fromfile(f,'<i4',3)
  def read(count):
   rr=np.fromfile(f,'<i4',count);cc=np.fromfile(f,'<i4',count);v=np.fromfile(f,'<c16',count);return {(int(i),int(j)):z for i,j,z in zip(rr,cc,v)}
  a,b=read(na),read(nb);rhs=np.fromfile(f,'<c16',n);assert not f.read(1)
  rows=set(i for i,j in a);assert {k:v for k,v in b.items() if k[0] in rows}==a
  assert np.all(rhs[np.array(sorted(rows))-1]==0)
  assert np.all(rhs[[i for i in range(n) if i+1 not in rows]]==3+2j)
  for k in range(1,n+1):
   if k not in rows:assert b[(k,k)]==2+1j and b[(k,k%n+1)]==-.3+.2j
report=dict(passed=True,exact_reference='Actual Region==10 block extracted from main 3f9c8d6, not retyped expected coefficients',modes=[-1,1],auxiliary_and_off_axis_rows_preserved=True,old_selectors_0_to_7_noop=True,idempotent=True,source_sha256=hashlib.sha256((C/'fun_fdfd.f90').read_bytes()).hexdigest());(O/'axis_rows.json').write_text(json.dumps(report,indent=2)+'\n');print(report)
