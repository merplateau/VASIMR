"""Read explicit v6.1.2+ native double diagnostic, independent of text precision."""
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
PI=float(np.float32(3.1415926))
def flat(a):return a.transpose(2,1,0).ravel()
def load(folder):
 folder=Path(folder)
 with next(folder.glob('region9_audit_m*.bin')).open('rb') as f:
  nr,nz,m,var,nn=np.fromfile(f,'<i4',5);n=3*nr*nz
  omega,mu,I=np.fromfile(f,'<f8',3);r=np.fromfile(f,'<f8',nr);z=np.fromfile(f,'<f8',nz)
  pm=np.fromfile(f,'<f8',nr*nz).reshape(nz,nr);mass=np.fromfile(f,'<f8',n).reshape(3,nz,nr)
  E,N,J,B=[np.fromfile(f,'<c16',n).reshape(3,nz,nr) for _ in range(4)]
  sigma=np.fromfile(f,'<c16',18*nr*nz).reshape(3,3,2,nz,nr).transpose(2,1,0,3,4)
  region=np.fromfile(f,'<i4',nr*nz).reshape(nz,nr);wall=np.fromfile(f,'<i4',nz)
  ep=np.fromfile(f,'<c16',9*nr*nz).reshape(9,nz,nr)
  rows=np.fromfile(f,'<i4',nn)-1;cols=np.fromfile(f,'<i4',nn)-1;vals=np.fromfile(f,'<c16',nn);rhs=np.fromfile(f,'<c16',n)
  assert not f.read(1)
 mass[:2,[0,-1]]*=.5;mass[2,-1]=0
 zw=np.ones(nz);zw[[0,-1]]=.5;pv=pm*zw[:,None]
 A=coo_matrix((vals,(rows,cols)),shape=(n,n)).tocsr()
 A0=None;files=list(folder.glob('region9_vacuum_operator_m*.bin'))
 if files:
  with files[0].open('rb') as f:
   nr0,nz0,m0,var0,nn=np.fromfile(f,'<i4',5);assert (nr,nz,m,var)==(nr0,nz0,m0,var0)
   rows=np.fromfile(f,'<i4',nn)-1;cols=np.fromfile(f,'<i4',nn)-1;vals=np.fromfile(f,'<c16',nn);assert not f.read(1)
  A0=coo_matrix((vals,(rows,cols)),shape=(n,n)).tocsr()
 return dict(folder=folder,nr=nr,nz=nz,m=int(m),variant=int(var),omega=omega,mu=mu,I=I,r=r,z=z,E=E,N=N,J=J,B=B,sigma=sigma,region=region,wall=wall,ep=ep,mass=mass,pv=pv,A=A,A0=A0,rhs=rhs)
def metrics(d):
 E,N,J,M=d['E'],d['N'],d['J'],d['mass'];e=flat(E)
 S=-PI*np.sum(E*np.conj(J)*M)
 j=np.einsum('sijzr,jzr->sizr',d['sigma'],N)
 species=PI*np.sum(np.real(np.conj(N)[None]*j)*d['pv'][None,None],axis=(1,2,3))
 dep=PI*np.real(np.sum(np.conj(N)[None]*j,axis=1))
 res=np.linalg.norm(d['A']@e-d['rhs'])/np.linalg.norm(d['rhs'])
 work=lambda A:float(-PI/(d['omega']*d['mu'])*np.imag(np.vdot(e,flat(M)*(A@e))))
 eraxis=1.5*E[0,1:-1,0]-.5*E[0,1:-1,1]
 axis=E[1,1:-1,0]-1j*d['m']*eraxis
 out=dict(case=d['folder'].name,mode=d['m'],variant=d['variant'],source_W=float(S.real),source_complex_abs_VA=float(abs(S)),species_W=species.tolist(),gap_W=float(S.real-species.sum()),relative_gap=float(abs(S.real-species.sum())/max(abs(S.real),abs(species.sum()),1e-30)),gap_over_complex_source=float(abs(S.real-species.sum())/max(abs(S),1e-30)),linear_residual=float(res),axis_relative_error=float(np.linalg.norm(axis)/max(np.linalg.norm(eraxis),1e-30)),max_native_E_Vm=float(abs(E).max()),max_point_E_Vm=float(np.sqrt(np.sum(abs(N)**2,axis=0)).max()),matrix_work_W=work(d['A']))
 if d['A0'] is not None:
  out['geometry_work_W']=work(d['A0']);out['material_matrix_work_W']=work(d['A']-d['A0'])
 return out,dep
