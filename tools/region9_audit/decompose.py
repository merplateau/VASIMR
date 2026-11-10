"""Exact same-field split of actual assembled cold matrix into vacuum and material."""
from pathlib import Path
import json,argparse
import numpy as np
from scipy.sparse import coo_matrix
ROOT=Path(__file__).resolve().parents[2]
parser=argparse.ArgumentParser()
parser.add_argument('--results',type=Path,default=ROOT/'data/fix-gonglv-bu-shouheng/decomposition_results')
parser.add_argument('--plasma-baseline',type=Path,default=ROOT/'data/fix-gonglv-bu-shouheng/results/6.1.2@21')
parser.add_argument('--vacuum-baseline',type=Path,default=ROOT/'data/fix-gonglv-bu-shouheng/vacuum_results/6.1.2@31')
parser.add_argument('--output',type=Path,default=ROOT/'output/fix-gonglv-bu-shouheng')
args=parser.parse_args();D=args.results
PI=float(np.float32(3.1415926))
def load(folder):
 with next(folder.glob('region9_audit_m*.bin')).open('rb') as f:
  nr,nz,m,var,nn=np.fromfile(f,'<i4',5);n=3*nr*nz
  w,mu,I=np.fromfile(f,'<f8',3);r=np.fromfile(f,'<f8',nr);z=np.fromfile(f,'<f8',nz)
  pm=np.fromfile(f,'<f8',nr*nz).reshape(nz,nr);mass=np.fromfile(f,'<f8',n).reshape(3,nz,nr)
  E,N,J,B=[np.fromfile(f,'<c16',n).reshape(3,nz,nr) for _ in range(4)]
  sigma=np.fromfile(f,'<c16',18*nr*nz).reshape(3,3,2,nz,nr).transpose(2,1,0,3,4)
  region=np.fromfile(f,'<i4',nr*nz).reshape(nz,nr);wall=np.fromfile(f,'<i4',nz)
  eps=np.fromfile(f,'<c16',9*nr*nz)
  rows=np.fromfile(f,'<i4',nn)-1;cols=np.fromfile(f,'<i4',nn)-1;v=np.fromfile(f,'<c16',nn)
  rhs=np.fromfile(f,'<c16',n);assert not f.read(1)
 A=coo_matrix((v,(rows,cols)),shape=(n,n)).tocsr()
 with next(folder.glob('region9_vacuum_operator_m*.bin')).open('rb') as f:
  nr0,nz0,m0,var0,nn=np.fromfile(f,'<i4',5);assert (nr,nz,m,var)==(nr0,nz0,m0,var0)
  rows=np.fromfile(f,'<i4',nn)-1;cols=np.fromfile(f,'<i4',nn)-1;v=np.fromfile(f,'<c16',nn);assert not f.read(1)
 A0=coo_matrix((v,(rows,cols)),shape=(n,n)).tocsr()
 mass[:2,[0,-1]]*=.5;mass[2,-1]=0
 flat=lambda a:a.transpose(2,1,0).ravel()
 e,j,M=flat(E),flat(J),flat(mass)
 factor=-PI/(w*mu)
 work=lambda a:float(factor*np.imag(np.vdot(e,M*(a@e))))
 psrc=float(-PI*np.real(np.vdot(e,M*j)))
 zw=np.ones(nz);zw[[0,-1]]=.5
 current=np.einsum('sijzr,jzr->sizr',sigma,N)
 pabs=float(PI*np.sum(np.real(np.conj(N)[None]*current)*pm[None,None]*zw[None,None,:,None]))
 # Pair-symmetric categories, so Hermitian contributions cancel in each bucket.
 a=A0.tocoo();ii,jj=a.row,a.col
 ri,zi=ii//(3*nz),(ii//3)%nz;rj,zj=jj//(3*nz),(jj//3)%nz
 regi,regj=region[zi,ri],region[zj,rj]
 cat=np.full(len(ii),'other',dtype='<U40')
 cat[(regi==1)&(regj==1)]='plasma_interior'
 cat[(regi==2)&(regj==2)]='vacuum_interior'
 cat[((regi==1)&(regj==2))|((regi==2)&(regj==1))]='plasma_vacuum_cross'
 cat[(regi==9)|(regj==9)]='wall_interface_Region9'
 cat[(ri<=1)|(rj<=1)]='axis_neighborhood'
 cat[(ri==nr-1)|(rj==nr-1)|(zi==0)|(zj==0)|(zi==nz-1)|(zj==nz-1)]='outer_PEC_or_end'
 pw=factor*np.imag(np.conj(e[ii])*M[ii]*a.data*e[jj])
 buckets={s:float(pw[cat==s].sum()) for s in np.unique(cat)}
 iz0=int(np.argmin(abs(z)));ir0=int(np.flatnonzero(region[iz0]==9)[0]);aer=3*(ir0*nz+iz0);ber=aer+3*nz
 pair=dict(r_interface_m=float(r[ir0]),r_neighbor_m=float(r[ir0+1]),z_m=float(z[iz0]),forward=[float(A0[aer,ber].real),float(A0[aer,ber].imag)],reverse=[float(A0[ber,aer].real),float(A0[ber,aer].imag)],weighted_forward=[float((M[aer]*A0[aer,ber]).real),float((M[aer]*A0[aer,ber]).imag)],weighted_adjoint_reverse=[float(np.conj(M[ber]*A0[ber,aer]).real),float(np.conj(M[ber]*A0[ber,aer]).imag)])
 # Reconstruct the actual point interpolation independently.
 T=np.empty_like(E);T[1]=E[1];T[0,:,0]=1.5*E[0,:,0]-.5*E[0,:,1];T[0,:,1:]=.5*(E[0,:,1:]+E[0,:,:-1]);T[2,0]=E[2,0];T[2,1:]=.5*(E[2,1:]+E[2,:-1])
 interp=float(np.linalg.norm(T-N)/max(np.linalg.norm(N),1e-30))
 g=current.sum(axis=0)*pm[None]*zw[None,:,None]
 adj=np.zeros_like(E);adj[1]=g[1]
 adj[0,:,0]+=1.5*g[0,:,0];adj[0,:,1]-=.5*g[0,:,0]
 adj[0,:,1:]+=.5*g[0,:,1:];adj[0,:,:-1]+=.5*g[0,:,1:]
 adj[2,0]+=g[2,0];adj[2,1:]+=.5*g[2,1:];adj[2,:-1]+=.5*g[2,1:]
 adjwork=float(PI*np.real(np.vdot(e,flat(adj))))
 np.testing.assert_allclose(adjwork,pabs,rtol=1e-12,atol=1e-12)
 actual_material=M*((A-A0)@e);compatible_material=-1j*w*mu*flat(adj)
 material_vector_error=float(np.linalg.norm(actual_material-compatible_material)/max(np.linalg.norm(compatible_material),1e-30))
 out=dict(case=folder.name,source_W=psrc,species_W=pabs,geometry_W=work(A0),matrix_material_W=work(A-A0),source_vs_matrix_W=psrc-work(A),relative_linear_residual=float(np.linalg.norm(A@e-rhs)/np.linalg.norm(rhs)),geometry_pair_groups_W=buckets,interpolation_relative_error=interp)
 out['Region9_Er_radial_pair']=pair
 out['volume_adjoint_species_work_W']=adjwork
 out['material_operator_vs_volume_adjoint_relative_difference']=material_vector_error
 out['material_work_mismatch_W']=out['matrix_material_W']-pabs
 out['total_defect_W']=psrc-pabs
 return out
out=[]
for k,baseline in [('6.1.3@1',args.plasma_baseline),('6.1.3@2',args.vacuum_baseline)]:
 folder=D/k
 reg={}
 for name in ['Erf_all_m_0.dat','deposition_0.dat','dielectric_stat_0.dat','plasma_0.dat']:
  a=np.loadtxt(folder/name);b=np.loadtxt(baseline/name);np.testing.assert_array_equal(a,b);reg[name]=0.
 assert next(folder.glob('region9_audit_m*.bin')).read_bytes()==next(baseline.glob('region9_audit_m*.bin')).read_bytes()
 item=load(folder);item['native_double_dump_unchanged']=True;item['exported_regression_relative_difference']=reg;out.append(item)
O=args.output;O.mkdir(exist_ok=True,parents=True)
(O/'decomposition.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
