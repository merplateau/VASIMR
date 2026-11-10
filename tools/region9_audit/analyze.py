"""Native-field power audit of the controlled Region-9 experiments."""
from pathlib import Path
import json,argparse
import numpy as np
from scipy.sparse import coo_matrix
ROOT=Path(__file__).resolve().parents[2]
parser=argparse.ArgumentParser();parser.add_argument('--vacuum',action='store_true');parser.add_argument('--results',type=Path);parser.add_argument('--output',type=Path);args=parser.parse_args()
D=ROOT/('data/fix-gonglv-bu-shouheng/vacuum_results' if args.vacuum else 'data/fix-gonglv-bu-shouheng/results');D=args.results or D;OUT=args.output or ROOT/'output/fix-gonglv-bu-shouheng';OUT.mkdir(parents=True,exist_ok=True)
PI=float(np.float32(3.1415926))
def read(folder):
 p=next(folder.glob('region9_audit_m*.bin'))
 with p.open('rb') as f:
  nr,nz,m,var,nn=np.fromfile(f,'<i4',5);n=3*nr*nz;w,mu,I=np.fromfile(f,'<f8',3)
  r=np.fromfile(f,'<f8',nr);z=np.fromfile(f,'<f8',nz)
  pm=np.fromfile(f,'<f8',nr*nz).reshape(nz,nr);mass=np.fromfile(f,'<f8',n).reshape(3,nz,nr)
  E,N,J,B=[np.fromfile(f,'<c16',n).reshape(3,nz,nr) for k in range(4)]
  sigma=np.fromfile(f,'<c16',18*nr*nz).reshape(3,3,2,nz,nr).transpose(2,1,0,3,4)
  region=np.fromfile(f,'<i4',nr*nz).reshape(nz,nr);wall=np.fromfile(f,'<i4',nz)
  eps=np.fromfile(f,'<c16',9*nr*nz).reshape(9,nz,nr)
  rows=np.fromfile(f,'<i4',nn)-1;cols=np.fromfile(f,'<i4',nn)-1;vals=np.fromfile(f,'<c16',nn)
  rhs=np.fromfile(f,'<c16',n);assert not f.read(1)
 cfg={a.strip():b.strip() for l in (folder/'1physical_configuration.dat').read_text().splitlines() if '=' in l for a,b in [l.split('=',1)]}
 if args.vacuum:
  expected=np.zeros_like(eps);expected[[0,4,8]]=1
  np.testing.assert_array_equal(eps,expected);assert np.max(abs(sigma))==0
 pml=cfg.get('quanbo_open_boundary')=='1';cells=int(cfg['quanbo_pml_cells_per_side']) if pml else 0
 if pml:
  left,right=cells,nz-cells-2
  zw=np.zeros(nz);zw[left+1:right+1]=1
  mass[:,zw==0]=0
  mass[2]=np.zeros((nz,nr));mass[2,left:right+1]=pm[left:right+1]*0+((np.minimum(r+np.diff(r)[0]/2,r[-1])**2-np.maximum(r-np.diff(r)[0]/2,0)**2)/2*np.diff(z)[0])[None,:]
  mass[2,[left,right]]*=.5
 else:
  left,right=0,nz-2;zw=np.ones(nz);zw[[0,-1]]=.5
  mass[:2,[0,-1]]*=.5;mass[2,-1]=0
 flat=lambda a:a.transpose(2,1,0).ravel()
 e,j,wm=flat(E),flat(J),flat(mass)
 A=coo_matrix((vals,(rows,cols)),shape=(n,n)).tocsr();ae=A@e
 residual=float(np.linalg.norm(ae-rhs)/np.linalg.norm(rhs))
 # Necessary lossless-adjoint check on a vacuum Er/Etheta coupling pair.
 ir_test=int(np.argmin(abs(r-.05)));iz_test=int(np.argmin(abs(z)))
 er_row=3*(ir_test*nz+iz_test);et_row=er_row+1
 lhs=wm[er_row]*A[er_row,et_row];rhsv=np.conj(wm[et_row]*A[et_row,er_row])
 pair={'r_m':float(r[ir_test]),'z_m':float(z[iz_test]),'Er_to_Etheta_mass_weighted':[float(lhs.real),float(lhs.imag)],'adjoint_reverse':[float(rhsv.real),float(rhsv.imag)],'relative_mismatch':float(abs(lhs-rhsv)/max(abs(lhs),abs(rhsv),1e-30))}
 S=-PI*np.sum(E*np.conj(J)*mass);p_source=float(S.real)
 current=np.einsum('sijzr,jzr->sizr',sigma,N)
 p_species=PI*np.sum(np.real(np.conj(N)[None]*current)*pm[None,None]*zw[None,None,:,None],axis=(1,2,3))
 dr,dz=r[1]-r[0],z[1]-z[0];rh=(r[:-1]+dr/2)*dr;rn=(np.minimum(r+dr/2,r[-1])**2-np.maximum(r-dr/2,0)**2)/2
 def flux(k):
  er=.5*(E[0,k+1,:-1]+E[0,k,:-1]);et=.5*(E[1,k+1]+E[1,k])
  return float(PI/mu*(np.sum(rh*np.real(er*np.conj(B[1,k,:-1])))-np.sum(rn*np.real(et*np.conj(B[0,k])))))
 dep=np.loadtxt(folder/'deposition_0.dat').reshape(2,nz,nr)
 exported=np.sum(dep*pm[None]*zw[None,:,None],axis=(1,2))
 np.testing.assert_allclose(exported,p_species,rtol=5e-5,atol=1e-12)
 p_out=flux(right)-flux(left) if pml else 0.
 p_operator=float(-PI/(w*mu)*np.imag(np.sum(np.conj(e)*wm*ae)))
 # Check the actual vacuum Ampere equation independently of the assembled matrix.
 # All three components are evaluated on their native staggered locations.
 H=B/mu;R=np.zeros_like(E);rhpos=r+dr/2
 R[0,1:,:-1]=1j*m/rhpos[None,:-1]*H[2,1:,:-1]-(H[1,1:,:-1]-H[1,:-1,:-1])/dz
 R[1,1:,1:]=(H[0,1:,1:]-H[0,:-1,1:])/dz-(H[2,1:,1:]-H[2,1:,:-1])/dr
 R[2,:,1:]=(rhpos[None,1:]*H[1,:,1:]-rhpos[None,:-1]*H[1,:,:-1])/(r[None,1:]*dr)-1j*m/r[None,1:]*H[0,:,1:]
 R+=1j*w*float(np.float32(8.8542e-12))*E
 # At least two cells outside the tube; avoid axis, outer conductor and PML joins.
 mask=np.zeros((nz,nr),bool)
 for iz0 in range(max(left+2,2),min(right-1,nz-2)):
  mask[iz0]=(r>=r[wall[iz0]-1]+1.5*dr)&(r<r[-1]-dr/2)
 assert np.max(abs(eps[0][mask]-1))<1e-12
 active=np.broadcast_to(mask,E.shape).copy();active[0,:,-1]=False
 W=np.maximum(mass,0)
 vacuum_error=float(np.sqrt(np.sum(W[active]*abs((R-J)[active])**2)/max(np.sum(W[active]*abs(J[active])**2),1e-30)))
 defect=p_source-p_species.sum()-p_out
 return dict(case=folder.name,variant=int(var),pml=pml,mode=int(m),grid=[int(nr),int(nz)],native_relative_residual=residual,lossless_vacuum_pair_adjoint_check=pair,vacuum_native_Ampere_relative_defect=vacuum_error,source_work_W=p_source,species_work_W=p_species.tolist(),outgoing_axial_flux_W=p_out,defect_W=float(defect),source_real_fraction_of_complex_power=float(abs(S.real)/max(abs(S),1e-30)),max_sigma_abs=float(abs(sigma).max()),relative_defect=float(defect/max(abs(p_source),abs(p_species.sum()),1e-30)),operator_quadratic_W=p_operator,source_vs_matrix_work_W=p_source-p_operator,max_abs_native_E_Vm=float(abs(E).max()),source_X_engineering_mOhm=float(-2*S.imag/I**2*1000),exported_species_work_W=exported.tolist(),scope='Cold diagnostic stencil experiment, not a validated production result')
results=[]
for p in sorted(D.glob('6.1.2@*')):
 if list(p.glob('region9_audit_m*.bin')):results.append(read(p))
base=D/'6.1.1@102';control=D/('6.1.2@31' if args.vacuum else '6.1.2@11')
reg={}
for name in ([] if args.vacuum else ['Erf_all_m_0.dat','deposition_0.dat','dielectric_stat_0.dat']):
 a=np.loadtxt(base/name);b=np.loadtxt(control/name)
 diff=float(np.linalg.norm(a-b)/max(np.linalg.norm(a),1e-30));assert diff<1e-12,(name,diff);reg[name]=diff
for p in D.glob('6.1.2@*'):
 if not(p/'plasma_0.dat').exists():continue
 a=np.loadtxt(control/'dielectric_stat_0.dat');b=np.loadtxt(p/'dielectric_stat_0.dat');np.testing.assert_array_equal(a,b)
 a=np.loadtxt(control/'plasma_0.dat').reshape(4,-1);b=np.loadtxt(p/'plasma_0.dat').reshape(4,-1);np.testing.assert_array_equal(a[:3],b[:3])
report=dict(baseline_field_deposition_moment_regression=reg,backgrounds_identical=True,controls=results)
(OUT/('audit_vacuum.json' if args.vacuum else 'audit.json')).write_text(json.dumps(report,indent=2)+'\n')
for r in results:print(r['case'],'var',r['variant'],'PML',r['pml'],'res',r['native_relative_residual'],'Psource',r['source_work_W'],'Pabs',sum(r['species_work_W']),'Pout',r['outgoing_axial_flux_W'],'gap',r['relative_defect'],'vac_Ampere',r['vacuum_native_Ampere_relative_defect'])
