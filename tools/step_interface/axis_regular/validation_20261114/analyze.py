"""Independent native-field/work validation for production regular auxiliary results."""
from pathlib import Path
import sys,json,argparse,hashlib
import numpy as np
R=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(R/'scripts/vasimr_hodge_precond_20261113'))
from cell_common import load,PI,read_cell,read_warm,warm_cells,nodal_tensors
p=argparse.ArgumentParser();p.add_argument('--case',type=int,required=True);num=p.parse_args().case
D=R/'data/vasimr_axis_20261114';f=D/f'collected_6.1.32@{num}';O=R/'output/vasimr_axis_20261114';O.mkdir(exist_ok=True)
for x in json.loads((f/'transfer_hashes.json').read_text(encoding='utf-8-sig')):assert hashlib.sha256((f/x['name']).read_bytes()).hexdigest()==x['sha256']
d=load(f);nr,nz,m=d['nr'],d['nz'],d['m'];r,z=d['r'],d['z'];dr,dz=r[1]-r[0],z[1]-z[0];nn=nr*nz
oldnum={1:6,2:11,3:10,4:12,5:14,6:15}[num]
oldfolder=R/f'data/vasimr_hodge_precond_20261113/collected_6.1.30@{oldnum}'
old=load(oldfolder)
for key in ['r','z','J']:
 np.testing.assert_array_equal(d[key],old[key])
# Fourth plasma record is solved power, not an input profile.
np.testing.assert_array_equal(np.loadtxt(f/'plasma_0.dat').reshape(4,nz,nr)[:3],np.loadtxt(oldfolder/'plasma_0.dat').reshape(4,nz,nr)[:3])
np.testing.assert_array_equal(np.loadtxt(f/'dielectric_stat_0.dat'),np.loadtxt(oldfolder/'dielectric_stat_0.dat'))
assert d['metrics']['linear_relative_residual']<=1e-6
assert d['pml']==0
np.testing.assert_array_equal(d['E'][1:,:,-1],0);np.testing.assert_array_equal(d['E'][:2,[0,-1]],0)
with next(f.glob('regular_channel_m*.bin')).open('rb') as st:
 n1,n2,mm,J,NH=np.fromfile(st,'<i4',5);assert (n1,n2,mm)==(nr,nz,m)
 mass=np.fromfile(st,'<f8',nn).reshape(nr,nz).T;free=np.fromfile(st,'<i4',nn).reshape(nr,nz).T!=0
 g,q=[np.fromfile(st,'<c16',nn).reshape(nr,nz).T for _ in range(2)]
 W=np.fromfile(st,'<c16',J*nn).reshape(J,nr,nz).transpose(0,2,1);assert not st.read(1)
assert np.max(abs(W[:,~free]))==0;assert np.max(abs(q[~free]))==0
with next(f.glob('material_regular_warm_gauss_m*.bin')).open('rb') as st:
 np.testing.assert_array_equal(np.fromfile(st,'<i4',4),[nr,nz,m,9]);om,eps,mu,I=np.fromfile(st,'<f8',4);assert om==d['omega'];np.testing.assert_array_equal(np.fromfile(st,'<f8',nr),r);np.testing.assert_array_equal(np.fromfile(st,'<f8',nz),z)
 N=(nr-1)*(nz-1);work=np.fromfile(st,'<f8',9*N).reshape(9,nz-1,nr-1)
 Eg,Jg=[np.fromfile(st,'<c16',27*N).reshape(3,9,nz-1,nr-1) for _ in range(2)];qg=np.fromfile(st,'<c16',9*N).reshape(9,nz-1,nr-1);assert not st.read(1)
P=R/f'data/vasimr_interface_20261113/mesh_inputs/nz{nz}' if nr==61 else R/'data/vasimr_pml_repair_20261111/padding_fixed/pad0'
br,bz=np.loadtxt(P/'B0.dat').reshape(2,nz,nr)*.714635247911930671;br[:,0]=0
xg=(np.polynomial.legendre.leggauss(3)[0]+1)/2;wg=np.polynomial.legendre.leggauss(3)[1]/2
rho=r*r;inside=((r[1:]+r[:-1])/2)[None,:]<np.where(((z[:-1]+z[1:])/2)[:,None]<.21,.035,.1475)
mc=np.zeros((nz,nr));cg=np.zeros((nz,nr),complex);oldcg=np.zeros((nz,nr),complex);export=np.zeros((nz,nr));E=d['E'];oldE=old['E']
def interp(a,N):return N[0]*a[:-1,:-1]+N[1]*a[:-1,1:]+N[2]*a[1:,:-1]+N[3]*a[1:,1:]
for k,x in enumerate(xg):
 for l,y in enumerate(xg):
  iq=3*k+l;rq=np.sqrt(rho[:-1]+x*np.diff(rho));xi=(rq-r[:-1])/dr;psi=np.array([(1-x)*(1-y),x*(1-y),(1-x)*y,x*y]);nw=np.array([(1-xi)*(1-y),xi*(1-y),(1-xi)*y,xi*y]);weight=np.diff(rho)[None,:]*dz/2*wg[k]*wg[l]*inside
  ef=np.array([(1-y)*E[0,:-1,:-1]+y*E[0,1:,:-1],interp(r[None,:]*E[1],nw)/rq[None,:],(1-xi)*E[2,:-1,:-1]+xi*E[2,:-1,1:]])
  Brr,Bzz=interp(br,nw),interp(bz,nw);B=np.hypot(Brr,Bzz);ur,uz=Brr/B,Bzz/B
  qs=interp(q,psi);unit=np.array([uz,-1j*np.ones_like(uz),-ur])/np.sqrt(2);jj=-1j*eps*om*unit*qs
  np.testing.assert_allclose(Eg[:,iq]*inside,ef*inside,rtol=2e-8,atol=1e-9)
  np.testing.assert_allclose(qg[iq],qs*inside,rtol=2e-9,atol=1e-9);np.testing.assert_allclose(Jg[:,iq],jj*inside,rtol=2e-9,atol=1e-8)
  pe=PI*weight*np.real(np.sum(ef.conj()*jj,axis=0));np.testing.assert_allclose(work[iq],pe,rtol=2e-8,atol=1e-11)
  ep=(uz*ef[0]+1j*ef[1]-ur*ef[2])/np.sqrt(2)
  oldef=np.array([(1-y)*oldE[0,:-1,:-1]+y*oldE[0,1:,:-1],interp(r[None,:]*oldE[1],nw)/rq[None,:],(1-xi)*oldE[2,:-1,:-1]+xi*oldE[2,:-1,1:]])
  oldep=(uz*oldef[0]+1j*oldef[1]-ur*oldef[2])/np.sqrt(2)
  for a,(iz,ir) in enumerate([(0,0),(0,1),(1,0),(1,1)]):
   mc[iz:iz+nz-1,ir:ir+nr-1]+=weight*psi[a];cg[iz:iz+nz-1,ir:ir+nr-1]+=weight*psi[a]*ep;export[iz:iz+nz-1,ir:ir+nr-1]+=psi[a]*work[iq]
   oldcg[iz:iz+nz-1,ir:ir+nr-1]+=weight*psi[a]*oldep
np.testing.assert_allclose(mc,mass,rtol=2e-12,atol=1e-16)
gc=np.divide(cg,mass,out=np.zeros_like(cg),where=mass>0);gc[~free]=0;np.testing.assert_allclose(g,gc,rtol=2e-8,atol=1e-9)
weak_power=PI*eps*om*np.imag(np.sum(g.conj()*mass*q));np.testing.assert_allclose(weak_power,work.sum(),rtol=2e-8,atol=1e-10)
v=d['pm'].copy();v[[0,-1]]*=.5;warm=read_warm(f,d);np.testing.assert_allclose(warm*v,export,rtol=2e-8,atol=1e-11)
with next(f.glob('material_ion_cold_node_m*.bin')).open('rb') as st:
 np.testing.assert_array_equal(np.fromfile(st,'<i4',3),[nr,nz,m]);cold=np.fromfile(st,'<f8').reshape(nz,nr);assert not st.read(1)
cgp,_=read_cell(f,d);power=np.array([(cold*v).sum()+work.sum(),cgp[1].sum()]);np.testing.assert_allclose(power,(d['dep']*v).sum(axis=(1,2)),rtol=2e-8,atol=1e-10)
with next(f.glob('material_quadrature_m*.bin')).open('rb') as st:
 np.testing.assert_array_equal(np.fromfile(st,'<i4',3),[nr,nz,m]);ledger=np.fromfile(st,'<f8').reshape(2,nz,nr);assert not st.read(1)
np.testing.assert_allclose(PI*np.real(np.sum(d['N'].conj()*d['Jp'],axis=0))+ledger.sum(axis=0),d['dep'].sum(axis=0),rtol=2e-8,atol=2e-7)
source=d['metrics']['source_W'];assert abs(source-power.sum())<max(1e-7,1e-4*abs(source))
cell_i=warm_cells(d,cold)+work.sum(axis=0);line=np.array([cell_i.sum(axis=1),cgp[1].sum(axis=(0,2))])/dz
report=dict(case=f.name,mode=m,nr=int(nr),nz=int(nz),raw=d['metrics']['linear_relative_residual'],source_W=source,species_W=power.tolist(),source_minus_species_W=float(source-power.sum()),gauss_and_weak_work_relative_difference=float(abs(work.sum()-weak_power)/max(abs(work.sum()),1e-30)),signed_negative_ion_cell_work_W=float(np.minimum(cell_i,0).sum()),all_hashes_checked=True,independent_native_field_projection_current_and_work=True,production_solution_local_structure_review_pending=True)
oldg=np.divide(oldcg,mass,out=np.zeros_like(oldcg),where=mass>0);oldg[~free]=0
oldgp,_=read_cell(oldfolder,old);oldic=warm_cells(old,old['dep'][0]);oldline=np.array([oldic.sum(axis=1),oldgp[1].sum(axis=(0,2))])/dz
report.update(reference_case=oldfolder.name,reference_axis_option=('diagnostic zero-axis' if num in [3,4] else 'previous regularity row'),identical_antenna_current_and_plasma_profiles=True,relative_native_complex_field_change={key:float(np.linalg.norm(d[key]-old[key])/np.linalg.norm(old[key])) for key in ['E','B']},reference_source_W=old['metrics']['source_W'])
np.savez_compressed(O/f'case{num}_before.npz',r=r,z=z,zcell=(z[1:]+z[:-1])/2,line=oldline,ion_cell=oldic.astype(np.float32),electron_cell=oldgp[1].sum(axis=0).astype(np.float32),etheta=oldE[1].astype(np.complex64),g=oldg)
np.savez_compressed(O/f'case{num}_plots.npz',r=r,z=z,zcell=(z[1:]+z[:-1])/2,line=line,ion_cell=cell_i.astype(np.float32),electron_cell=cgp[1].sum(axis=0).astype(np.float32),etheta=E[1].astype(np.complex64),g=g,q=q)
(O/f'case{num}.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
