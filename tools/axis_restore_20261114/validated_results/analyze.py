from pathlib import Path
import sys,json,hashlib,argparse,re
import numpy as np
root=Path('D:/Data/resource/vasimr_hodge_precond_20261113/analysis_root');sys.path.insert(0,str(root/'scripts/vasimr_hodge_precond_20261113'));from cell_common import load,PI,warm_cells,read_cell
p=argparse.ArgumentParser();p.add_argument('--case',type=int,required=True);args=p.parse_args();num=args.case
C=Path('D:/Data/resource/vasimr_axis_restore_20261114');f=C/f'collected_6.1.33@{num}';O=C/'analysis';O.mkdir(exist_ok=True)
for x in json.loads((f/'transfer_hashes.json').read_text(encoding='utf-8-sig')):assert hashlib.sha256((f/x['name']).read_bytes()).hexdigest()==x['sha256']
d=load(f);nr,nz,m=d['nr'],d['nz'],d['m'];r,z=d['r'],d['z'];v=d['pm'].copy();v[[0,-1]]*=.5
before_num={1:1,2:2,3:5,4:6}[num];oldfolder=Path(f'D:/Data/resource/vasimr_axis_20261114/collected_6.1.32@{before_num}');old=load(oldfolder)
for k in ['r','z','J']:np.testing.assert_array_equal(d[k],old[k])
for name,blocks,keep in [('plasma_0.dat',4,3),('dielectric_stat_0.dat',13,13)]:np.testing.assert_array_equal(np.loadtxt(f/name).reshape(blocks,nz,nr)[:keep],np.loadtxt(oldfolder/name).reshape(blocks,nz,nr)[:keep])
assert d['metrics']['linear_relative_residual']<1e-6 and d['pml']==0
E,N=d['E'],d['N'];peak=max(abs(E).max(),1e-20)
checks=dict(Er_half_axis=float(abs(E[0,1:-1,0]-E[0,1:-1,1]).max()/peak),Etheta_axis=float(abs(E[1,1:-1,0]-1j*m*(1.5*E[0,1:-1,0]-.5*E[0,1:-1,1])).max()/peak),Ez_axis=float(abs(E[2,1:-1,0]).max()/peak),PEC=max(float(abs(E[:2,[0,-1]]).max()/peak),float(abs(E[1:,:,-1]).max()/peak)))
assert max(checks.values())<1e-6,checks
cgp,_=read_cell(f,d);power=(d['dep']*v).sum(axis=(1,2));ion=warm_cells(d,d['dep'][0]);electron=cgp[1].sum(axis=0);dz=z[1]-z[0]
np.testing.assert_allclose([ion.sum(),electron.sum()],power,rtol=2e-8,atol=1e-9)
with next(f.glob('material_quadrature_m*.bin')).open('rb') as st:
 np.testing.assert_array_equal(np.fromfile(st,'<i4',3),[nr,nz,m]);ledger=np.fromfile(st,'<f8').reshape(2,nz,nr);assert not st.read(1)
np.testing.assert_allclose(PI*np.real(np.sum(N.conj()*d['Jp'],axis=0))+ledger.sum(axis=0),d['dep'].sum(axis=0),rtol=2e-8,atol=2e-7)
j=np.argmin(abs(z-.24));source=d['metrics']['source_W']
bpath=re.search(r"(?im)^\s*b0Dir\s*=\s*'([^']+)'",(f/'1input.nml').read_text()).group(1)
br,bz=np.loadtxt(Path(bpath)).reshape(2,nz,nr);br[:,0]=0;ba=np.hypot(br,bz);br,bz=br/ba,bz/ba
pointplus=(bz*N[0]+1j*N[1]-br*N[2])/np.sqrt(2);oldplus=(bz*old['N'][0]+1j*old['N'][1]-br*old['N'][2])/np.sqrt(2)
report=dict(case=f.name,mode=int(m),nr=int(nr),nz=int(nz),raw=d['metrics']['linear_relative_residual'],source_W=source,species_W=power.tolist(),gap_W=float(source-power.sum()),relative_gap=float(abs(source-power.sum())/max(abs(source),abs(power.sum()),1e-30)),axis_and_PEC_relative_errors=checks,point_axis_Eplus_at_z0p24_Vpm=float(abs(pointplus[j,0])),before_point_axis_Eplus_at_z0p24_Vpm=float(abs(oldplus[j,0])),same_antenna_and_frozen_profiles=True,negative_cell_work_W=float(np.minimum(ion,0).sum()),all_collected_hashes_checked=True,old_axis_rows_enforced=True)
np.savez_compressed(O/f'case{num}_plots.npz',r=r,z=z,zcell=(z[1:]+z[:-1])/2,line=np.array([ion.sum(axis=1),electron.sum(axis=1)])/dz,ion_cell=ion.astype(np.float32),electron_cell=electron.astype(np.float32),etheta=E[1].astype(np.complex64),pointplus=pointplus.astype(np.complex64),point_ion=d['dep'][0]/(2*PI),brhat=br,bzhat=bz)
(O/f'case{num}.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
