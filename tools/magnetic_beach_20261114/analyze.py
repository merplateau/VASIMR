"""Remote analysis of native fields with the new straight-pipe geometry."""
from pathlib import Path
import sys,json,argparse,hashlib
import numpy as np
sys.path.insert(0,'D:/Data/resource/vasimr_hodge_precond_20261113/analysis_root/scripts/vasimr_hodge_precond_20261113')
from cell_common import load,read_cell,PI
parser=argparse.ArgumentParser();parser.add_argument('--case',type=int,required=True);num=parser.parse_args().case
C=Path('D:/Data/resource/magnetic_beach_20261114/production');F=Path(f'D:/Data/6.1.33@{num}');O=C/'analysis';O.mkdir(exist_ok=True)
d=load(F);r,z=d['r'],d['z'];nr,nz,m=d['nr'],d['nz'],d['m'];dr=r[1]-r[0];dz=z[1]-z[0]
assert (nr,nz)==(61,601) and d['pml']==0 and d['metrics']['linear_relative_residual']<=1e-6
volweights=d['pm'].copy();volweights[[0,-1]]*=.5;power=(d['dep']*volweights).sum(axis=(1,2))
# Conservative nodal-to-cell redistribution of signed ion work, using the
# actual 6-cm straight plasma radius rather than a previous nozzle mask.
rm=(r[:-1]+r[1:])/2;vl=(rm**2-r[:-1]**2)/2;vr=(r[1:]**2-rm**2)/2;w=d['dep'][0]
ion=(w[:-1,:-1]*vl+w[:-1,1:]*vr+w[1:,:-1]*vl+w[1:,1:]*vr)*dz/2
ion*=rm[None,:]<.06
if list(F.glob('material_cell_*m*.bin')):
 gp,_=read_cell(F,d);electron=gp[1].sum(axis=0)
else:
 w=d['dep'][1]
 electron=(w[:-1,:-1]*vl+w[:-1,1:]*vr+w[1:,:-1]*vl+w[1:,1:]*vr)*dz/2
 electron*=rm[None,:]<.06
np.testing.assert_allclose([ion.sum(),electron.sum()],power,rtol=3e-8,atol=1e-12)
pl=np.loadtxt(F/'plasma_0.dat').reshape(4,nz,nr);st=np.loadtxt(F/'dielectric_stat_0.dat').reshape(13,nz,nr)
target=np.loadtxt(C/'density.dat').reshape(13,nz,nr)[7];inside=pl[0]==1
np.testing.assert_allclose(pl[1][inside],target[inside],rtol=5.1e-5,atol=1e-10)
np.testing.assert_allclose(st[5][inside],0,rtol=0,atol=1e-12)
np.testing.assert_allclose(st[7:9][:,inside],3,rtol=0,atol=1e-12)
np.testing.assert_allclose(pl[2][inside],3,rtol=0,atol=1e-12)
br,bz=np.loadtxt(C/'B0.dat').reshape(2,nz,nr);ba=np.hypot(br,bz);ur,uz=br/ba,bz/ba
ep=(uz*d['N'][0]+1j*d['N'][1]-ur*d['N'][2])/np.sqrt(2)
E=d['E'];B=d['B'];peak=max(abs(E).max(),1e-30)
checks=dict(Er_axis=float(abs(E[0,1:-1,0]-E[0,1:-1,1]).max()/peak),Etheta_axis=float(abs(E[1,1:-1,0]-1j*m*(1.5*E[0,1:-1,0]-.5*E[0,1:-1,1])).max()/peak),Ez_axis=float(abs(E[2,1:-1,0]).max()/peak),PEC=max(float(abs(E[:2,[0,-1]]).max()/peak),float(abs(E[1:,:,-1]).max()/peak)))
assert max(checks['PEC'],checks['Ez_axis'])<1e-6,checks
# The built-in straight-pipe compatible path uses selector 0, whose axis
# assembly is distinct from selector 8 (only allowed for step geometry).
# Record Er/Etheta comparisons to the historical strong rows, do not claim
# these separate formulations impose identical row conditions.
# Same native face pairing and radial masses as region9_device_audit.
radial=(np.minimum(r[-1],r+dr/2)**2-np.maximum(0,r-dr/2)**2)/2
et=.5*(E[1,:-1]+E[1,1:]);er=.5*(E[0,:-1,:-1]+E[0,1:,:-1])
flux=PI/d['mu']*(-np.sum(radial[None,:]*np.real(et*B[0,:-1].conj()),axis=1)+np.sum((r[:-1]+dr/2)[None,:]*dr*np.real(er*B[1,:-1,:-1].conj()),axis=1))
source=d['metrics']['source_W'];zc=(z[:-1]+z[1:])/2
regions={}
for name,lo,hi in [('antenna',-1.22,-.58),('propagation_gap',-.58,.7),('cyclotron_neighbourhood',.7,1.1),('downstream',1.1,1.5)]:
 mask=(zc>=lo)&(zc<hi);regions[name]=dict(z_range_m=[lo,hi],ion_W=float(ion[mask].sum()),electron_W=float(electron[mask].sum()))
record=dict(case=f'6.1.33@{num}',mode=m,nr=int(nr),nz=int(nz),raw_residual=d['metrics']['linear_relative_residual'],source_W=source,species_W=power.tolist(),gap_W=float(source-power.sum()),relative_gap=float(abs(source-power.sum())/max(abs(source),abs(power.sum()),1e-30)),boundary_checks=checks,verified_density_temperature_zero_flow=True,regions=regions,negative_ion_work_W=float(np.minimum(ion,0).sum()),poynting_qualification='Electromagnetic axial face flux using native staggered E/B. Does not include energy flux in kinetic auxiliary variables.',native_fields_sha256=hashlib.sha256(next(F.glob('compatible_fields_m*.bin')).read_bytes()).hexdigest())
np.savez_compressed(O/f'case{num}_plots.npz',r=r,z=z,zcell=zc,etheta=E[1],pointplus=ep,ion_cell=ion,electron_cell=electron,line=np.array([ion.sum(axis=1),electron.sum(axis=1)])/dz,poynting_z_W=flux,field_amplitude=np.sqrt(np.sum(abs(d['N'])**2,axis=0)))
(O/f'case{num}.json').write_text(json.dumps(record,indent=2)+'\n');print(json.dumps(record,indent=2))
