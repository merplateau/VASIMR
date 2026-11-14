from pathlib import Path
import numpy as np,json,re,hashlib,zipfile
R=Path(__file__).resolve().parents[2];D=R/'data/magnetic_beach_20261114/production';O=R/'output/magnetic_beach_20261114'
D.mkdir(exist_ok=True);O.mkdir(exist_ok=True)
nr,nz=61,601;r=np.linspace(0,.08,nr);z=np.linspace(-1.5,1.5,nz)
mi=40*1.6726231e-27;qi=float(np.float32(1.6022e-19));pi=float(np.float32(3.1415926));omega=2*pi*560e3;bres=omega*mi/qi
# Linear, current-free, solenoidal magnetic beach: both divergence and curl
# vanish analytically. No spurious radial current or magnetic null is added.
g=-.5*bres;bz=np.broadcast_to(bres*(1.45-.5*z[:,None]),(nz,nr)).copy();br=np.broadcast_to(-.5*g*r[None,:],(nz,nr)).copy()
sigma=.025;rp=.06;rad=np.exp(-r*r/(2*sigma*sigma));taper=np.ones(nr);edge=(r>.05)&(r<rp)
taper[edge]=.5*(1+np.cos(np.pi*(r[edge]-.05)/.01));taper[r>=rp]=0
density=1e19*(bz/bz[nz//2,0])*rad[None,:]*taper[None,:]
# Tiny positive values outside the explicit plasma are not active material.
density=np.maximum(density,1e7);mom=np.zeros((13,nz,nr));mom[7:9]=3.;mom[11:13]=100.
den=np.zeros((13,nz,nr));den[7]=density
files=[]
for name,a,fmt in [('B0.dat',np.array([br,bz]),'%12.4E'),('density.dat',den,'%.17e'),('moments.dat',mom,'%.17e')]:
 p=D/name;np.savetxt(p,a.reshape(-1,nr),fmt=fmt);files.append(p)
# Unused legacy tables are local to this case as well; no unrelated frozen
# VASIMR input is silently reused for a grid of different dimensions.
for name,a,fmt in [('kap.dat',np.full((nz,nr),20.),'%12.4E'),('plasma_load.dat',np.stack([np.broadcast_to((r<rp)[None,:],(nz,nr)),density,np.full((nz,nr),3.),np.zeros((nz,nr))]),'%12.5E')]:
 p=D/name;np.savetxt(p,a.reshape(-1,nr),fmt=fmt);files.append(p)
base=(R/'data/vasimr_gaussian_tail_20261114/6.1.33@13.nml').read_text();base=base[base.index('&ini'):]
remote='D:\\Data\\resource\\magnetic_beach_20261114\\production'
for number,m in [(23,-1),(24,1)]:
 t=base.replace('6.1.33@13',f'6.1.33@{number}')
 values=dict(nr=nr,nz=nz,r_var_1=rp,r_met_1=.08,z_vac_1=1.5,iswitch_wall_expansion=0,region9CutCellInterface=0,b0_static_scale_factor='1.0d0',z_resonance=.9,za=-.9,la=.6,ra=.063,width_r=.004,width_z=.02,m_specific=m,till_uni=3.,tipp_uni=3.,tell_uni=3.,t2pp_uni=3.,vz0=1.0e4,vl_in_FDFD=0.,max_density_set='1.0d19',n0_set='1.0d19',density_floor_fraction='1.0d-12',width_ne_r=sigma,quanboRequireStatisticalIonClosure=0,quanboAssumeZeroParallelFlow=1,quanboGmresMaxIterations=1800)
 for key,val in values.items():
  t,count=re.subn(r'(?im)^(\s*'+key+r'\s*=\s*)[^\n]+',lambda match:match[1]+str(val),t);assert count==1,(key,count)
 for key,name in [('b0Dir','B0.dat'),('kapDir','kap.dat'),('plasmaLoadDir','plasma_load.dat'),('dev_fdfd_density_snapshot','density.dat'),('dev_fdfd_temperature_snapshot','moments.dat'),('dev_fdfd_velocity_snapshot','moments.dat')]:
  t,count=re.subn(r"(?im)^(\s*"+key+r"\s*=\s*)'[^']+'",lambda match:match[1]+"'"+remote+'\\'+name+"'",t);assert count==1
 p=D/f'6.1.33@{number}.nml';p.write_text('! Straight magnetic beach; centre n(0,0)=1e19 m-3; Ti_parallel=Ti_perp=Te=3 eV; U=0.\n! Exact divergence-free linear beach; retain the verified v6.1.33 Maxwell/PEC straight-pipe operators.\n'+t);files.append(p)
# Verify the actual text replay, including the fixed-width magnetic map.
br_file,bz_file=np.loadtxt(D/'B0.dat').reshape(2,nz,nr)
assert np.all(np.diff(bz_file[:,0])<0) and np.all(bz_file>0)
np.testing.assert_allclose(np.loadtxt(D/'density.dat').reshape(13,nz,nr)[7],density,rtol=0,atol=0)
assert density[nz//2,0]==1e19 and np.all(mom[5]==0) and np.all(mom[7:9]==3)
div=np.gradient(br,r,axis=1)+np.divide(br,r[None,:],out=np.full_like(br,-g/2),where=r[None,:]>0)+np.gradient(bz,z,axis=0)
assert np.max(np.abs(div))<1e-10
manifest=dict(passed=True,description='Idealized straight argon magnetic beach, not the nozzle/PIC background',centre_density_m3=1e19,normalization='ni(r=0,z=0)=1e19 m^-3',density='1e19 * Bz(z)/Bz(0) * exp(-r^2/(2*0.025^2)); smooth cosine taper r=0.05..0.06 m; outside plasma floor=1e7, inactive',temperatures_eV=dict(Ti_parallel=3,Ti_perp=3,Te=3),U_parallel_mps=0,magnetic_field=dict(Bz='Bres*(1.45-0.5*z)',Br='0.25*Bres*r',Bres_T=bres,axis_B_high_T=float(bz[0,0]),axis_B_low_T=float(bz[-1,0]),analytic_max_abs_divB_Tpm=float(np.max(abs(div)))),antenna=dict(type=11,description='same series-fed dual-strip right helix',centre_z_m=-.9,length_m=.6,radius_m=.063,peak_current_A=1.,axis_B_over_Bres_at_centre=1.9),axis_cyclotron_z_m=.9,antenna_centre_to_cyclotron_m=1.8,antenna_downstream_edge_to_cyclotron_m=1.48,grid=dict(nr=nr,nz=nz,dr_m=float(r[1]-r[0]),dz_m=float(z[1]-z[0]),plasma_radius_m=rp,conductor_radius_m=.08,z_min_m=-1.5,z_max_m=1.5),electrons='cold collisional response retained, iswitch_fdfd_electron_collisions=1',ion_response='kinetic E+ with J=8/NH=8 response bank; 3 eV',boundary='PEC external electromagnetic and auxiliary truncation; built-in straight-pipe compatible axis (selector 0; selector 8 only supports step geometry); no nozzle expansion',numerical_source='v6.1.33, unchanged executable',cold_FW_window_not_used_to_tune_density=True,files=[dict(name=p.name,bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in files])
(D/'input_checks.json').write_text(json.dumps(manifest,indent=2)+'\n')
np.savez_compressed(O/'profiles.npz',r=r,z=z,br=br_file,bz=bz_file,density=density,temperature=np.full_like(density,3.))
with zipfile.ZipFile(D/'inputs.zip','w',zipfile.ZIP_DEFLATED) as zz:
 for p in files+[D/'input_checks.json']:zz.write(p,p.name)
(D/'inputs.sha256').write_text(hashlib.sha256((D/'inputs.zip').read_bytes()).hexdigest())
print(json.dumps({k:v for k,v in manifest.items() if k!='files'},indent=2))
