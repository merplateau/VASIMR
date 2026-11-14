from pathlib import Path
import numpy as np,json,hashlib,re,zipfile
from scipy.special import erf
R=Path(__file__).resolve().parents[2];P=R/'data/vasimr_pml_repair_20261111/padding_fixed/pad0';D=R/'data/vasimr_gaussian_tail_20261114';O=R/'output/vasimr_gaussian_tail_20261114'
N=np.loadtxt(P/'density.dat').reshape(13,301,181);M=np.loadtxt(P/'moments.dat').reshape(13,301,181);nr,nz=181,301;r=np.arange(nr)/1200;z=-.5+np.arange(nz)/300
nnew=N.copy();mnew=M.copy();nmask=np.zeros((nz,nr),bool);tmask=nmask.copy();sigma=.020;join=.005;density_min=float(N[7][N[7]>0].min());floor=float(N[7].max()*1e-4);threshold=50.;anchors=[]
for j,zj in enumerate(z):
 if zj<.21-1e-12:continue
 physical=(M[7,j]>0)&(M[8,j]>0)&(r<=.1475+1e-12)
 density_trusted=(N[7,j]>2*floor)&physical
 temp_trusted=(M[12,j]>=threshold)&(M[11,j]>1e-10)&(M[7,j]>3)&(M[8,j]>3)&physical
 row=dict(z_m=float(zj),values={})
 for name,src,dst,fbase,trusted in [('density',N[7,j],nnew[7,j],density_min,density_trusted),('Ti_parallel',M[7,j],mnew[7,j],3.,temp_trusted),('Ti_perp',M[8,j],mnew[8,j],3.,temp_trusted)]:
  ids=np.flatnonzero(trusted)
  if len(ids)<5:raise ValueError(f'Insufficient trusted edge samples for {name} at z={zj}')
  edge=int(ids[-1]);tail=physical&(r>r[edge]);x=r[tail]-r[edge];fit=ids[-5:];excess=src[fit]-fbase;assert np.all(excess>0)
  slope=float(np.polyfit(r[fit]-r[edge],np.log(excess),1)[0])
  if name=='density':slope=min(0.,slope)
  exponent=slope*join*np.sqrt(np.pi)/2*erf(x/join)-x*x/(2*sigma*sigma)
  dst[tail]=fbase+(src[edge]-fbase)*np.exp(exponent)
  row['values'][name]=dict(anchor_r_m=float(r[edge]),anchor_value=float(src[edge]),baseline=fbase,log_slope_per_m=slope,anchor_Neff=float(M[12,j,edge]))
  if name=='density':nmask[j]=tail
  else:tmask[j]|=tail
 anchors.append(row)
assert np.all(np.isfinite(nnew)) and np.all(np.isfinite(mnew))
assert np.all(nnew[7,nmask]>0) and np.all(mnew[7:9][:,tmask]>=3)
assert np.max(mnew[8,tmask]/mnew[7,tmask])<=9+1e-10
for k in range(13):
 if k!=7:np.testing.assert_array_equal(nnew[k],N[k])
 if k not in [7,8]:np.testing.assert_array_equal(mnew[k],M[k])
np.testing.assert_array_equal(nnew[7,~nmask],N[7,~nmask]);np.testing.assert_array_equal(mnew[7:9][:,~tmask],M[7:9][:,~tmask]);np.testing.assert_array_equal(mnew[5],M[5]);assert not np.any((nmask|tmask)[z<.21-1e-12])
paths=[]
for name,a in [('density_gaussian.dat',nnew),('moments_gaussian.dat',mnew)]:
 p=D/name;np.savetxt(p,a.reshape(-1,nr),fmt='%.17e');np.testing.assert_array_equal(a,np.loadtxt(p).reshape(a.shape));paths.append(p)
base=R/'data/vasimr_axis_restore_20261114/candidate';remote='D:\\Data\\resource\\vasimr_gaussian_tail_20261114'
for number,old in [(13,3),(14,4)]:
 t=(base/f'6.1.33@{old}.nml').read_text().replace(f'6.1.33@{old}',f'6.1.33@{number}')
 for key,name in [('dev_fdfd_density_snapshot','density_gaussian.dat'),('dev_fdfd_temperature_snapshot','moments_gaussian.dat')]:
  t,count=re.subn(r"(?im)^(\s*"+key+r"\s*=\s*)'[^']+'",lambda m:m[1]+"'"+remote+'\\'+name+"'",t);assert count==1
 p=D/f'6.1.33@{number}.nml';p.write_text(t);paths.append(p)
checks=dict(passed=True,trusted_core_preserved_exactly=True,upstream_preserved_exactly=True,only_density_block8_and_temperature_blocks8_9_changed=True,flow_B_antenna_PEC_unchanged=True,text_roundtrip_exact=True,changed_density_nodes=int(nmask.sum()),changed_temperature_nodes=int(tmask.sum()),minimum_density_m3=density_min,sigma_r_m=sigma,slope_relaxation_width_m=join,temperature_baseline_eV=3.,definition='f=fbase+(fa-fbase)*exp(sa*L*sqrt(pi)/2*erf((r-ra)/L)-(r-ra)^2/(2*sigma^2)); sa is log-excess slope fitted to last five trusted radial nodes; density slope nonpositive. Matches edge value and fitted slope; far tail Gaussian. RF fields are not smoothed.',density_anchor_rule='outermost physical node n>2*original floor; preserve larger measured densities',temperature_anchor_rule='outermost physical node Neff>=50 and both Ti>3eV; avoid already mixed near-threshold edge points. Preserve this more reliable core.',changed_axial_domain='z>=0.21 only',original_hashes={name:hashlib.sha256((P/name).read_bytes()).hexdigest() for name in ['density.dat','moments.dat','B0.dat']},files=[dict(name=p.name,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),bytes=p.stat().st_size) for p in paths],anchors=anchors)
(O/'input_checks.json').write_text(json.dumps(checks,indent=2)+'\n');np.savez_compressed(O/'profiles.npz',r=r,z=z,density_old=N[7],density_new=nnew[7],Tpar_old=M[7],Tpar_new=mnew[7],Tperp_old=M[8],Tperp_new=mnew[8],Neff=M[12],density_changed=nmask,temperature_changed=tmask)
paths+=[O/'input_checks.json']
with zipfile.ZipFile(D/'inputs.zip','w',zipfile.ZIP_DEFLATED) as zz:
 for p in paths:zz.write(p,p.name)
(D/'inputs.sha256').write_text(hashlib.sha256((D/'inputs.zip').read_bytes()).hexdigest());print(json.dumps({k:v for k,v in checks.items() if k not in ['anchors','files']},indent=2))
