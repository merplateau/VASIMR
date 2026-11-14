from pathlib import Path
import numpy as np,json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
R=Path(__file__).resolve().parents[2];O=R/'output/vasimr_gaussian_tail_20261114';F=R/'data/vasimr_gaussian_tail_20261114/export';B=R/'output/vasimr_axis_restore_20261114'
a,b=[np.load(B/f'case{i}_plots.npz') for i in [3,4]];c,d=[np.load(F/f'case{i}_plots.npz') for i in [13,14]];r,z=a['r'],a['z'];V=np.pi*np.diff(r*r)[None,:]*np.diff(z)[:,None]
old=[(a[k].astype(float)+b[k])/V for k in ['ion_cell','electron_cell']];new=[(c[k].astype(float)+d[k])/V for k in ['ion_cell','electron_cell']]
plt.rcParams.update({'font.size':10})
fig,axs=plt.subplots(2,2,figsize=(11,6.6),layout='constrained')
limits=[]
for sp in range(2):
 vm=max(abs(old[sp]).max(),abs(new[sp]).max());lo=-vm if sp==0 else min(0.,old[sp].min(),new[sp].min());norm=Normalize(vmin=lo,vmax=vm);limits.append([float(lo),float(vm)])
 for j,(q,title) in enumerate([(old[sp],'Original flat fill'),(new[sp],'Gaussian fill, sigma=20 mm')]):
  ax=axs[sp,j];im=ax.pcolormesh(z,r,q.T,cmap='RdBu_r' if sp==0 else 'viridis',norm=norm,shading='flat',rasterized=True);ax.plot([-.5,.21,.21,.5],[.035,.035,.1475,.1475],color='.4',lw=.6);ax.set(xlabel='z (m)',ylabel='r (m)',title=title if sp==0 else ['Ion','Electron'][sp],xlim=(-.5,.5),ylim=(0,.15))
 fig.colorbar(im,ax=list(axs[sp]),label=['Ion','Electron'][sp]+r' deposition (W m$^{-3}$)')
fig.suptitle('Linear colour scales; m=-1 and +1 summed; same range for each before/after pair')
for ext in ['png','pdf']:fig.savefig(O/f'deposition_linear_full.{ext}',dpi=180)
plt.close(fig)
zc=(z[1:]+z[:-1])/2;rc=(r[1:]+r[:-1])/2;mask=(zc[:,None]>=.21)&(zc[:,None]<=.38)&(rc[None,:]>=.035)&(rc[None,:]<=.09)
vm=max(abs(old[0][mask]).max(),abs(new[0][mask]).max());step=10**np.floor(np.log10(vm))/5;vm=np.ceil(vm/step)*step
fig,axs=plt.subplots(1,2,figsize=(11,3.8),layout='constrained');norm=Normalize(vmin=-vm,vmax=vm)
for ax,q,title in zip(axs,[old[0],new[0]],['Original flat fill','Gaussian fill, sigma=20 mm']):
 im=ax.pcolormesh(z,r,q.T,cmap='RdBu_r',norm=norm,shading='flat',rasterized=True);ax.set(xlabel='z (m)',ylabel='r (m)',xlim=(.21,.38),ylim=(.035,.09),title=title)
fig.colorbar(im,ax=list(axs),label=r'Ion deposition (W m$^{-3}$)');fig.suptitle('Nozzle detail: linear, shared colour range; no smoothing')
for ext in ['png','pdf']:fig.savefig(O/f'deposition_linear_nozzle.{ext}',dpi=180)
(O/'linear_plot_ranges.json').write_text(json.dumps(dict(full_species_ranges_Wpm3=limits,nozzle_ion_range_Wpm3=[-float(vm),float(vm)],nozzle_z_m=[.21,.38],nozzle_r_m=[.035,.09],normalization='linear; no percentile clipping; no smoothing'),indent=2)+'\n')
print(json.dumps(dict(full=limits,nozzle=[-float(vm),float(vm)])))
