from pathlib import Path
import numpy as np,json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import SymLogNorm,LogNorm
R=Path(__file__).resolve().parents[2];O=R/'output/vasimr_gaussian_tail_20261114';F=R/'data/vasimr_gaussian_tail_20261114/export';B=R/'output/vasimr_axis_restore_20261114'
a,b=[np.load(B/f'case{i}_plots.npz') for i in [3,4]];c,d=[np.load(F/f'case{i}_plots.npz') for i in [13,14]];p=np.load(O/'profiles.npz');r,z=a['r'],a['z'];vol=np.pi*np.diff(r*r)[None,:]*np.diff(z)[:,None]
old=[a['ion_cell']+b['ion_cell'],a['electron_cell']+b['electron_cell']];new=[c['ion_cell']+d['ion_cell'],c['electron_cell']+d['electron_cell']]
fig,axs=plt.subplots(2,2,figsize=(11,7),layout='constrained')
for ax,q,title in [(axs[0,0],old[0]/vol,'Original flat fill'),(axs[0,1],new[0]/vol,'Gaussian radial fill (sigma=20 mm)')]:
 im=ax.pcolormesh(z,r,q.T,cmap='RdBu_r',norm=SymLogNorm(linthresh=.05,vmin=-200,vmax=200),shading='flat',rasterized=True);ax.contour(z,r,p['Neff'].T,levels=[20],colors='black',linewidths=.7,linestyles='--');ax.set(xlim=(.19,.39),ylim=(.025,.09),xlabel='z (m)',ylabel='r (m)',title=title);fig.colorbar(im,ax=ax,label=r'Signed ion cell work (W m$^{-3}$)')
for sp,ax,label in [(0,axs[1,0],'Ion axial deposition'),(1,axs[1,1],'Electron axial deposition')]:
 ax.plot(a['zcell'],(a['line'][sp]+b['line'][sp])*1000,'--',label='Original');ax.plot(c['zcell'],(c['line'][sp]+d['line'][sp])*1000,label='Gaussian fill');ax.axhline(0,color='.5',lw=.6);ax.set(xlabel='z (m)',ylabel='dP/dz (mW/m)',title=label);ax.legend()
for ext in ['png','pdf']:fig.savefig(O/f'deposition_comparison.{ext}',dpi=180)
plt.close(fig)
fig,axs=plt.subplots(2,2,figsize=(11,7),layout='constrained')
for ax,q,label in [(axs[0,0],new[0]/vol,'Ion: signed'),(axs[0,1],new[1]/vol,'Electron')]:
 vm=max(abs(q).max(),1e-30);norm=SymLogNorm(linthresh=.1,vmin=-vm,vmax=vm) if label.startswith('Ion') else LogNorm(vmin=vm*1e-5,vmax=vm);data=q if label.startswith('Ion') else np.ma.masked_less_equal(q,0)
 im=ax.pcolormesh(z,r,data.T,cmap='RdBu_r' if label.startswith('Ion') else 'viridis',norm=norm,shading='flat',rasterized=True);ax.set(xlabel='z (m)',ylabel='r (m)',title=label);fig.colorbar(im,ax=ax,label=r'W/m$^3$')
for sp,ax in enumerate(axs[1]):
 ax.plot(c['zcell'],c['line'][sp]*1000,'--',label='m=-1');ax.plot(d['zcell'],d['line'][sp]*1000,':',label='m=+1');ax.plot(c['zcell'],(c['line'][sp]+d['line'][sp])*1000,color='black',label='Sum');ax.axhline(0,color='.5',lw=.6);ax.set(xlabel='z (m)',ylabel='dP/dz (mW/m)');ax.legend()
for ext in ['png','pdf']:fig.savefig(O/f'gaussian_full_deposition.{ext}',dpi=180)
plt.close(fig)
