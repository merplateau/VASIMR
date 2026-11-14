from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize,LogNorm,SymLogNorm
R=Path(__file__).resolve().parents[2];O=R/'output/magnetic_beach_20261114';D=R/'data/magnetic_beach_20261114/production'
p=np.load(O/'profiles.npz');r,z=p['r'],p['z'];meta=json.loads((D/'input_checks.json').read_text());bres=meta['magnetic_field']['Bres_T']
plt.rcParams.update({'font.size':10})
def marks(ax):
 ax.axvspan(-1.22,-.58,color='#bdbdbd',alpha=.24,zorder=0)
 ax.axvline(.9,c='#a50026',ls='--',lw=.9)
 ax.set_xlim(-1.5,1.5)
fig,axs=plt.subplots(2,1,figsize=(11,5.4),layout='constrained')
ax=axs[0];ax.plot(z,p['bz'][:,0],c='C0',label=r'Axis $B_z$');ax.axhline(bres,c='#a50026',ls=':',label=r'$\Omega_i=\omega$');ax.set(ylabel='B (T)',title='Straight magnetic beach: 560 kHz, Ar+, Ti_parallel = Ti_perp = Te = 3 eV, U = 0')
ax2=ax.twinx();ax2.plot(z,p['density'][:,0]/1e19,c='C2',ls='--',label='Axis density');ax2.set(ylabel=r'$n_i(0,z)$ ($10^{19}$ m$^{-3}$)');marks(ax);ax.legend(loc='upper right');ax2.legend(loc='lower left');ax.text(-.9,2.5,'Antenna',ha='center');ax.text(.93,2.5,'ICR',color='#a50026')
im=axs[1].pcolormesh(z,r,p['density'].T/1e19,cmap='viridis',shading='auto',rasterized=True);axs[1].plot([-1.5,1.5],[.06,.06],c='.3',lw=.7);axs[1].plot([-1.2,-.6],[.065,.065],lw=5,c='#d95f02',label='Antenna footprint');axs[1].set(xlabel='z (m)',ylabel='r (m)',ylim=(0,.08));marks(axs[1]);axs[1].legend(loc='upper right');fig.colorbar(im,ax=axs[1],label=r'$n_i$ ($10^{19}$ m$^{-3}$)')
for ext in ['png','pdf']:fig.savefig(O/f'background.{ext}',dpi=180)
plt.close(fig)
cases=[i for i in [23,24] if (D/'export'/f'case{i}_plots.npz').exists()]
if not cases:
 print('Background plotted; waiting for solved fields');raise SystemExit(0)
ds=[np.load(D/'export'/f'case{i}_plots.npz') for i in cases];recs=[json.loads((D/'export'/f'case{i}.json').read_text()) for i in cases]
V=np.pi*np.diff(r*r)[None,:]*np.diff(z)[:,None];zc=(z[1:]+z[:-1])/2
fig,axs=plt.subplots(3,len(ds),figsize=(6*len(ds),9),layout='constrained',squeeze=False)
for j,(d,rec) in enumerate(zip(ds,recs)):
 for row,key,cmap in [(0,'etheta','RdBu_r'),(1,'pointplus','magma')]:
  q=d[key].real if row==0 else abs(d[key]);v=max(abs(q).max(),1e-30);norm=Normalize(-v,v) if row==0 else LogNorm(v*1e-6,v)
  im=axs[row,j].pcolormesh(z,r,q.T,cmap=cmap,norm=norm,shading='auto',rasterized=True)
  axs[row,j].set(title=[r'Re $E_\theta$',r'$|E_+|$ (log colour)'][row]+f', m={rec["mode"]:+d}',xlabel='z (m)',ylabel='r (m)',ylim=(0,.08));marks(axs[row,j]);fig.colorbar(im,ax=axs[row,j],label='V/m')
 q=d['ion_cell']/V;v=max(abs(q).max(),1e-30)
 im=axs[2,j].pcolormesh(z,r,q.T,cmap='RdBu_r',norm=Normalize(-v,v),shading='flat',rasterized=True);axs[2,j].set(title=f'Signed ion deposition (linear), m={rec["mode"]:+d}',xlabel='z (m)',ylabel='r (m)',ylim=(0,.06));marks(axs[2,j]);fig.colorbar(im,ax=axs[2,j],label=r'W m$^{-3}$')
fig.suptitle('Magnetic beach: source region shaded; axis ion-cyclotron surface dashed')
for ext in ['png','pdf']:fig.savefig(O/f'fields_deposition.{ext}',dpi=180)
plt.close(fig)
fig,axs=plt.subplots(3,1,figsize=(11,8.4),layout='constrained')
for d,rec in zip(ds,recs):
 label=f'm={rec["mode"]:+d}';axs[0].plot(zc,d['line'][0]*1e3,label=label+' ions');axs[0].plot(zc,d['line'][1]*1e3,'--',label=label+' electrons')
 source_free=zc>-.58
 axs[1].plot(zc[source_free],d['poynting_z_W'][source_free]*1e3,label=label)
 radial=(r<.06)[None,:]
 e2=(abs(d['pointplus'])**2*radial*r[None,:]).sum(axis=1)*(r[1]-r[0])*2*np.pi/(np.pi*.06**2)
 axs[2].semilogy(z,np.sqrt(e2),label=label)
for ax in axs:marks(ax);ax.axhline(0,c='.5',lw=.5) if ax is not axs[2] else None;ax.legend(loc='best');ax.set_xlabel('z (m)');ax.grid(alpha=.2)
axs[0].set(ylabel=r'dP/dz (mW m$^{-1}$)',title='Signed deposition; grey = antenna, red dashed = axis ICR')
axs[1].set(ylabel=r'$P_{{\rm EM},z}$ (mW)',title='Axial electromagnetic Poynting flux beyond the antenna (+z positive; EM flux only)')
axs[2].set(ylabel=r'RMS $|E_+|$ (V m$^{-1}$)',title='Plasma-area RMS field amplitude (log ordinate)')
for ext in ['png','pdf']:fig.savefig(O/f'axial_power_transport.{ext}',dpi=180)
plt.close(fig)
summary=dict(cases=recs,total_source_W=sum(x['source_W'] for x in recs),total_species_W=np.sum([x['species_W'] for x in recs],axis=0).tolist(),note='Signed powers preserved. Modal powers add; complex fields shown separately. Poynting is EM flux, not total kinetic wave-energy flux.')
(O/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
