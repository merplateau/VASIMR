from pathlib import Path
import sys,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[2];O=R/'output/vasimr_axis_restore_20261114';H=R/'data/vasimr_axis_history_20261114/analysis';W=R/'output/vasimr_axis_20261114'
plt.rcParams.update({'font.size':10})
def axis(n):
 d=np.load(O/f'case{n}_plots.npz');r,z=d['r'],d['z'];j=np.argmin(abs(z-.24));vol=np.pi*np.diff(r*r)[None,:]*np.diff(z)[:,None];q=d['ion_cell']/vol
 fig,axs=plt.subplots(2,2,figsize=(10,7),layout='constrained')
 im=axs[0,0].pcolormesh(z,r*1000,q.T,cmap='RdBu_r',vmin=-100,vmax=100,shading='flat',rasterized=True);axs[0,0].set(xlim=(.20,.32),ylim=(0,10),xlabel='z (m)',ylabel='r (mm)',title='Restored main axis: signed ion cell work');fig.colorbar(im,ax=axs[0,0],label=r'W/m$^3$')
 im=axs[0,1].pcolormesh(z,r*1000,abs(d['pointplus']).T,cmap='viridis',vmin=0,vmax=1,shading='nearest',rasterized=True);axs[0,1].set(xlim=(.20,.32),ylim=(0,10),xlabel='z (m)',ylabel='r (mm)',title='Restored main axis: point E+');fig.colorbar(im,ax=axs[0,1],label='V/m')
 for name,label in ([('6.1.32_102','Compatible axis (coarse)'),('6.1.1_201','Pre-branch operator, PEC (coarse)')] if n==1 else [('6.1.30_14','Before auxiliary weak change'),('6.1.32_5','Auxiliary weak change')]):
  a=np.load(H/(name+'.npz'));k=np.argmin(abs(a['z']-.24));nk=len(a['r']);ep=(d['bzhat'][k,:nk]*a['N'][0,k]+1j*a['N'][1,k]-d['brhat'][k,:nk]*a['N'][2,k])/np.sqrt(2);axs[1,0].plot(a['r']*1000,abs(ep),'.--',label=label)
 axs[1,0].plot(r*1000,abs(d['pointplus'][j]),'o-',label='Restored main axis');axs[1,0].set(xlim=(0,8),xlabel='r (mm)',ylabel='Same point |E+| (V/m)',title='z=0.24 m');axs[1,0].legend(fontsize=7)
 axs[1,1].plot(d['zcell'],d['line'][0]*1000,label='Ion');axs[1,1].plot(d['zcell'],d['line'][1]*1000,label='Electron');axs[1,1].axhline(0,color='.5',lw=.7);axs[1,1].set(xlabel='z (m)',ylabel='dP/dz (mW/m)',title='Signed axial deposition');axs[1,1].legend()
 for ext in ['png','pdf']:fig.savefig(O/f'axis_case{n}.{ext}',dpi=180)
 plt.close(fig)

def full():
 a,b=[np.load(O/f'case{n}_plots.npz') for n in [3,4]];line=a['line']+b['line'];r,z=a['r'],a['z'];vol=np.pi*np.diff(r*r)[None,:]*np.diff(z)[:,None]
 fig,axs=plt.subplots(2,2,figsize=(11,7),layout='constrained')
 from matplotlib.colors import SymLogNorm,LogNorm
 for sp,name,cmap in [(0,'Ion: signed deposition','RdBu_r'),(1,'Electron deposition','viridis')]:
  qq=(a['ion_cell']+b['ion_cell'])/vol if sp==0 else(a['electron_cell']+b['electron_cell'])/vol
  top=abs(qq).max();norm=SymLogNorm(linthresh=.1,vmin=-top,vmax=top) if sp==0 else LogNorm(vmin=max(top*1e-5,1e-6),vmax=top)
  im=axs[0,sp].pcolormesh(z,r,np.ma.masked_less_equal(qq,0).T if sp==1 else qq.T,cmap=cmap,norm=norm,shading='flat',rasterized=True);axs[0,sp].set(xlabel='z (m)',ylabel='r (m)',title=name);fig.colorbar(im,ax=axs[0,sp],label=r'W/m$^3$')
  olda,oldb=[np.load(W/f'case{n}_plots.npz') for n in [5,6]];axs[1,sp].plot(a['zcell'],(olda['line'][sp]+oldb['line'][sp])*1000,'--',label='Before restoration (v32)');axs[1,sp].plot(a['zcell'],line[sp]*1000,label='Restored main axis (v33)');axs[1,sp].axhline(0,color='.5',lw=.6);axs[1,sp].set(xlabel='z (m)',ylabel='dP/dz (mW/m)');axs[1,sp].legend(fontsize=8)
 for ext in ['png','pdf']:fig.savefig(O/f'full_deposition.{ext}',dpi=180)
 plt.close(fig)

def compare_axis():
 d=np.load(O/'case3_plots.npz');a=np.load(H/'6.1.30_14.npz');r,z=d['r'],d['z'];k=len(a['r']);j=np.argmin(abs(z-.24))
 fig,axs=plt.subplots(2,2,figsize=(10,7),layout='constrained')
 for ax,zz,rr,q,title in [(axs[0,0],a['z'],a['r'],a['dep'][0],'Before: compatible axis (v30)'),(axs[0,1],z,r[:k],d['point_ion'][:,:k],'After: restored main axis (v33)')]:
  im=ax.pcolormesh(zz,rr*1000,q.T,cmap='RdBu_r',vmin=-100,vmax=100,shading='nearest',rasterized=True);ax.set(xlim=(.2,.32),ylim=(0,8),xlabel='z (m)',ylabel='r (mm)',title=title);fig.colorbar(im,ax=ax,label=r'Signed ion node work (W m$^{-3}$)')
 ep=(d['bzhat'][j,:k]*a['N'][0,j]+1j*a['N'][1,j]-d['brhat'][j,:k]*a['N'][2,j])/np.sqrt(2)
 axs[1,0].plot(a['r']*1000,abs(ep),'o--',label='Before (v30)');axs[1,0].plot(r*1000,abs(d['pointplus'][j]),'o-',label='Restored (v33)');axs[1,0].set(xlim=(0,8),xlabel='r (mm)',ylabel='Same point |E+| (V/m)',title='z=0.24 m');axs[1,0].legend(fontsize=8)
 axs[1,1].plot(a['r']*1000,a['dep'][0,j],'o--',label='Before (v30)');axs[1,1].plot(r*1000,d['point_ion'][j],'o-',label='Restored (v33)');axs[1,1].set(xlim=(0,8),xlabel='r (mm)',ylabel=r'Signed ion node work (W m$^{-3}$)',title='z=0.24 m');axs[1,1].axhline(0,color='.5',lw=.6);axs[1,1].legend(fontsize=8)
 for ext in ['png','pdf']:fig.savefig(O/f'axis_comparison.{ext}',dpi=180)
 plt.close(fig)

if __name__=='__main__':
 if sys.argv[1]=='full':axis(3);full();compare_axis()
 else:axis(int(sys.argv[1]))
