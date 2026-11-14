from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[2];O=R/'output/vasimr_axis_20261114'
plt.rcParams.update({'font.size':10})

def compare(n):
 ds=[np.load(O/f'case{n}_before.npz'),np.load(O/f'case{n}_plots.npz')]
 fig,axs=plt.subplots(3,2,figsize=(10,9),layout='constrained')
 for k,(title,d) in enumerate(zip(['Previous auxiliary discretization','Regular weak auxiliary discretization'],ds)):
  r,z=d['r'],d['z'];vol=np.pi*np.diff(r*r)[None,:]*np.diff(z)[:,None];q=d['ion_cell']/vol
  im=axs[0,k].pcolormesh(z,r*1000,q.T,cmap='RdBu_r',vmin=-100,vmax=100,shading='flat',rasterized=True)
  axs[0,k].set(xlim=(.20,.32),ylim=(0,8),title=title,ylabel='r (mm)',xlabel='z (m)');fig.colorbar(im,ax=axs[0,k],label=r'Ion work (W m$^{-3}$)')
  im=axs[1,k].pcolormesh(z,r*1000,abs(d['g']).T,cmap='viridis',vmin=0,vmax=2.5,shading='nearest',rasterized=True)
  axs[1,k].set(xlim=(.20,.32),ylim=(0,8),ylabel='r (mm)',xlabel='z (m)');fig.colorbar(im,ax=axs[1,k],label=r'Same projected $|E_+|$ (V/m)')
  j=np.argmin(abs(d['zcell']-.24));axs[2,0].plot((r[1:]+r[:-1])*500,q[j],'.-',label=title)
  j=np.argmin(abs(z-.24));axs[2,1].plot(r*1000,abs(d['g'][j]),'.-',label=title)
 axs[2,0].set(xlim=(0,8),xlabel='r (mm)',ylabel=r'Ion work at z ~ 0.24 m (W m$^{-3}$)');axs[2,0].axhline(0,c='.5',lw=.5)
 axs[2,1].set(xlim=(0,8),xlabel='r (mm)',ylabel=r'Same projected $|E_+|$ at z = 0.24 m (V/m)')
 for ax in axs[2]:ax.legend(fontsize=8)
 for ext in ['png','pdf']:fig.savefig(O/f'comparison_m{n}.{ext}',dpi=180)
 plt.close(fig)

def combined():
 fig,axs=plt.subplots(1,2,figsize=(10,3.8),layout='constrained')
 totals=[]
 for name,suffix,ls in [('Previous','before','--'),('Regular weak','plots','-')]:
  a=np.load(O/f'case5_{suffix}.npz');b=np.load(O/f'case6_{suffix}.npz');line=a['line']+b['line'];totals.append((name,line))
  for s,ax in enumerate(axs):ax.plot(a['zcell'],line[s]*1000,ls,label=name);ax.set(xlabel='z (m)',ylabel='dP/dz (mW/m)',title=['Ion, m = -1 and +1','Electron, m = -1 and +1'][s]);ax.axhline(0,color='.5',lw=.6);ax.legend()
 for ext in ['png','pdf']:fig.savefig(O/f'full_deposition_comparison.{ext}',dpi=180)

if __name__=='__main__':
 import sys
 if sys.argv[1]=='all':compare(5);compare(6);combined()
 else:compare(int(sys.argv[1]))
