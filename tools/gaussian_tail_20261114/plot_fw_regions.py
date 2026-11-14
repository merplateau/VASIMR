"""Cold, stationary fast-wave approximation; mark its tenuous-plasma limit."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap,BoundaryNorm
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
R=Path(__file__).resolve().parents[2];O=R/'output/vasimr_gaussian_tail_20261114'
P=R/'data/vasimr_pml_repair_20261111/padding_fixed/pad0'
data=np.load(R/'output/vasimr_axis_restore_20261114/case3_plots.npz');r,z=data['r'],data['z']
br,bz=np.loadtxt(P/'B0.dat').reshape(2,len(z),len(r))*.714635247911930671
# Cell-centred backgrounds avoid treating a material-boundary grid node as a
# finite-width plasma layer. These maps are separate from deposition data.
avg=lambda a:(a[:-1,:-1]+a[1:,:-1]+a[:-1,1:]+a[1:,1:])/4
bm=np.hypot(avg(br),avg(bz));rc=(r[1:]+r[:-1])/2;zc=(z[1:]+z[:-1])/2
e=1.6022e-19;eps0=8.8542e-12;mi=40*1.6726231e-27;me=9.1e-31;omega=2*np.pi*560e3;c=299792458.
oi=e*bm/(mi*omega);oe=-e*bm/(me*omega)
wall=np.where(zc<.21,.035,.1475);outside=rc[None,:]>=wall[:,None]
paths=[P/'density.dat',R/'data/vasimr_gaussian_tail_20261114/density_gaussian.dat']
ks=[10,20,40];fig,axs=plt.subplots(3,2,figsize=(11,9),layout='constrained')
records=[]
for j,path in enumerate(paths):
 n=avg(np.loadtxt(path).reshape(13,len(z),len(r))[7]);pi=n*e*e/(eps0*mi*omega**2);pe=n*e*e/(eps0*me*omega**2)
 rr=1-pi/(1+oi)-pe/(1+oe);ll=1-pi/(1-oi)-pe/(1-oe);ss=(rr+ll)/2;pp=1-pi-pe
 for row,k in enumerate(ks):
  x=(c*k/omega)**2;np2=(rr-x)*(ll-x)/(ss-x)
  weak=np.abs(pp)<10*x
  state=np.where(weak,2,np.where(np2<0,0,1));state=np.ma.array(state.T,mask=outside.T)
  ax=axs[row,j];ax.pcolormesh(z,r,state,cmap=ListedColormap(['#b7b7b7','#d7edda','#fff0c2']),norm=BoundaryNorm([-.5,.5,1.5,2.5],3),shading='flat',rasterized=True)
  # Plot zeroes after removing cyclotron poles. A sign change through a pole
  # is not a cutoff. Exclude tenuous plasma from these approximate boundaries.
  mask=outside|weak
  for f,col,style in [((rr-x)*(1+oi)*(1+oe),'#1565c0','-'),((ll-x)*(1-oi)*(1-oe),'#d55e00','--'),((ss-x)*(1-oi**2),'#ad168b',':')]:
   ax.contour(zc,rc,np.ma.array(f.T,mask=mask.T),levels=[0],colors=[col],linestyles=[style],linewidths=1.)
  ax.plot([-.5,.21,.21,.5],[.035,.035,.1475,.1475],c='.3',lw=.7)
  ax.set(xlim=(-.5,.5),ylim=(0,.15),xlabel='z (m)',ylabel='r (m)',title=['Original flat fill','Gaussian fill'][j]+rf'; $k_\parallel={k}$ m$^{{-1}}$')
  crop=(zc[:,None]>=.21)&(zc[:,None]<=.38)&(rc[None,:]>=.035)&(rc[None,:]<=.09)&~outside
  axis=state[0].filled(-1);runs=[]
  for v in [0,1,2]:
   ids=np.flatnonzero(axis==v)
   if len(ids):
    for group in np.split(ids,np.where(np.diff(ids)>1)[0]+1):runs.append(dict(state=['evanescent','propagating','approximation_not_used'][v],z_left=float(z[group[0]]),z_right=float(z[group[-1]+1])))
  records.append(dict(profile=j,k_parallel_per_m=k,axis_intervals=runs,nozzle_cell_fraction_evanescent=float(np.mean((np2[crop]<0)&~weak[crop])),nozzle_cell_fraction_unclassified=float(np.mean(weak[crop]))))
handles=[Patch(facecolor='#b7b7b7',label=r'FW evanescent: $n_\perp^2<0$'),Patch(facecolor='#d7edda',label=r'FW propagating: $n_\perp^2>0$'),Patch(facecolor='#fff0c2',label=r'Tenuous: $|P|<10 n_\parallel^2$, not classified'),Line2D([],[],c='#1565c0',label=r'$R=n_\parallel^2$ cutoff'),Line2D([],[],c='#d55e00',ls='--',label=r'$L=n_\parallel^2$ cutoff'),Line2D([],[],c='#ad168b',ls=':',label=r'$S=n_\parallel^2$ reference')]
fig.legend(handles=handles,loc='outside lower center',ncol=2,fontsize=9)
fig.suptitle(r'Cold stationary FW reference: $n_\perp^2\simeq (R-n_\parallel^2)(L-n_\parallel^2)/(S-n_\parallel^2)$'+'\nLocal fast-wave approximation; no flow or thermal corrections',fontsize=11)
for ext in ['png','pdf']:fig.savefig(O/f'fw_evanescent_reference.{ext}',dpi=180)
(O/'fw_evanescent_reference.json').write_text(json.dumps(dict(condition='n_perp^2 approximately (R-x)*(L-x)/(S-x), x=(c*k_parallel/omega)^2',frame='stationary cold electron/Ar+; ne=ni',unclassified='abs(P)<10*x; pragmatic validity mask, not a physical boundary',records=records),indent=2)+'\n')
print(json.dumps(records,indent=2))
