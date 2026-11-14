"""Overlay stationary cold-plasma reference surfaces, not fitted wave numbers."""
exec(compile((__import__('pathlib').Path(__file__).with_name('plot_linear.py')).read_text(), 'plot_linear.py', 'exec'))
from scipy.interpolate import interp1d
from matplotlib.lines import Line2D
import matplotlib.patheffects as pefx

P=R/'data/vasimr_pml_repair_20261111/padding_fixed/pad0'
br,bz=np.loadtxt(P/'B0.dat').reshape(2,len(z),len(r))*.714635247911930671
densities=[np.loadtxt(P/'density.dat').reshape(13,len(z),len(r))[7],
           np.loadtxt(R/'data/vasimr_gaussian_tail_20261114/density_gaussian.dat').reshape(13,len(z),len(r))[7]]
# Refine only the background interpolation for reference contours. Deposition
# remains the original unsmoothed cell data. Multiplying out the ion pole avoids
# accidentally identifying omega=Omega_i as a zero of S-n_parallel**2.
zz=np.linspace(z[0],z[-1],6001)
interp=lambda x:interp1d(z,x,axis=0)(zz)
bm=np.hypot(interp(br),interp(bz))
e=1.6022e-19;eps0=8.8542e-12;mi=40*1.6726231e-27;me=9.1e-31
omega=2*np.pi*560e3;c0=299792458.
ti=1-(e*bm/mi/omega)**2;te=1-(e*bm/me/omega)**2
wall=np.where(zz<.21,.035,.1475)
outside=r[None,:]>wall[:,None]+1e-12
ks=[10,20,40];colors=['#005a32','#ae017e','#161616'];styles=['solid','dashed','dotted']
surfaces=[];stats=[]
for n in densities:
 nn=interp(n);pi=nn*e*e/(eps0*mi*omega*omega);pe=nn*e*e/(eps0*me*omega*omega)
 fs=[];ss={}
 for k in ks:
  f=(1-pe/te-(c0*k/omega)**2)*ti-pi
  fs.append(np.ma.array(f.T,mask=outside.T))
 surfaces.append(fs)

def overlays(ax,j):
 for k,f,col,style in zip(ks,surfaces[j],colors,styles):
  cs=ax.contour(zz,r,f,levels=[0],colors=[col],linestyles=[style],linewidths=1.25)
  cs.set_path_effects([pefx.Stroke(linewidth=2.2,foreground='white'),pefx.Normal()])
  if ax is axs[0,0]:
   segs=[v for v in cs.allsegs[0] if len(v)>1]
   stats.append(dict(k_parallel_per_m=k,segments=[dict(z_min=float(v[:,0].min()),z_max=float(v[:,0].max()),r_min=float(v[:,1].min()),r_max=float(v[:,1].max())) for v in segs]))

handles=[Line2D([0],[0],color=col,ls=style,lw=1.5,label=rf'$k_\parallel={k}$ m$^{{-1}}$') for k,col,style in zip(ks,colors,styles)]
fig,axs=plt.subplots(2,2,figsize=(11.5,7.5),layout='constrained')
for sp in range(2):
 norm=Normalize(*limits[sp])
 for j,q in enumerate([old[sp],new[sp]]):
  ax=axs[sp,j];im=ax.pcolormesh(z,r,q.T,cmap='RdBu_r' if sp==0 else 'viridis',norm=norm,shading='flat',rasterized=True)
  overlays(ax,j)
  ax.plot([-.5,.21,.21,.5],[.035,.035,.1475,.1475],color='.4',lw=.6)
  ax.set(xlabel='z (m)',ylabel='r (m)',xlim=(-.5,.5),ylim=(0,.15),title=['Original flat fill','Gaussian fill, sigma=20 mm'][j]+' — '+['ions','electrons'][sp])
 fig.colorbar(im,ax=list(axs[sp]),label=['Ion','Electron'][sp]+r' deposition (W m$^{-3}$)')
axs[0,0].legend(handles=handles,loc='upper left',fontsize=8,framealpha=.95)
fig.suptitle(r'Linear deposition with cold Alfvén reference: $S=(ck_\parallel/\omega)^2$, $U_\parallel=0$'+'\nReference contours only; deposition retains the simulated flow and temperatures',fontsize=11)
for ext in ['png','pdf']:fig.savefig(O/f'deposition_linear_full_alfven.{ext}',dpi=200)
plt.close(fig)

fig,axs=plt.subplots(1,2,figsize=(11,4.3),layout='constrained')
for j,(ax,q) in enumerate(zip(axs,[old[0],new[0]])):
 im=ax.pcolormesh(z,r,q.T,cmap='RdBu_r',norm=Normalize(-vm,vm),shading='flat',rasterized=True)
 for f,col,style in zip(surfaces[j],colors,styles):ax.contour(zz,r,f,levels=[0],colors=[col],linestyles=[style],linewidths=1.25)
 ax.set(xlabel='z (m)',ylabel='r (m)',xlim=(.21,.38),ylim=(.035,.09),title=['Original flat fill','Gaussian fill, sigma=20 mm'][j])
 ax.text(.025,.96,'No cold Alfvén reference contour\nin this window (k = 10, 20, 40 m$^{-1}$)',transform=ax.transAxes,va='top',fontsize=8,bbox=dict(facecolor='white',alpha=.85,edgecolor='none'))
fig.colorbar(im,ax=list(axs),label=r'Ion deposition (W m$^{-3}$)')
fig.suptitle(r'Nozzle detail; stationary cold-plasma references ($U_\parallel=0$)',fontsize=11)
for ext in ['png','pdf']:fig.savefig(O/f'deposition_linear_nozzle_alfven.{ext}',dpi=200)
plt.close(fig)

# Check that the stated absence in the nozzle is supported without relying on
# the plotted contour visibility. The masked residual must not change sign.
crop=(zz[:,None]>=.21)&(zz[:,None]<=.38)&(r[None,:]>=.035)&(r[None,:]<=.09)
for fs in surfaces:
 for f in fs:
  vals=f.T[crop].compressed();assert vals.size and (np.all(vals>0) or np.all(vals<0))
meta=dict(model='Stationary collisionless cold singly ionized argon; ne=ni; finite cyclotron frequency retained',condition='S=(c*k_parallel/omega)^2',pole_free_residual='(1-pe/(1-Omega_e^2/omega^2)-n_parallel^2)*(1-Omega_i^2/omega^2)-pi',k_parallel_per_m=ks,frequency_Hz=560e3,flow_in_reference=False,flow_in_deposition=True,background_interpolation='linear Br,Bz,n on original grid; evaluate residual on refined z grid, no deposition smoothing',original_contours=stats,no_cold_reference_in_nozzle_crop=True,caveat='Reference surfaces only, not exact resonances of the warm flowing spatially nonlocal full-wave model; subgrid contour separations are not resolved physical shifts.',source='https://nstx.pppl.gov/DragNDrop/Publications_Presentations/Publications/2017%20Papers/Hosea_EPJ.pdf')
(O/'alfven_reference.json').write_text(json.dumps(meta,indent=2)+'\n')
print(json.dumps(meta,indent=2))
