from pathlib import Path
import json,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[2];O=R/'output/vasimr_gaussian_tail_20261114';p=np.load(O/'profiles.npz');r,z=p['r'],p['z'];j=np.argmin(abs(z-.28));m=json.loads((O/'input_checks.json').read_text());a=min(m['anchors'],key=lambda a:abs(a['z_m']-.28));rn=a['values']['density']['anchor_r_m'];rt=a['values']['Ti_perp']['anchor_r_m']
fig,axs=plt.subplots(2,2,figsize=(11,7),layout='constrained')
axs[0,0].semilogy(r*1000,p['density_old'][j],'--',label='Original');axs[0,0].semilogy(r*1000,p['density_new'][j],label='Gaussian tail');axs[0,0].axvline(rn*1000,c='.5',ls=':');axs[0,0].set(xlabel='r (mm)',ylabel=r'Density (m$^{-3}$)',title='z=0.28 m',xlim=(20,147.5),ylim=(1e9,1e19));axs[0,0].legend()
for field,label,c in [('Tpar',r'$T_{i\parallel}$','tab:blue'),('Tperp',r'$T_{i\perp}$','tab:orange')]:
 axs[0,1].plot(r*1000,p[field+'_old'][j],'--',c=c,label=label+' original');axs[0,1].plot(r*1000,p[field+'_new'][j],c=c,label=label+' Gaussian')
axs[0,1].axvline(rt*1000,c='.5',ls=':');axs[0,1].set(xlabel='r (mm)',ylabel='Temperature (eV)',title='z=0.28 m',xlim=(20,110),ylim=(0,60));axs[0,1].legend(fontsize=8)
for ax,key,title in [(axs[1,0],'Tperp_old','Original perpendicular temperature'),(axs[1,1],'Tperp_new','Gaussian-filled perpendicular temperature')]:
 im=ax.pcolormesh(z,r,np.ma.masked_less_equal(p[key],0).T,cmap='viridis',vmin=3,vmax=60,shading='nearest',rasterized=True);ax.contour(z,r,p['Neff'].T,levels=[20],colors='black',linewidths=.7,linestyles='--');ax.set(xlim=(.19,.4),ylim=(.025,.10),xlabel='z (m)',ylabel='r (m)',title=title);fig.colorbar(im,ax=ax,label='eV')
fig.suptitle('Prescribed Gaussian tails: sigma_r=20 mm; matched edge value and fitted slope; trusted core unchanged')
for ext in ['png','pdf']:fig.savefig(O/f'input_profiles.{ext}',dpi=180)
