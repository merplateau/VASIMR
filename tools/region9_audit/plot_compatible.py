"""Compare original and compatible cold PEC cases, including native power work."""
from pathlib import Path
import json,argparse
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm,SymLogNorm
from native import load,metrics,PI,flat
ROOT=Path(__file__).resolve().parents[2]
parser=argparse.ArgumentParser()
parser.add_argument('--results',type=Path,default=ROOT/'data/fix-gonglv-bu-shouheng/compatible_616_results')
parser.add_argument('--baseline',type=Path,default=ROOT/'data/fix-gonglv-bu-shouheng/results/6.1.2@21')
parser.add_argument('--operator-only',type=Path,default=ROOT/'data/fix-gonglv-bu-shouheng/compatible_615_results/6.1.5@1')
parser.add_argument('--corrected-results',type=Path,default=ROOT/'data/fix-gonglv-bu-shouheng/compatible_617_results')
parser.add_argument('--output',type=Path,default=ROOT/'output/fix-gonglv-bu-shouheng/compatible_617')
args=parser.parse_args();D=args.results;O=args.output;O.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.titlesize':11,'savefig.dpi':190})
old=load(args.baseline)
new=load(args.corrected_results/'6.1.7@1');vac=load(D/'6.1.6@2');minus=load(args.corrected_results/'6.1.7@3');vacminus=load(D/'6.1.6@4');reg=load(D/'6.1.6@6');sourceonly=load(D/'6.1.6@5');matrixonly=load(args.operator_only);sourceonlyvac=load(D/'6.1.6@7')
# Complete double native arrays/matrix regression, with only version absent from the dump.
for key in ['E','N','J','B','sigma','region','ep','mass','pv','rhs']:
 np.testing.assert_array_equal(old[key],reg[key])
assert (old['A']-reg['A']).nnz==0
report=[]
for d in [old,new,vac,minus,vacminus,reg,sourceonly,matrixonly,sourceonlyvac]:
 result,dep=metrics(d);d['metrics']=result;d['dep']=dep;report.append(result)
 for name in ['dielectric_stat_0.dat','plasma_0.dat']:
  if d['metrics']['case'] in ['6.1.7@1','6.1.7@3','6.1.6@5','6.1.6@6']:
   a=np.loadtxt(d['folder']/name);b=np.loadtxt(old['folder']/name)
   if name.startswith('plasma'):a=a.reshape(4,-1)[:3];b=b.reshape(4,-1)[:3]
   np.testing.assert_array_equal(a,b)
# Algebraic structure is tested on the independent free DOFs after axis/PEC elimination.
for d in [new,vac,minus,vacminus]:
 n=d['nr']*d['nz']*3;ids=np.arange(n);ri=ids//(3*d['nz']);zi=(ids//3)%d['nz'];ci=ids%3
 free=(ri<d['nr']-1)&np.where(ci==2,(ri>0)&(zi<d['nz']-1),(zi>0)&(zi<d['nz']-1)&((ci==0)|(ri>0)))
 from scipy.sparse import diags
 Q=diags(flat(d['mass'])[free])@d['A0'][free][:,free]
 mismatch=float(np.linalg.norm((Q-Q.getH()).data)/max(np.linalg.norm(Q.data),1e-30))
 d['metrics']['vacuum_free_operator_adjoint_relative_error']=mismatch
 assert mismatch<1e-12
 assert d['metrics']['axis_relative_error']<1e-7
 # Real work must be small relative to the resolved complex source power, also in vacuum.
 assert d['metrics']['gap_over_complex_source']<1e-6
 if d['metrics']['source_W']>1e-5 and d['metrics']['species_W'][0]+d['metrics']['species_W'][1]>1e-5:
  assert d['metrics']['relative_gap']<1e-5
for d in [old,new,vac,minus,vacminus,sourceonly,sourceonlyvac,matrixonly]:
 np.testing.assert_array_equal(d['J'][2],old['J'][2] if d['m']==1 else old['J'][2].conj())
 np.testing.assert_array_equal(d['J'][0],old['J'][0])
 dz=d['z'][1]-d['z'][0];rr=d['r'][None,1:]
 term=d['m']*1j*d['J'][1,1:-1,1:]/rr
 axial=(d['J'][2,1:-1,1:]-d['J'][2,:-2,1:])/dz
 d['metrics']['source_divergence_relative']=float(np.linalg.norm(term+axial)/max(np.linalg.norm(axial),1e-30))
 if d['variant'] in [5,6]:assert d['metrics']['source_divergence_relative']<1e-12
for d,ref in [(new,D/'6.1.6@1'),(minus,D/'6.1.6@3')]:
 assert next(d['folder'].glob('region9_audit_m*.bin')).read_bytes()==next(ref.glob('region9_audit_m*.bin')).read_bytes()
 h=np.loadtxt(d['folder']/'1dielectric_health_history.dat')[-2:]
 np.testing.assert_allclose(h,d['metrics']['species_W'],rtol=1e-12,atol=1e-14)
 d['metrics']['internal_species_W']=h.tolist()
 d['metrics']['internal_total_gap_W']=float(d['metrics']['source_W']-h.sum())
report.append({'legacy_regression_exact':True,'cold_background_and_dielectric_moments_unchanged':True})
(O/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
def field_figure(cases,titles,filename,heading):
 fig,axes=plt.subplots(3,2,figsize=(11.8,10.0),layout='constrained')
 for col,d in enumerate(cases):
  z,r=d['z']*100,d['r']*100
  amp=np.sqrt(np.sum(abs(d['N'])**2,axis=0)).T
  eth=d['N'][1].real.T
  dep=d['dep'].sum(axis=0).T/(2*PI) # actual W/m^3, exported convention divided by 2*pi
  for row,data in enumerate([amp,eth,dep]):
   ax=axes[row,col]
   if row==0:
    vmax=max(float(np.sqrt(np.sum(abs(q['N'])**2,axis=0)).max()) for q in cases);vmin=max(vmax*1e-4,1e-12)
    im=ax.pcolormesh(z,r,data,shading='auto',cmap='magma',norm=LogNorm(vmin,vmax));label='|E| [V/m]'
   elif row==1:
    lim=max(float(abs(q['N'][1].real).max()) for q in cases)
    im=ax.pcolormesh(z,r,data,shading='auto',cmap='RdBu_r',vmin=-lim,vmax=lim);label='Re E_theta [V/m]'
   else:
    vmax=max(float(abs(q['dep'].sum(axis=0)).max())/(2*PI) for q in cases)
    im=ax.pcolormesh(z,r,data,shading='auto',cmap='RdBu_r',norm=SymLogNorm(linthresh=vmax*1e-4,vmin=-vmax,vmax=vmax));label='Signed absorption [W/m^3]'
   cb=fig.colorbar(im,ax=ax,pad=.015,shrink=.9,label=label)
   if row==2:cb.set_ticks([-10,-.1,0,.1,10])
   ax.axhline(3.5,color='#18bfc6',ls='--',lw=1)
   ja=np.sqrt(np.sum(abs(d['J'])**2,axis=0)).T
   if ja.max()>0:ax.contour(z,r,ja,levels=[ja.max()*.05],colors=['#17a5bf'],linewidths=.8)
   ax.set(xlabel='z [cm]',ylabel='r [cm]',xlim=(z[0],z[-1]),ylim=(0,r[-1]))
   ax.set_title(f"({chr(97+2*row+col)}) "+titles[col]+f' — {label.split(" [")[0]}')
 fig.suptitle(heading+'\nDashed line: plasma edge; cyan contour: antenna. Shared color ranges across each row.',fontsize=12)
 for ext in ['png','pdf']:fig.savefig(O/f'{filename}.{ext}')
 plt.close(fig)
field_figure([old,new],['Original stencil','Compatible operator + source'],'fields_before_after','Cold plasma, closed PEC tube | m = +1 | 560 kHz | peak current = 1 A')
field_figure([new,minus],['Compatible m = +1','Compatible m = -1'],'fields_both_modes','Compatible cold plasma | closed PEC tube | 560 kHz | peak current = 1 A')
fig,axes=plt.subplots(1,2,figsize=(11.8,4.5),layout='constrained')
ax=axes[0];labels=['Original +1','Compatible +1','Compatible -1'];ds=[old,new,minus];x=np.arange(3);bw=.24
for off,key,color,title in [(-bw,'source_W','#344d74','Antenna'),(0,'species_W','#e58b39','Plasma'),(bw,'gap_W','#bb4444','Difference')]:
 vals=[sum(d['metrics'][key]) if isinstance(d['metrics'][key],list) else d['metrics'][key] for d in ds]
 bars=ax.bar(x+off,vals,bw,color=color,label=title)
 for bar,val in zip(bars,vals):ax.annotate(f'{val:.4g}',(bar.get_x()+bw/2,val),xytext=(0,4 if key!='species_W' else 15),textcoords='offset points',ha='center',fontsize=8,rotation=0)
ax.set_xticks(x,labels);ax.set_ylabel('Average real power [W]');ax.set_title('(a) Closed plasma power balance');ax.legend(fontsize=8);ax.axhline(0,color='.3',lw=.6);ax.margins(y=.18)
ax=axes[1]
for d,label,color in [(old,'Original +1','#344d74'),(new,'Compatible +1','#c85d22'),(minus,'Compatible -1','#238077')]:
 line=np.sum(d['dep']*d['pv'][None],axis=(0,2))/(d['z'][1]-d['z'][0])
 ax.plot(d['z']*100,line,label=label,color=color,lw=1.7)
ax.set(xlabel='z [cm]',ylabel='Signed absorbed power per length [W/m]',title='(b) Axial deposition');ax.legend(fontsize=8);ax.grid(alpha=.18)
fig.suptitle('Same frozen cold background, closed PEC | original and corrected winding discretizations',fontsize=12)
for ext in ['png','pdf']:fig.savefig(O/f'power_before_after.{ext}')
plt.close(fig)
fig,ax=plt.subplots(figsize=(8.5,4.4),layout='constrained')
stages=[old,sourceonly,matrixonly,new]
vals=[100*q['metrics']['relative_gap'] for q in stages]
ax.bar(range(4),vals,color=['#8d3d3d','#e58b39','#647fa0','#238077'],width=.6)
ax.set_yscale('log');ax.set_ylim(1e-12,1e3)
ax.set_xticks(range(4),['Original','Source only','Operator only','Operator + source'])
ax.set_ylabel('|P_source - P_plasma| / max(|P_source|, |P_plasma|) [%]')
for k,val in enumerate(vals):ax.text(k,val*2,f'{val:.3g}%',ha='center',fontsize=10)
ax.set_title('Independent fixes: the operator and the closed-antenna source both matter')
ax.grid(axis='y',alpha=.2)
for ext in ['png','pdf']:fig.savefig(O/f'factorial_power_defect.{ext}')
plt.close(fig)
print(json.dumps(report,indent=2))
