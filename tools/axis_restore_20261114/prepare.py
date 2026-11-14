from pathlib import Path
import re,json,hashlib,difflib
R=Path(__file__).resolve().parents[2];B=R/'data/vasimr_axis_20261114/candidate';D=R/'data/vasimr_axis_restore_20261114';C=D/'candidate';C.mkdir(exist_ok=True);S=R/'scripts/vasimr_axis_restore_20261114';O=R/'output/vasimr_axis_restore_20261114'
for n in ['hypic.f90','fun_fdfd.f90','fun_quanbo_cyl.f90','fun_ini.f90']:(C/n).write_bytes((B/n).read_bytes())
def change_routine(s,name,fn):
 start=s.index('subroutine '+name+'(') if 'subroutine '+name+'(' in s else s.index('subroutine '+name+'\n')
 end=s.index('\nend subroutine',start)+len('\nend subroutine');end=s.find('\n',end) if s.find('\n',end)>=0 else len(s)
 part=s[start:end];return s[:start]+fn(part)+s[end:]
p=C/'fun_fdfd.f90';s=p.read_text();s=s.replace('region9CutCellInterface>7','region9CutCellInterface>8')
s=s.replace('if(region9CutCellInterface==6)node_delta(rr,zz,:)=0d0','if(region9CutCellInterface==6.or.region9CutCellInterface==8)node_delta(rr,zz,:)=0d0')
# Retain native axis Etheta columns instead of injecting their conjugate
# projection into neighbouring Er rows. The original strong equations supply it.
old='''      elseif(comp==2.and.rr==1.and.zz>1.and.zz<nz)then
        n=2;cols=(/idx(1,zz,1),idx(2,zz,1)/)'''
new='''      elseif(comp==2.and.rr==1.and.zz>1.and.zz<nz)then
        if(region9CutCellInterface==8)then
          n=1;cols(1)=row;weights(1)=1d0
          return
        endif
        n=2;cols=(/idx(1,zz,1),idx(2,zz,1)/)'''
def core(x):
 assert old in x;x=x.replace(old,new)
 # The old strong-axis rows have no standalone positive-volume cold response.
 anchor='''    do ir0=1,nr-1
      do iz0=1,nz
        zw=1d0;if(iz0==1.or.iz0==nz)zw=.5d0'''
 assert anchor in x;x=x.replace(anchor,'''    do ir0=1,nr-1
      if(region9CutCellInterface==8.and.ir0==1)cycle
      do iz0=1,nz
        zw=1d0;if(iz0==1.or.iz0==nz)zw=.5d0''',1)
 anchor='    call findnzmax(A_helicon)\ncontains';assert anchor in x;x=x.replace(anchor,'    call region9_restore_main_axis(A_helicon,eq_b)\n'+anchor)
 return x
s=change_routine(s,'region9_compatible_device_A_core',core)
def trace(x):
 x=x.replace('m,i,rf_e_free','m,i,rf_e_free,region9CutCellInterface')
 anchor='''    elseif(comp==2.and.rr==1.and.zz>1.and.zz<nz)then
        n=2''';assert anchor in x
 return x.replace(anchor,'''    elseif(comp==2.and.rr==1.and.zz>1.and.zz<nz)then
        if(region9CutCellInterface==8)then
          n=1;cols(1)=row;weights(1)=1d0
          return
        endif
        n=2''')
s=change_routine(s,'region9_device_trace',trace)
def schur(x):
 anchor='    field_csr.n=A_helicon.n;field_csr.nzmax=A_helicon.nzmax';assert anchor in x
 return x.replace(anchor,'    call region9_restore_main_axis(A_helicon,eq_b)\n'+anchor)
s=change_routine(s,'region9_device_schur_csr',schur)
s+='\n'+(S/'restore_axis.f90').read_text();p.write_text(s)
p=C/'fun_quanbo_cyl.f90';s=p.read_text()
def aux(x):
 x=x.replace('if(region9CutCellInterface==6)cycle','if(region9CutCellInterface==6.or.region9CutCellInterface==8)cycle')
 anchor='    call findnzmax(A_quanbo)';assert anchor in x
 return x.replace(anchor,'    call region9_restore_main_axis(A_quanbo,eq_b)\n'+anchor)
s=change_routine(s,'quanbo_assemble_paper_eplus_matrix',aux)
# Do not zero the axis diagnostic current/power in postprocessing. The original
# main computed those from the extrapolated auxiliary values even though the
# strong axis equations have no standalone warm-feedback row.
p.write_text(s)
for n,base in [(1,1),(2,2),(3,5),(4,6),(7,7)]:
 src=B/f'6.1.32@{base}.nml';t=src.read_text().replace(f'6.1.32@{base}',f'6.1.33@{n}')
 if n!=7:t=re.sub(r'region9CutCellInterface\s*=\s*7','region9CutCellInterface = 8',t)
 (C/f'6.1.33@{n}.nml').write_text(t)
files={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in C.glob('*')};(O/'candidate.json').write_text(json.dumps(dict(version='6.1.33',base_source_commit='6d4141a5540a82e2f8483df1b42a4158db2e6b32',checkpoint='6c1ef927026dcc85854e255511db36c5e4063e8b',files=files),indent=2)+'\n')
(O/'source.diff').write_text(''.join(''.join(difflib.unified_diff((B/n).read_text().splitlines(True),(C/n).read_text().splitlines(True),fromfile='v32/'+n,tofile='v33/'+n)) for n in ['fun_fdfd.f90','fun_quanbo_cyl.f90']))
print('Prepared legacy-axis selector 8; historical selectors unchanged')
