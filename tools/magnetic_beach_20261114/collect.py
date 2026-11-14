from pathlib import Path
import sys,zipfile,hashlib,json
R=Path(__file__).resolve().parents[2];D=R/'data/magnetic_beach_20261114/production';E=D/'export';E.mkdir(exist_ok=True)
for label in sys.argv[1:]:
 p=D/f'results_{label}.zip';expected=p.with_suffix('.zip.sha256').read_text(encoding='utf-8-sig').strip()
 assert hashlib.sha256(p.read_bytes()).hexdigest()==expected
 with zipfile.ZipFile(p) as zz:
  for x in zz.infolist():
   name=x.filename.replace('\\','/');assert len(Path(name).parts)==1 and not x.is_dir()
   dest=E/name;b=zz.read(x)
   if dest.exists() and name!='hashes.json':assert dest.read_bytes()==b,name
   else:dest.write_bytes(b)
  manifest=json.loads(zz.read('hashes.json').decode('utf-8-sig'))
  for f in manifest:assert hashlib.sha256((E/f['name']).read_bytes()).hexdigest()==f['sha256'],f['name']
 (D/f'transfer_{label}.json').write_text(json.dumps(dict(archive=p.name,sha256=expected,all_member_hashes_verified=True),indent=2)+'\n')
 print('Verified and collected',label)
