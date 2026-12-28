from pathlib import Path
import json,zipfile,sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from CLA_Unified_Core import compare_gap_python
z=zipfile.ZipFile(sys.argv[1])
base='Covered_Lie_Algebras/'
fresh=Path(sys.argv[2])
n=0; summaries=0
for f in z.namelist():
 if not f.startswith(base):continue
 r=f[len(base):]
 target=None
 if r.startswith('Phase1/results/') and r.endswith(('/python.json','/gap.json')):
  target=fresh/'phase1'/r.split('/')[-2]/'python.json'
 elif r.startswith('Phase2/results/results/') and r.endswith(('/gap.json','/base_python.json','/cover_python.json')):
  parts=r.split('/')
  target=fresh/'phase2'/parts[3]/(parts[4]+'_python.json' if parts[-1]=='gap.json' else parts[-1])
 elif r.startswith('Phase3/results/results/') and r.endswith(('/gap.json','/python.json','/base_python.json','/cover_python.json')):
  parts=r.split('/')[3:]
  if parts[-1]=='gap.json':
   if parts[-2] in ('base','cover'): parts=parts[:-2]+[parts[-2]+'_python.json']
   else:parts[-1]='python.json'
  target=fresh/'phase3'/Path(*parts)
 if target:
  assert target.exists(),(r,target)
  prior=json.loads(z.read(f));now=json.loads(target.read_text())
  compare_gap_python(prior,now);n+=1
  print('MATCH',r)
 if r.startswith('Phase2/results/results/') and r.endswith('/summary.json') and len(r.split('/'))==5:
  old=json.loads(z.read(f));new=json.loads((fresh/'phase2'/r.split('/')[3]/'result.json').read_text())
  for key in old.keys() & new.keys()-{'status','seconds'}: assert old[key]==new[key],(r,key,old[key],new[key])
  summaries+=1
 if r.startswith('Phase3/results/results/') and r.endswith('/result.json'):
  old=json.loads(z.read(f));new=json.loads((fresh/'phase3'/r.split('/')[3]/'result.json').read_text())
  if r.split('/')[3]=='06':
   old['schur'].pop('status',None);new['schur'].pop('status',None)
  assert old==new,(r,old.keys(),new.keys())
  summaries+=1
print('MATCHED',n,'complete archived orbit catalogs and',summaries,'structural/module summaries.')
