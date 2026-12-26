"""Replay exactly 75 Trae MAMBO recipes. Preserve the original path, controls and history."""
from pathlib import Path
import argparse,csv,hashlib,os,json,subprocess,shutil,time,collections,concurrent.futures

def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_bytes())
def main():
 ap=argparse.ArgumentParser(description=__doc__)
 for name in ('exe','reference','destination'):ap.add_argument(name,type=Path)
 ap.add_argument('--jobs',type=int,choices=[1,2,3],default=2);a=ap.parse_args()
 exe=a.exe.resolve(strict=True);ref=a.reference;out=a.destination
 hist=read(ref/'results.json');assert len(hist)==len({i['name'] for i in hist})==75
 for c in hist:
  assert Path(c['name']).name==c['name'] and c['name'] not in ('','.','..')
  geom=Path(read(ref/c['name']/'recipe.json')['geometry']['path']);assert geom.is_absolute() and geom.is_file() and geom.name==c['file']
 out.mkdir(parents=True,exist_ok=False);sha=digest(exe)
 meta={'cli':str(exe),'sha256':sha,'reference':str(ref),'history_sha256':digest(ref/'results.json'),'jobs':a.jobs,'timeout':420}
 (out/'engine.json').write_text(json.dumps(meta,indent=2),'utf8')
 def run(c):
  name=c['name'];folder=out/name;folder.mkdir();recipe=folder/'recipe.json';shutil.copyfile(ref/name/'recipe.json',recipe)
  source=Path(read(recipe)['geometry']['path']);target=folder/'mesh';before=time.monotonic()
  row=dict(name=name,baseline=c.get('status'),baseline_cells=c.get('cells'),status='failed',product='not_evaluated',cells='',negative='',max_angle='',max_skew='',weight='',fv_invalid='',fv_over4='',rank_defects='',run_exit=None,check_exit=None,seconds=None,model_sha256=digest(source),recipe_sha256=digest(recipe),cli_sha256=sha,error='')
  def call(args,log,t):
   with (folder/log).open('xb') as f:
    try:return subprocess.run([exe]+args,cwd=folder,stdout=f,stderr=subprocess.STDOUT,timeout=t,env={**os.environ,'OMP_NUM_THREADS':'1'}).returncode
    except subprocess.TimeoutExpired:return 'timeout'
  try:
   row['run_exit']=call(['run','recipe.json','mesh'],'run.log',420);row['seconds']=round(time.monotonic()-before,3)
   if (target/'constant/polyMesh/neighbour').is_file():row['check_exit']=call(['check','mesh/constant/polyMesh'],'check.log',90)
   if (target/'product_checks.json').is_file():
    q=read(target/'product_checks.json');m=q['metrics'];s=q['fv_skew']
    row.update(status=read(target/'quality.json')['status'] if row['run_exit']==row['check_exit']==0 else 'failed',product=q['status'],cells=q['topology']['cells'],negative=m['negative_volumes'],max_angle=m['max_non_orthogonality'],max_skew=m['max_skewness'],weight=m['min_face_weight'],fv_invalid=sum(s[k]['invalid'] for k in ('internal','boundary')),fv_over4=sum(s[k]['over_limit'] for k in ('internal','boundary')),rank_defects=q['fv_stencil']['deficient'])
   if row['run_exit'] or row['check_exit']:row['error']=(folder/'run.log').read_text('utf8','replace')[-360:]
  except Exception as e:row['error']=str(e)
  (folder/'receipt.json').write_text(json.dumps(row,indent=2,ensure_ascii=False),'utf8');print(name,row['status'],row['product'],row['seconds'],row['error'][:90],flush=True);return row
 with concurrent.futures.ThreadPoolExecutor(a.jobs) as pool:rows=list(pool.map(run,hist))
 with (out/'comparison.csv').open('w',newline='',encoding='utf-8-sig') as stream:
  w=csv.DictWriter(stream,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 stats={k:dict(collections.Counter(r[k] for r in rows)) for k in ('baseline','status','product','run_exit','check_exit')}
 (out/'summary.json').write_text(json.dumps(stats,indent=2),'utf8');print(stats)
 if any(r['status']=='failed' or r['product']=='failed' for r in rows):raise SystemExit(1)
if __name__=='__main__':main()