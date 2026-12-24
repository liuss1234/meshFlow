"""External fill version regression and explicit unsupported spatial contract tests."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for key in ('exe','baseline','out'):
        ap.add_argument(key,type=Path)
    args=ap.parse_args()
    root=args.out.resolve();root.mkdir(parents=True,exist_ok=False)
    trusted=root/'plugins';trusted.mkdir()
    source=Path(__file__).resolve().parents[1]/'backends/worker.py'
    entry=trusted/'ext-fixture.py'
    entry.write_text(source.read_text('utf8').split('def foam_job(')[0]+'''
work=Path(sys.argv[1]);req=json.loads((work/'request.json').read_text('utf8'))
if req['op']!='fill' or not req['frozen'] or req['skin_sha256']!=digest(work/'skin.bin'):
    raise ValueError('unexpected fixture input')
t=time.perf_counter();detail={};netgen_job(work,req,detail)
answer=dict(protocol=req['protocol'],plugin='ext-fixture',version='1.0',operation='fill',engine='wrapped fill',
            diagnostics=detail,fallback=False,ok=True,seconds=time.perf_counter()-t)
(work/'result.json').write_text(json.dumps(answer),'utf8')
''','utf8')
    meta=dict(id='ext-fixture',version='1.0',protocol='meshflow.stage/1',stage='volume',input='frozen-tri32',
              output='tet32',layers=False,parameters={},sha256=sha(entry))
    (trusted/'ext-fixture.json').write_text(json.dumps(meta),'utf8')
    env=dict(os.environ,MESHFLOW_TRUSTED_PLUGINS=str(trusted))
    case=args.baseline.resolve()/'01-cavity/poly'
    recipe=json.loads((case/'recipe.json').read_text('utf-8-sig'))
    recipe['geometry']['path']=str(case/'fluid.step');recipe['backend']=dict(surface='gmsh',volume='ext-fixture')
    def run(name):
        inp=root/(name+'.json');inp.write_text(json.dumps(recipe),'utf8')
        q=subprocess.run([args.exe.resolve(),'run',inp,root/name],cwd=root,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=300)
        (root/(name+'.log')).write_bytes(q.stdout)
        return q
    run('wrapped').check_returncode()
    m=json.loads((root/'wrapped/manifest.json').read_text('utf8'))
    v=m['versions']; trace=m['stats']['meshing']['backend']['fill']
    assert v['plugins']['fill']['version']=='1.0' and v['plugins']['fill']['entry_sha256']==sha(entry)
    assert v['netgen']==trace['diagnostics']['version']!='1.0' and trace['diagnostics']['frozen_verified']
    recipe['sizing'].update(growth=1.2,disks=[dict(center=[0,0,0],normal=[1,0,0],radius=65,size=32)])
    q=run('unsupported');assert q.returncode and b'spatial-size/1' in q.stdout and not (root/'unsupported/manifest.json').exists()
    print('verified plugin 1.0; engine',v['netgen'],'; unsupported disk rejected')


if __name__=='__main__':main()
