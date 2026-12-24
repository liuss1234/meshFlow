"""Run real stages and checked failures without relying on the developer's PATH."""
import argparse
from pathlib import Path
import os,subprocess,json,hashlib,shutil,sys

def read(p):return json.loads(p.read_text('utf-8-sig'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def run(a):
    root=a.output;root.mkdir(parents=True,exist_ok=False)
    env=dict(os.environ);env.pop('PYTHONPATH',None);env['MESHFLOW_TRUSTED_PLUGINS']=str(a.plugins.resolve())
    if a.isolated:
        prefix=a.isolated.resolve()
        env['PATH']=os.pathsep.join(map(str,[prefix/'bin',Path(os.environ['SystemRoot'])/'System32',Path(os.environ['SystemRoot'])]))
        if any(p.exists() for p in (prefix/'include/gmsh.h',prefix/'bin/libgmsh.dll',prefix/'lib/libgmsh.dll.a')):raise RuntimeError('Gmsh present')
    def call(args,en=env):
        return subprocess.run([a.exe]+list(args),cwd=root,env=en,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=540)
    q=call(['providers']); q.check_returncode(); catalog=json.loads(q.stdout)
    assert catalog['gmsh_compiled']!=bool(a.isolated)
    assert any(i['id']=='ext-ngskin' for i in catalog['plugins'])
    bad=root/'bad';bad.mkdir();shutil.copyfile(a.plugins/'ext-ngskin.json',bad/'ext-ngskin.json')
    (bad/'ext-ngskin.py').write_text('raise RuntimeError("this must not be executed")','utf8')
    old=read(bad/'ext-ngskin.json');old.update(protocol='meshflow.stage/0',id='ext-other')
    (bad/'ext-other.json').write_text(json.dumps(old),'utf8')
    rejected=json.loads(call(['providers'],{**env,'MESHFLOW_TRUSTED_PLUGINS':str(bad)}).stdout)
    assert not rejected['plugins'] and len(rejected['rejected'])==2
    report=dict(sha256=sha(a.exe),path=env['PATH'] if a.isolated else None,catalog=catalog,rejected=rejected['rejected'],runs=[])
    def save():(root/'checks.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),'utf8')
    save()
    skin=dict(surface='ext-ngskin',volume='netgen',parameters={'surface_scale':1.})
    occ=dict(surface='netgen',volume='netgen')
    tests=[('missing-python',skin,{'MESHFLOW_BACKEND_PYTHON':''},'MESHFLOW_BACKEND_PYTHON'),
           ('wrong-range',{**skin,'parameters':{'surface_scale':2}}, {},'out-of-range'),
           ('path-instead-of-id',{**skin,'surface':'ext-../abc'}, {},'unavailable'),
           ('wrong-type',{**skin,'parameters':{'surface_scale':'2'}},{},'parameter'),
           ('unpinned',skin,{'MESHFLOW_TRUSTED_PLUGINS':str(bad)},'unavailable'),
           ('occ-layers',occ,{},'layers')]
    if a.isolated:tests.append(('auto-without-gmsh',{}, {},'Gmsh disabled'))
    tests.extend([('cad',occ,{},None),('plugin',skin,{},None)])
    if a.front:tests.append(('front',skin,{},None))
    for name,b,patch,expect in tests:
        layered=name in ('occ-layers','front');k=a.front if layered and a.front else '01-cavity'
        old=a.baseline/k/('prism' if layered else 'poly');folder=root/k/name;folder.mkdir(parents=True)
        recipe=read(old/'recipe.json');recipe['geometry']['path']=str((old/'fluid.step').resolve());recipe['backend']=b
        inp=folder/'recipe.json';inp.write_text(json.dumps(recipe,ensure_ascii=False),'utf8')
        proc=call(['run',inp,folder/'mesh'],{**env,**patch});(folder/'console.log').write_bytes(proc.stdout)
        manifest=folder/'mesh/manifest.json';rec=dict(test=name,model=k,exit=proc.returncode,expected_rejection=expect,recipe=sha(inp))
        report['runs'].append(rec);save()
        if expect:
            err=proc.stdout.decode('utf8','replace');rec['diagnostic']=err[-300:]
            assert proc.returncode and not manifest.exists() and expect.lower() in err.lower(),(name,err[-400:])
        elif manifest.exists():
            m=read(manifest);trace=m['stats']['meshing']['backend'];rec.update(cells=m['stats']['cells'],quality=m['quality_status'],trace=trace)
            assert m['versions']['gmsh']=='not called' and not trace['fallback'] and trace['volume']=='netgen'
            if name in ('front','plugin'):
                assert trace['surface']['diagnostics']['tets']==0 and trace['surface']['entry_sha256']==sha(a.plugins/'ext-ngskin.py')
                assert trace['fill']['frozen_verified'] and trace['surface']['plugin']=='ext-ngskin'
            if proc.returncode or rec['quality'] not in ('ok','warning'):
                save();raise RuntimeError(f"{name} failed (exit {proc.returncode}, quality {rec['quality']})")
        else:
            rec['error']=proc.stdout.decode('utf8','replace')[-800:];save()
            raise RuntimeError(rec['error'])
        save();print(name,rec.get('quality',rec.get('error','rejected')),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('exe',type=Path);p.add_argument('plugins',type=Path);p.add_argument('baseline',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--isolated',type=Path);p.add_argument('--front');run(p.parse_args())
