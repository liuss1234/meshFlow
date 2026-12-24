"""Reproducible cross-engine comparison. Never changes the reference recipes.
Use a fresh directory per run. A/B/C on the frozen skin; D/E check dual on A/C;
F is native Netgen OCC (different surface). auto runs via regress_step separately.
"""
import argparse, concurrent.futures as cf, ctypes, hashlib, json, os, shutil, subprocess, time
from pathlib import Path


def load(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def save(p,obj):p.write_text(json.dumps(obj,ensure_ascii=False,indent=2),encoding='utf-8')
def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def selector(profile):
    return dict(surface='netgen' if profile=='F' else 'gmsh',volume={'A':'gmsh-delaunay','B':'gmsh-frontal','C':'netgen','D':'gmsh-delaunay','E':'netgen','F':'netgen'}[profile],dual='foam14' if profile in 'DE' else 'native')


def peak(proc):
    if os.name=='nt':
        class Memory(ctypes.Structure):
            _fields_=[('cb',ctypes.c_ulong),('faults',ctypes.c_ulong),('peak',ctypes.c_size_t),('rest',ctypes.c_size_t*7)]
        m=Memory();m.cb=ctypes.sizeof(m)
        if ctypes.windll.psapi.GetProcessMemoryInfo(ctypes.c_void_p(int(proc._handle)),ctypes.byref(m),m.cb):return round(m.peak/1048576,2)


def run(k,exe,log,cmd,timeout,r):
    with (k/log).open('wb') as f,subprocess.Popen([str(exe),*cmd],cwd=k,stdout=f,stderr=subprocess.STDOUT) as proc:
        try:rc=proc.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            proc.kill();proc.wait();rc='timeout'
        if log=='run.log':r['cli_peak_mib']=peak(proc)
        return rc


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('kit',type=Path);p.add_argument('exe',type=Path);p.add_argument('out',type=Path);p.add_argument('--fan',type=Path);p.add_argument('--jobs',type=int,default=2);p.add_argument('--profiles',default='ACBDEF');p.add_argument('--auto',type=Path,help='reuse actual A and B defaults from the same frozen engine, if present')
    a=p.parse_args();root=a.out.resolve();exe=a.exe.resolve();kit=a.kit.resolve();root.mkdir(parents=True,exist_ok=False)
    ident={'engine_sha256':digest(exe),'exe':str(exe),'worker_sha256':digest(Path(os.environ['MESHFLOW_BACKEND_WORKER'])),'gmsh_sha256':digest(exe.with_name('libgmsh.dll'))};save(root/'engine.json',ident)
    jobs=[];inventory=[]
    def plan(case,mode,src,profile,old=None):
        recipe=load(src);choice=selector(profile);step=src.parent/recipe['geometry']['path']
        job=dict(model=case,mode=mode,profile=profile,model_sha256=digest(step),recipe_sha256=digest(src),**ident)
        if old:
            assert old['model_sha256']==job['model_sha256'] and old['recipe_sha256']==job['recipe_sha256']
        if 'boundary_layer' in recipe and (profile in 'DEF' or not recipe['boundary_layer'].get('honeycomb')):
            job.update(status='unsupported',reason='preserve existing prism front' if profile in 'DEF' else 'dedicated sweep/planar algorithm');inventory.append(job);return
        if old and a.auto and profile in 'AB':
            k=(a.auto/case/mode).resolve();m=k/'mesh/manifest.json'
            if m.exists() and load(m)['stats']['meshing']['backend'].get('volume')==choice['volume']:
                v=load(k/'receipt.json');assert all(job[s]==v[s] for s in ['engine_sha256','model_sha256','recipe_sha256'])
                job.update(status='auto',path=str(k));inventory.append(job);return
        k=root/profile/case/mode;k.mkdir(parents=True);job.update(status='scheduled',path=str(k));inventory.append(job)
        if not Path(recipe['geometry']['path']).is_absolute():shutil.copyfile(step,k/'fluid.step')
        recipe['backend']=choice;save(k/'recipe.json',recipe);jobs.append(job.copy())
    if a.fan:
        for zone in ['inlet','stator','outlet','blades']:
            src=a.fan/('blades.recipe.json' if zone=='blades' else 'run/'+zone+'.recipe.json')
            for profile in a.profiles:
                plan('8025-'+zone,'prism' if zone=='blades' else 'poly',src,profile)
    else:
        for old in load(kit/'selected.json')['cases']:
            case=old['model'];mode=old['mode']
            for profile in a.profiles:plan(case,mode,kit/'models'/case/(mode+'.json'),profile,old)
    save(root/'inventory.json',inventory)
    def execute(job):
        k=Path(job['path']);t=time.monotonic();job['input_sha256']=digest(k/'recipe.json');job['status']='error'
        try:
            rc=run(k,exe,'run.log',['run','recipe.json','mesh'],1800 if a.fan else 240,job);job.update(run_exit=rc,seconds=round(time.monotonic()-t,3))
            if rc==0 and (k/'mesh/manifest.json').is_file():
                m=load(k/'mesh/manifest.json');b=m['stats']['meshing']['backend'];sel=selector(job['profile'])
                assert b['volume']==sel['volume'] and b['request']==sel and not b['fallback']
                assert (b['dual']=='foam14-polyDualMesh')==(sel['dual']=='foam14')
                job.update(status=m['quality_status'],check_exit=run(k,exe,'check.log',['check','mesh/constant/polyMesh'],180 if a.fan else 30,job))
            else:job.update(status='timeout' if rc=='timeout' else 'failed',reason=(k/'run.log').read_text('utf8','replace')[-1000:])
        except Exception as e:job.update(reason=repr(e))
        save(k/'receipt.json',job);print(job['profile'],job['model'],job['mode'],job['status'],job.get('seconds'),job.get('check_exit'),str(job.get('reason',''))[:130],flush=True)
    jobs.sort(key=lambda j:(0 if j['profile'] in 'ACB' else 1, 0 if j['mode']=='poly' else 1))
    with cf.ThreadPoolExecutor(a.jobs) as pool:list(pool.map(execute,jobs))


if __name__=='__main__':main()
