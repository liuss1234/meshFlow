"""Rebuild 8025 from unchanged recipes with *frozen opposite* footprints.

No coupling iterations: both sides are sampled from a single approved base.
Run twice into fresh folders, with and without --off. Export never constitutes
quality acceptance (also run check_ports.sh / product_gate.py for ON).
"""
import argparse,json,os,shutil,subprocess,sys
from pathlib import Path
from assemble import SHA256, digest, read_json, require, verify_source
from port_front import emit,annulus

ZONES={'rotor':'blades','stator':'run/stator','inlet':'run/inlet','outlet':'run/outlet'}
PORTS={'inlet':'rotor','outlet':'stator','rotor':'stator','stator':'rotor'}
HERE=Path(__file__).resolve().parent


def recipe(root,name):return root/(ZONES[name]+'.recipe.json')


def validate(root,base,off=False):
    results={}
    for name,dirname in ZONES.items():
        folder=root/dirname
        facts=verify_source(name,folder)
        m=read_json(folder/'manifest.json')
        trace=m['stats']['meshing']['backend']
        require(not trace['fallback'] and trace['skip_optional_repairs']==off,name+': wrong repair profile')
        require(m['recipe_sha256']==digest(recipe(root,name))==digest(recipe(base,name)),name+': recipe changed')
        require(m['input_sha256']==read_json(base/dirname/'manifest.json')['input_sha256']==SHA256,name+': wrong STEP')
        results[name]=dict(files=facts,recipe=m['recipe_sha256'],step=m['input_sha256'],status=m['quality_status'])
        if name not in PORTS:continue
        opposite=PORTS[name];path=root/(Path(dirname).name+'-front.json');port=read_json(path);request=trace['port_front']
        require(port['protocol']=='meshflow.port/1' and port['units']=='m' and port['opposite']==opposite and
                port['target_recipe_sha256']==m['recipe_sha256'] and port['inputs']==verify_source(opposite,base/ZONES[opposite]) and
                request['sites_sha256']==digest(path) and request['cad_face']==port['cad_face'] and
                request['count']==len(port['sites']) and request['placement']=='prior-to-surface',name+': stale or unbound port table')
        results[name]['port']=request
    return results


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('baseline',type=Path);ap.add_argument('job',type=Path)
    mode=ap.add_mutually_exclusive_group(required=True)
    mode.add_argument('--exe',type=Path);mode.add_argument('--verify-only',action='store_true')
    ap.add_argument('--off',action='store_true',help='skip optional repair and size matching')
    ap.add_argument('--precut',action='store_true',help='Reconstruct contact patches before final clipping')
    args=ap.parse_args();root=args.job.resolve();base=args.baseline.resolve()
    if args.verify_only:
        print(json.dumps(validate(root,base,args.off),indent=2));return
    exe=args.exe.resolve(strict=True)
    root.mkdir(parents=True,exist_ok=False);(root/'run').mkdir()
    env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
    def call(*command,log):
        with (root/(log+'.log')).open('xb') as output:
            subprocess.run(command,stdout=output,stderr=subprocess.STDOUT,env=env,check=True)
    for name,dirname in ZONES.items():
        path=recipe(root,name);shutil.copyfile(recipe(base,name),path)
        step=Path(read_json(path)['geometry']['path'])
        require(step.is_absolute() and digest(step)==SHA256,'need the original absolute STEP path')
        cmd=[exe,'run',path,root/dirname,'--trace-stages',root/('stage-'+Path(dirname).name)]
        if name in PORTS:
            table=root/(Path(dirname).name+'-front.json')
            other=base/ZONES[PORTS[name]]
            if name in ('rotor','stator'):annulus(name,other,path,table)
            else:emit(name,other,path,table,False)
            cmd+=['--port-front',table]
        if args.off:cmd+=['--no-optional-repair']
        call(*cmd,log=Path(dirname).name)
    evidence=dict(exe=digest(exe),regions=validate(root,base,args.off))
    (root/'port-inputs.json').write_text(json.dumps(evidence,indent=2),'utf8')
    q=root/'QFlux';py=[sys.executable,'-B','-X','utf8']
    call(*py,HERE/'assemble.py',q,'--near',root/'run','--rotor',root/'blades',*([] if args.off else ['--joint-sizes']),*(['--precut'] if args.precut else []),'--exe',exe,log='assembly')
    call(*py,HERE/'audit_zones.py',q,log='audit_zones')
    call(*py,HERE/'growth_audit.py',q,q/'growth.json',log='growth')
    print('CGNS assembled. NOT released: run QFlux readback, check_ports.sh and product_gate.py.')


if __name__=='__main__':main()
