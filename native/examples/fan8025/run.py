"""Create portable copies of the five MeshFlow recipes for the verified 8025 STEP."""
from pathlib import Path
import argparse
import hashlib
import json
import subprocess
import time

SHA256='d4a0bba4d370ae07fca5332bb693467af561da9417feff12ca9f2c6227078b5c'
CASES=('blades','stator','rotor','inlet','outlet')

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('step',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--exe',type=Path,help='Generate and run, rather than just writing recipes')
    parser.add_argument('--cases',nargs='+',choices=CASES,default=CASES)
    parser.add_argument('--honeycomb',action='store_true',help='Use the restricted vertex dual and narrow the blade trim (blades only)')
    ports=parser.add_mutually_exclusive_group()
    ports.add_argument('--port-growth',type=float,metavar='G',
                       help='Grade finite interface disks in the inlet/outlet and refine the stator (e.g. 1.10)')
    ports.add_argument('--near-ports',action='store_true',help='Refine inlet and outlet base faces for the four-zone case')
    parser.add_argument('--graded',action='store_true',help='Use the finer 8025 gap and polygon-wall recipe (blades)')
    args=parser.parse_args()
    if args.graded and ('blades' not in args.cases or args.honeycomb):parser.error('--graded requires blades and already enables honeycomb')
    if args.honeycomb and 'blades' not in args.cases: parser.error('--honeycomb needs the blades case')
    if args.port_growth is not None:
        if not 1.05 <= args.port_growth <= 1.3:parser.error('use 1.05 <= --port-growth <= 1.30 on this case')
        if not {'inlet','outlet','stator'}.intersection(args.cases):parser.error('--port-growth needs a stationary region')
    step=args.step.resolve(strict=True)
    if hashlib.sha256(step.read_bytes()).hexdigest()!=SHA256:
        parser.error('STEP hash mismatch: local face IDs cannot be reused on another revision')
    out=args.output.resolve();out.mkdir(parents=True,exist_ok=True)
    root=Path(__file__).resolve().parent
    failed=[]
    for name in args.cases:
        target=out/name;recipe=out/(name+'.recipe.json')
        if target.exists() or recipe.exists(): parser.error(f'Use a fresh directory: {name} already exists')
        template='graded.recipe.json' if args.graded and name=='blades' else recipe.name
        spec=json.loads((root/template).read_text(encoding='utf-8'))
        spec['geometry']['path']=step.as_posix()
        if args.near_ports and name in ('inlet','outlet'):
            spec['sizing'].update(min_size=1.25,local=[{'selection':'base','size':3.4 if name=='inlet' else 2.5}])
        if args.port_growth is not None:
            if name=='stator':
                spec['sizing']=dict(global_size=1.,min_size=.20,growth=args.port_growth,
                                   local=[dict(selection='to_rotor',size=.70),dict(selection='to_outlet',size=.80)])
            if name in ('inlet','outlet'):
                disk=dict(center=[0,0 if name=='inlet' else -25,0],normal=[0,1,0],radius=41.0,size=0.80)
                spec['sizing']=dict(global_size=12.,min_size=.12,growth=args.port_growth,disks=[disk])
        if args.honeycomb and name=='blades':spec['boundary_layer']['honeycomb']=True
        recipe.write_text(json.dumps(spec,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
        if not args.exe: continue
        t=time.monotonic()
        with (out/(name+'.log')).open('wb') as log:
            job=subprocess.run([args.exe.resolve(),'run',recipe,target],stdout=log,stderr=subprocess.STDOUT)
        print(name,'exit',job.returncode,round(time.monotonic()-t,2),'s',flush=True)
        if job.returncode or not json.loads((target/'quality_checks.json').read_text(encoding='utf-8'))['pass']:
            failed.append(name)
    if failed: raise SystemExit(f'Failed generation or hard checks: {failed}')

if __name__=='__main__':main()
