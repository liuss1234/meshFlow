"""Bind generated and reopened FV reports to the same mesh and CLI; fail closed."""
import argparse
import json
import math
from pathlib import Path
import re
import subprocess
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'examples/fan8025'))
from product_gate import load, mesh_signatures, sha, valid_product


def run_one(folder,exe,engine):
    mesh=folder/'mesh'
    poly=mesh/'constant/polyMesh'
    if not (poly/'points').is_file():return
    root=folder/'strict'
    root.mkdir(exist_ok=False)
    receipt=dict(cli_sha256=engine,mesh=mesh_signatures(poly))
    with (root/'quality.log').open('xb') as log:
        try:
            receipt['exit']=subprocess.run([exe,'quality',poly,'--product','--json',root/'reopened.json'],
                                           stdout=log,stderr=subprocess.STDOUT,timeout=180).returncode
        except subprocess.TimeoutExpired:receipt['exit']='timeout'
    for f in [mesh/'product_checks.json',root/'reopened.json']:
        if f.is_file():receipt[f.name]=sha(f)
    (root/'receipt.json').write_text(json.dumps(receipt,indent=2),'utf8')


def same_layers(a,b):
    # Reordering the closed shell changes summation by a few ulps. Compare
    # only floating diagnostics this way, never IDs, counts or pass limits.
    if type(a) is not type(b):return False
    if isinstance(a,dict):return a.keys()==b.keys() and all(same_layers(a[k],b[k]) for k in a)
    if isinstance(a,list):return len(a)==len(b) and all(same_layers(x,y) for x,y in zip(a,b))
    if isinstance(a,float):return math.isclose(a,b,rel_tol=1.e-12,abs_tol=0.)
    return a==b


def verify(folder,engine):
    root=folder/'strict'; mesh=folder/'mesh'
    rec=load(root/'receipt.json'); manifest=load(mesh/'manifest.json')
    if rec['cli_sha256']!=engine or rec['mesh']!=mesh_signatures(mesh/'constant/polyMesh'):
        raise ValueError('stale CLI or mesh in product readback')
    artifacts={Path(x['path'].replace('\\','/')).name:x['sha256'] for x in manifest['artifacts']}
    for name,signature in rec['mesh'].items():
        if artifacts.get(name)!=signature:raise ValueError('generated mesh changed: '+name)
    if any(rec[p.name]!=sha(p) for p in (mesh/'product_checks.json',root/'reopened.json')) or \
            artifacts.get('product_checks.json')!=rec['product_checks.json']:
        raise ValueError('stale product reports')
    a=load(mesh/'product_checks.json'); b=load(root/'reopened.json')
    if not (rec['exit']==0 and valid_product(a,generated=True) and valid_product(b)):
        raise ValueError('product check failed: generated='+a['status']+', reopened='+b['product_status'])
    if not (a['status']==manifest['product_status']==b['product_status'] and a['criteria']==b['criteria']):
        raise ValueError('generation/readback status or criteria differ')
    for key in ['cells','points','faces','internal_faces','boundary_faces','cell_types']:
        if a['topology'][key]!=b['topology'][key]:raise ValueError('reopened topology: '+key)
    if a['fv_stencil']!=b['fv_stencil'] or not same_layers(a.get('wall_layers'),b.get('wall_layers')):
        raise ValueError('reopened stencil or wall layers differ')
    return b['product_status']


def verified_external(folder,logs,key,record):
    """CSV or exit 0 alone cannot make stale or contradictory OF evidence pass."""
    log=logs/(key.replace('/','-')+'.log')
    try:
        if record['exit']!='0' or record['verdict']!='ok':return False
        if sha(log)!=Path(str(log)+'.sha256').read_text().split()[0]:return False
        signatures={name:digest for digest,name in (s.split() for s in Path(str(log)+'.mesh.sha256').read_text().splitlines())}
        if signatures!=mesh_signatures(folder/'mesh/constant/polyMesh'):return False
        text=log.read_text(encoding='utf8',errors='replace')
        return all(re.search(expr,text,re.M) for expr in (r'Version:\s+14\s*$',
            r'^Exec\s*:\s*checkMesh\b[^\n]*-nonOrthThreshold\s+65\s*$',r'^\s*Mesh OK\.\s*$',r'^End\s*$')) and not re.search(r'Failed \d+ mesh checks?|FOAM FATAL',text)
    except (OSError,ValueError,IndexError,KeyError):return False


def run_batch(folder,exe):
    engine=sha(exe)
    if engine!=load(folder/'engine.json')['cli_sha256']:raise ValueError('different binary')
    for receipt in sorted(folder.glob('*/*/receipt.json')):
        case=receipt.parent
        print(case.relative_to(folder),flush=True)
        run_one(case,exe,engine)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('batch',type=Path);ap.add_argument('exe',type=Path)
    args=ap.parse_args();run_batch(args.batch.resolve(),args.exe.resolve())
    engine=sha(args.exe);bad=[]
    for rec in sorted(args.batch.glob('*/*/receipt.json')):
        try:verify(rec.parent,engine)
        except Exception as exc:bad.append((str(rec.parent),str(exc)))
    print('incomplete/failed:',bad)
    if bad or not list(args.batch.glob('*/*/receipt.json')):raise SystemExit(1)
