"""Diagnostic-only pass for a CLI which rejected quality *after* emitting files.
Does not change the original receipt, native status or acceptance gate.
"""
from pathlib import Path
import sys,subprocess,json,traceback,time,argparse
from backend_matrix import load,save,digest
from backend_inspect import row


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('kit',type=Path);p.add_argument('root',type=Path);p.add_argument('--watch',action='store_true');a=p.parse_args()
    sys.path.insert(0,str(a.kit.resolve()));import audit
    dest=a.root/'rejected';dest.mkdir(exist_ok=True);jobs=[r for r in load(a.root/'inventory.json') if r['status']=='scheduled']
    deadline=time.monotonic()+4*3600
    while jobs:
        if time.monotonic()>deadline:raise TimeoutError('unfinished receipts')
        left=[]
        for j in jobs:
            d=Path(j['path']);target=dest/(j['profile']+'-'+j['model']+'-'+j['mode']+'.json');exe=Path(j['exe'])
            if not (d/'receipt.json').is_file():left.append(j);continue
            receipt=load(d/'receipt.json');m=d/'mesh';r={'status':receipt['status']}
            if receipt['run_exit']==0 or target.exists() or not (m/'manifest.json').exists():continue
            assert digest(exe)==j['engine_sha256']
            with target.with_suffix('.log').open('xb') as f:
                try:r['recheck']=subprocess.run([str(exe),'check','mesh/constant/polyMesh'],cwd=d,stdout=f,stderr=subprocess.STDOUT,timeout=30).returncode
                except subprocess.TimeoutExpired:r['recheck']='timeout'
            try:r.update(row(j,a.root,audit))
            except Exception as e:r.update(audit='failed',audit_error=repr(e));traceback.print_exc()
            print(target.name,r.get('recheck'),r.get('audit'),r.get('extra_error',''),flush=True);save(target,r)
        if not a.watch:break
        jobs=left
        if jobs:time.sleep(12)
if __name__=='__main__':main()
