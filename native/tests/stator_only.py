"""Evaluate one stator against the three unchanged default zones. No mixed success claimed."""
import sys,subprocess,os,math,json,shutil,traceback
from pathlib import Path
from backend_matrix import load,digest,save,selector,run
from compare_caps import caps
import verify,assemble,growth_audit,audit_zones

def main():
    old,exe,out=map(Path,sys.argv[1:4]);profile=sys.argv[4];out.mkdir(parents=True,exist_ok=False);exe=exe.resolve();old=old.resolve();out=out.resolve()
    src=old/'run/stator.recipe.json';r=load(src);assert 'boundary_layer' not in r
    inventory={'engine_sha256':digest(exe),'recipe_sha256':digest(src),'cad_sha256':digest(Path(r['geometry']['path'])),'profile':profile}
    save(out/'engine.json',inventory);r['backend']=selector(profile);k=out/profile/'8025-stator/poly';k.mkdir(parents=True);save(k/'recipe.json',r);save(out/'inventory.json',[dict(**inventory,model='8025-stator',mode='poly',path=str(k),status='scheduled')])
    import time
    t=time.monotonic();rc=run(k,exe,'run.log',['run','recipe.json','mesh'],1800,inventory);inventory.update(run_exit=rc,seconds=time.monotonic()-t);save(k/'receipt.json',inventory);print('generated',inventory,flush=True)
    if rc:raise SystemExit('candidate rejected; not assembled')
    d=k/'mesh';ref=old/'run/stator';m=load(d/'manifest.json');q=load(d/'quality_checks.json');assert m['stats']['meshing']['backend']['volume']==r['backend']['volume'] and m['input_sha256']==inventory['cad_sha256']
    os.chdir(k);assert verify.verify(d,exe);row=caps(d);row.update(status=q['status'],min_m3=q['metrics']['min_cell_volume'],max_angle=q['metrics']['max_non_orthogonality'],cells=q['topology']['cells'],skin_sha256=m['stats']['meshing']['backend']['skin_sha256']);save(out/'stator.json',row);print(row,flush=True)
    other={'inlet':old/'run/inlet','outlet':old/'run/outlet','rotor':old/'blades','stator':d};assembled=out/'QFlux';assemble.assemble(other,assembled,exe);audit_zones.audit(assembled);data=growth_audit.measure(assembled);save(assembled/'growth.json',data);print('verified mixed control',data['interfaces']['-19']['p95'],flush=True)
if __name__=='__main__':main()
