"""Independent STEP inspection for backend_matrix. Use with the fixed kit's audit.py.
No writes to reference runs. --watch waits for each scheduled receipt in any order.
"""
import argparse,csv,gc,json,sys,time,traceback
from pathlib import Path
import numpy as np
from backend_matrix import load,digest,save
from compare_caps import caps
from mesh_hotspots import extract
from fv_columns import evaluate


def row(job,root,audit):
    d=Path(job['path']);r=load(d/'receipt.json');f=d/'mesh';out=root/'inspection'/job['profile']/job['model']/job['mode'];out.mkdir(parents=True,exist_ok=True)
    rec={k:r.get(k) for k in ('seconds','run_exit','check_exit','cli_peak_mib','status','reason')}
    if rec['run_exit']!=0 and not (f/'manifest.json').is_file():return rec
    if job['engine_sha256']!=r['engine_sha256']:raise ValueError('unexpected CLI')
    if job['model_sha256']!=digest(d/'fluid.step'):raise ValueError('changed step')
    if job['status']!='auto' and r['input_sha256']!=digest(d/'recipe.json'):raise ValueError('changed input')
    q=load(f/'quality_checks.json');top=q['topology'];met=q['metrics'];b=load(f/'manifest.json')['stats']['meshing']['backend']
    rec.update({key:b.get(key) for key in ('surface','volume','dual','optimizer','fallback','parent_sha256','skin_sha256','parent_tets','skin_triangles','meshing_seconds')})
    rec.update(native=q['status'],negative=met['negative_volumes'],unclosed=top['non_closed_cells'],orientation=top['orientation_errors'],winding=top['winding_conflict_cells'],weight=met['min_face_weight'],angle=met['max_non_orthogonality'],skew=met['max_skewness'],twist=met['min_face_twist'],cells=top['cells'],faces=top['faces'])
    a=load(d/'audit.json') if job['status']=='auto' else audit.audit(d)
    if job['status']!='auto':save(d/'audit.json',a)
    if not (a['cgns_polyMesh_match'] and a['vtk_counts_and_coordinates'] and a['cells']==top['cells']):raise ValueError('incomplete readback')
    rec.update(audit='ok',cover4=a['coverage_pct'],vc_bad=a['vc_le_001'],min_v=a['min_volume'],vc_min=a['vc_min'],cad_delta_pct=a['volume_delta_pct'],first_mm={k:[h*1000 for h in q['wall_layers'][k]['first_height_m_p05_p50_p95']] for k in a['layer_wall_patches']})
    try:
        if not (out/'hot.json').exists():
            h=extract(d,out,None); save(out/'hot.json',{k:(v.item() if hasattr(v,'item') else v) for k,v in h.items()})
        rec.update(load(out/'hot.json'));p=out/(job['model']+'-'+job['mode']+'.csv')
        rec['fv_over80']=0
        if p.exists():
            with p.open(encoding='utf-8-sig') as fh:
                rec['fv_over80']=sum(float(v['fv_angle_deg'])>80 for v in csv.DictReader(fh))
        rec.update(caps(f))
        if rec.get('fitted_columns') is not None:
            vals=evaluate(f);fields=list(vals.values());
            with (out/'linear.csv').open('w',encoding='utf-8-sig',newline='') as stream:
                writer=csv.DictWriter(stream,['wall_sha256',*fields[0]]);writer.writeheader();writer.writerows(dict(wall_sha256=k,**v) for k,v in vals.items())
            for key in ['E','reference','core_E_max']:
                a=[i[key] for i in fields];rec[key+'_p50'],rec[key+'_p95']=map(float,np.percentile(a,[50,95]));rec[key+'_max']=max(a)
    except Exception as exc:rec['extra_error']=str(exc);traceback.print_exc()
    return rec


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('kit',type=Path);p.add_argument('root',type=Path);p.add_argument('--watch',action='store_true');a=p.parse_args()
    sys.path.insert(0,str(a.kit.resolve()));import audit
    jobs=load(a.root/'inventory.json');folder=a.root/'inspection';folder.mkdir(exist_ok=True)
    deadline=time.monotonic()+4*3600
    while jobs:
        if time.monotonic()>deadline:raise TimeoutError('unfinished receipts')
        waiting=[]
        for j in jobs:
            dest=folder/(j['profile']+'-'+j['model']+'-'+j['mode']+'.json')
            if dest.exists():continue
            if j['status']=='unsupported':save(dest,j);continue
            d=Path(j['path'])
            if not (d/'receipt.json').exists() or (j['status']=='auto' and not (d/'audit.json').exists()):waiting.append(j);continue
            if (d/'receipt.json').stat().st_size==0:waiting.append(j);continue
            if j['status']!='auto' and load(d/'receipt.json')['run_exit']!=0:
                save(dest,{**j,**load(d/'receipt.json')});continue
            try:r=row(j,a.root,audit)
            except Exception as e:traceback.print_exc();r=dict(audit='failed',audit_error=repr(e),**{k:v for k,v in load(d/'receipt.json').items() if k in ['run_exit','status','seconds','check_exit']})
            save(dest,{**j,**r});print(dest.stem,r.get('status'),r.get('audit'),r.get('extra_error',''),flush=True);gc.collect()
        if not a.watch:break
        if waiting:time.sleep(6)
        jobs=waiting

if __name__=='__main__':main()
