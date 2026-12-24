"""Compare two 13x2 STEP runs without assuming that their face IDs match.
H is the neighbouring volume length ratio; R is normal to the actual cap.
"""
import argparse,csv,sys
from pathlib import Path
import numpy as np
from compare_dual import measure,read_mesh,load,same
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'examples'/'fan8025'))
from readfoam import layer_data


def caps(folder):
    row=measure(folder)
    meta=load(folder/'manifest.json')['stats'].get('polyhedral',{})
    if not meta.get('polygon_wall_columns'):return row
    p,o,n,s,v=read_mesh(folder);nc=int(max(o.max(),n.max())+1)
    start=s.cumsum()-s
    _,_,_,stacks=layer_data(folder,v,start,s,o,n,nc)
    fit=split=fragment=0;area=full=0.
    for _,(_,_,faces) in stacks.items():
        if len(faces)==1:fit+=1
        else:fragment+=len(faces);split+=1
        for j in faces:
            x=p[v[start[j]:start[j]+s[j]]];x-=x[0].copy()
            A=np.linalg.norm(np.cross(x,np.roll(x,-1,axis=0)).sum(0))/2
            area+=A
            if len(faces)==1:full+=A
    for key,value in [('fitted_columns',fit),('split_columns',split),('split_triangles',fragment),('polygon_cap_area_m2',area),('shared_polygon_area_m2',full)]:
        if key in meta and not np.isclose(meta[key],value,atol=1.e-16,rtol=1.e-9):raise ValueError(f'{folder}: {key}')
        row[key]=value
    row['shared_area_pct']=100*full/area
    row['new_cells']=meta.get('inserted_cap_cells',0)
    row['recovered']=meta.get('refitted_columns',0)
    return row


def compare(before,after):
    if not same(before/'recipe.json',after/'recipe.json'):raise ValueError('recipe changed: '+str(after))
    if load(before/'manifest.json')['input_sha256']!=load(after/'manifest.json')['input_sha256']:raise ValueError('CAD changed: '+str(after))
    a=caps(before);b=caps(after)
    return {**{'old_'+k:v for k,v in a.items()},**b}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('before',type=Path);ap.add_argument('after',type=Path);ap.add_argument('output',type=Path)
    args=ap.parse_args();rows=[]
    files=sorted(f.parent.relative_to(args.after) for f in args.after.glob('*/*/mesh/quality_checks.json'))
    if len(files)!=26:raise ValueError('expected 26 mesh reports')
    for f in files:
        name=f.parent.as_posix();r=compare(args.before/f,args.after/f)
        rows.append(dict(case=name,**r))
        print(name,r.get('old_fitted_columns'),r.get('fitted_columns'),r.get('old_r_area_p95'),r.get('r_area_p95'),flush=True)
    with args.output.open('x',encoding='utf-8-sig',newline='') as out:
        writer=csv.DictWriter(out,list(dict.fromkeys(k for row in rows for k in row)));writer.writeheader();writer.writerows(rows)

if __name__=='__main__':main()
