"""Compare two completed native STEP batches, separately measuring h=V**(1/3)
across internal faces and normal growth above the outer layer. Requires NumPy.
No quality criteria are changed here. Reads the actual (unsmoothed) polyMesh.
"""
from pathlib import Path
import argparse,csv,hashlib,json,re
import numpy as np


def load(p):return json.loads(p.read_text('utf8'))


def read_mesh(folder):
    path=folder/'constant/polyMesh'
    def text(f):return (path/f).read_text('utf8').split('\n(\n',1)[1].rsplit('\n)',1)[0]
    p=np.fromstring(text('points').replace('(','').replace(')',''),sep=' ').reshape(-1,3)
    o,n=(np.fromstring(text(name),sep=' ',dtype=np.int32) for name in ('owner','neighbour'))
    body=text('faces');size=np.fromiter(map(int,re.findall(r'(?m)^(\d+)\(',body)),dtype=np.int32)
    a=np.fromstring(re.sub(r'\d+\(',' ',body).replace(')',' '),sep=' ',dtype=np.int32)
    if len(size)!=len(o) or size.sum()!=len(a):raise ValueError(f'{folder}: face addressing')
    return p,o,n,size,a


def measure(folder):
    q=load(folder/'quality_checks.json');w=q['wall_layers'];meta=load(folder/'manifest.json')
    p,o,n,size,a=read_mesh(folder);ni=len(n);nc=q['topology']['cells']
    # Integrate signed volumes and first moments with a fan through the face
    # mean. Chunk the face loops so the 8025 rotor fits on a workstation.
    p-=p.mean(0);s=np.r_[0,np.cumsum(size)];vol=np.zeros(nc);moment=np.zeros((nc,3))
    center=np.empty((len(o),3));vec=np.empty_like(center)
    def dot(x,y):return np.einsum('ij,ij->i',x,y)
    for i in range(0,len(o),65536):
        j=min(i+65536,len(o));t=s[i:j+1]-s[i];v=a[s[i]:s[j]]
        nxt=np.roll(v,-1);nxt[t[1:]-1]=v[t[:-1]];u=p[v];z=p[nxt]
        fc=center[i:j]=np.add.reduceat(u,t[:-1],axis=0)/size[i:j,None];ref=np.repeat(fc,size[i:j],axis=0)
        cross=np.cross(u-ref,z-ref);vec[i:j]=np.add.reduceat(cross,t[:-1],axis=0)/2
        dv=dot(cross,ref)/6;V=np.add.reduceat(dv,t[:-1]);M=np.add.reduceat((u+z+ref)*(dv*.25)[:,None],t[:-1],axis=0)
        for index,sign in ((o[i:j],1),(n[i:j],-1)):
            np.add.at(vol,index,sign*V[:len(index)]);np.add.at(moment,index,sign*M[:len(index)])
    if not np.all(vol>0) or not np.isclose(vol.sum(),q['metrics']['total_volume'],atol=1.e-18,rtol=1.e-8):
        raise ValueError(f'{folder}: signed volume mismatch')
    h=np.cbrt(vol);jump=h[o[:ni]]/h[n];jump=np.maximum(jump,1/jump)
    stats=meta['stats']['meshing'].get('dual_grading',{})
    row=dict(internal=ni,h_p95=float(np.percentile(jump,95)),h_p99=float(np.percentile(jump,99)),
             h_max=float(jump.max()),h_gt2=int((jump>2).sum()),vc_le001_cells=int(np.unique(np.where(vol[o[:ni]]<vol[n],o[:ni],n)[jump>=np.cbrt(100.)]).size),
             trials=stats.get('tet_trial_sites',0),accepted=stats.get('accepted_dual_updates',0),
             tet_contributions=stats.get('with_tet_stencil',0),vetoes=stats.get('rejected_dual_updates',0))
    row['wall_max_p95']=max((next(v[2] for k,v in x.items() if k.endswith('_to_last_prism_normal_distance_ratio_p05_p50_p95'))
                         for x in w.values() if x['transition_samples']),default=None)
    row['wall_max_ratio']=max((x['max_transition_ratio'] for x in w.values() if x['transition_samples']),default=None)
    # Recover only true triangular prisms and recorded polygon columns.
    # Swept hexes have different incidence; report their native per-wall
    # metrics without treating every quadrilateral as a layer interface.
    if not (folder/'constant/polyMesh/meshflowLayers').is_file():return row
    pair=np.r_[o,n];nodes=np.r_[size,size[:ni]]
    layer=(np.bincount(pair)==5)&(np.bincount(pair,weights=nodes==4)==3)&(np.bincount(pair,weights=nodes==3)==2)
    if int(layer.sum())!=q['topology']['cell_types'].get('prism',0):raise ValueError('prism classification')
    import sys
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'examples/fan8025'))
    from readfoam import layer_data
    _,rim,poly,_=layer_data(folder,a,s[:-1],size,o,n,nc);layer|=poly
    cap=np.flatnonzero((size[:ni]!=4)&(layer[o[:ni]]!=layer[n]))
    if len(cap)!=sum(x['transition_samples'] for x in w.values()):raise ValueError(f'{folder}: cap count')
    if not len(cap):return row
    c=moment/vol[:,None];left=o[cap];right=n[cap]
    A=vec[cap];area=np.linalg.norm(A,axis=1);a1=dot(center[cap]-c[left],A);a2=dot(c[right]-center[cap],A)
    r=np.where(layer[left],a2/a1,a1/a2)
    if not np.all(r>0) or not np.isclose(r.max(),row['wall_max_ratio'],rtol=1.e-6):raise ValueError(f'{folder}: cap distance')
    ids=np.argsort(r);q95=r[ids[np.searchsorted(np.cumsum(area[ids]),.95*area.sum())]]
    row.update(contacts=len(cap),r_p50=float(np.median(r)),r_p95=float(np.percentile(r,95)),r_area_p95=float(q95),
               r_gt5=int((r>5).sum()),r_gt10=int((r>10).sum()),h_cap_gt2=int((jump[cap]>2).sum()))
    return row


def same(a,b):
    if not a.exists() or not b.exists():return a.exists()==b.exists()
    def sha(p):
        with p.open('rb') as f:return hashlib.file_digest(f,'sha256').digest()
    return sha(a)==sha(b)


def compare(before,after):
    row={}
    for f in ('faces','owner','neighbour','boundary','meshflowLayers'):
        path=Path('constant/polyMesh')/f
        if not same(before/path,after/path):raise ValueError(f'{after}: changed {f}, needs a topology-aware comparison')
    for folder,key in [(before,'old_'),(after,'')]:
        if not same(before/'recipe.json',folder/'recipe.json'):raise ValueError(f'{after}: changed recipe')
        row.update({key+k:v for k,v in measure(folder).items()})
    return row


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('before',type=Path);ap.add_argument('after',type=Path);ap.add_argument('output',type=Path)
    args=ap.parse_args();rows=[]
    paths=sorted(p.relative_to(args.after) for p in args.after.glob('*/*/mesh/quality_checks.json'))
    if len(paths)!=26:raise ValueError('expected 26 meshes')
    for f in paths:
        name=f.parent.parent.as_posix();r=compare((args.before/f).parent,(args.after/f).parent)
        rows.append(dict(case=name,**r));print(name,r['old_h_gt2'],r['h_gt2'],r.get('old_r_area_p95'),r.get('r_area_p95'),flush=True)
    with args.output.open('x',encoding='utf-8-sig',newline='') as f:
        writer=csv.DictWriter(f,list(dict.fromkeys(k for row in rows for k in row)));writer.writeheader();writer.writerows(rows)


if __name__=='__main__':main()
