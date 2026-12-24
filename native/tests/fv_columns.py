"""Paired Green-Gauss linear coordinate diagnostic. Not a flow solve.

Reads both actual exported meshes. For a skewed/warped support the exact
face-centroid linear field is a useful reference, not an accuracy guarantee.
"""
import argparse
import hashlib
from pathlib import Path
import numpy as np
from joint_zones import write, layer_data
from track_extremes import Mesh, dot


def error(m,field):
    a=m.area;v=m.volume
    l=field-m.centres[m.o];r=field[:m.ni]-m.centres[m.n]
    residual=np.zeros_like(v)
    for j in range(3):
        for k in range(3):
            owner=np.bincount(m.o,weights=a[:,k]*l[:,j],minlength=len(v))
            other=np.bincount(m.n,weights=a[:m.ni,k]*r[:,j],minlength=len(v))
            residual+=((owner-other)/v-(j==k))**2
    return np.sqrt(residual/3.)


def evaluate(folder):
    m=Mesh(folder);field=m.fc.copy()
    left=m.centres[m.o[:m.ni]];delta=m.centres[m.n]-left
    normal=m.area[:m.ni]
    t=dot(field[:m.ni]-left,normal)/dot(delta,normal)
    assert np.all((t>0)&(t<1))
    field[:m.ni]=left+delta*t[:,None]
    E=error(m,field);ref=error(m,m.fc)
    _,_,_,stacks=layer_data(folder,m.v,m.s[:-1],np.diff(m.s),m.o,m.n,len(m.volume))
    by_wall={}
    for w,(cells,bases,caps) in stacks.items():
        pts=m.p[m.vertices(w)];key=hashlib.sha256(np.array(sorted(map(tuple,pts)),dtype='<f8').tobytes()).hexdigest()
        assert key not in by_wall
        col=cells[-1];core=np.unique([m.o[i] if m.n[i]==col else m.n[i] for i in caps]);fc=pts.mean(0)
        by_wall[key]=dict(top=col,pieces=len(caps),E=E[col],reference=ref[col],max_deg=max(m.theta[i] for i in caps),
                         core_E_max=max(E[core]),core_ids=';'.join(map(str,core)),x_mm=fc[0],y_mm=fc[1],z_mm=fc[2])
    return by_wall


def compare(before,after,out):
    rows=[];stats=[]
    for path in sorted(after.glob('*/prism/mesh')):
        if not (path/'constant/polyMesh/meshflowLayers').exists():continue
        name=path.relative_to(after);case=name.parent.as_posix()
        old=evaluate(before/name);new=evaluate(path)
        if old.keys()!=new.keys():raise ValueError('different wall geometry: '+case)
        if not new:continue
        for k,r in new.items():
            rows.append(dict(case=case,wall_sha256=k,joined=int(old[k]['pieces']>1 and r['pieces']==1),
                        **{'old_'+f:v for f,v in old[k].items()},**r,delta=r['E']-old[k]['E']))
        s=dict(case=case,columns=len(old))
        for p,values in (('old_',old),('',new)):
            for q in ('E','reference','core_E_max'):
                a=np.array([r[q] for r in values.values()]);s[p+q+'_p50'],s[p+q+'_p95']=np.percentile(a,[50,95]);s[p+q+'_max']=max(a)
        stats.append(s);print(case,s['columns'],s['old_E_p95'],s['E_p95'],flush=True)
    joined=[r for r in rows if r['joined']]
    write(out/'fv-by-case.csv',stats);write(out/'fv-columns.csv',rows)
    write(out/'fv-joined.csv',sorted(joined,key=lambda v:-v['delta']))
    print('joined',len(joined),'lower',sum(r['delta']< -1.e-10 for r in joined),'higher',sum(r['delta']>1.e-10 for r in joined),'roundoff',sum(abs(r['delta'])<=1.e-10 for r in joined),
          'worse >0.01',sum(r['delta']>.01 for r in joined))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ('before','after','out'):p.add_argument(arg,type=Path)
    compare(**vars(p.parse_args()))
