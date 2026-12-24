"""8025 raw rotor/stator area intersections. Includes explicitly rejected diagnostics.
Never assembles, modifies or certifies meshes. Uses the exact solid revision in assemble.py.
"""
import sys,gc,json,math
from pathlib import Path
import numpy as np
import shapely as sh
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'examples'/'fan8025'))
from readfoam import foam
from growth_audit import face_data,stats
from assemble import PAIRS,SHA256
from backend_matrix import load,save
from compare_caps import caps


def zone(folder,k):
    q=load(folder/'quality_checks.json');meta=load(folder/'manifest.json');assert meta['input_sha256']==SHA256
    p,a,b,start,n,ids,o,nb,nc,t=foam(folder);ni=len(nb);del b,ids
    flux=np.empty(len(n));off=np.r_[start,len(a)]
    for sl,_,f in face_data(p,off,a+1):flux[sl]=f
    vol=np.bincount(o,weights=flux,minlength=nc)-np.bincount(nb,weights=flux[:ni],minlength=nc)
    assert np.all(vol>0.) and math.isclose(vol.sum(),q['metrics']['total_volume']*1e9,rel_tol=1e-7)
    m=int(vol.argmin());fs=np.r_[np.flatnonzero(o==m),np.flatnonzero(nb==m)]
    v=np.unique(np.concatenate([a[start[i]:start[i]+n[i]] for i in fs]));pts=p[v];face_ids=list(map(int,fs[fs>=ni]));where=pts.mean(0).tolist()
    row=dict(cells=int(nc),low_count=int((vol<1.e-4).sum()),minimum_m3=float(vol[m]*1e-9),min_cell=m,min_position_mm=where,incident_patches=[int(t[i]) for i in face_ids],d_to_interface_mm=float(abs(where[1]+19)),native=q['status'])
    index=np.flatnonzero(t==k);assert len(index)>0
    vv=np.concatenate([a[start[i]:start[i]+n[i]] for i in index]);xy=p[vv][:,[0,2]];assert np.max(np.abs(p[vv,1]+19.))<1e-5
    rings=sh.linearrings(xy,indices=np.repeat(np.arange(len(index)),n[index]));polys=sh.polygons(rings);assert np.all(sh.is_valid(polys))
    return row,(polys,np.cbrt(vol[o[index]]),index,o[index])


def compare(a,b):
    left,hl,fi,oi=a;right,hr,fj,oj=b
    i,j=sh.STRtree(right).query(left,predicate='intersects');w=sh.area(sh.intersection(left[i],right[j]));keep=w>0
    i,j,w=i[keep],j[keep],w[keep];r=np.maximum(hl[i]/hr[j],hr[j]/hl[i]);k=int(r.argmax());x=sh.point_on_surface(left[i[k]].intersection(right[j[k]]))
    return {**stats(r,w),'area_mm2':float(w.sum()),'worst_overlap_mm2':float(w[k]),'point_mm':[x.x,-19,x.y],'faces':[int(fi[i[k]]),int(fj[j[k]])],'cells':[int(oi[i[k]]),int(oj[j[k]])],'h_mm':[float(hl[i[k]]),float(hr[j[k]])]}


def main(old,out):
    data={};parts={};_,(_,ri),(_,si),_=next(r for r in PAIRS if r[0]==-19.)
    for name,folder,k in [('baseline_R',old/'blades',ri),('baseline_S',old/'run/stator',si),('C_R',out/'fan-C/C/8025-blades/prism/mesh',ri),('C_S',out/'fan-C/C/8025-stator/poly/mesh',si),('B_S',out/'stator-B/B/8025-stator/poly/mesh',si)]:
        data[name],parts[name]=zone(folder,k);print(name,data[name],flush=True);gc.collect()
    for name,x,y in [('baseline','baseline_R','baseline_S'),('C','C_R','C_S'),('B_stator','baseline_R','B_S'),('C_stator','baseline_R','C_S')]:
        data[name]=compare(parts[x],parts[y]);print(name,data[name],flush=True)
    v=load(old/'QFlux/growth.json')['interfaces']['-19'];data['base_delta']={k:data['baseline'][k]-v[k] for k in ('p95','maximum','area_mm2')}
    save(out/'raw-contact.json',data)
    trial=out/'fan-C/C/8025-blades/prism/mesh';save(out/'candidate-caps.json',caps(trial))
if __name__=='__main__':main(*map(Path,sys.argv[1:3]))
