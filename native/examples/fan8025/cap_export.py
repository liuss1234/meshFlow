"""8025: trace v3 layer caps through a four-zone CGNS with signed NFACE incidence.

Run after assemble.py. NGON ids are preserved for internal faces by assembly;
this test deliberately fails on silent triangulation or reordering. No QFlux API.
"""
import argparse
import hashlib
import json
from pathlib import Path
import h5py
import numpy as np
from audit_zones import data, xyz, require
from readfoam import foam, layer_data


def check(root):
    raw=root/'blades'; mesh=root/'QFlux'/'fan8025.cgns'
    p,v,_,off,size,_,o,n,nc,patch=foam(raw)
    _,rim,poly,columns=layer_data(raw,v,off,size,o,n,nc)
    require(bool(columns), 'no polygon columns')
    used=set(); fitted=[]; split=[]; cells=[]; tags=[]
    for wall,(col,_,faces) in columns.items():
        for j in faces:
            require(j not in used and 0<=j<len(n) and col[-1] in (o[j],n[j]), 'duplicate/non-internal cap')
            used.add(j); cells.append(n[j] if o[j]==col[-1] else o[j]);tags.append(patch[wall])
            (fitted if len(faces)==1 else split).append(int(j))
    require(not poly[cells].any() and not np.isin(cells,rim).any(),'unexpected transition owner')
    ids=np.array([j for _,_,faces in columns.values() for j in faces]); tags=np.asarray(tags)
    require((size[fitted]>=5).all() and (size[split]==3).all(), 'wrong cap size')
    with h5py.File(mesh,'r') as f:
        zone=f['base/fluid_rotor']; ngon=zone['InternalFaces']; nface=zone['fluid_rotor']
        require(list(data(ngon,'ElementRange'))==[1,len(n)], 'internal face range')
        s=data(ngon,'ElementStartOffset'); nodes=data(ngon,'ElementConnectivity')-1
        require(np.array_equal(np.diff(s)[ids],size[ids]), 'cap vertex count changed')
        k=np.arange(size[ids].sum())-np.repeat(size[ids].cumsum()-size[ids],size[ids])
        vi=v[np.repeat(off[ids],size[ids])+k]; ni=nodes[np.repeat(s[ids],size[ids])+k]
        require(np.array_equal(vi,ni) and np.allclose(p[vi],xyz(zone)[ni],rtol=0,atol=1.e-10), 'cap loop changed')
        a=data(nface,'ElementConnectivity'); m=np.abs(a)-1
        # Assembly can split boundary faces at named interface windows.
        nf=int(data(nface,'ElementRange')[0])-1
        require(m.min()>=0 and m.max()<nf, 'assembled NFACE out of range')
        hit=np.zeros(nf,bool); hit[ids]=True; mask=hit[m]
        owners=np.repeat(np.arange(nc),np.diff(data(nface,'ElementStartOffset')))[mask]
        for sign,want in ((1,o),(-1,n)):
            faces=a[mask]*sign; half=faces>0; idx=faces[half]-1
            require(np.array_equal(np.sort(idx),np.sort(ids)) and np.array_equal(want[idx],owners[half]),
                    'missing, duplicate or reversed NFACE incidence')
    q=p[vi]; start=size[ids].cumsum()-size[ids]; j=np.roll(q,-1,axis=0);j[start+size[ids]-1]=q[start]
    area=np.linalg.norm(np.add.reduceat(np.cross(q,j),start,axis=0),axis=1)/2
    def stats(mask):
        shared=mask & (size[ids]>=5)
        return dict(shared=int(shared.sum()),triangles=int(mask.sum()-shared.sum()),
                    shared_pct=float(100*area[shared].sum()/area[mask].sum()))
    with mesh.open('rb') as f:sha=hashlib.file_digest(f,'sha256').hexdigest()
    return dict(mesh_sha256=sha,verified=True,columns=len(columns),checked_contacts=len(ids),
                all=stats(tags>0),blades=stats((tags>=24)&(tags<=93)),
                main=stats(np.isin(tags,[28+i*10+j for i in range(7) for j in [0,2]])))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('keep assertions enabled')
    ap=argparse.ArgumentParser(description=__doc__)
    for key in ['before','after','output']:ap.add_argument(key,type=Path)
    args=ap.parse_args(); result=[]
    for root in (args.before,args.after):
        row=check(root);result.append(row);print(root,row,flush=True)
    args.output.write_text(json.dumps(result,indent=2),'utf-8')
