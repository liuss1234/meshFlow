"""Classify independently integrated OpenFOAM angle hotspots by actual layer incidence.

Usage: joint_zones.py BATCH HOTSPOTS OUTPUT. Requires the summary and overlays
from mesh_hotspots.py, completed audit, and the meshflowLayers sidecars. No
cell index range assumptions or inter-batch addressing are used.
"""
import csv
import json
from pathlib import Path
import sys
import numpy as np
from compare_dual import read_mesh
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'examples'/'fan8025'))
from readfoam import layer_data


def rows(path):
    with path.open(encoding='utf-8-sig') as stream:
        return list(csv.DictReader(stream))


def write(path,data):
    fields=list(dict.fromkeys(k for r in data for k in r)) or ['case']
    with path.open('w',encoding='utf-8-sig',newline='') as stream:
        writer=csv.DictWriter(stream,fields)
        writer.writeheader()
        writer.writerows(data)


def classify(folder,high,rec,tops,extremes):
    key=rec['case']
    layered=(folder/'constant/polyMesh/meshflowLayers').is_file()
    if not high and not layered:return
    p,o,n,s,a=read_mesh(folder)
    p*=1.e3
    ni=len(n);nc=int(max(n.max(),o.max()))+1
    st=s.cumsum()-s
    addr=np.r_[o,n];dim=np.r_[s,s[:ni]]
    cf=np.bincount(addr)
    v=np.zeros(nc,dtype=np.int8)
    typ=['core','rim','prism','polycol']
    mapped={}
    if layered:
        wedges=(cf==5)&(np.bincount(addr,weights=dim==4)==3)&(np.bincount(addr,weights=dim==3)==2)
        columns,rim,poly,stack=layer_data(folder,a,st,s,o,n,nc)
        v[wedges]=2;v[poly]=3;v[rim]=1
        layer=v>=2
        assert layer.sum()==columns[:,1].sum(),key
        cap=np.flatnonzero((s[:ni]!=4)&(layer[o[:ni]]!=layer[n]))
        q=json.loads((folder/'quality_checks.json').read_text('utf-8'))
        assert len(cap)==sum(w['transition_samples'] for w in q['wall_layers'].values()),key
        for wf,(cells,_,faces) in stack.items():
            for i in faces:
                assert i not in mapped and (len(faces)==1 or s[i]==3)
                mapped[int(i)]=('shared' if len(faces)==1 else 'split',int(cells[-1]),int(wf))
        for i in cap:
            if i not in mapped:
                c=o[i] if layer[o[i]] else n[i]
                assert v[c]==2 and s[i]==3
                mapped[int(i)]=('tri',int(c),-1)
        assert len(mapped)==len(cap)
        for k in ('shared','split','tri'):
            ids={i for i,(name,c,w) in mapped.items() if name==k}
            bad=ids&high.keys()
            rec[k+'_faces']=len(ids);rec[k+'_65']=len(bad)
            rec[k+'_cols']=len({mapped[i][1] for i in ids})
            rec[k+'_bad']=len({mapped[i][1] for i in bad})
            for i in sorted(bad):
                tops.append(dict(case=key,group=k,column=mapped[i][1],wall=mapped[i][2],**high[i]))
        rec['cap65']=sum(i in high for i in mapped)
        rec['back65']=sum(v[o[i]]==v[n[i]]==0 for i in high)
        rec['side65']=sum(layer[o[i]]!=layer[n[i]] and i not in mapped for i in high)
        rec['layer65']=sum(layer[o[i]] and layer[n[i]] for i in high)
        rec['rim65']=sum((v[o[i]]==1 or v[n[i]]==1) and not (layer[o[i]] or layer[n[i]]) for i in high)
        assert sum(rec[k] for k in ('cap65','back65','side65','layer65','rim65'))==len(high)
    if not rec['all80']:return
    pinned=np.zeros(len(p),bool);pinned[a[st[ni]:]]=True
    if layered:
        mask=(v[o]>0)|np.r_[v[n]>0,np.zeros(len(o)-ni,bool)]
        pinned[a[np.repeat(mask,s)]]=True
    order=np.argsort(addr);end=np.cumsum(cf)
    def cell(c):
        ids=order[end[c]-cf[c]:end[c]]%len(o)
        return np.unique(np.concatenate([a[st[j]:st[j]+s[j]] for j in ids]))
    for i,x in high.items():
        assert o[i]==int(x['owner']) and n[i]==int(x['neighbour'])
        if float(x['fv_angle_deg'])<=80:continue
        b,c=o[i],n[i];ids=a[st[i]:st[i]+s[i]]
        ring=';'.join(','.join('%.11g'%y for y in q) for q in sorted(map(tuple,p[ids])))
        extremes.append(dict(case=key,group=mapped.get(i,('other',))[0],types=typ[v[b]]+'/'+typ[v[c]],
                             nf1=cf[b],nf2=cf[c],nodes=len(ids),free=int(sum(~pinned[ids])),
                             free1=sum(~pinned[cell(b)]),free2=sum(~pinned[cell(c)]),**x,ring=ring))


def evaluate(batch,hot,out):
    cases=rows(batch/'comparison.csv')
    checks={r['case']:r for r in rows(hot/'summary.csv')}
    assert len(cases)==len(checks)==26
    counts=[];worst=[];tops=[]
    for row in cases:
        key=row['case'];folder=batch/key/'mesh'
        path=hot/(key.replace('/','-')+'.csv')
        high={int(x['face_id']):x for x in rows(path) if float(x['fv_angle_deg'])>65} if path.exists() else {}
        # Native CLI timeout and independent audit are different outcomes.
        # Only accept an audited mesh with both exports and reproduced OF14.
        audit=json.loads((folder.parent/'audit.json').read_text('utf8'))
        assert audit['cgns_polyMesh_match'] and audit['vtk_counts_and_coordinates'],key
        assert int(checks[key]['of_reproduced'])==1 and int(checks[key]['of_ok'])==1,key
        assert len(high)==int(checks[key]['of_over65']),key
        rec={'case':key,'native_check':row['check_exit'],'all65':len(high),'all80':sum(float(x['fv_angle_deg'])>80 for x in high.values())}
        counts.append(rec)
        classify(folder,high,rec,tops,worst)
    out.mkdir(exist_ok=True,parents=True)
    write(out/'zone-summary.csv',counts);write(out/'hot-caps.csv',tops);write(out/'extreme.csv',worst)
    print({k:int(sum(x.get(k,0) for x in counts)) for k in dict.fromkeys(k for r in counts for k in r) if k not in ('case','native_check')})


if __name__=='__main__':evaluate(*map(Path,sys.argv[1:4]))

