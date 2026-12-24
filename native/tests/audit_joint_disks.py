"""Physical correspondence and backside audit for newly joined layer disks.

Use only for paired batches with an identical physical surface and layer plan.
Counts behind the interface are *unique* core-core faces incident to the
cores that directly touch a newly repaired disk, not all mesh triangles.
"""
import json,sys
from pathlib import Path
import numpy as np
from joint_zones import rows,write,read_mesh,layer_data


def disks(folder,hot):
    p,o,n,s,v=read_mesh(folder);ni=len(n);st=s.cumsum()-s
    pair=np.r_[o,n];dim=np.r_[s,s[:ni]];cnt=np.bincount(pair)
    wedge=(cnt==5)&(np.bincount(pair,weights=dim==4)==3)&(np.bincount(pair,weights=dim==3)==2)
    cols,rim,poly,stacks=layer_data(folder,v,st,s,o,n,len(cnt))
    core=~(poly|wedge);core[rim]=False;cc=core[n]&core[o[:ni]]
    high={int(r['face_id']):float(r['fv_angle_deg']) for r in rows(hot) if float(r['fv_angle_deg'])>65}
    def nodes(i):return v[st[i]:st[i]+s[i]]
    def key(i):return tuple(sorted(map(tuple,p[nodes(i)])))
    # No cell or vertex number is carried across meshes.
    records={}
    for wall,(cells,bases,faces) in stacks.items():
        k=key(wall);assert k not in records
        t=cells[-1];donors={int(o[i] if o[i]!=t else n[i]) for i in faces}
        assert all(core[d] for d in donors)
        ring=tuple(sorted({tuple(x) for i in faces for x in p[nodes(i)]}))
        records[k]=(tuple(key(i) for i in bases),ring,donors,wall,faces)
    addr=np.argsort(pair)%len(o);start=cnt.cumsum()-cnt
    def back(donors):
        return {int(i) for c in donors for i in addr[start[c]:start[c]+cnt[c]] if i<ni and cc[i]}
    def metrics(ids):
        return [len(ids),int(sum(s[i]==3 for i in ids)),len(ids&high.keys()),max((high[i] for i in ids if i in high),default=None)]
    return records,back,metrics,high


def run(before,after,control,current,out):
    summary=[];contacts=[];walls=[]
    for rec in rows(after/'comparison.csv'):
        case=rec['case'];old=before/case/'mesh';new=after/case/'mesh'
        def layers(d):return json.loads((d/'quality_checks.json').read_text('utf8'))['wall_layers']
        a,b=layers(old),layers(new)
        assert a.keys()==b.keys(),case
        for key,r in a.items():
            q=b[key]
            for x in ['columns','complete_columns','depth_histogram','planned_columns','target_layers']:
                assert r[x]==q[x],(case,key,x)
            for x in ['coverage','full_layer_area_m2','wall_area_m2','first_height_m_p05_p50_p95','normal_center_distance_m_p05_p50_p95']:
                assert r[x]==q[x] or np.allclose(r[x],q[x],rtol=1.e-9,atol=1.e-15),(case,key,x)
            row=dict(case=case,patch=key,columns=q['columns'],complete=q['complete_columns'],coverage=q['coverage'],depth_histogram=json.dumps(q['depth_histogram']))
            for prefix,wall in (('old_',r),('',q)):
                row.update({prefix+'height_mm_'+k:v*1.e3 for k,v in zip(['p05','p50','p95'],wall['first_height_m_p05_p50_p95'])})
            walls.append(row)
        if not (old/'constant/polyMesh/meshflowLayers').is_file():continue
        h=case.replace('/','-')+'.csv'
        x,bx,mx,hx=disks(old,control/h);y,by,my,hy=disks(new,current/h)
        assert x.keys()==y.keys(),case
        left=set();right=set();joined=0
        for k,(bases,loop,donors,w,faces) in x.items():
            layers2,pts,owners,v,caps=y[k]
            assert layers2==bases and loop==pts,(case,w)
            if len(faces)==len(caps):continue
            assert len(faces)>1 and len(caps)==len(owners)==1,(case,w)
            l=bx(donors);r=by(owners);left|=l;right|=r;joined+=1
            center=1000*np.mean(loop,axis=0)
            contacts.append(dict(case=case,old_wall=w,wall=v,x_mm=center[0],y_mm=center[1],z_mm=center[2],
                                 old_pieces=len(faces),old_donors=len(donors),new_face=caps[0],new_core=min(owners),
                                 old_over65=sum(i in hx for i in faces),new_over65=sum(i in hy for i in caps),
                                 old_back65=len(l&hx.keys()),new_back65=len(r&hy.keys())))
        row=dict(case=case,columns=len(x),joined=joined)
        for prefix,data in (('old_',mx(left)),('',my(right))):
            row.update(dict(zip([prefix+k for k in ('back_faces','back_triangles','back65','worst_back65')],data)))
        summary.append(row);print(row,flush=True)
        del x,y,bx,by,mx,my,hx,hy
    write(out/'backs.csv',summary);write(out/'joins.csv',contacts);write(out/'step-walls.csv',walls)
    print(len(contacts),'new shared contacts;',len(walls),'walls checked')


if __name__=='__main__':run(*map(Path,sys.argv[1:6]))

