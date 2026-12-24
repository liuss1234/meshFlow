"""Cross-topology audit of the 8025 polygon disks. Compare *physical* wall
footprints, not renumbered internal faces. Also used by the plotter."""
import json,sys,csv
from pathlib import Path
from collections import Counter
import numpy as np
from readfoam import foam,layer_data


def load(path):return json.loads(path.read_text('utf-8-sig'))


def disks(folder):
    p,v,_,s,size,_,o,n,nc,patch=foam(folder)
    _,_,_,stacks=layer_data(folder,v,s,size,o,n,nc)
    del _
    def loop(f):return p[v[s[f]:s[f]+size[f]]]
    def key(f):return tuple(sorted(map(tuple,loop(f))))
    def area(q):
        z=q-q.mean(0);return np.linalg.norm(np.cross(z,np.roll(z,-1,axis=0)).sum(0))*.5
    metrics={}
    with (folder/'outer-caps.csv').open(encoding='utf-8-sig') as f:
        for row in list(csv.reader(f))[1:]:metrics[int(row[0])]=[float(row[4]),float(row[5])]
    records={}
    for w,(cells,bases,caps) in stacks.items():
        c=cells[-1];labels=np.where(o[caps]==c,n[caps],o[caps]);assert np.all(labels>=0)
        faces=[loop(j) for j in caps];a=np.array([area(q) for q in faces]);rs,theta=np.array([metrics[j] for j in caps]).T
        idx=(int(patch[w]),key(w));assert idx not in records
        records[idx]=(tuple(key(f) for f in bases),dict(caps=list(map(int,caps)),neighbours=list(map(int,labels)),
              area_mm2=float(a.sum()),ratio=float(np.average(rs,weights=a)),max_deg=float(max(theta)),
              wall=int(w),cad=int(patch[w])),faces)
    return records


def cross(ring,y):
    t=np.stack([ring,np.roll(ring,-1,axis=0),np.tile(ring.mean(0),(len(ring),1))],axis=1)
    b=np.roll(t,-1,axis=1);cut=(t[:,:,1]>y)!=(b[:,:,1]>y);u=t[cut];w=b[cut]
    pts=u+(w-u)*((y-u[:,1])/(w[:,1]-u[:,1]))[:,None]
    return pts[:,[0,2]].reshape(-1,2,2)


def join(before,after,root):
    a=disks(before);b=disks(after)
    if not a.keys()==b.keys():raise ValueError('wall footprint or polygon column set changed')
    rows=[];candidates=[];plane=-10.5
    for key in a:
        low,u,old=a[key];high,v,new=b[key]
        if low!=high:raise ValueError('changed an intermediate layer section')
        assert set(map(tuple,np.vstack(old)))==set(map(tuple,np.vstack(new))), 'top moved or new node on layer'
        if len(old)==1 or len(new)>1:
            assert len(old)==len(new);continue
        rows.append(dict(cad=v['cad'],before_wall=u['wall'],after_wall=v['wall'],before_contacts=len(old),
                         before_neighbours=len(set(u['neighbours'])),after_face=v['caps'][0],after_owner=v['neighbours'][0],
                         before_area_mm2=u['area_mm2'],after_area_mm2=v['area_mm2'],before_R=u['ratio'],after_R=v['ratio'],
                         before_max_deg=u['max_deg'],after_deg=v['max_deg']))
        q=new[0];r=q.mean(0);rad=np.hypot(r[0],r[2]);cut=cross(q,plane)
        if not (24<v['cad']<=93 and 24<rad<33 and len(cut)>0 and len(set(u['neighbours']))>=3):continue
        old_segments=[cross(t,plane) for t in old];hit=sum(len(s)>0 for s in old_segments)
        length=np.linalg.norm(cut[:,1]-cut[:,0],axis=1).sum()
        candidates.append(((hit,length),u,v,old,new))
    assert candidates and rows
    with (root/'reconstructed.csv').open('w',newline='',encoding='utf-8-sig') as f:
        out=csv.DictWriter(f,list(rows[0]));out.writeheader();out.writerows(rows)
    score,u,v,old,new=max(candidates,key=lambda t:t[0]);q=new[0];origin=q.mean(0)
    info=dict(unchanged_polygon_columns=len(a),reconstructed=len(rows),neighbours_histogram=dict(Counter(r['before_neighbours'] for r in rows)),
           previously_triangles=sum(r['before_contacts'] for r in rows),improved_R=sum(r['before_R']>r['after_R'] for r in rows),
           worse_R=sum(r['after_R']>r['before_R'] for r in rows),new_area_mm2=sum(r['after_area_mm2'] for r in rows),
           sample=dict(y=plane,candidates=len(candidates),old=u,new=v,old_loops=[q.tolist() for q in old],new_loop=q.tolist()))
    (root/'cap-audit.json').write_text(json.dumps(info,indent=2),'utf8');print(info,flush=True)
    return info['sample']


def detail(sample):
    from sections import paint,base,B,R,ink,teal,muted,plt
    from matplotlib.collections import LineCollection,PolyCollection
    u,v=sample['old'],sample['new'];y=sample['y'];old=list(map(np.array,sample['old_loops']));ring=np.array(sample['new_loop'])
    crosses=cross(ring,y);x,z=crosses.reshape(-1,2).mean(0);ref=ring.mean(0)
    perp=np.cross(ring-ref,np.roll(ring,-1,axis=0)-ref).sum(0);perp/=np.linalg.norm(perp)
    along=np.cross(perp,[0,1,0]);along/=np.linalg.norm(along);basis=np.stack([along,np.cross(perp,along)]).T
    def plot(root,data,labels):
        fig=base('从分片到整面  |  叶片边界层与核心', f'CAD 面 {v["cad"]}，Y = {y:g} mm，X = {x:.2f}，Z = {z:.2f} mm。上排为同一层顶的局部正投影，下排为该处真实剖切。')
        qs=(ring-ref)@basis;mid=(qs.max(0)+qs.min(0))*.5;w=max(np.ptp(qs[:,0]),np.ptp(qs[:,1])*2.2)*1.23
        for i,(s,parts,m) in enumerate(zip(data,[old,[ring]],[u,v])):
            left=.035+i*.476
            fig.text(left,.82,labels[i],fontproperties=B,color=ink,size=12)
            fig.text(left+.45,.82,f'{len(parts)} 个接触面  /  {len(set(m["neighbours"]))} 个核心邻居',fontproperties=B,color=teal,size=11,ha='right')
            ax=fig.add_axes([left,.47,.45,.32]);ax.set_aspect('equal');ax.axis('off')
            ax.set(xlim=(mid[0]-w/2,mid[0]+w/2),ylim=(mid[1]-w*.215,mid[1]+w*.215))
            for j,q in enumerate(parts):
                r=(q-ref)@basis; color=['#b8d5ed','#82b3dc','#cce6ec','#89c8c3'][j%4] if not i else '#b7a6ee'
                ax.add_collection(PolyCollection([r],closed=True,facecolors=color,edgecolors=ink,linewidths=1.45))
                a,b=r.mean(0);ax.text(a,b,f'#{m["neighbours"][j]}',ha='center',va='center',fontproperties=B,color=ink,size=9.7,bbox=dict(fc='white',alpha=.84,ec='none',pad=1.8))
            ry=(-10.5-ref[1])/basis[1,1];ax.axhline(ry,ls='--',color='#d34513',lw=1.55,zorder=2)
            ax=paint(fig,[left,.085,.45,.344],s,x,z,3.24,1.475,.5,.76,True)
            colors=['#cf450f','#ff9511','#cc3146','#e06139'] if not i else ['#7332b1']
            for j,t in enumerate(parts):ax.add_collection(LineCollection(cross(t,y),colors=colors[j%len(colors)],linewidths=3.8,zorder=8))
            fig.text(left,.45,f'层顶法向距离比（面积平均） {m["ratio"]:.2f}     /     最大非正交角 {m["max_deg"]:.1f}°',fontproperties=B,color=ink,size=10.5)
        fig.text(.036,.029,'虚线为切面位置，编号为相邻核心单元。下排绿色为边界层，紫色为整面相接的核心。按剖面穿过的分片数和交线长度挑选示例。',fontproperties=R,color=muted,size=10)
        fig.savefig(root/'contact.png');plt.close(fig)
    return plot


if __name__=='__main__':
    before,after,root=map(Path,sys.argv[1:4])
    if '--plot' in sys.argv:
        from graded_report import figures
        sample=load(root/'cap-audit.json')['sample']
        figures(root,before,after,['上一版  ·  dualbalance','本轮  ·  capcore'],detail(sample))
    else:join(before,after,root)
