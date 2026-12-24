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
        q=new[0];cut=cross(q,plane)
        if not (24<v['cad']<=93 and len(cut)>0):continue
        old_segments=[cross(t,plane) for t in old];hit=sum(len(s)>0 for s in old_segments)
        length=np.linalg.norm(cut[:,1]-cut[:,0],axis=1).sum()
        candidates.append(((hit,len(set(u['neighbours'])),length),u,v,old,new))
    if not rows: return None
    with (root/'reconstructed.csv').open('w',newline='',encoding='utf-8-sig') as f:
        out=csv.DictWriter(f,list(rows[0]));out.writeheader();out.writerows(rows)
    if not candidates: return None
    score,u,v,old,new=max(candidates,key=lambda t:t[0])
    q=new[0]
    assert len(cross(q,plane)) and set(map(tuple,q))==set(map(tuple,np.vstack(old)))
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
        fig.text(.036,.029,'虚线为切面位置，编号为相邻核心单元。下排绿色为边界层，紫色为整面相接的核心。按穿过的分片数、邻居数和交线长度挑选示例。',fontproperties=R,color=muted,size=10)
        fig.savefig(root/'contact.png');plt.close(fig)
    return plot




def crest(before, after, root):
    from sections import section, base, paint, B, R, ink, teal, muted, plt
    with (root/'rotor-tracked.csv').open(encoding='utf8') as f:
        pairs=list(csv.DictReader(f))
    if not pairs:
        return
    worst=max(pairs,key=lambda row:float(row['old_skew']))
    xyz=np.array([float(worst[k+'_mm']) for k in 'xyz'])
    def face_loop(folder, key):
        p,v,_,s,size,*_=foam(folder)
        i=int(worst[key]);return p[v[s[i]:s[i]+size[i]]]
    loop=face_loop(before,'old_id');new=face_loop(after,'new_id')
    assert sorted(map(tuple,loop))==sorted(map(tuple,new))
    # The axial plane is generally almost tangent to these flanks.
    # Cut normal to the long edge of exactly the worst skew quadrilateral.
    edges=np.roll(loop,-1,axis=0)-loop
    d=edges[np.argmax(np.linalg.norm(edges,axis=1))];d/=np.linalg.norm(d)
    h=edges[np.argmin(np.linalg.norm(edges,axis=1))]
    x=np.cross(d,h);x/=np.linalg.norm(x);z=np.cross(x,d)
    basis=np.stack([x,d,z]).T
    frame=(xyz,basis);q=(loop-xyz)@basis
    seg=cross(q,0.).reshape(-1,2)
    fig=base('叶尖棱线  |  高偏斜侧面的重分柱',
             f'以旧版最差侧面为中心，垂直长边剖切。坐标 ({xyz[0]:.4f}, {xyz[1]:.4f}, {xyz[2]:.4f}) mm。左右同位置、同比例。')
    for side,(folder,label) in enumerate(((before,'基线'),(after,'本轮'))):
        data=section(folder,0.,True,frame=frame)
        pos=.035+side*.476;key='new' if side else 'old'
        fig.text(pos,.825,label+'  /  侧面 #'+worst[key+'_id'],fontproperties=B,color=ink,size=12)
        fig.text(pos+.45,.825,f"偏斜 {float(worst[key+'_skew']):.3f}    非正交 {float(worst[key+'_deg']):.2f}°",fontproperties=B,color=teal,size=11,ha='right')
        ax=paint(fig,[pos,.079,.45,.71],data,0,0,1.13,.86,.1,.92,True)
        ax.plot(*seg.T,color='#cc4208',lw=4,zorder=9)
        ax.scatter([0],[0],s=60,fc='none',ec='#cc4208',lw=1.5,zorder=9)
    fig.text(.036,.027,'橙红线为同一物理侧面，按四个顶点配对。绿色为棱柱层；原壁面棱线位置不变。',fontproperties=R,color=muted,size=10)
    fig.savefig(root/'crest.png');plt.close(fig)


if __name__=='__main__':
    from graded_report import figures
    before,after,root=map(Path,sys.argv[1:4])
    if '--crest' in sys.argv:
        crest(before,after,root)
    else:
        sample=join(before,after,root)
        figures(root,before,after,['基线  ·  jointcaps','本轮  ·  firstrow'],detail(sample) if sample else None)
