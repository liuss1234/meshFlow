"""Compare two 8025 rotor runs without changing geometry, topology or layer depth.
Run centroids.py on both first. Face indices are matched only after validating
both topology files and the full coordinates of every frozen stack.
"""
from pathlib import Path
import json, sys
import numpy as np
from matplotlib.collections import LineCollection
from graded_report import figures
from sections import paint,base,B,R,ink,teal,muted,plt,Rectangle
from readfoam import layer_data
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'tests'))
from compare_dual import read_mesh,compare


def details(before,after):
    def load(folder):
        c=np.loadtxt(folder/'outer-caps.csv',delimiter=',',skiprows=1,encoding='utf-8-sig')
        return c[np.argsort(c[:,0])]
    old,now=load(before),load(after)
    if not np.array_equal(old[:,:4],now[:,:4]):raise ValueError('shared cap ids/positions changed')
    p,o,n,size,v=read_mesh(after);p*=1000
    old_points=read_mesh(before)[0]*1000
    start=np.cumsum(size)-size;ni=len(n);nc=max(n.max(),o.max())+1
    rows,rim,poly,_=layer_data(after,v,start,size,o,n,nc)
    # Vertices of every boundary, layer, and termination cell must not move.
    a=np.r_[o,n];face_sizes=np.r_[size,size[:ni]]
    fixed=(np.bincount(a)==5)&(np.bincount(a,weights=face_sizes==4)==3)&(np.bincount(a,weights=face_sizes==3)==2)
    fixed|=poly;fixed[rim]=True
    mask=fixed[o];mask[ni:]=True;mask[:ni]|=fixed[n]
    keep=np.zeros(len(p),bool);keep[v[np.repeat(mask,size)]]=True
    if not np.array_equal(old_points[keep],p[keep]):raise ValueError('protected point moved')
    move=np.linalg.norm(p-old_points,axis=1)
    y=-10.5;ids=now[:,0].astype(int);radius=np.hypot(now[:,1],now[:,3])
    side=p[v,1]-y
    hit=(np.minimum.reduceat(side,start)[ids]<0)&(np.maximum.reduceat(side,start)[ids]>0)
    select=np.flatnonzero(hit&(radius>24)&(radius<33)&(old[:,4]>now[:,4]))
    if not len(select):raise ValueError('no improved mid-span contacts on this plane')
    j=select[np.argmax((old[:,4]-now[:,4])[select])];f=ids[j]
    ring=p[v[start[f]:start[f]+size[f]]];center=ring.mean(0)
    # Intersect exactly the same centroid-fan triangles as sections.section().
    t=np.stack((ring,np.roll(ring,-1,axis=0),np.tile(center,(len(ring),1))),axis=1)
    b=np.roll(t,-1,axis=1);cross=(t[:,:,1]>y)!=(b[:,:,1]>y);u=t[cross];w=b[cross]
    hits=u+(w-u)*((y-u[:,1])/(w[:,1]-u[:,1]))[:,None]
    lines=hits[:,[0,2]].reshape(-1,2,2);x,z=hits[:,[0,2]].mean(0)
    info=dict(face=int(f),plane_y_mm=y,x_mm=x,z_mm=z,ratio_before=old[j,4],ratio_after=now[j,4],
              angle_before=old[j,5],angle_after=now[j,5],caps_on_plane=int(hit.sum()),
              comparable_contacts=len(now),moved_nodes=int((move>1e-12).sum()),frozen_nodes=int(keep.sum()),
              improved=int((now[:,4]<old[:,4]-1e-8).sum()),worse=int((now[:,4]>old[:,4]+1e-8).sum()),
              worse_above_2=int(((now[:,4]>2+1e-8)&(now[:,4]>old[:,4]+1e-8)).sum()))
    def plot(root,data,labels):
        (root/'slice-probe.json').write_text(json.dumps(info,indent=2),'utf8')
        fig=base('叶片中段  |  层顶与第一圈核心网格',
                 f'Y = {y:g} mm，X = {x:.2f}，Z = {z:.2f} mm。标记为截面穿过的中段层顶中距离比降幅最大的一处（面 {f}），不是全域平均。')
        for i,(s,rec) in enumerate(zip(data,(old[j],now[j]))):
            left=.035+i*.476
            fig.text(left,.82,labels[i],fontproperties=B,color=ink,size=12)
            fig.text(left+.45,.82,f'法向距离比  {rec[4]:.2f}    /    非正交角  {rec[5]:.1f}°',fontproperties=B,color=teal,size=10.5,ha='right')
            ax=paint(fig,[left,.445,.45,.35],s,x,z,7.2,3.295,1,.45,True)
            ax.add_patch(Rectangle((x-1.18,z-.54),2.36,1.08,fill=False,ec='#a03818',lw=1.25,linestyle='--',zorder=8))
            zoom=paint(fig,[left,.067,.45,.35],s,x,z,2.36,1.08,.5,.73,True)
            if i:
                mesh=data[0][0];near=(np.abs(mesh[:,:,0]-x)<1.7)&(np.abs(mesh[:,:,1]-z)<1.)
                zoom.add_collection(LineCollection(mesh[near.any(1)],colors='#904026',linestyles='dotted',linewidths=.9,alpha=.58,zorder=1.9))
            for a in (ax,zoom):a.add_collection(LineCollection(lines,colors='#eb561c',linewidths=2.8,zorder=10))
        fig.text(.036,.023,'橙色实线：同一层顶接触面      右下棕色虚线：原网格位置      绿色：铺层      蓝色：核心      紫色：共用整张多边形层顶的核心',fontproperties=R,color=muted,size=10)
        fig.savefig(root/'contact.png');plt.close(fig)
    return plot


def main():
    before,after,root=map(Path,sys.argv[1:4]);root.mkdir(exist_ok=True,parents=True)
    measured=compare(before,after);(root/'dual-fan.json').write_text(json.dumps(measured,indent=2),'utf8')
    figures(root,before,after,['改动前 · 工程基线','本轮 · 层顶与核心联合优化'],details(before,after))


if __name__=='__main__':main()
