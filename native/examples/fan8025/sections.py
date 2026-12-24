"""Slice exported face loops, including warped polyhedron faces. No CAD rendering."""
from pathlib import Path
import sys, json, collections
import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path as MPath
from readfoam import foam, layer_data

B=FontProperties(fname='C:/Windows/Fonts/msyhbd.ttc'); R=FontProperties(fname='C:/Windows/Fonts/msyh.ttc')
ink='#112f45';muted='#496579';teal='#006d73';pale='#edf1f4';red='#af4920';aqua='#09b7a4';amber='#f59d43';blue='#285b71'
root=Path(sys.argv[1] if len(sys.argv)>1 else '.').resolve()

def section(folder,y,mark_fitted=False,frame=None,*,mesh=None):
    p,a,b,start,N,face,o,n,nc,patch=foam(folder) if mesh is None else mesh
    if frame is not None:
        origin,basis=frame
        p=(p-origin)@basis
    centers=np.add.reduceat(p[a],start,axis=0)/N[:,None]
    # Use the same centroid fan for warped faces as the volume integration.
    v=np.vstack([p,centers]);sg=(p[a,1]>y).astype(int)+(p[b,1]>y)+(centers[face,1]>y)
    idx=np.flatnonzero((sg>0)&(sg<3)); A=np.c_[a[idx],b[idx],len(p)+face[idx]]; C=np.roll(A,-1,axis=1)
    take=(v[A,1]>y)!=(v[C,1]>y); lo=np.minimum(A,C)[take];hi=np.maximum(A,C)[take]
    xyz=v[lo]+((y-v[lo,1])/(v[hi,1]-v[lo,1]))[:,None]*(v[hi]-v[lo]);lines=xyz[:,[0,2]].reshape(-1,2,2)
    wall=face[idx]>=len(n);keys=(lo.astype(np.int64)*len(v)+hi).reshape(-1,2)
    def contours(which):
        edges=collections.defaultdict(list);points={}
        for (a,b),(u,w) in zip(keys[which],lines[which]):
            edges[a].append(b);edges[b].append(a);points[a]=u;points[b]=w
        assert all(len(a)==2 for a in edges.values())
        loops=[]
        while edges:
            k=next(iter(edges)); first=k;line=[points[k]];prev=-1
            while True:
                a,b=edges.pop(k);prev,k=k,b if a==prev else a;line.append(points[k])
                if k==first:break
            path=np.array(line);ar=np.sum(path[:-1,0]*path[1:,1]-path[:-1,1]*path[1:,0])/2
            loops.append((abs(ar),path if ar>0 else path[::-1]))
        return [p for _,p in sorted(loops,key=lambda t:-t[0])]
    loops=contours(wall);curves=[]
    for j,path in enumerate(loops):
        depth=sum(MPath(other).contains_point(path[0]) for other in loops[:j]);curves.append(MPath(path if depth%2==0 else path[::-1],closed=True))
    layers=[[],[],[],[],[]]
    sidecar=folder/'constant/polyMesh/meshflowLayers'
    if sidecar.exists():
        kind=np.arange(nc,dtype=int)%3+3
        counts=np.bincount(np.r_[o,n]);qs=np.bincount(np.r_[o,n],weights=np.r_[N==4,N[:len(n)]==4])
        kind[(counts==5)&(qs==3)&(np.bincount(np.r_[o,n],weights=np.r_[N==3,N[:len(n)]==3])==2)]=1
        _,rim,poly,stacks=layer_data(folder,a,start,N,o,n,nc)
        kind[poly]=1;kind[rim]=2
        if mark_fitted:
            layers.append([])
            for cells,_,caps in stacks.values():
                if len(caps)!=1:continue
                i=caps[0];other=n[i] if o[i]==cells[-1] else o[i]
                assert kind[other]>=3
                kind[other]=6
        cells=collections.defaultdict(list)
        for j,f in enumerate(face[idx]):
            if kind[o[f]]:cells[o[f]].append(j)
            if f<len(n) and kind[n[f]]:cells[n[f]].append(j)
        for c,rows in cells.items():layers[kind[c]-1].extend(contours(rows))
    print(folder.name,y,len(lines),'segments',len(loops),'closed boundaries',list(map(len,layers)),flush=True)
    return lines[~wall],lines[wall],MPath.make_compound_path(*curves),layers

def base(title,note):
    fig=plt.figure(figsize=(14.5,8.55),facecolor='white',dpi=156)
    fig.text(.038,.943,title,va='center',fontproperties=B,color=ink,size=19)
    fig.text(.038,.894,note,va='center',fontproperties=R,color=muted,size=11)
    fig.text(.959,.94,'8025    /    MeshFlow',ha='right',va='center',fontproperties=B,color=teal,size=13)
    return fig

def paint(fig,box,data,x,z,width,height,scale,lw=.25,zoom=False):
    ax=fig.add_axes(box);ax.set_facecolor(pale);ax.set_aspect('equal')
    ax.set(xlim=(x-width/2,x+width/2),ylim=(z-height/2,z+height/2),xticks=[],yticks=[])
    for spine in ax.spines.values():spine.set_visible(False)
    mesh,wall,shape,groups=data;ax.add_patch(PathPatch(shape,facecolor='#e0eff4',edgecolor='none'))
    for color,group in zip((aqua,amber,'#cadeee','#a6c8df','#daebf8','#a795e7'),groups):
        if group:ax.add_collection(PolyCollection(group,closed=True,facecolors=color,edgecolors='none'))
    ax.add_collection(LineCollection(mesh,colors=blue,linewidths=lw,alpha=.95,capstyle='round'))
    ax.add_collection(LineCollection(wall,colors=ink,linewidths=.78 if zoom else .64,capstyle='round'))
    u=x+width*.448;v=z-height*.415
    ax.add_patch(Rectangle((u-scale-width*.025,v-height*.04),scale+width*.05,height*.15,fc='white',alpha=.94,ec='none',zorder=12))
    ax.plot([u-scale,u],[v,v],color=ink,lw=1.7,zorder=20)
    ax.text(u-scale/2,v+height*.025,f'{scale:g} mm',color=ink,size=9,ha='center',zorder=20)
    if not zoom:
        ax.annotate('',xy=(-33,-37.8),xytext=(-38,-37.8),arrowprops=dict(arrowstyle='->',lw=.95,color=muted));ax.annotate('',xy=(-38,-32.8),xytext=(-38,-37.8),arrowprops=dict(arrowstyle='->',lw=.95,color=muted))
        ax.text(-32.7,-38.25,'X',size=8,color=muted);ax.text(-38.6,-32.3,'Z',size=8,color=muted)
    return ax

def quality(name):return json.loads((root/name/'quality_checks.json').read_text(encoding='utf8'))

def dual():
    fig=base('叶轮与支架  |  顶点对偶多面体','垂直转轴的 X–Z 截面。蓝色网格为流体，灰色为空白区。数值为各自整个分区的检查结果。')
    for i,(name,title,y) in enumerate([('rotor','叶轮',-10.5),('stator','支架',-22.35)]):
        x=[.035,.526][i];q=quality(name);t=q['topology'];m=q['metrics']
        fig.text(x,.827,f'{title}    Y = {y:g} mm',fontproperties=B,color=ink,size=12)
        fig.text(x+.432,.827,f"{t['cells']:,} 单元    /    最大非正交角 {m['max_non_orthogonality']:.2f}°",fontproperties=R,color=teal,size=10.5,ha='right')
        paint(fig,[x,.073,.432,.734],section(root/name,y),0,0,83,83,10)
    fig.text(.038,.03,'独立分区  /  未拼接转静接口。此图为无棱柱对照，叶片铺层见另图。',fontproperties=R,color=muted,size=10)
    fig.text(.958,.03,'取自导出的 constant/polyMesh',fontproperties=R,color=muted,ha='right',size=10)
    fig.savefig(root/'dual-section.png');plt.close(fig)

def blades(name):
    q=quality(name);t=q['topology'];w=q['wall_layers'];s=section(root/name,-10.5)
    coverage=sum(x['full_layer_area_m2'] for x in w.values())/sum(x['wall_area_m2'] for x in w.values())
    assert set(t['cell_types'])=={'polyhedron','prism'}
    fig=base('叶轮  |  多面体核心与四层棱柱',f"Y = −10.5 mm    ·    {t['cell_types']['polyhedron']:,} 个多面体（含收口）  +  {t['cell_types']['prism']:,} 个棱柱    ·    叶片主曲面完整覆盖 {coverage:.2%}")
    fig.text(.036,.827,'叶轮流体区   /   X–Z 截面',fontproperties=B,size=12,color=ink)
    ax=paint(fig,[.035,.073,.432,.734],s,0,0,83,83,10,.142)
    for j,(x,z,label,subtitle) in enumerate([(-8.26,-24.6,'A   叶身  ·  棱柱与核心共面','首层设定 0.030 mm'),(-1.095,-18.84,'B   叶根  ·  局部终止','橙色为过渡单元')]):
        v=.826-j*.391;fig.text(.502,v,label,fontproperties=B,color=ink,size=12);fig.text(.962,v,subtitle,ha='right',fontproperties=R,size=10.5,color=teal)
        ax.add_patch(Rectangle((x-2.25,z-.94),4.5,1.88,ec='#a82921',lw=1.3,fc='none',zorder=7))
        ax.annotate('AB'[j],xy=(x+2.25,z),xytext=(x+8,z-2.5),ha='center',va='center',size=10,color='white',weight='bold',bbox=dict(boxstyle='circle',facecolor='#af3126',edgecolor='none'),arrowprops=dict(arrowstyle='-',color='#af3126',lw=1.1))
        paint(fig,[.502,v-.35,.46,.33],s,x,z,4.5,1.89,.5,.42,True)
    for i,(color,text) in enumerate([(aqua,'棱柱层'),(amber,'收口多面体'),('#a6c8df','核心多面体')]):
        x=.037+.111*i;fig.add_artist(Rectangle((x,.029),.014,.014,fc=color,transform=fig.transFigure));fig.text(x+.019,.029,text,fontproperties=R,color=ink,size=10)
    fig.text(.956,.029,'蓝色深浅只区分单元；零棱柱收口不计入完整覆盖率。',ha='right',fontproperties=R,color=muted,size=10)
    fig.savefig(root/'blade-section.png');plt.close(fig)
    return s

def compare(old,new):
    # Plot the same physical windows, not one hand-picked example per mesh.
    left=section(Path(old)/'blades',-10.5)
    fig=base('8025  |  同一位置对照','Y = −10.5 mm   ·   上排为叶间核心，下排为叶根棱柱收口。每排左右等比例，均由导出的三维网格面求交。')
    for j,(label,data,folder) in enumerate([('原版  /  四面体聚合',left,Path(old)),('新版  /  受限顶点对偶',new,root)]):
        x=.036+.475*j
        w=json.loads((folder/'blades'/'quality_checks.json').read_text('utf8'))['wall_layers']
        cov=sum(v['full_layer_area_m2'] for v in w.values())/sum(v['wall_area_m2'] for v in w.values())
        fig.text(x,.823,label,fontproperties=B,color=ink,size=13)
        fig.text(x+.451,.823,f'四层覆盖  {cov:.2%}',fontproperties=B,color=teal,size=11,ha='right')
        paint(fig,[x,.444,.451,.357],data,4.,-29.4,15.2,7.11,2,.42,True)
        paint(fig,[x,.062,.451,.357],data,-1.45,-19.,3.4,1.59,.5,.5,True)
    for i,(color,text) in enumerate([(aqua,'棱柱层'),(amber,'收口多面体'),('#a6c8df','核心多面体')]):
        x=.037+.111*i;fig.add_artist(Rectangle((x,.021),.014,.014,fc=color,transform=fig.transFigure));fig.text(x+.019,.021,text,fontproperties=R,color=ink,size=10)
    fig.text(.96,.021,'同一 STEP  /  同一 14 个主曲面  /  首层 0.030 mm  /  增长率 1.20',ha='right',fontproperties=R,color=muted,size=10)
    fig.savefig(root/'compare.png');plt.close(fig)

if __name__=='__main__':
    if len(sys.argv)>2:
        new=blades(sys.argv[2])
        if len(sys.argv)>3:compare(sys.argv[3],new)
    else:dual();blades('blades')
