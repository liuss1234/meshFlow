"""Measure grading on audited, assembled CGNS meshes, not on prescribed size fields."""
import hashlib
from pathlib import Path
import json,sys
import h5py
import numpy as np
import shapely as sh
from audit_zones import sections,xyz,read_labels,require


def face_data(x,off,conn):
    # Centroid fans, chunked to avoid materializing all the face corners at once.
    for k in range(0,len(off)-1,50000):
        stop=min(k+50000,len(off)-1)
        f=off[k:stop+1]-off[k]
        a=x[conn[off[k]:off[stop]]-1]
        b=np.roll(a,-1,axis=0); b[f[1:]-1]=a[f[:-1]]
        c=np.add.reduceat(a,f[:-1],axis=0)/np.diff(f)[:,None]
        normal=np.add.reduceat(np.cross(a,b),f[:-1],axis=0)*.5
        yield slice(k,stop),c,np.einsum('ij,ij->i',c,normal)/3


def stats(r,w=None):
    if w is None:
        w=np.ones_like(r)
    i=np.argsort(r); s=np.cumsum(w[i]); total=s[-1]
    q=r[i[np.searchsorted(s,total*np.array([.5,.95,.99]))]]
    return dict(p50=float(q[0]),p95=float(q[1]),p99=float(q[2]),maximum=float(r.max()),
                over_1_5=float(w[r>1.5].sum()/total),over_2=float(w[r>2].sum()/total))


def zone(root,z,name,src,labels,contacts):
    folder=root/name.removeprefix('fluid_')/'constant/polyMesh'
    own,nei=(read_labels(folder,k) for k in ('owner','neighbour'))
    ni=len(nei);nc=src['cells']; p=xyz(z)
    flux=np.empty(len(own)); center=np.empty((len(own),3)); faces={}
    for key,kind,lo,hi,off,conn in sections(z):
        if kind!=22:continue
        for sl,cen,v in face_data(p,off,conn):
            center[lo-1:hi][sl]=cen;flux[lo-1:hi][sl]=v
        if key in labels:
            pts=p[conn-1][:,[0,2]]
            polys=sh.polygons(sh.linearrings(pts,indices=np.repeat(np.arange(len(off)-1),np.diff(off))))
            faces[key]=(polys,own[lo-1:hi])
    V=np.bincount(own,weights=flux,minlength=nc)-np.bincount(nei,weights=flux[:ni],minlength=nc)
    require(np.isfinite(V).all() and V.min()>0,'invalid cell volume: '+name)
    h=np.cbrt(V)
    for key,(polys,idx) in faces.items():contacts[key]=(polys,h[idx])
    ratio=h[own[:ni]]/h[nei]; ratio=np.maximum(ratio,1/ratio)
    maximum=V.copy()
    np.maximum.at(maximum,own[:ni],V[nei]);np.maximum.at(maximum,nei,V[own[:ni]])
    result=dict(cells=nc,faces=len(own),internal=stats(ratio),min_mm3=float(V.min()),max_h_mm=float(h.max()),
                vc_le_001=int((V/maximum<=.01).sum()),under_1e_13_m3=int((V<1e-4).sum()))
    if name in ('fluid_outlet','fluid_inlet'):
        # Face-centre means are used only to assign cells to axial bins, never for volume.
        count=np.bincount(own,minlength=nc)+np.bincount(nei,minlength=nc)
        x,y,z=[(np.bincount(own,weights=a,minlength=nc)+np.bincount(nei,weights=a[:ni],minlength=nc))/count for a in center.T]
        depth=y if name=='fluid_inlet' else -25-y
        edges=[0,1,3,5,10,15,20,30,40,60,80,100,120,150,220,300,450,640]
        profile=[]
        for l,u in zip(edges,edges[1:]):
            mask=(depth>=l)&(depth<u)&(x*x+z*z<=41**2)
            if mask.any():profile.append([l,u,int(mask.sum()),*np.percentile(h[mask],[50,95]).tolist()])
        result['axial_mm']=profile
    return result


def overlap(a,b,area):
    A,ha=a;B,hb=b
    i,j=sh.STRtree(B).query(A,predicate='intersects')
    w=sh.area(sh.intersection(A[i],B[j]));keep=w>0
    w=w[keep];i=i[keep];j=j[keep]
    require(abs(w.sum()-area)<1e-6,'lost interface area')
    r=np.maximum(ha[i]/hb[j],hb[j]/ha[i]);k=r.argmax()
    q=sh.point_on_surface(A[i[k]].intersection(B[j[k]]))
    return ha[i],hb[j],w,dict(x_mm=q.x,z_mm=q.y,ratio=float(r[k]),overlap_mm2=float(w[k]),
                              left_mm=float(ha[i[k]]),right_mm=float(hb[j[k]]))


def measure(root):
    inv=json.loads((root/'inventory.json').read_text())
    with (root/'fan8025.cgns').open('rb') as stream:
        require(hashlib.file_digest(stream,'sha256').hexdigest()==inv['mesh_sha256'],'stale inventory')
    audit=json.loads((root/'audit-zones.json').read_text())
    require(audit['verified'],'audit_zones.py must pass first')
    labels={name for item in inv['interfaces'] for name in item['names']}
    contacts={}; result={'cgns_sha256':inv['mesh_sha256'],'zones':{},'interfaces':{}}
    with h5py.File(root/'fan8025.cgns') as f:
        for name,src in inv['regions'].items():
            result['zones'][name]=zone(root,f['base'][name],name,src,labels,contacts)
            print(name,result['zones'][name]['internal'],flush=True)
    for y in [0,-19,-25]:
        pairs=[p for p in inv['interfaces'] if p['y_mm']==y]
        samples=[overlap(*(contacts[k] for k in p['names']),p['area_mm2']) for p in pairs]
        a,b,w=map(np.concatenate,zip(*(sample[:3] for sample in samples)));r=np.maximum(a/b,b/a)
        hotspots=[dict(y_mm=y,names=pair['names'],**sample[3]) for pair,sample in zip(pairs,samples)]
        group=dict(area_mm2=float(w.sum()),left_p50_mm=stats(a,w)['p50'],right_p50_mm=stats(b,w)['p50'],**stats(r,w))
        group['worst_contact']=max(hotspots,key=lambda h:h['ratio'])
        group['ports']=[dict(names=pair['names'],**stats(np.maximum(x/y1,y1/x),w1))
                        for pair,(x,y1,w1,_) in zip(pairs,samples)]
        result['interfaces'][str(y)]=group
        print(y,'p50/p95/max',group['p50'],group['p95'],group['maximum'],flush=True)
    return result

def compare(old,new,dest,raw=None):
    from zones_report import PLANE,section,ZH,PALETTE,frame,plt,LineCollection,Patch
    inv=[json.loads((r/'inventory.json').read_text()) for r in (old,new)]
    require(inv[0]['input_sha256']==inv[1]['input_sha256'] and
            inv[0]['source_hashes']['rotor']==inv[1]['source_hashes']['rotor'],'rotor or STEP changed')
    before,after=map(measure,(old,new))
    from assemble import verify_source
    settings={}
    for z in ('stator','inlet','outlet'):
        src=(raw or new.parent/'run')/z
        require(verify_source(z,src)==inv[1]['source_hashes'][z],'wrong raw input: '+z)
        settings[z]=json.loads((src/'recipe.json').read_text('utf-8-sig'))['sizing']
    result={'before':before,'after':after,'sizing_mm':settings}
    (dest/'growth.json').write_text(json.dumps(result,indent=2),'utf8')
    # The same physical window in both columns. No screen-space smoothing.
    figure,axes=plt.subplots(3,2,figsize=(15,13.3),dpi=145,gridspec_kw={'height_ratios':[9,12,8]})
    figure.subplots_adjust(left=.045,right=.98,bottom=.04,top=.886,hspace=.285,wspace=.1)
    figure.text(.044,.962,'8025   /   接口与下游网格过渡',fontsize=19,weight='bold')
    figure.legend(handles=[Patch(color=c,label=ZH[z]) for z,c in PALETTE.items()],loc='upper right',
                  bbox_to_anchor=(.985,.99),frameon=False,ncols=4,fontsize=11,handlelength=1.1)
    figure.text(.045,.932,f'同一轴向截面 Z = {PLANE:.3f} mm，单位 mm。前两排 X 水平、Y 竖直；底排横轴为距静子出口的下游距离，纵轴为 X。',fontsize=10,color='#476275')
    bounds=[(16,41,-3,6),(16,41,-28.5,-16.5),(0,285,-46,46)]
    for col,(root,tag,metrics) in enumerate([(old,'原网格',before),(new,'渐变网格',after)]):
        v=metrics['interfaces']
        titles=[f"入口 → 叶轮     /     尺寸比 P95   {v['0']['p95']:.2f}×",
                f"叶轮 → 静子 → 出口     /     P95   {v['-19']['p95']:.2f}×、{v['-25']['p95']:.2f}×",
                '下游 285 mm     /     流向向右']
        for ax,box,title in zip(axes[:,col],bounds,titles):
            frame(ax,box);ax.set_title(tag+'   ·   '+title,loc='left',pad=8,fontsize=11.5,weight='bold')
        with h5py.File(root/'fan8025.cgns') as f:
            for key,color in PALETTE.items():
                group=f['base/fluid_'+key];p=xyz(group)
                for label,kind,lo,hi,off,conn in sections(group):
                    if kind!=22:continue
                    lines=section(p,off,conn-1);wall=label!='InternalFaces'
                    for j,(ax,(l,r,b,t)) in enumerate(zip(axes[:,col],bounds)):
                        if j==2 and key!='outlet':continue
                        segments=lines if j!=2 else np.stack((-25-lines[:,:,1],lines[:,:,0]),axis=2)
                        keep=(segments[:,:,0].max(1)>=l)&(segments[:,:,0].min(1)<=r)&(segments[:,:,1].max(1)>=b)&(segments[:,:,1].min(1)<=t)
                        if keep.any():ax.add_collection(LineCollection(segments[keep],colors=color,linewidths=.9 if wall else (.27 if j==2 else .44),alpha=1 if wall else .9,zorder=3 if wall else 1))
    figure.savefig(dest/'growth.png');plt.close(figure)
    return result


def panel(result):
    from zones_report import ZH, PALETTE
    a,b=result['before'],result['after'];s=result['sizing_mm']
    def pair(x,y,k,fmt='.2f'):
        return f'<td>{x[k]:{fmt}} → <strong>{y[k]:{fmt}}</strong></td>'
    ports='';zones='';hotspots=''
    for k,title in zip(('0','-19','-25'),('入口 → 叶轮','叶轮 → 静子','静子 → 出口（8 个开口）')):
        x,y=a['interfaces'][k],b['interfaces'][k]
        ports+=f'<tr><td>{title}</td>'+''.join(pair(x,y,i) for i in ('p50','p95','p99','maximum'))+pair(x,y,'over_2','.2%')+'</tr>'
        v=y['worst_contact']
        hotspots+=f"<tr><td>{v['names'][0]}</td><td>{v['x_mm']:.3f}</td><td>{v['y_mm']:.3f}</td><td>{v['z_mm']:.3f}</td><td>{v['left_mm']:.3f}</td><td>{v['right_mm']:.3f}</td><td>{v['overlap_mm2']:.3g}</td></tr>"
    for z in PALETTE:
        x,y=a['zones']['fluid_'+z],b['zones']['fluid_'+z];u,v=x['internal'],y['internal']
        zones+=f'<tr><td>{ZH[z]}</td>'+pair(x,y,'cells',',d')+pair(u,v,'p95')+pair(u,v,'maximum')+pair(u,v,'over_2','.2%')+'</tr>'
    def count(m):return sum(z['cells'] for z in m['zones'].values())
    def over2(m):
        contacts=m['interfaces'].values()
        return sum(r['area_mm2']*r['over_2'] for r in contacts)/sum(r['area_mm2'] for r in contacts)
    worst=''
    for key,label in [('0','入口与叶轮'),('-19','叶轮与静子'),('-25','静子与出口')]:
        left,right=a['interfaces'][key],b['interfaces'][key]
        if right['maximum']>left['maximum']:
            worst+=f' {label}的单点最大比值由 {left["maximum"]:.2f} 升至 {right["maximum"]:.2f}，仍需局部优化。'

    return f"""<section id="growth"><h2>从接口向远场逐渐加粗　|　{count(a):,} → {count(b):,} 单元（{count(b)/count(a)-1:+.1%}）</h2>
<p><b>接口两侧尺寸相差超过 2 倍的面积占比：{over2(a):.2%} → {over2(b):.2%}。</b>按 10 对接口通流面积合并统计，每对只计一次。{worst}</p>
<p>入口、出口在半径 {s['inlet']['disks'][0]['radius']:g} mm 的接口圆盘上指定 {s['inlet']['disks'][0]['size']:.2f} mm，目标增长率 <b>{s['inlet']['growth']:.2f}</b>，外场目标上限 24 → {s['outlet']['global_size']:g} mm。按到有限圆盘的最短距离渐变。静子转静侧 0.70 mm、出流侧 0.80 mm，短边尺寸场下限 {s['stator']['min_size']:.2f} mm。叶轮输入和铺层记录校验值一致，未调整叶片首层 0.030 mm 或层厚倍率 1.20。</p>
<p>表中是<b>实际等效边长比</b>，取两侧单元体积立方根的大值除以小值，越接近 1 越好。逐面对非共形接口求交，按重叠面积加权；不把微小裁剪碎面当作整个单元。1.10 是每跨一个局部目标边长允许的尺寸场增幅，不是成品相邻比的硬上限。</p>
<div class="scroll"><table><tr><th>原版 → 新版</th><th>中位数</th><th>P95</th><th>P99</th><th>最大</th><th>比值 &gt; 2 的面积</th></tr>{ports}</table></div>
<details><summary>定位三处接口最差接触点（mm）</summary><div class="scroll"><table><tr><th>上游边界</th><th>X</th><th>Y</th><th>Z</th><th>上游边长</th><th>下游边长</th><th>交叠 mm²</th></tr>{hotspots}</table></div></details>
<a href="growth.png"><img src="growth.png" alt="旧版和新版实际截面的相同位置对照"></a>
<h2>区内相邻单元　|　每个内面等权</h2><div class="scroll"><table><tr><th>网格区</th><th>单元</th><th>P95</th><th>最大</th><th>比值 &gt; 2 的内面</th></tr>{zones}</table></div>
<p>计入所有单元，包括薄棱柱和多边形柱。等效边长不能代替壁面法向层厚。静子小于 10⁻¹³ m³ 的单元 {b['zones']['fluid_stator']['under_1e_13_m3']} 个；VC ≤ 0.01 的单元 {a['zones']['fluid_stator']['vc_le_001']} → {b['zones']['fluid_stator']['vc_le_001']} 个。极端值未截断；入口远处和出口远处的尺寸变化不同，并非所有位置都加密。<a href="growth.json">尺寸场、分位数及轴向分箱数据</a>（距接口深度下界、上界、样本数、P50、P95；R ≤ 41 mm）。</p></section>"""


if __name__=='__main__':
    Path(sys.argv[2]).write_text(json.dumps(measure(Path(sys.argv[1])),indent=2),encoding='utf8')
