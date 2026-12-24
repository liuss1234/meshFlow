"""8025 wall/section comparisons. Read actual exports, never render the CAD tessellation."""
import csv
import hashlib
import json
import sys
from pathlib import Path
import numpy as np
from readfoam import foam,layer_data
from sections import (base,section,paint,plt,PolyCollection,Rectangle,B,R,ink,blue,muted,teal,aqua,amber)

MAIN=[i+10*j for j in range(7) for i in (28,30)]
TIPS=list(range(33,94,10))
GROUPS={'叶片主曲面':MAIN,'叶尖端面':TIPS,'叶尖小圆角':[i+10*j for j in range(7) for i in (29,31)],
        '机壳内壁 · 2':[2],'机壳圆角 · 3':[3],'轮毂端面 · 22':[22],'轮毂圆角 · 23':[23],
        '轮毂柱面 · 21':[21]}

def load(path):return json.loads(path.read_text('utf8'))

def summarize(folder):
    p,a,b,start,N,ids,o,n,nc,patch=foam(folder)
    rows,rim,poly,stacks=layer_data(folder,a,start,N,o,n,nc)
    wall=rows[:,0];level=np.full(len(N),-1);level[wall]=rows[:,1]
    q=load(folder/'quality_checks.json');w=q['wall_layers']
    face=np.arange(len(n),len(o));c=np.add.reduceat(p[a],start,axis=0)/N[:,None]
    vec=np.add.reduceat(np.cross(p[a]-c[ids],p[b]-c[ids]),start,axis=0)*.5
    A=np.linalg.norm(vec,axis=1)
    def stats(fi):
        total=A[fi].sum()
        return dict(area=float(total),faces=len(fi),four=float(A[fi[level[fi]==4]].sum()/total),
                    polygon=float(A[fi[N[fi]>=5]].sum()/total),
                    polygon_faces=int(sum(N[fi]>=5)),hist={int(k):int(v) for k,v in zip(*np.unique(N[fi],return_counts=True))})
    groups={name:stats(face[np.isin(patch[face],numbers)]) for name,numbers in GROUPS.items()}
    groups['全部所选']=stats(wall)
    groups['全部实体壁面']=stats(face[~np.isin(patch[face],[1,12])])
    per_wall={i:stats(face[patch[face]==i]) for i in range(1,94)}
    for key,item in w.items():
        t=int(key.split('_')[-1]);assert abs(per_wall[t]['four']-item['coverage'])<1e-9
    def loops(tag):
        return [p[a[start[i]:start[i]+N[i]]] for i in np.flatnonzero(patch==tag)]
    # Unwrap the casing about the rotor axis. Orthographic projection on the
    # blade uses the same local axes and crop in both versions.
    casing=[]
    for loop in loops(2):
        if np.max(np.abs(loop[:,0]))<11 and np.min(loop[:,2])>30:
            casing.append(np.c_[np.arctan2(loop[:,0],loop[:,2])*37.9,loop[:,1]])
    # Compare zeros by position and patch. Compacting faces changes IDs.
    zeros=[]
    for j in wall[level[wall]==0]:
        xyz=sorted(tuple(q) for q in np.round(p[a[start[j]:start[j]+N[j]]],8))
        zeros.append((int(patch[j]),xyz))
    fingerprint=hashlib.sha256(json.dumps(sorted(zeros)).encode()).hexdigest()
    return {'groups':groups,'by_face':per_wall,'zero_signature':fingerprint},(loops(28),casing)

def wall_plot(root,surfaces,labels=None):
    ref=np.vstack(surfaces[0][0]);origin=ref.mean(axis=0)
    plane=np.linalg.svd(ref-origin,full_matrices=False)[2][:2].T
    def project(ls):return [(item-origin)@plane for item in ls]
    ref=np.vstack(project(surfaces[0][0]));center=np.median(ref,axis=0)
    fig=base('合并后的壁面  |  实际面环','上排为同一片叶面（face_28）的局部正投影，下排为叶尖对面机壳（face_2）的圆周展开。每条线都是导出文件里的真实边。')
    for i,(blade,case) in enumerate(surfaces):
        x=.034+i*.477
        fig.text(x,.82,(labels or ['上版  /  三角形壁面','新版  /  多边形整列与保留三角形'])[i],fontproperties=B,color=ink,size=12)
        for j,(loops,cen) in enumerate([(project(blade),center),(case,(2.,-10.5))]):
            ax=fig.add_axes([x,.444-.38*j,.45,.352]);ax.set_aspect('equal');ax.set_axis_off()
            w=10.;h=4.61
            ax.set(xlim=(cen[0]-w/2,cen[0]+w/2),ylim=(cen[1]-h/2,cen[1]+h/2))
            ax.add_collection(PolyCollection(loops,facecolors=[{3:'#ebeff2',5:'#a3e3d7',6:'#53c1b1'}.get(len(k),'#31aa99') for k in loops],edgecolors=blue,linewidths=.56,closed=True))
            ax.text(.014,.89,['叶面','机壳'][j],fontproperties=B,transform=ax.transAxes,size=10,color=ink,bbox=dict(fc='white',alpha=.94,ec='none',pad=4))
    fig.text(.035,.024,'浅灰  三角形       浅绿  五边形       深绿  六边形及以上',fontproperties=B,color=teal,size=10)
    fig.text(.96,.024,'视窗宽 10 mm  /  同排等比例  /  不隐藏三角边',fontproperties=R,color=muted,ha='right',size=10)
    fig.savefig(root/'walls.png');plt.close(fig)

def transition_plot(root,data,labels):
    # Select a repeatable close-up in the mid-span annulus. Both panels use
    # the exact same coordinates, not interpolated surfaces or CAD edges.
    xz=np.array([loop[:-1].mean(0) for loop in data[1][3][5]])
    radial=np.linalg.norm(xz,axis=1)
    xz=xz[(radial>24)&(radial<33)]  # exclude the hub, tip and casing
    center=xz[np.argmin(np.linalg.norm(xz-[23.,22.],axis=1))]
    x,z=center; print('Blade detail',center,flush=True)
    fig=base('层顶过渡  |  同一叶片的截面',f'Y = −10.5 mm，视窗中心 X = {x:.2f}，Z = {z:.2f} mm。下排为白框放大图，紫色只标出直接共用整张多边形层顶的核心单元。')
    for i,s in enumerate(data):
        left=.035+i*.476
        fig.text(left,.82,labels[i],fontproperties=B,color=ink,size=12)
        ax=paint(fig,[left,.445,.45,.35],s,x,z,8.8,4.02,1,.46,True)
        ax.add_patch(Rectangle((x-1.46,z-.667),2.92,1.334,fill=False,ec='white',lw=2.6,zorder=7))
        ax.add_patch(Rectangle((x-1.46,z-.667),2.92,1.334,fill=False,ec='#674797',lw=1,linestyle='--',zorder=8))
        paint(fig,[left,.067,.45,.35],s,x,z,2.92,1.334,.5,.65,True)
    for i,(color,text) in enumerate([(aqua,'完整边界层'),('#a795e7','层顶适配核心'),('#a6c8df','其余多面体核心'),(amber,'特征收口'),('#e4eaee','非流体')]):
        x=.035+.152*i;fig.add_artist(Rectangle((x,.021),.014,.014,fc=color,transform=fig.transFigure));fig.text(x+.019,.021,text,fontproperties=R,color=ink,size=10)
    fig.text(.96,.021,'每排等比例  /  单位 mm',ha='right',fontproperties=R,color=muted,size=10)
    fig.savefig(root/'transition.png');plt.close(fig)


def cuts(root,old,new,labels=None,detail=None):
    data=[section(f,-10.5,mark_fitted=bool(labels)) for f in (old,new)]
    if labels:transition_plot(root,data,labels)
    if detail:detail(root,data,labels)
    # Directly sample a line through the tip. Consecutive intersection
    # intervals inside a column are distinct cells at this location.
    def crossings(lines,x):
        seg=lines[(lines[:,0,0]>x)!=(lines[:,1,0]>x)]
        u,v=seg[:,0,:],seg[:,1,:]
        z=u[:,1]+(v[:,1]-u[:,1])*(x-u[:,0])/(v[:,0]-u[:,0])
        return np.sort(z[(z>35.4)&(z<38.2)])
    probe=[]
    for s in data:
        z=crossings(s[1],2.35);assert len(z)==2
        hits=[]
        for loop in s[3][0]:
            h=crossings(np.stack([loop[:-1],loop[1:]],axis=1),2.35)
            if len(h) and h.min()>z[0]-1e-7 and h.max()<z[1]+1e-7:hits.extend(h.tolist())
        levels=np.unique(np.round(hits,8));lower=levels[levels<z.mean()];upper=levels[levels>z.mean()]
        probe.append(dict(x=2.35,y=-10.5,tip_z=z[0],casing_z=z[1],gap=float(z[1]-z[0]),
                          tip_intersections=lower.tolist(),casing_intersections=upper.tolist(),
                          tip_levels=max(0,len(lower)-1),casing_levels=max(0,len(upper)-1)))
    (root/'gap-probe.json').write_text(json.dumps(probe,indent=2),'utf8');print('Probe',probe)
    fig=base('叶尖狭缝与叶根  |  同位置剖切','Y = −10.5 mm，沿转轴看 X–Z 截面。上排为叶尖与机壳，下排为叶根和轮毂柱面。各排左右等比例。')
    for i,s in enumerate(data):
        x=.035+.476*i;sample=probe[i]
        fig.text(x,.823,(labels or ['上版    1.40 / 0.12 mm','新版    1.20 / 0.09 mm'])[i],fontproperties=B,color=ink,size=12)
        fig.text(x+.45,.823,f"测线处  叶尖 {sample['tip_levels']} 层  ·  机壳 {sample['casing_levels']} 层",fontproperties=B,color=teal,size=11,ha='right')
        ax=paint(fig,[x,.444,.45,.357],s,2.35,36.83,6.32,2.952,1,.46,True)
        ax.plot([2.35]*2,[sample['tip_z'],sample['casing_z']],linestyle=(0,(4,4)),color='#bd4b31',lw=.93,zorder=8)
        ax.text(2.4,36.81,f"{sample['gap']:.3f} mm",color='#92361b',size=9,va='center',bbox=dict(fc='white',alpha=.95,ec='none',pad=2))
        paint(fig,[x,.062,.45,.357],s,-1.43,-19.08,4.28,2.00,.5,.42,True)
    for j,(color,text) in enumerate([(aqua,'完整边界层'),(amber,'特征收口'),('#a6c8df','多面体核心')]):
        x=.035+.117*j;fig.add_artist(Rectangle((x,.021),.014,.014,fc=color,transform=fig.transFigure));fig.text(x+.019,.021,text,fontproperties=R,color=ink,size=10)
    if labels:fig.text(.39,.021,'紫色：贴合层顶的核心单元',fontproperties=B,color='#68479b',size=10)
    fig.text(.96,.021,'红色测线 X = 2.35 mm，长度为剖面 Z 向间距。灰色为非流体区。',ha='right',fontproperties=R,color=muted,size=10)
    fig.savefig(root/'gap.png');plt.close(fig)
    fig=base('8025  |  叶轮流体域','上图标记叶尖，下图标记叶间核心。颜色仅用于区分单元类别，非流场云图。')
    s=data[1];ax=paint(fig,[.035,.078,.432,.735],s,0,0,83,83,10,.135)
    for j,(x,z,w,h,desc) in enumerate([(2.35,36.83,6.32,2.952,'叶尖与机壳'),(4.,-29.4,15.2,7.10,'叶间核心')]):
        ax.add_patch(Rectangle((x-w/2,z-h/2),w,h,fill=False,ec='#c54b29',lw=1.5,zorder=9))
        ax.text(x+w/2+1,z,chr(65+j),color='#b74623',size=12,weight='bold')
        fig.text(.503,.827-j*.39,chr(65+j)+'   '+desc,fontproperties=B,size=12,color=ink)
        paint(fig,[.503,.47-.39*j,.457,.35],s,x,z,w,h,[1,2][j],.38,True)
    if labels:fig.text(.95,.03,'紫色：贴合层顶的核心单元',ha='right',fontproperties=B,color='#68479b',size=10)
    fig.text(.038,.03,'实际体网格剖切  /  Y = −10.5 mm  /  未拼接转静接口',fontproperties=R,size=10,color=muted)
    fig.savefig(root/'overview.png');plt.close(fig)
    return probe

def figures(root,old,new,labels=None,detail=None):
    summary=[];surf=[]
    for folder in (old,new):
        info,projection=summarize(folder);summary.append(info);surf.append(projection)
    (root/'wall-stats.json').write_text(json.dumps(summary,indent=2,ensure_ascii=False),'utf8')
    with (root/'walls.csv').open('w',newline='',encoding='utf-8-sig') as f:
        writer=csv.writer(f);writer.writerow(['face','version','area_mm2','faces','four_layer_area_fraction','polygon_faces','polygon_area_fraction'])
        for i in range(1,94):
            for j,kind in enumerate(['baseline','fitted' if labels else 'graded']):
                row=summary[j]['by_face'][i];writer.writerow([i,kind,row['area'],row['faces'],row['four'],row['polygon_faces'],row['polygon']])
    wall_plot(root,surf,labels);cuts(root,old,new,labels,detail)

def report(root,old,new):
    g,h=[a['groups'] for a in load(root/'wall-stats.json')]
    a,b=[load(f/'audit.json') for f in (old,new)]
    q,r=[load(f/'quality_checks.json') for f in (old,new)]
    c,d=[load(f/'centroid-sensitivity.json') for f in (old,new)]
    v,w=[load(f/'bands.json') for f in (root/'baseline',new)]
    cg=load(new/'cgns-audit.json');probe=load(root/'gap-probe.json')[-1]
    assert probe['tip_levels']==probe['casing_levels']==4, 'Expected 4+4 layers on the 8025 gap probe'
    assert b['layers']['checked_common_caps']==d['outer_caps']['samples']
    assert r['pass'] and cg['cells']==b['cells'] and abs(b['layers']['polygon_area_fraction']-h['全部所选']['polygon'])<1e-9
    def table(titles,rows):
        return '<div class="scroll"><table><thead><tr>'+''.join(f'<th>{n}</th>' for n in titles)+'</tr></thead><tbody>'+''.join('<tr>'+''.join(f'<td>{value}</td>' for value in row)+'</tr>' for row in rows)+'</tbody></table></div>'
    def image(name):return f'<a href="{name}.png"><img loading="lazy" alt="{name}" src="{name}.png"></a>'
    def pair(row,k):return f'{row[k]:,}'
    def metric(name,field,fmt='.3f'):
        return [name]+[format(k['metrics'][field],fmt) for k in [q,r]]
    summary=table(['检查项','上版 · 蜂窝核心','新版 · 狭缝加密'],[
        ['全局 / 最小尺寸（mm）','1.40 / 0.12','1.20 / 0.09'],
        ['单元数',pair(a,'cells'),pair(b,'cells')],
        ['总面数',*[pair(m['topology'],'faces') for m in (q,r)]],
        ['内面 / 不重复的相邻单元对',*[f"{m['all']['faces']:,} / {m['all']['adjacent_pairs']:,}" for m in (v,w)]],
        ['核心多面体',pair(a['layers'],'polyhedral_core'),pair(b['layers'],'polyhedral_core')],
        ['≥10 面单元占核心体积',*[f"{m['core_shape']['ten_plus_volume_fraction']:.2%}" for m in (a,b)]],
        ['完整四层覆盖率 · 同一 14 个叶片主曲面',*[f"{m['叶片主曲面']['four']:.2%}" for m in (g,h)]],
        metric('最小体积（m³）','min_cell_volume','.4e'),
        ['低于 1×10⁻¹³ m³ 的单元',*[pair(m['all'],'tiny') for m in (v,w)]],
        metric('最小相邻体积比（小 / 大）','min_volume_ratio','.8f'),
        ['VC ≤ 0.001 / VC ≤ 0.01 的单元',*[f"{m['all']['vc_le_0001']:,} / {m['all']['vc_le_001']:,}" for m in (v,w)]],
        ['相邻体积比超过 100 倍的单元对',*[pair(m['all'],'jump_neighbours') for m in (v,w)]],
        ['相邻体积比超过 100 倍的内面',*[pair(m['all'],'jumps') for m in (v,w)]],
        ['相邻体积比超过 20 倍的内面',*[pair(m['all'],'below_005') for m in (v,w)]],
        metric('最大非正交角（°）','max_non_orthogonality','.2f'),
        ['>65° 提示 · 数量 / 内面占比',*[f"{m['all']['over_65']:,} / {m['all']['over_65']/m['all']['faces']:.3%}" for m in (v,w)]],
        ['>90° / 低权重面 / 偏斜度超限面',*[f"{m['over_90']} / {m['low_weight']} / {m['skew_over_4']}" for m in (a,b)]],
        metric('最小面权重（≥0.05）','min_face_weight','.5f'),metric('最大偏斜度（≤4）','max_skewness'),
        ['三角棱柱最小带符号 SJ',*[f"{m['cell_quality']['prism']['min']:.4f}" for m in (q,r)]],
        ['同一 14 个叶面 · 层顶距离比 P95 / 最大值',*[f"{m['main_caps']['p95']:.2f} / {m['main_caps']['maximum']:.2f}" for m in (v,w)]],
        ['同一 14 个叶面 · 距离比 >10 / 接触面数',*[f"{m['main_caps']['over_10']:,} / {m['main_caps']['samples']:,}" for m in (v,w)]],
        ['同一 14 个叶面 · 层顶角 >65°（顶点均值）',*[f"{m['main_caps']['vertex_over_65']:,} / {m['main_caps']['samples']:,}" for m in (v,w)]],
        ['同一 14 个叶面 · 层顶角 >65°（体积质心）',*[f"{m['main_caps']['centroid_over_65']:,} / {m['main_caps']['samples']:,}" for m in (v,w)]],
        ['全部层顶法向距离比 · 中位数 / P95 / 最大值',*[' / '.join(f'{x:.2f}' for x in m['outer_caps']['p05_p50_p95_max'][1:]) for m in (c,d)]],
        ['层顶距离比 >10 · 数量 / 顶面占比',*[f"{m['outer_caps']['over_10']:,} / {m['outer_caps']['over_10_fraction']:.2%}" for m in (c,d)]],
    ])
    walls=table(['区域','上版四层面积占比','新版四层面积占比','新版多边形面积占比','新版多边形面数 / 总面数'],[[name,'未选' if not g[name]['four'] else f"{g[name]['four']:.2%}",f"{row['four']:.2%}" if row['four'] else '未选',f"{row['polygon']:.2%}",f"{row['polygon_faces']:,} / {row['faces']:,}"] for name,row in h.items()])
    bands=table(['半径环带','版本','最小体积（m³）','极小单元','>100 倍内面','最大非正交角','>65° 内面占比'],[[label,ver,f"{m[k]['vmin_mm3']*1e-9:.4e}",pair(m[k],'tiny'),pair(m[k],'jumps'),f"{m[k]['max_angle']:.2f}°",f"{m[k]['over_65']/m[k]['faces']:.3%}"] for k,label in [('root','叶根 18–22 mm'),('tip','叶尖 33–37.5 mm')] for ver,m in [('上版',v),('新版',w)]])
    hist='、'.join(f'{n} 边形 {count:,} 个' for n,count in h['全部所选']['hist'].items())
    screen=''
    if 'flat_screen' in v and 'flat_screen' in w:
        screen=f"核心区可尝试合并的共面三角面由 {v['flat_screen']['candidates']:,} → {w['flat_screen']['candidates']:,} 对。这里只统计候选，未合并内部面，也未计为体积改善。"
    material=b['layers'];low=min(r['wall_layers'][f'face_{i}']['coverage'] for i in MAIN)
    html=f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>8025 · 狭缝与表面多边形验收</title><style>
    body{{margin:0 auto;max-width:1180px;font:16px/1.8 'Microsoft YaHei',sans-serif;color:#16394b;padding:3% 4% 8%}}h1{{font-size:clamp(23px,3.3vw,35px);margin:.4em 0}}h2{{border-top:1px solid #bbd6d8;margin:36px 0 14px;padding-top:18px;font-size:21px}}a,b{{color:#006f70}}p{{margin:.65em 0}}img,table{{display:block;width:100%;margin:12px 0}}table{{display:table;border-collapse:collapse;font-size:14px;font-variant-numeric:tabular-nums}}td,th{{text-align:right;padding:7px 13px;border-bottom:1px solid #dbe6eb;white-space:nowrap}}tr:nth-child(even){{background:#f1f6f8}}th{{background:#164458;color:white}}th:first-child,td:first-child{{text-align:left}}.scroll{{overflow-x:auto}}aside{{background:#eaf6f3;padding:14px 22px;border-left:4px solid #009783}}nav a{{display:inline-block;margin-right:18px}}small{{color:#56707a}}</style>
    <small>MESHFLOW　/　8025　/　原始 STEP · 实体 2 · 叶轮流体域</small>
    <h1>狭缝两侧的四层边界层与表面多边形</h1>
    <aside>所选壁面有 <b>{h['全部所选']['polygon']:.2%}</b> 的面积由五边及以上面组成。<br>叶片主曲面完整四层覆盖 <b>{h['叶片主曲面']['four']:.2%}</b>，最差单面 {low:.2%}。叶尖端面 <b>{h['叶尖端面']['four']:.2%}</b>。全域 {b['cells']:,} 个单元，零四面体。<br>硬性检查通过，状态仍为 warning：存在高非正交角和局部收口。这是网格检查，不是风量、压升或 y⁺ 验证。</aside>
    <nav><a href="#wall">表面网格</a><a href="#gap">狭缝剖切</a><a href="#metrics">质量对比</a><a href="#files">数据文件</a></nav>
    <h2 id="wall">01　哪些壁面真正合并成了多边形？</h2>{image('walls')}
    <p>整列一起合并，壁面与层间是同一圈边，顶面按核心邻居保留共形分面。所选表面：{hist}。<b>多边形按实际五边及以上面环统计</b>，不是把三角形边线隐藏。尖角、强曲率区和合并后会降低质量的位置仍保留三角形。</p>
    {walls}
    <p>按各区真实离散面积加权；未选面在“全部实体壁面”内按零覆盖，进出口不计入。上版只选 14 面，新版选 39 面，“全部所选”不是同一分母。上版未在端面和机壳铺层。新增局部尺寸 0.80 mm，叶片主曲面仍为 0.70 mm，首层设定 0.030 mm、增长率 1.20、4 层。最小尺寸为网格尺寸参数，不是首层厚度或最短边下限。</p>
    <h2 id="gap">02　叶尖间隙两侧铺了几层？</h2>
    {image('gap')}
    <p>测线 X = 2.35、Y = −10.5 mm，切面内 Z 向间距 {probe['gap']:.4f} mm。下侧为叶尖端面，上侧为机壳内壁。层数按真实单元交点计数，不代表整个狭缝处处铺满。下排仍能看到叶根的特征收口；轮毂柱面 21 未铺层。</p>
    <h2 id="metrics">03　同一份几何的质量对比</h2>{summary}{bands}
    <p>环带以 Y 轴为中心，按单元顶点平均中心及公共面中心的半径归类，极小单元阈值 10⁻¹³ m³。为避免将曲面分区变化当成质量改善，环带范围固定。体积跳变和极小单元得到控制，但不代表每一项都改善：关注最小棱柱 SJ、最大非正交角及层顶距离比的尾部。</p>
    <p>VC = min(1，单元体积 / 最大相邻单元体积)。两个单元可能共用多个面，分别统计单元、去重后的相邻对和内面。{screen}</p>
    <p>新版 {w['all']['over_65']:,} 个超过 65° 的内面中，{b['over_65_by_pair'].get('core/poly_layer',0):,} 个位于多边形底面层与核心之间。上述统计基于顶点均值。用体积质心复算，单看相同的 14 个叶面，层顶超过 65° 的分面占比为 {v['main_caps']['centroid_over_65']/v['main_caps']['samples']:.2%} → {w['main_caps']['centroid_over_65']/w['main_caps']['samples']:.2%}。后续应优先改善这些层顶接触面，而不是压薄首层。</p>
    <p>层顶距离比为核心体心到公共面法向距 / 最外层体心到该面法向距，体心用有符号体积一阶矩。同一 14 个叶面按真实列逐层追踪，每个与核心共用的分面计一次。全部层顶范围在新版还包含机壳、轮毂和叶尖。与相邻单元体积比不同。SJ 只统计实际三角棱柱，不对多面体套用该指标。</p>
    {image('overview')}
    <h2 id="files">04　导出与独立回读</h2>
    <p>核心 {material['polyhedral_core']:,}、收口 {material['transition_cells']:,}、多边形底面层单元 {material['polyhedral_layers']:,}、三角棱柱 {material['verified_prisms']:,}。VTK 核对 {material['polygon_wall_faces']:,} 个多边形壁面列和 {material['checked_common_caps']:,} 个层顶接触面。CGNS 逐项匹配 {cg['face_loops']:,} 个面环、{cg['signed_face_references']:,} 条有符号面引用和 {cg['patches']} 个分区。换用体积质心复算：最大角 {d['angle_deg']:.2f}°，最小权重 {d['weight']:.5f}，最大偏斜度 {d['skew']:.3f}。</p>
    <nav><a href="blades.recipe.json">配方</a><a href="walls.csv">分面数据</a><a href="gap-probe.json">测线交点</a><a href="blades/quality_checks.json">质量报告</a><a href="blades/critical-faces.csv">高角内面</a><a href="blades/volume-jumps.csv">体积比最差的内面</a><a href="blades/outer-caps.csv">层顶距离比</a><a href="blades/transition-by-wall.csv">逐壁面层厚与过渡</a><a href="blades/terminated-faces.csv">零层位置</a><a href="blades/bands.json">分区及 VC</a><a href="blades/audit.json">VTK 复核</a><a href="blades/cgns-audit.json">CGNS 复核</a><a href="blades/poly.cgns">CGNS 网格</a></nav>
    <p><small>只重跑叶轮流体域，未拼接转静接口，未求解流场。局部方法为本项目实现，不是 Fluent 原生网格器。</small></p></html>'''
    (root/'REPORT.html').write_text(html,'utf8')

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Do not disable assertions')
    root=Path(sys.argv[1]);old=Path(sys.argv[2])/'blades';new=root/'blades'
    if '--report-only' not in sys.argv:figures(root,old,new)
    if '--figures-only' not in sys.argv:report(root,old,new)
