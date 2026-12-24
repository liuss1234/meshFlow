"""Draw the actual four-zone axial section and the clipped boundaries from CGNS."""
from pathlib import Path
import json
import numpy as np
import h5py
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.patches import Patch, Rectangle
from audit_zones import sections, xyz

mpl.rcParams.update({'font.sans-serif':['Microsoft YaHei','Noto Sans CJK SC','DejaVu Sans'],
                     'axes.unicode_minus':False, 'font.size':11, 'text.color':'#162e42'})
INK = '#142d42'
PALETTE = {'inlet':'#107ea1','rotor':'#bb530e','stator':'#6744a3','outlet':'#147a67'}
ZH = {'inlet':'入口域','rotor':'叶轮域','stator':'静子域','outlet':'出口域'}
PLANE = .317


def read(path):
    return json.loads(path.read_text('utf8'))


def section(p, offsets, ids):
    # Face-plane intersections, not a point cloud or an illustrative sketch.
    nxt = np.roll(ids,-1); nxt[offsets[1:]-1] = ids[offsets[:-1]]
    side = p[:,2] > PLANE
    cut = np.flatnonzero(side[ids] != side[nxt])
    a,b = p[ids[cut]], p[nxt[cut]]
    if not len(cut):
        return np.empty((0,2,2))
    f = np.searchsorted(offsets,cut,side='right')-1
    x = a[:,:2]+(b[:,:2]-a[:,:2])*((PLANE-a[:,2])/(b[:,2]-a[:,2]))[:,None]
    _, first, count = np.unique(f,return_index=True,return_counts=True)
    if (count%2).any():
        raise ValueError('odd number of section crossings')
    for j,n in zip(first[count>2],count[count>2]):
        pts = x[j:j+n]; order = pts[:,np.ptp(pts,axis=0).argmax()].argsort()
        x[j:j+n] = pts[order]
    return x.reshape(-1,2,2)


def frame(ax, bounds, labels=True):
    ax.set(xlim=bounds[:2],ylim=bounds[2:],aspect='equal',facecolor='#f6f9fb')
    for s in ax.spines.values(): s.set_color('#c6d4de')
    if labels:
        ax.tick_params(colors='#52697b',labelsize=9,length=3)
    else:
        ax.set_xticks([]); ax.set_yticks([])


def plots(root,dest):
    figure=plt.figure(figsize=(15,8.4),dpi=140,facecolor='white')
    full=figure.add_axes([.036,.073,.259,.81]); close=figure.add_axes([.338,.457,.634,.417]); detail=figure.add_axes([.338,.074,.634,.313])
    axes = [(full,(-210,210,-674,190)),(close,(-43,43,-32,5)),(detail,(15,40,-26.5,-19+2))]
    for ax,bounds in axes:
        frame(ax,bounds);ax.set_anchor('W')
    figure.text(.041,.935,'8025   /   整机四区轴向截面',fontsize=20,weight='bold')
    figure.text(.043,.893,f'Z = {PLANE:.3f} mm     ·     X 水平，Y 竖直     ·     图中尺寸均为 mm',fontsize=10,color='#52697b')
    figure.legend(handles=[Patch(color=c,label=ZH[z]) for z,c in PALETTE.items()],loc='upper right',
                  bbox_to_anchor=(.98,.97),frameon=False,ncols=4,fontsize=12,handlelength=1)
    full.add_patch(Rectangle((-43,-32),86,37,fill=False,lw=1.1,ls='--',edgecolor=INK,zorder=5))
    full.annotate('风扇位置',xy=(43,-12),xytext=(77,-95),arrowprops={'arrowstyle':'->','lw':.8,'color':INK},fontsize=10)
    close.add_patch(Rectangle((15,-26.5),25,9.5,fill=False,lw=1.1,ls='--',edgecolor=INK,zorder=6))
    close.set_title('风扇局部    /    Y = 0、−19、−25 mm 处划分网格区',loc='left',fontsize=12,pad=9)
    detail.set_title('转静交界与静子出口放大    /    虚线框内的实际网格',loc='left',fontsize=12,pad=9)
    fig,panels=plt.subplots(1,3,figsize=(15,5.5),dpi=140)
    fig.subplots_adjust(left=.024,right=.976,bottom=.065,top=.80,wspace=.06)
    fig.text(.025,.905,'三处接口   /   X–Z 平面',fontsize=19,weight='bold')
    fig.legend(handles=[Patch(color='#80d7c5',label='通流开口'),Patch(color='#f8bd72',label='未重合挡壁'),
                        Patch(color='#dfe8ee',label='外部端板')],loc='upper right',bbox_to_anchor=(.976,.967),frameon=False,ncols=3)
    audit = read(root/'audit-zones.json');items=audit['interfaces']
    areas=[items[0]['area_mm2'],items[1]['area_mm2'],sum(t['area_mm2'] for t in items[2:])]
    for i,(ax,title) in enumerate(zip(panels,('入口 → 叶轮   ·   Y = 0','叶轮 → 静子   ·   Y = −19','静子 → 出口   ·   Y = −25'))):
        frame(ax,(-44,44,-44,44),False)
        ax.set_title(title+f' mm    /    {areas[i]:,.2f} mm²',fontsize=11,pad=9)
    with h5py.File(root/'fan8025.cgns') as h:
        for zone,color in PALETTE.items():
            node=h['base/fluid_'+zone];p=xyz(node)
            for name,kind,lo,hi,off,conn in sections(node):
                if kind!=22: continue
                ids = conn-1
                lines = section(p,off,ids)
                wall = name!='InternalFaces'
                for j,(ax,(l,r,b,t)) in enumerate(axes):
                    keep = (lines[:,:,0].max(1)>=l)&(lines[:,:,0].min(1)<=r)&(lines[:,:,1].max(1)>=b)&(lines[:,:,1].min(1)<=t)
                    ax.add_collection(LineCollection(lines[keep],colors=color,linewidths=([.66,.68,.9] if wall else [.23,.29,.44])[j],alpha=1 if wall else [.73,.82,.9][j],zorder=3 if wall else 1))
                panel = None
                if name=='interface_ir_rotor': panel=0
                elif name=='interface_rs_rotor' or name.startswith('wall_rs_'): panel=1
                elif name.startswith('interface_so_') and name.endswith('_stator'):panel=2
                elif name=='wall_upstream_plate':panel=0
                elif name=='wall_downstream_plate':panel=2
                if panel is None: continue
                pts = p[ids][:,[0,2]]
                poly = [pts[i:j] for i,j in zip(off,off[1:])]
                is_wall=name.startswith('wall_');plate=name.endswith('_plate')
                fill='#dfe8ee' if plate else '#f8bd72' if is_wall else '#80d7c5'
                edge='#a7bac7' if plate else '#bd7317' if is_wall else '#228d83'
                ax=panels[panel]
                ax.add_collection(PolyCollection(poly,facecolors=fill,edgecolors=edge,linewidths=.13 if plate else .18))
                if panel==2 and not is_wall:
                    x,y=pts.mean(0);ax.text(x,y,name.split('_')[2],fontsize=10,va='center',ha='center',color='white',
                         bbox=dict(boxstyle='circle,pad=.24',fc='#125d54',ec='none',alpha=.92))
    figure.savefig(dest/'section.png');plt.close(figure)
    fig.savefig(dest/'interfaces.png');plt.close(fig)



def report(root,dest,comparison=None):
    from collections import Counter
    from hashlib import file_digest
    import csv
    inv = read(root/'inventory.json'); audit = read(root/'audit-zones.json')
    actual = read(root/'qflux-readback.json'); saved = read(root/'qflux-save.json')
    raw = read(root/'qflux-import.json'); bc = actual['boundaries']
    if not actual['verified'] or not audit['verified'] or saved['pid']==actual['pid']:
        raise ValueError('missing verification')
    for key,path in [('mesh','fan8025.cgns'),('qfx','fan8025.qfx')]:
        with (root/path).open('rb') as f:
            if file_digest(f,'sha256').hexdigest()!=actual[key+'_sha256']:
                raise ValueError('project changed')
    quality = {z: read(root/z/'quality_checks.json') for z in PALETTE}
    counts = Counter(b['condition'] for b in bc.values())
    names = {b['id']:n for n,b in bc.items()}
    types = {'CBCWall':'壁面','CBCInterfaceBoundary':'接口','CBCPressInlet':'压力入口','CBCPressOutlet':'压力出口'}
    layers = quality['rotor']['wall_layers']
    blade = [v for k,v in layers.items() if k.startswith('wall_blade_')]
    total = sum(v['full_layer_area_m2'] for v in blade)*1e6
    selected = total/(sum(v['wall_area_m2'] for v in blade)*1e6)
    all_area = sum(a for k,a in audit['zones']['fluid_rotor']['boundary_area_mm2'].items() if k.startswith('wall_blade_'))
    total_faces=0; cell_types=Counter(); rows=[]; planes=[]; table=[]
    for z,color in PALETTE.items():
        info=quality[z]; m=info['metrics']; t=info['topology']; name='fluid_'+z
        if not info['pass'] or any(t[k] for k in ('non_closed_cells','winding_conflict_cells','orientation_errors','degenerate_faces')) or m['negative_volumes']:
            raise ValueError('invalid mesh: '+z)
        if t['cells']!=actual['zones'][name]['cells']:
            raise ValueError('zone size changed')
        cell_types.update(t['cell_types']);total_faces+=t['faces']
        rows.append(f'''<tr><td><strong style="color:{color}">{ZH[z]}</strong> · {name}</td><td>{t['cells']:,}</td><td>{len(actual['zones'][name]['surfaces'])}</td><td>{t['boundary_faces']:,}</td><td>{m['max_non_orthogonality']:.2f}°</td><td>{m['min_cell_volume']:.3g}</td><td><a href="{z}/quality_checks.json">{info['status']}</a></td></tr>''')
        for n,v in sorted(bc.items()):
            if v['zone']!=name: continue
            area=audit['zones'][name]['boundary_area_mm2'][n]
            partner=names[v['partner_id']] if v['paired'] else ''
            cad=' '.join(map(str,inv['regions'][name]['source_patches'][n]))
            table.append([name,n,types[v['condition']],str(v['faces']),f'{area:.5f}',partner,cad])
    for i,pair in enumerate(audit['interfaces']):
        x,y=pair['names']
        if names[bc[x]['partner_id']]!=y or names[bc[y]['partner_id']]!=x:
            raise ValueError('unexpected interface mapping')
        planes.append(f'''<tr><td>{x}</td><td>{y}</td><td>{bc[x]['faces']:,} / {bc[y]['faces']:,}</td><td>{pair['area_mm2']:,.3f}</td><td>{pair['symmetric_difference_mm2']:.2g}</td></tr>''')
    headers=['网格区','边界名','QFX 类型','面数','面积 mm²','配对边界','实体内 CAD 面号']
    with (dest/'boundaries.csv').open('w',encoding='utf-8-sig',newline='') as stream:
        writer=csv.writer(stream);writer.writerow(headers);writer.writerows(table)
    table_html=''.join('<tr>'+''.join(f'<td>{v}</td>' for v in vs[:-1])+'</tr>' for vs in table)
    previous=''
    gui='<details><summary>展开 MeshFlow 界面</summary><img src="zones-ui.png" alt="四区选择及整机导出"></details>' if (root/'zones-ui.png').exists() else ''
    if (root/'before-qflux.json').exists() and (root/'single-zone-check.json').exists():
        old=read(root/'before-qflux.json');new=read(root/'single-zone-check.json')
        previous=f'''<p><b>同一份叶轮网格复测：</b>旧版 QFlux 管理器只有 {len(old['boundaries'])} 个 <code>NGON_n</code> 壁面；按边界写独立面段后，读回 <b>{len(new['boundaries'])} 个 CAD 分面</b>，总计 {sum(v[1] for v in new['zones'][0]['surfaces']):,} 个边界面。<a href="before-qflux.json">旧版清单</a> · <a href="single-zone-check.json">新版清单</a>。下表是按物理用途命名并重新切分后的整机，不是把这些分面逐个作为工况。</p>'''
    growth_panel='';growth_nav=''
    if comparison is not None:
        from growth_audit import panel
        growth_panel=panel(comparison);growth_nav='<a href="#growth">增长率对比</a>'
    checks={'min_volume':'小单元','non_orthogonality':'非正交角超过 65°','volume_ratio':'相邻体积比',
            'feature_termination':'特征边收口','face_twist':'局部面扭曲'}
    warnings='；'.join(ZH[z]+'：'+'、'.join(dict.fromkeys(checks.get(v['check'],v['check']) for v in q['violations']))
                      for z,q in quality.items() if q['violations'])
    html=f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>8025 风扇 · 四区网格与 QFlux 回读</title>
<style>
*{{box-sizing:border-box}}body{{margin:0;color:#1b3549;background:#f1f5f8;font:15px/1.75 'Microsoft YaHei',sans-serif}}main{{max-width:1210px;margin:auto;padding:22px}}header,section{{background:white;border:1px solid #dae4ec;padding:20px 26px;margin:0 0 16px;border-radius:8px}}header{{border-top:5px solid #196483}}h1,h2,p{{margin:0 0 10px}}h1{{font-size:26px}}h2{{font-size:19px}}.note{{background:#fff4df;padding:10px 14px;border-left:3px solid #d08b1b}}a{{color:#106081}}nav a{{display:inline-block;margin-right:20px}}code,table{{font-variant-numeric:tabular-nums}}code{{font-size:14px;color:#0f5a81}}table{{min-width:730px;width:100%;white-space:nowrap;border-collapse:collapse;font-size:14px}}td,th{{padding:7px 10px;border-bottom:1px solid #dfe9ee;text-align:right}}th{{background:#e7eff5}}td:first-child,th:first-child,.left td:nth-child(2),.left th:nth-child(2){{text-align:left}}.scroll{{overflow:auto;margin:10px 0 15px}}img{{display:block;width:100%;height:auto;margin:10px auto}}summary{{cursor:pointer;color:#0e5476;font-weight:600}}input{{padding:8px;border:1px solid #9bb7c7;width:min(100%,320px)}}small{{color:#4a6778}}@media(max-width:650px){{main{{padding:6px}}header,section{{padding:12px}}h1{{font-size:22px}}}}
</style><main>
<header><h1>8025 风扇　|　四区网格与 QFlux 回读</h1>
<p><strong>请用 QFlux 的“打开工程”载入 <a href="fan8025.qfx">fan8025.qfx</a>。</strong> 展开 <code>fluid</code>：这是一个流体求解域，包含 {len(actual['zones'])} 个网格区。新进程实测 {len(bc)} 个边界：{counts['CBCWall']} 个壁面、1 个入口、1 个出口、{counts['CBCInterfaceBoundary']} 个接口侧，组成 {len(actual['interface_groups'])} 对非共形接口。</p>
<p class="note">单独导入 <a href="fan8025.cgns">CGNS</a> 也能分区，但在本机直读为 1 入口、1 出口、{sum(b['condition']=='CBCWall' for b in raw['boundaries'].values())} 壁面。接口须在 QFlux 中配对，原生 QFX 已保存配对。入口与出口使用软件的默认类型，未设定风扇转速和实际工况，未启动求解。</p>
<nav>{growth_nav}<a href="#section">整机剖切</a><a href="#pairs">接口配对</a><a href="#boundaries">完整边界表</a><a href="boundaries.csv">下载 CSV 与面号映射</a><a href="qflux-readback.json">QFX 回读记录</a></nav></header>
{growth_panel}
<section id="section"><h2>四区合计 {sum(cell_types.values()):,} 单元　·　{total_faces:,} 面</h2>
<div class="scroll"><table><tr><th>网格区</th><th>单元</th><th>边界组</th><th>边界面</th><th>最大非正交角</th><th>最小体积 m³</th><th>质量记录</th></tr>{''.join(rows)}</table></div>
<a href="section.png"><img src="section.png" alt="CGNS 四区实际轴向截面及转静界面放大"></a>
<p>按多面体拓扑回读：{cell_types['polyhedron']:,} 多面体（含多边形底棱柱）、{cell_types['prism']:,} 三角棱柱、{cell_types['hex']:,} 六面体。非正体积、非闭合、面向错误和大于 90° 的区内内面均为 0。角度统计不跨非共形网格区。</p>
<p>叶轮保留原有多面体核心和四层边界层。七叶片已选的 35 个面按面积计四层覆盖 <b>{selected:.2%}</b>；把未选的叶片小边缘也计入分母，全部 70 个叶片面为 <b>{total/all_area:.2%}</b>。这不是全机壁面覆盖率，静子与外围两区未加专用棱柱层。</p>
<p class="note">仍有质量提示：{warnings}。静子最小相邻体积比 {quality['stator']['metrics']['min_volume_ratio']:.5f}。通过拓扑和导入检查不代表流量、守恒或性能已验证。</p></section>
<section id="pairs"><h2>接口按实际通流轮廓切开，两侧独立编号</h2><a href="interfaces.png"><img src="interfaces.png" alt="入口、转静、静子出口的通流区和挡壁"></a>
<p>Y = −19 mm 的两片环面没有完全重合。仅 {audit['interfaces'][1]['area_mm2']:,.2f} mm² 参与耦合，叶轮侧内圈和静子侧外圈各保留 {audit['zones']['fluid_rotor']['boundary_area_mm2']['wall_rs_inner']:.2f} / {audit['zones']['fluid_stator']['boundary_area_mm2']['wall_rs_outer']:.2f} mm² 挡壁。静子第 72 号面对应 04 号开口，八个开口均有独立下游配对。</p>
<div class="scroll"><table class="left"><tr><th>上游侧</th><th>下游侧</th><th>两侧面数</th><th>通流面积 mm²</th><th>轮廓对称差 mm²</th></tr>{''.join(planes)}</table></div>
<small>面积为实际离散网格投影，不是 CAD 理论值。不同侧面数可以不同。用 GEOS 求交与差集，切点同步插入同区所有邻面；开口边界保持固定，面内节点最大移位 {max(v['max_in_plane_shift_mm'] for v in inv['regions'].values()):.4f} mm，向 CAD 平面最大校正 {max(v['max_plane_shift_mm'] for v in inv['regions'].values()):.5f} mm。已核对有符号面引用及各对外法向相反。</small></section>
<section id="boundaries"><h2>边界名称、面积和归属</h2>{previous}
<p>叶片按 01–07 独立编号：<code>wall_blade_01</code> 为主叶面及选中圆角，<code>_tip</code> 是叶尖，<code>_edges</code> 是其他边缘。机壳、轮毂、静子和电机分开。不能把旋转区内的所有壁面一起设为随转。</p>
<input id="query" placeholder="筛选名称、网格区或边界类型" aria-label="筛选边界">　<span id="hits">{len(table)} 条</span>
<div class="scroll"><table class="left"><thead><tr>{''.join('<th>'+k+'</th>' for k in headers[:-1])}</tr></thead><tbody id="rows">{table_html}</tbody></table></div></section>
<section><h2>查看和核验</h2><p>在 MeshFlow 选择“打开网格”，打开含 meshflow-zones.json 的目录。MeshFlow 上方下拉框切换当前网格区，CGNS 导出全部四区，VTK 与当前质量检查仅针对所选区。剖切不修改体网格。</p>
{gui}
<nav><a href="inventory.json">源网格与分组</a><a href="audit-zones.json">CGNS 独立核验</a><a href="qflux-import.json">QFlux 直接导入</a><a href="qflux-save.json">保存前</a><a href="qflux-readback.json">重开后</a><a href="qflux-save.log">厂商导入日志</a></nav></section></main>
<script>const q=document.getElementById('query'),rows=Array.from(document.querySelectorAll('#rows tr'));q.oninput=()=>{{let n=0;for(let r of rows){{r.hidden=!r.textContent.toLowerCase().includes(q.value.trim().toLowerCase());if(!r.hidden)n++}}document.getElementById('hits').textContent=n+' 条'}};</script></html>'''
    (dest/'REPORT.html').write_text(html,encoding='utf8')


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root',type=Path);parser.add_argument('dest',type=Path,nargs='?')
    parser.add_argument('--compare',type=Path,help='Original assembled 8025 folder')
    parser.add_argument('--near',type=Path,help='Raw stationary jobs for growth comparison (default: ../run)')
    args=parser.parse_args();root=args.root;dest=args.dest or root
    plots(root,dest)
    comparison=None
    if args.compare:
        from growth_audit import compare
        comparison=compare(args.compare,root,dest,args.near)
    report(root,dest,comparison)
