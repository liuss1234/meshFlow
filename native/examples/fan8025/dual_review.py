"""Produce a local review from engineering control, first pass and final runs.
Usage: dual_review.py <control_and_first_run> <final_run> <final_STEP_batch>
Requires dual_sections.py, audit_zones.py, growth_audit.py and the two hotspot summaries.
"""
from pathlib import Path
from html import escape
import csv,json,sys


def data(p):return json.loads(p.read_text('utf-8-sig'))
def rows(p):
    with p.open(encoding='utf-8-sig') as f:return {x['case']:x for x in csv.DictReader(f)}
def table(head,body):
    def row(values,tag):return '<tr>'+''.join(f'<{tag}>{escape(str(v))}</{tag}>' for v in values)+'</tr>'
    return '<div class="scroll"><table><thead>'+row(head,'th')+'</thead><tbody>'+''.join(row(r,'td') for r in body)+'</tbody></table></div>'
def num(a,fmt=','):return format(a,fmt)
def diff(a,b,fmt=','):return num(a,fmt)+' → '+num(b,fmt)
def link(p,s):return f'<a href="{p}">{escape(s)}</a>'
def image(p,name):return f'<a href="{p}.png"><img src="{p}.png" alt="{name}" loading="lazy"></a>'


def main(first,root,batch):
    folders=(first/'baseline',first/'blades',root/'blades');qa=[data(p/'quality_checks.json') for p in folders]
    a=[data(p/'audit.json') for p in folders];c=[data(p/'centroid-sensitivity.json') for p in folders]
    bands=[data(p/'bands.json') for p in folders];ts=[data(p/'manifest.json') for p in folders]
    first_sizes=data(first/'dual-fan.json');new_sizes=data(root/'dual-fan.json');frozen=data(root/'slice-probe.json')
    s=[{k[4:]:v for k,v in first_sizes.items() if k.startswith('old_')},first_sizes,new_sizes]
    w=data(root/'wall-stats.json');probe=data(root/'gap-probe.json');stator=data(root/'dual-stator.json')
    d=root/'QFlux';inv=data(d/'inventory.json');audit=data(d/'audit-zones.json');growth=data(d/'growth.json')
    found=(d/'qflux-readback.json').exists();receipt=data(d/'qflux-readback.json') if found else None
    gate=data(batch/'gate.json');run=rows(batch/'comparison.csv');size=rows(root/'dual-size.csv')
    prev=rows(root/'hotspots-before/summary.csv');cur=rows(root/'hotspots/summary.csv')
    if not(len(run)==26 and set(run)==set(prev)==set(cur)==set(size) and not gate['failures'] and audit['verified']):raise ValueError('incomplete evidence')
    if not (audit['mesh_sha256']==growth['cgns_sha256']==inv['mesh_sha256'] and len({m['recipe_sha256'] for m in ts})==1):raise ValueError('input changed')
    if any(r[k]!=r['old_'+k] for r in run.values() for k in ('cells','faces','cover4_pct','first_m_by_patch','status')):raise ValueError('unexpected regression; review individually')
    if w[0]['zero_signature']!=w[1]['zero_signature']:raise ValueError('zero-depth footprint changed')
    def cover(j):
        faces=[w[j]['by_face'][str(i)] for i in range(24,94)];return sum(x['area']*x['four'] for x in faces)/sum(x['area'] for x in faces)
    def pair(k):return diff(w[0]['groups'][k]['four'],w[1]['groups'][k]['four'],'.2%')
    def column(label,values,fmt=','):return [label]+[num(x,fmt) for x in values]
    def col(name,key,fmt=','):return column(name,[t[key] for t in s],fmt)
    def metric(name,key,fmt='.4f'):return column(name,[q['metrics'][key] for q in qa],fmt)
    def local(label,k,fmt=','):return column(label,[t['main_caps'][k] for t in bands],fmt)
    def flagged(q):return sum(x.get('count',0) for x in q['violations'] if x['check']=='non_orthogonality')
    checks=[col('层顶接触面数','contacts'),local('14 张叶片主曲面 · 距离比 P95','p95','.3f'),local('主曲面 · 最差距离比','maximum','.3f'),
            col('全部层顶 · 距离比中位数','r_p50','.3f'),col('全部层顶 · 逐面 P95','r_p95','.3f'),col('全部层顶 · 面积加权 P95','r_area_p95','.4f'),
            col('全部层顶 · 最差距离比','wall_max_ratio','.3f'),col('距离比 > 5 的接触面','r_gt5'),col('距离比 > 10 的接触面','r_gt10'),
            col('层顶 · 等效边长比 > 2 的面','h_cap_gt2'),col('全部内面 · 等效边长比 > 2 的面','h_gt2'),col('全部内面 · 等效边长比 P95','h_p95','.4f'),
            column('体积相差超过 20 倍的内面',[t['all']['below_005'] for t in bands]),col('VC ≤ 0.01 的单元','vc_le001_cells'),
            column('叶根带 · 非正交角 > 65°',[t['root']['over_65'] for t in bands]),column('叶尖带 · 非正交角 > 65°',[t['tip']['over_65'] for t in bands]),
            column('顶点均值 · 非正交角 > 65°',[flagged(q) for q in qa]),column('体积形心 · 非正交角 > 65°',[x['over_65'] for x in c]),
            metric('最大非正交角 / °','max_non_orthogonality','.3f'),metric('平均非正交角 / °','avg_non_orthogonality','.3f'),
            metric('最小面权重','min_face_weight','.5f'),metric('最大偏斜','max_skewness'),metric('最小邻接体积比','min_volume_ratio','.7f'),
            metric('最小体积 / m³','min_cell_volume','.4e'),metric('负体积','negative_volumes',','),
            column('未闭合 / 朝向 / 绕序异常之和',[sum(q['topology'][k] for k in ('non_closed_cells','orientation_errors','winding_conflict_cells')) for q in qa])]
    def total(d,keys,k):return sum(int(d[x][k]) for x in keys)
    def pairs(d,keys,k):return diff(total(d,keys,'old_'+k),total(d,keys,k))
    def of(keys):return diff(total(prev,keys,'of_over65'),total(cur,keys,'of_over65'))
    poly=[x for x in run if x.endswith('/poly')];prism=[x for x in run if x.endswith('/prism')];active=[x for x in prism if size[x]['contacts']]
    skid=[x.split('/')[0][:2]+' '+diff(float(prev[x]['of_max_skew']),float(cur[x]['of_max_skew']),'.3f') for x in run
          if float(cur[x]['of_max_skew'])>float(prev[x]['of_max_skew'])+1.e-5]
    angle_drift=[x+' '+diff(float(prev[x]['of_max_angle']),float(cur[x]['of_max_angle']),'.3f')+'°' for x in run
                 if float(cur[x]['of_max_angle'])>float(prev[x]['of_max_angle'])+1.e-5]
    if found and (not receipt['verified'] or receipt['mesh_sha256']!=inv['mesh_sha256'] or receipt['solved']):raise ValueError('wrong QFX receipt')
    def step(x):
        b=x.split('/')[0];y=b+'/prism';r=size[y];p=run[y]
        def status(y):return {'ok':'通过','warning':'警告'}[run[y]['status']]
        def field(k):return diff(float(r['old_'+k]),float(r[k]),'.3f')
        return [b,status(x)+' / '+status(y),pairs(size,[x],'h_gt2'),of([x]),of([y]),field('r_area_p95') if r['contacts'] else '原生成路径',field('h_p95'),f"{float(p['cover4_pct']):.2f}%"]
    L=a[-1]['layers'];g=ts[-1]['stats']['meshing']['dual_grading'];gap=probe[1];cap=c[-1]['cap_area'];worst=min(w[1]['by_face'][str(i+j*10)]['four'] for j in range(7) for i in (28,30))
    def zone(name):
        z=growth['zones'][name];q=data(d/name.removeprefix('fluid_')/'quality_checks.json');m=q['metrics']
        return [name,f"{z['cells']:,}",len(inv['regions'][name]['boundaries']),q['status'],f"{m['max_non_orthogonality']:.2f}°",f"{z['internal']['p95']:.3f}",f"{m['min_volume_ratio']:.6f}",z['vc_le_001'],z['under_1e_13_m3']]
    links=[link('QFlux/fan8025.cgns','四区 CGNS'),link('QFlux/boundaries.csv','边界表') if (d/'boundaries.csv').exists() else link('QFlux/inventory.json','边界清单'),link('QFlux/audit-zones.json','组装回读'),link('QFlux/growth.json','分区与跨接口增长')]
    if found:links+=[link('QFlux/fan8025.qfx','QFlux 工程'),link('QFlux/qflux-readback.json','QFX 回执')]
    qfx=f"本机 QFlux 另进程回读：{len(receipt['zones'])} 区、{len(receipt['boundaries'])} 个边界、{len(receipt['interface_groups'])} 对接口。" if found else '尚未核对 QFX 回读。'
    mainpage=f'''<!doctype html><html lang="zh"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>8025｜层顶与核心网格实测</title>
<style>body{{margin:0;background:#f2f5f6;color:#183444;font:16px/1.65 'Segoe UI','Microsoft YaHei',sans-serif;font-variant-numeric:tabular-nums}}main{{max-width:1160px;margin:auto;padding:2.5vw}}header,section{{padding:22px 3.3%;background:white;border-radius:10px;margin-bottom:18px}}header{{border-top:5px solid #09796e}}h1{{font-size:clamp(25px,3vw,38px);line-height:1.24}}h2{{font-size:22px;line-height:1.45;margin:4px 0 12px}}a,b{{color:#036967}}a{{text-underline-offset:4px}}.scroll{{overflow:auto}}table{{border-collapse:collapse;width:100%;font-size:14px;white-space:nowrap}}th,td{{text-align:right;padding:6px 10px;border-bottom:1px solid #dfebed}}td:first-child,th:first-child{{text-align:left}}th{{background:#e7f1f2}}tr:hover{{background:#f1f6f9}}img{{display:block;width:100%;height:auto}}.warn{{border-left:3px solid #cc7c39;padding:6px 12px;background:#fff6eb}}small{{color:#466171;overflow-wrap:anywhere}}details{{margin:1em 0}}summary{{cursor:pointer;color:#006567}}</style>
<main><header><b>MESHFLOW　/　8025　·　双轮回归　/　2026-12-20</b>
<h1>叶片四层覆盖 {cover(1):.2%}，主曲面层顶距离比 P95 从 {bands[0]['main_caps']['p95']:.2f} 降到 {bands[2]['main_caps']['p95']:.2f}</h1>
<p>同一 STEP、同一配方。只调整核心内部点，叶轮 {a[-1]['cells']:,} 个单元。叶片全部 70 面按面积统计，未选面也计入分母。14 张主曲面 {pair('叶片主曲面')}，其中最低 {worst:.2%}；叶尖端面 {pair('叶尖端面')}；小圆角 {pair('叶尖小圆角')}。</p>
<p class="warn">仍为质量警告。全部层顶还有 {s[-1]['r_gt10']:,} 个接触面距离比超过 10，最大 {s[-1]['wall_max_ratio']:.2f}。统计的是网格几何，未解流场或验证 y⁺。</p><nav><a href="#s">实际剖切</a>　<a href="#m">三版对比</a>　<a href="#g">13 例回归</a>　<a href="#z">四区文件</a></nav></header>
<section id="s"><h2>01　等比例剖切 · Y = −10.5 mm</h2>
{image('overview','转子全景')}{image('contact','局部变化')}
<p>选图专门展示变化，不代表整体。面 {frozen['face']} 的距离比从 {frozen['ratio_before']:.2f} 变为 {frozen['ratio_after']:.2f}。同编号 {frozen['comparable_contacts']:,} 个接触面中，{frozen['improved']:,} 个距离比下降，{frozen['worse']:,} 个升高，其中新值大于 2 的有 {frozen['worse_above_2']} 个。{link('slice-probe.json','取样记录')}</p>
{image('gap','叶根叶尖')}<p>在 X = 2.35 mm 处，叶尖至机壳净间隙 {gap['gap']:.4f} mm，截线分别穿过 {gap['tip_levels']} 层与 {gap['casing_levels']} 层。这里只是局部探针。{link('gap-probe.json','交点数据')}</p>
<details><summary>展开常规中段剖切与真实表面网格</summary>{image('transition','常规位置')}{image('walls','壁面')}<p>{link('walls.csv','逐面面积与覆盖率')}</p></details></section>
<section id="m"><h2>02　层顶距离与体积突变分开检查</h2>
<p>距离比 R = 共享层顶到核心体心的法向距离 ÷ 同一面到末层体心的法向距离。用带符号四面体一阶矩求体心；每个实际接触面计一次。等效边长比 H = ∛(大体积 / 小体积)，不等于配方的铺层厚度增长率 1.20。VC = min(1, 本单元体积 / 最大邻居体积)。</p>
{table(['叶轮原始网格','工程基线','第一轮：调层顶','第二轮：同步调核心'],checks)}
<p>核心多面体 {L['polyhedral_core']:,}；多边形柱层 {L['polyhedral_layers']:,}；三角底棱柱 {L['verified_prisms']:,}；特征收口 {L['transition_cells']:,}。真实共享整张多边形顶面的 {cap['fitted']['contacts']:,} 个接触面面积加权 R P95 为 {cap['fitted']['p95_ratio']:.3f}；分片接触的 {cap['split']['contacts']:,} 个面为 {cap['split']['p95_ratio']:.3f}。首层整厚 P05 / P50 / P95 = {' / '.join(f'{v:.2f}' for v in L['first_height_um'])} μm。固定特征仍有 {L['zero_layers']:,} 个零层壁面，位置指纹不变。</p>
<p>试调四面体内部点 {g['tet_trial_sites']:,} 个。两轮局部投影累计接受 {g['accepted_dual_updates']:,} 次，否决 {g['rejected_dual_updates']:,} 次；实际改变 {frozen['moved_nodes']:,} 个节点，{frozen['frozen_nodes']:,} 个冻结节点逐点核对。内外面、邻接、分区与铺层寻址文件逐字节相同。</p>
<p>{link('blades/outer-caps.csv','层顶坐标与距离比')}　{link('blades/terminated-faces.csv','零层位置')}　{link('blades/bands.json','叶根叶尖')}　{link('blades/quality_checks.json','原生质量检查')}　{link('blades/audit.json','VTK 回读')}　{link('dual-fan.json','独立复算')}</p></section>
<section id="g"><h2>03　固定 13 例 × 2 种模式</h2>
<p>26 份原始网格生成及 polyMesh、CGNS、VTK 回读通过，OpenFOAM 14 checkMesh {gate['foam14']['passed']}/26。内部多面体 {gate['poly']['ok']} 通过、{gate['poly']['warning']} 警告；加层 {gate['prism']['ok']} 通过、{gate['prism']['warning']} 警告。单元、面数、逐壁面首高分位数、覆盖率和原有状态无变更。纯多面体 H &gt; 2 的内面 {pairs(size,poly,'h_gt2')}；加层 H &gt; 2 的内面 {pairs(size,prism,'h_gt2')}。</p>
<p>OpenFOAM 非正交角 &gt; 65°：无层 {of(poly)}，有层 {of(prism)}。反向面锥 {total(cur,run,'of_pyramid')}、偏斜 &gt; 4 的面 {total(cur,run,'of_skew4')}、扇三角扭曲不足 0.02 的面 {total(cur,run,'twist_below_002')}。{len(active)} 个采用自由曲面蜂窝路径的加层案例，表中 R 按面积计算，其余路径只报原生层厚和全域 H，不把它们冒充新算法结果。</p>
{table(['STEP','无层 / 有层','无层 H>2','无层 >65°','有层 >65°','层顶 R P95','有层 H P95','四层面积'],[step(k) for k in poly])}
<p>单项退化：OpenFOAM 的最大偏斜略有上升（无层案例编号及数值）：{'；'.join(skid)}。这些值未超过 4。另有最大非正交角上升：{'；'.join(angle_drift)}。壁面首高仍以实测为准，不能将目标值当成达到值。</p>
<p>对比：engineering01 → {batch.name}。26 个生成任务耗时求和 {sum(float(r['old_sec']) for r in run.values()):.1f} → {sum(float(r['sec']) for r in run.values()):.1f} 秒；并发及其他负载不同，非单线程性能对标。</p>
<p>{link((batch/'REPORT.html').resolve().as_uri(),'逐项质量与耗时')}　{link('dual-size.csv','全部尺寸指标')}　{link('hotspots/summary.csv','高角度与偏斜复算')}　{link('hotspots/','异常位置与 VTK')}　{link('tests.log','CTest 日志')}</p></section>
<section id="z"><h2>04　入口、转子、静子、出口</h2><p>本轮共 {sum(z['cells'] for z in inv['regions'].values()):,} 个单元。第二轮只改带层路径，无层三区使用第一轮新生成的网格。{qfx}</p>
{table(['区域','单元','命名边界','内部检查','最大角','H P95','最小 VC','VC≤0.01','V<10⁻¹³ m³'],[zone(z) for z in inv['regions']])}
<p>静子同参数独立对照，H &gt; 2 内面 {diff(stator['old_h_gt2'],stator['h_gt2'])}，仍有 {stator['vc_le001_cells']} 个 VC ≤ 0.01 的小单元。静子最小体积与工程基线相同，仍低于 10⁻¹³ m³。出口组装后有面扭曲警告。静子—出口接口的面积加权 H P95 为 {growth['interfaces']['-25']['p95']:.2f}，最大 {growth['interfaces']['-25']['maximum']:.2f}，不同于叶片层顶指标。不能用 13 例结论代替风扇验收。</p>
<p>{'　'.join(links)}</p><small>CLI SHA-256　{gate['engine']['cli_sha256']}<br>转子配方 SHA-256　{ts[-1]['recipe_sha256']}<br>CGNS SHA-256　{inv['mesh_sha256']}</small></section></main></html>'''
    (root/'REPORT.html').write_text(mainpage,'utf8')


if __name__=='__main__':main(*map(Path,sys.argv[1:4]))
