"""Compare the two 8025 --graded runs with identical inputs and sizes."""
import sys
from pathlib import Path
from graded_report import MAIN, TIPS, load, figures


def report(root,old,new):
    g,h=load(root/'wall-stats.json')
    a,b=[load(f/'audit.json') for f in (old,new)]
    q,r=[load(f/'quality_checks.json') for f in (old,new)]
    u,v=[load(f/'manifest.json') for f in (old,new)]
    c,d=[load(f/'centroid-sensitivity.json') for f in (root/'baseline',new)]
    l,m=[load(f/'bands.json') for f in (old,new)]
    cg=load(new/'cgns-audit.json');probe=load(root/'gap-probe.json')[-1]
    assert load(old/'recipe.json')==load(new/'recipe.json') and u['input_sha256']==v['input_sha256']
    assert g['zero_signature']==h['zero_signature'] and a['layers']['zero_layers']==b['layers']['zero_layers']
    assert r['pass'] and cg['cells']==b['cells'] and probe['tip_levels']==probe['casing_levels']==4
    assert all(h['by_face'][str(i)]['four']>.95 for i in MAIN+TIPS)
    A,B=c['cap_area'],d['cap_area'];f=B['fitted'];layers=b['layers']
    assert layers['checked_common_caps']==B['all']['contacts'] and layers['fitted_columns']==f['contacts']
    assert f['over_65']==0 and B['polygon']['hot_fraction']<A['polygon']['hot_fraction']
    assert B['all']['over_65']<A['all']['over_65'] and d['core_over_65']<=c['core_over_65']
    assert not m['all']['vc_le_001'] and not m['all']['jump_neighbours']
    def group(info,k='全部所选'):return info['groups'][k]
    for case in (g,h):
        parts=[group(case,k) for k in ('叶片主曲面','叶尖端面','叶尖小圆角')]
        area=sum(i['area'] for i in parts)
        combined={key:sum(t['area']*t[key] for t in parts)/area for key in ('four','polygon')}
        combined['hist']={'3':sum(t['hist'].get('3',0) for t in parts)}
        case['groups']={'叶片合计 · 35 个所选面':combined,**case['groups']}
    assert group(h,'叶片合计 · 35 个所选面')['four']>.95
    def triangles(info,k='全部所选'):return group(info,k)['hist'].get('3',0)
    def worst(info,ids):return min(info['by_face'][str(i)]['four'] for i in ids)
    def table(head,rows):
        return '<div class="scroll"><table><thead><tr>'+''.join(f'<th>{x}</th>' for x in head)+'</tr></thead><tbody>'+''.join('<tr>'+''.join(f'<td>{c}</td>' for c in row)+'</tr>' for row in rows)+'</tbody></table></div>'
    def compare(rows):
        return table(['指标','上版 · 分面层顶','新版 · 核心适配'],[(title,format(x,spec),format(y,spec)) for title,x,y,spec in rows])
    def image(name,alt):return f'<a class="img" href="{name}.png"><img src="{name}.png" alt="{alt}"></a>'
    def badge(value,title):return f'<div><strong>{value}</strong>{title}</div>'
    def cap(key,title,fmt,group='all'):
        return (title,A[group][key],B[group][key],fmt)
    def metric(key,title,fmt):return title,q['metrics'][key],r['metrics'][key],fmt
    def link(path,title):return f'<a href="{path}">{title}</a>'
    coverage=table(['范围','四层面积 · 前 → 后','多边形面积 · 前 → 后','三角面数 · 前 → 后'],[
        (k,f"{p['four']:.2%} → {t['four']:.2%}",f"{p['polygon']:.2%} → {t['polygon']:.2%}",f'{triangles(g,k):,} → {triangles(h,k):,}')
        for k,p in g['groups'].items() for t in [group(h,k)]])
    wall=table(['CAD 分区','四层面积 · 前 → 后','多边形面积 · 前 → 后','三角面数 · 前 → 后'],[
        (f'face_{i}',f"{p['four']:.3%} → {t['four']:.3%}",f"{p['polygon']:.2%} → {t['polygon']:.2%}",f"{p['hist'].get('3',0):,} → {t['hist'].get('3',0):,}")
        for i in sorted(MAIN+TIPS) for p,t in [(g['by_face'][str(i)],h['by_face'][str(i)])]])
    contact=compare([
        ('整面适配 / 多边形列数',0,f['contacts']/layers['polygon_wall_faces'],'.2%'),
        ('整面适配 / 多边形层顶面积',0,f['area_mm2']/B['polygon']['area_mm2'],'.2%'),
        cap('hot_fraction','多边形层顶 >65° 面积占比','.2%','polygon'),
        cap('hot_fraction','全部层顶 >65° 面积占比','.2%'),
        cap('over_65','全部层顶 >65° 接触面数',','),
        ('14 个主曲面层顶 >65° 接触面数',l['main_caps']['centroid_over_65'],m['main_caps']['centroid_over_65'],','),
        ('14 个主曲面层顶 >65° 接触面占比',l['main_caps']['centroid_over_65']/l['main_caps']['samples'],m['main_caps']['centroid_over_65']/m['main_caps']['samples'],'.2%'),
        ('核心内部 >65° 面数（不含收口）',c['core_over_65'],d['core_over_65'],','),
        cap('p95_deg','层顶非正交角 P95 · 面积加权 / °','.2f'),
        cap('p95_ratio','法向距离比 P95 · 面积加权','.3f'),
        cap('over_10_fraction','法向距离比 >10 面积占比','.2%'),
        ('法向距离比 >10 的接触面数',c['outer_caps']['over_10'],d['outer_caps']['over_10'],','),
        ('法向距离比 P95 · 每面等权',c['outer_caps']['p05_p50_p95_max'][2],d['outer_caps']['p05_p50_p95_max'][2],'.3f'),
        cap('max_ratio','最大法向距离比','.3f')])
    mesh=compare([
        ('体单元总数',a['cells'],b['cells'],','),('总面数',u['stats']['faces'],v['stats']['faces'],','),
        ('核心体积中 ≥10 面单元的占比',a['core_shape']['ten_plus_volume_fraction'],b['core_shape']['ten_plus_volume_fraction'],'.2%'),
        ('多边形底面层单元',a['layers']['polyhedral_layers'],layers['polyhedral_layers'],','),
        ('三角棱柱',a['layers']['verified_prisms'],layers['verified_prisms'],','),
        ('首层整厚中位数 / μm',a['layers']['first_height_um'][1],layers['first_height_um'][1],'.3f'),
        ('>65° 内面 · 顶点均值',l['all']['over_65'],m['all']['over_65'],','),('>65° 内面 · 体积质心',c['over_65'],d['over_65'],','),
        metric('max_non_orthogonality','最大非正交角 · 顶点均值 / °','.3f'),('最大非正交角 · 体积质心 / °',c['angle_deg'],d['angle_deg'],'.3f'),
        metric('avg_non_orthogonality','平均非正交角 · 顶点均值 / °','.3f'),
        ('非正交角 P95 · 顶点均值 / °',a['angle_p50_p95_p99_deg'][1],b['angle_p50_p95_p99_deg'][1],'.2f'),
        metric('min_face_weight','最小面权重','.6f'),metric('max_skewness','最大偏斜度','.4f'),
        ('体积质心最小面权重',c['weight'],d['weight'],'.6f'),('体积质心最大偏斜度',c['skew'],d['skew'],'.4f'),
        metric('min_cell_volume','最小体积 / m³','.5e'),metric('min_volume_ratio','最小相邻体积比','.9f'),
        ('VC ≤ 0.01 单元',l['all']['vc_le_001'],m['all']['vc_le_001'],','),
        ('三角棱柱最小带符号 SJ',q['cell_quality']['prism']['min'],r['cell_quality']['prism']['min'],'.5f'),
        ('总容积 / mm³',a['signed_volume_mm3'],b['signed_volume_mm3'],',.2f')])
    bands=table(['半径区间 / mm','>65° 内面数 · 前 → 后','最小体积 / mm³ · 前 → 后','VC ≤ 0.01 · 前 → 后'],[
        (name,f"{l[k]['over_65']:,} → {m[k]['over_65']:,}",f"{l[k]['vmin_mm3']:.5g} → {m[k]['vmin_mm3']:.5g}",f"{l[k]['vc_le_001']} → {m[k]['vc_le_001']}") for k,name in [('root','叶根 18–22'),('tip','叶尖 33–37.5')]])
    hist='、'.join(f'{n} 边形 {value:,} 个' for n,value in group(h)['hist'].items())
    html=f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>8025 | 核心贴合多边形层顶</title>
    <style>body{{color:#153448;background:#edf3f6;font:16px/1.75 "Microsoft YaHei",sans-serif;margin:0}}main{{max-width:1080px;margin:auto;background:white;padding:3% 4%}}h1{{font-size:clamp(25px,4vw,39px);margin:.25em 0}}h2{{margin:1.7em 0 .6em;border-top:1px solid #dfebef;padding-top:1em}}p{{color:#415c6c}}b,small,summary,strong,a{{color:#006d70}}.scroll{{overflow:auto}}table{{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums;font-size:15px}}td,th{{white-space:nowrap;text-align:right;padding:7px 12px;border-bottom:1px solid #e6eef2}}th{{background:#eff5f6}}td:first-child,th:first-child{{text-align:left}}td:last-child{{color:#00646a}}img{{display:block;width:100%;border:1px solid #e1ebef;margin:18px 0}}nav,.stats{{display:flex;flex-wrap:wrap;gap:10px;margin:20px 0}}nav a{{padding:4px 13px;background:#edf6f7;text-decoration:none;border-radius:4px}}.stats div{{flex:1;min-width:165px;padding:13px 18px;background:#eff8f6;border-top:3px solid #0d8a80;font-size:14px}}strong{{font-size:26px;display:block}}aside{{background:#fff5e6;color:#814421;padding:13px 20px;margin:15px 0}}summary{{cursor:pointer;margin:12px 0}}a:hover{{text-decoration:underline}}</style><main>
    <small>MESHFLOW　/　8025　·　叶轮流体域　/　同尺寸 A/B</small><h1>让核心网格贴合多边形层顶</h1>
    <p>原 STEP 实体 2，39 个所选壁面。两版使用相同的 1.20 / 0.09 mm 全局与最小尺寸，叶片局部 0.70 mm，机壳 0.80 mm；目标首层 0.030 mm × 4 层，增长率 1.20。图均取自最终体网格，点击查看原图。</p>
    <div class="stats">{badge(f"{group(h,'叶片主曲面')['four']:.2%}",'14 个主曲面完整四层面积')}{badge(f"{group(h)['polygon']:.2%}",'所选壁面多边形面积')}{badge(f"{f['contacts']:,}",'核心与层顶整面共形')}{badge(f"−{1-B['all']['hot_fraction']/A['all']['hot_fraction']:.1%}",'层顶 >65° 面积占比相对降幅')}</div>
    <nav><a href="#surface">表面</a><a href="#gap">狭缝与叶根</a><a href="#contact">层顶质量</a><a href="#mesh">全域检查</a><a href="#export">数据</a></nav>
    {image('transition','叶片与核心的等比例截面')}
    <p>左图中，一个层顶对接多个核心单元。右侧紫色单元以完整层顶为底面，向核心侧过渡，不计作第五层。规则区域抬升三角扇的内点；狭长组合在内部对角线上插点，同步分割相交的核心面。整圈邻居通过双中心、体积、偏斜和面权重检查才提交；不合格时保留原有分面或三角棱柱。</p>
    <h2 id="surface">01　最终壁面</h2>{image('walls','叶片局部和机壳展开')}
    <p>所选三角面从 {triangles(g):,} 减至 {triangles(h):,}，减少 {1-triangles(h)/triangles(g):.2%}。新面环：{hist}。剩余三角面包括 {layers['zero_layers']:,} 个零层位置，其余为未能安全合并的完整列。按 CAD 面号与几何坐标核对，零层位置没有变化。</p>
    {coverage}<p>多边形指真实五边及以上的面，比例以实际壁面面积计。最差单个主曲面四层 {worst(h,MAIN):.3%}，最差叶尖端面 {worst(h,TIPS):.3%}。叶尖小圆角合计 {group(h,"叶尖小圆角")["four"]:.2%}，未到 95%；轮毂柱面 21 未选。</p><details><summary>查看 14 个主曲面与 7 个端面</summary>{wall}</details>
    <h2 id="gap">02　叶尖狭缝与叶根</h2>{image('gap','叶尖与叶根对照剖切')}
    <p>在 X = 2.35、Y = −10.5 mm，Z 向间距 {probe['gap']:.4f} mm，叶尖和机壳分别穿过 {probe['tip_levels']} 和 {probe['casing_levels']} 层。这是一条测线，不是全周最小间隙。</p>
    <h2 id="contact">03　层顶到核心</h2>{contact}
    <p>按有符号体积一阶矩算质心。面积占比分母为对应范围内的全部层顶面积；每面等权统计则会随合面改变。法向距离比 = 核心质心到接触面的法向距 / 最外层质心到同一面的法向距，不是相邻体积比。</p>
    <aside>整面适配部分的面积加权角度 P95 为 {f['p95_deg']:.2f}°，距离比 P95 为 {f['p95_ratio']:.2f}。仍有 {v['stats']['polyhedral']['split_columns']:,} 个多边形列保留分面，贡献 {B['split']['over_65']:,} 个超过 65° 的接触面。高角尾部和距离比并非每个指标都变好。</aside>
    <h2 id="mesh">04　全域质量与核验</h2>{mesh}<p>按项目上限 90° 检查通过，仍有 65° 预警和特征边收口。核心新增局部过渡面，不能将高角面减少等同于平均角度同步下降。面权重下限 0.05，偏斜度上限 4。VC 为单元体积 / 最大邻居体积，上限为 1。</p>{bands}
    {image('overview','叶轮剖面与蜂窝多面体核心')}
    <p>实际分为 {layers['polyhedral_core']:,} 核心多面体、{layers['transition_cells']:,} 收口多面体、{layers['polyhedral_layers']:,} 多边形底面层单元、{layers['verified_prisms']:,} 三角棱柱。零四面体。VTK 核验 {layers['checked_common_caps']:,} 个共享层顶的双侧绕向；CGNS 逐面比对 {cg['face_loops']:,} 个面环、{cg['signed_face_references']:,} 条有符号引用、{cg['patches']} 个边界分区。仅验证网格，未拼接转静区、未求解流场。</p>
    <h2 id="export">05　复核数据</h2><nav>{''.join(link(path,name) for path,name in [('blades.recipe.json','配方'),('walls.csv','壁面明细'),('gap-probe.json','狭缝交点'),('wall-stats.json','面积统计'),('blades/quality_checks.json','网格质量'),('blades/bands.json','分区 VC'),('blades/transition-by-wall.csv','厚度和体心壁距'),('blades/outer-caps.csv','层顶逐面数据'),('blades/terminated-faces.csv','零层坐标'),('baseline/centroid-sensitivity.json','旧版质心'),('blades/centroid-sensitivity.json','新版质心'),('blades/audit.json','VTK 核验'),('blades/cgns-audit.json','CGNS 核验'),('blades/poly.cgns','CGNS 网格'),('blades/mesh.vtk','VTK 网格')])}</nav>
    <p>算法参考 <a href="https://doi.org/10.1016/S0045-7825(00)00330-3">Owen 与 Saigal，2001</a> 的局部过渡单元与插点思路；原文讨论六面体到四面体，本项目自行扩展到多边形层顶与多面体核心。不是 Fluent 原生网格或求解精度对标。</p></main></html>'''
    (root/'REPORT.html').write_text(html,'utf8')


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Do not disable assertions')
    root=Path(sys.argv[1]);old=Path(sys.argv[2])/'blades';new=root/'blades'
    if '--report-only' not in sys.argv:
        figures(root,old,new,['上版  /  层顶保留三角分面','新版  /  核心贴合多边形层顶'])
    if '--figures-only' not in sys.argv:report(root,old,new)
