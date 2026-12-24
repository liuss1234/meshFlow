"""Build a local, auditable report for the five 8025 recipes, after verify.py."""
import csv
import json
import sys
from html import escape
from pathlib import Path

from run import CASES


def main(root):
    def read(rel):
        return json.loads((root / rel).read_text(encoding='utf-8-sig'))

    def link(rel, label):
        if not (root / rel).exists():
            raise FileNotFoundError(rel)
        return f'<a href="{escape(rel)}">{escape(label)}</a>'

    def picture(rel, alt):
        if not (root / rel).is_file():
            raise FileNotFoundError(rel)
        return f'<a class="plot" href="{rel}"><img src="{rel}" alt="{alt}"></a>'

    result = {k:read(f'{k}/quality_checks.json') for k in CASES}
    audits = {k:read(f'{k}/audit.json') for k in CASES}
    q = result['blades']; m = q['metrics']; t = q['topology']; w = q['wall_layers']
    a = audits['blades']; layers = a['layers']; angles = a['angle_p50_p95_p99_deg']
    c = read('blades/centroid-sensitivity.json'); cg = read('blades/cgns-audit.json')
    manifest = read('blades/manifest.json'); stats = manifest['stats']; meshing = stats['meshing']
    prism = meshing['prism_layers']; total = t['cells']; pol = t['cell_types']['polyhedron']
    assert q['criteria']['non_orthogonal_fail'] == 90 and q['pass'] and len(w) == 14
    assert all(result[k]['pass'] and audits[k]['cells'] == result[k]['topology']['cells'] for k in CASES)
    assert not any(c[key] for key in ('low_weight','over_90','over_4'))
    assert cg['cells'] == total and cg['face_loops'] == t['faces'] and cg['boundary_faces'] == t['boundary_faces']
    assert pol == layers['polyhedral_core'] + layers['transition_cells'] and total == pol + layers['verified_prisms']
    assert layers['checked_common_caps'] == layers['four_layers']
    warnings = sum(a['over_65_by_pair'].values())
    ratios = '，'.join(f'{k}：{v}' for k, v in sorted(a['over_65_by_pair'].items()))
    max_ratio = max(w.values(), key=lambda r:r['max_transition_ratio'])
    names = ['叶轮 · 棱柱 + 多面体','静子 · 对偶对照','叶轮 · 对偶对照','上游 · 对偶对照','下游 · 对偶对照']
    tbl = []
    for k, name in zip(CASES, names):
        v = result[k]; u = v['metrics']; top = v['topology']; audit = audits[k]
        assert not (top['non_closed_cells'] or top['winding_conflict_cells'] or top['orientation_errors'] or u['negative_volumes'])
        tag = '通过，有提示' if v['status']=='warning' else '通过'
        tbl.append(f'''<tr><td>{link(k+"/quality_checks.json",name)}</td><td>{top['cells']:,}</td>
        <td>{top['cell_types'].get('polyhedron',0):,}</td><td>{u['max_non_orthogonality']:.3f}°</td>
        <td>{audit['over_90']}</td><td>{u['min_face_weight']:.5f}</td><td>{u['max_skewness']:.3f}</td>
        <td>{link(k+'/audit.json',tag)}</td></tr>''')
    walls = []
    with (root/'walls.csv').open('w',encoding='utf-8-sig',newline='') as f:
        out=csv.writer(f)
        out.writerow(['patch','full_columns','terminated_triangles','wall_mm2','covered_mm2','coverage_fraction',
                      *[f'{name}_p{p}_um' for name in ('first_height','wall_center_distance') for p in ('05','50','95')],
                      'max_normal_distance_ratio','face_id'])
        for tag, row in sorted(w.items()):
            h=[1e6*x for x in row['first_height_m_p05_p50_p95']]
            d=[1e6*x for x in row['normal_center_distance_m_p05_p50_p95']]
            out.writerow([tag,row['complete_columns'],row['terminated_facets'],1e6*row['wall_area_m2'],
                          1e6*row['full_layer_area_m2'],row['coverage'],*h,*d,row['max_transition_ratio'],row['max_transition_face']])
            walls.append(f'''<tr><td>{tag}</td><td>{row['complete_columns']:,}</td><td>{row['terminated_facets']}</td>
              <td>{row['coverage']:.2%}</td><td>{h[1]:.3f}</td><td>{d[1]:.3f}</td><td>{row['max_transition_ratio']:.2f}</td></tr>''')
    previous = ''
    if all((root/f'{k}-legacy.json').exists() for k in ('rotorL-poly-1.4','statorM-poly')):
        old = [read(k+'-legacy.json') for k in ('rotorL-poly-1.4','statorM-poly')]
        assert all(not data['pass'] and data['criteria']['non_orthogonal_fail']==90 for data in old)
        previous = f'''<p>用同一版 90° 标准回查旧网格，{link('rotorL-poly-1.4-legacy.json','旧叶轮')}、{link('statorM-poly-legacy.json','旧静子')} 均失败。两个无层对照合计：壳面绕向冲突单元 <b>{sum(v['topology']['winding_conflict_cells'] for v in old)} → 0</b>，非正体积 <b>{sum(v['metrics']['negative_volumes'] for v in old)} → 0</b>。重建按共享边传播绕向，用有符号体积选外向；回读不自动翻面。修正绕向后再约束内部点，边界顶点和棱柱不参与平滑。</p>'''
    extras=[]
    for rel,label in [('ui-section.png','Qt 实机截面'),('import.txt','STEP 检查'),('blades.log','划分日志'),('python-checks.log','Python 质量测试'),('../v8025/ctest90.log','原生测试'),('../fan8025-check/interfaces.json','原 CAD 接口面积')]:
        if (root/rel).exists(): extras.append(link(rel,label))
    bf = (root/'blades.log').read_text('utf8',errors='replace').count('BFGS update error2') if (root/'blades.log').exists() else 0
    body = f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>8025 风扇 · 叶轮网格验收</title><style>
*{{box-sizing:border-box}}body{{margin:0;background:#f4f7f8;color:#132e43;font:15px/1.75 'Segoe UI','Microsoft YaHei',sans-serif;font-variant-numeric:tabular-nums}}main{{max-width:1240px;padding:28px 3%;margin:auto}}header{{display:flex;justify-content:space-between;flex-wrap:wrap;gap:8px;font-size:13px;font-weight:600;color:#00686b}}h1{{font-size:clamp(24px,3.5vw,36px);line-height:1.25;margin:18px 0 9px}}h2{{font-size:21px;margin:28px 0 10px}}p{{margin:8px 0 14px}}a{{color:#006a72;text-underline-offset:3px}}a:hover{{color:#954513}}nav{{display:flex;gap:7px 20px;flex-wrap:wrap;margin:14px 0;font-weight:600}}img{{width:100%;display:block}}.plot,.tbl{{display:block;overflow:auto;background:white;border:1px solid #dde6ec;border-radius:7px}}.note{{margin:18px 0;padding:12px 16px;background:#fff3df;color:#62411a;border-left:4px solid #d59a41}}table{{white-space:nowrap;border-collapse:collapse;width:100%;text-align:right}}th,td{{padding:9px 14px;border-bottom:1px solid #e5edf2}}th{{color:#496579;background:#edf3f6;font-size:13px}}td:first-child,th:first-child{{text-align:left}}summary{{cursor:pointer;font-weight:600;margin:12px 0;color:#00686b}}small{{color:#536879;overflow-wrap:anywhere}}@media print{{body{{background:white}}main{{padding:0}}table,img{{break-inside:avoid}}}}
</style><main><header><span>MESHFLOW　 /　8025 风扇　 /　网格验收</span><span>任务 {escape(manifest['job_id'])}</span></header>
<h1>叶轮多面体核心 + 四层棱柱</h1>
<p><b>通过硬性检查，保留提示。</b> 最高非正交角 {m['max_non_orthogonality']:.2f}°，超过 90° 的内面 {a['over_90']} 个。七片叶片的 14 个主曲面上，{layers['full_coverage']:.2%} 的面积长满四层。点击剖面看原图。</p>
<nav>{link('blades/poly.cgns','CGNS 网格')} {link('blades/mesh.vtk','VTK 网格')} {link('blades/critical-faces.csv','重点面坐标')} {link('blades/terminated-faces.csv','未铺满位置')} {link('walls.csv','逐壁面统计')} {link('blades.recipe.json','复现参数')} {link('blades/quality_checks.json','质量报告')}</nav>
{picture('blade-section.png','叶轮 Y = −10.5 mm 真实网格剖切，A 叶身、B 叶根')}
<p>从导出的 polyMesh 与 Y = −10.5 mm 平面求交。蓝色为核心，青色为棱柱，橙色为特征边收口。核心按共享面聚合，并非下图的顶点对偶网格。按真实面数复核：每个核心单元至少有 {min(map(int,a['core_face_count_histogram']))} 个面，最多 {max(map(int,a['core_face_count_histogram']))} 个面；其中 {a['core_face_count_histogram'].get('6',0):,} 个由 6 个面围成。</p>
<h2>组合网格的连接与尺度</h2>
<div class="tbl"><table><tr><th>总单元</th><th>核心多面体</th><th>收口多面体</th><th>棱柱</th><th>四面体</th><th>连通域</th><th>已核对共同顶面</th></tr>
<tr><td>{total:,}</td><td>{layers['polyhedral_core']:,}</td><td>{layers['transition_cells']:,}</td><td>{layers['verified_prisms']:,}</td><td>{stats['polyhedral']['remaining_tets']}</td><td>{t['disconnected_regions']}</td><td>{layers['checked_common_caps']:,}</td></tr></table></div>
<p>全局尺寸 1.4 mm，叶片局部 0.7 mm，最小尺寸 0.12 mm。首层设定 30 μm，增长率 1.2，总厚度 {1e6*prism['requested_thickness_m']:.2f} μm。实测首层法向整厚 P05 / P50 / P95 = {' / '.join(f'{x:.3f}' for x in layers['first_height_um'])} μm。壁面至首层体心的法向距离另列，不能当作 y⁺。</p>
<div class="note"><b>特征边没有铺满。</b> {layers['wall_faces']:,} 个选中壁面三角形中，{layers['zero_layers']:,} 个没有完整棱柱，其中 {layers['bare_faces']} 个直接接核心，其余由收口单元承接。面积按 {layers['full_area_mm2']:,.2f} / {layers['area_mm2']:,.2f} mm² 计算，不把收口当作完整层。外层棱柱到多面体的法向体心距比最大 {max_ratio['max_transition_ratio']:.2f}（面 #{max_ratio['max_transition_face']}），后续宜缓和局部尺寸跳变。</div>
<details><summary>展开 14 个主曲面 · 距离单位 μm</summary><div class="tbl"><table><tr><th>面组</th><th>完整列</th><th>终止面</th><th>面积覆盖</th><th>首层厚 P50</th><th>体心距 P50</th><th>最大过渡比</th></tr>{''.join(walls)}</table></div></details>
<h2>同一网格，两种单元中心复算</h2>
<div class="tbl"><table><tr><th>定义</th><th>最大非正交角</th><th>&gt;70°</th><th>&gt;90°</th><th>最小面权重</th><th>权重 &lt;0.05</th><th>最大偏斜度</th></tr>
<tr><td>{link('blades/audit.json','顶点平均 · 默认')}</td><td>{m['max_non_orthogonality']:.3f}°</td><td>{a['over_70']}</td><td>{a['over_90']}</td><td>{m['min_face_weight']:.6f}</td><td>{m['low_weight_faces']}</td><td>{m['max_skewness']:.4f}</td></tr>
<tr><td>{link('blades/centroid-sensitivity.json','有符号体积重心')}</td><td>{c['angle_deg']:.3f}°</td><td>{c['over_70']}</td><td>{c['over_90']}</td><td>{c['weight']:.6f}</td><td>{c['low_weight']}</td><td>{c['skew']:.4f}</td></tr></table></div>
<p>项目验收：≤90° 可接受，&gt;65° 只提示，70° 是生成目标。默认均值 {m['avg_non_orthogonality']:.2f}°，P95 {angles[1]:.2f}°，P99 {angles[2]:.2f}°。{warnings} 个内面超过 65°（{ratios}）。最大角在 #{a['max_angle_face']}，最低面权重在 #{a['min_weight_face']}。{link('blades/critical-faces.csv','定位表')} 含 0 起算的面号、两侧单元号及毫米坐标。{link('blades/centroid-sensitivity.csv','体积重心复核表')} 单列超过生成目标或违反质量限值的面。</p>
<p>绕向冲突、反向内面、未闭合单元、非正体积均为 0。最小体积 {m['min_cell_volume']:.4e} m³，最小相邻体积比 {m['min_volume_ratio']:.5f}，最大相对闭合残差 {a['max_relative_closure']:.2e}。棱柱最小有符号缩放 Jacobian 为 {q['cell_quality']['prism']['min']:.4f}；一般多面体不套用这一指标。这里的偏斜度是交点偏移 / 中心距，不是 Fluent 等角偏斜度。</p>
<p>VTK 逐列检查真实共享顶面和相反绕向。CGNS 独立检查 {cg['face_loops']:,} 条面环、{cg['signed_face_references']:,} 个带符号单元面引用和 {cg['patches']} 个边界分组。{link('blades/cgns-audit.json','CGNS 核验')} · {link('blades/manifest.json','输出清单与哈希')}。原始日志保留了 {bf} 条 BFGS update error2 输出，以上结论来自成品复查，不代表优化器完全收敛。</p>
<h2>同一 STEP 的分区对照</h2>
<p>原文件含 4 个闭壳，300 个面。下表第一行与第三行是同一个叶轮流体区的两种算法，不能相加；其余四行是不含棱柱的顶点对偶对照。区域名可打开质量详情，结果列可打开独立核验记录。</p>
<div class="tbl"><table><tr><th>区域 / 方案</th><th>总单元</th><th>多面体</th><th>最大角</th><th>&gt;90°</th><th>最小权重</th><th>最大偏斜</th><th>检查</th></tr>{''.join(tbl)}</table></div>
{previous}
<p>无层叶轮和静子的面扭转及相邻体积比仍有提示，静子另有六面体 Jacobian 提示。它们仅用于隔离面向与 CAD 问题，不是组合网格的质量统计。</p>
{picture('dual-section.png','不带边界层的对偶多面体参考截面')}
<div class="note"><b>范围：</b> 这是分区网格验收，不是整机旋转计算。叶轮与静子在 Y = −19 mm 处不能整面直接配对，需要先分割重叠区并处理剩余壁面；尚未验证流量、压升或 y⁺。</div>
<nav>{' '.join(extras)}</nav><small>原 STEP SHA-256　{manifest['input_sha256']}</small></main></html>'''
    (root/'REPORT.html').write_text(body,encoding='utf8')
    print('Report:',root/'REPORT.html')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Do not disable assertions')
    main(Path(sys.argv[1]).resolve())
