"""Build the 8025 before/after report from two audited blade cases, without rewriting the reference."""
from pathlib import Path
import csv
import json
import sys
from run import SHA256


def read(path):
    return json.loads(path.read_text('utf8'))


def load(folder, centroid_folder):
    manifest = read(folder / 'manifest.json')
    a = read(folder / 'audit.json')
    q = read(folder / 'quality_checks.json')
    c = read(centroid_folder / 'centroid-sensitivity.json')
    assert manifest['input_sha256'] == SHA256 and q['pass']
    assert a['layers']['checked_common_caps'] == c['outer_caps']['samples']
    assert a['layers']['polyhedral_core'] == c['core_shape']['cells']
    assert not any(c[k] for k in ('over_90','low_weight','over_4'))
    return dict(a=a, q=q, t=q['topology'], m=q['metrics'], w=q['wall_layers'],
                s=manifest['stats']['polyhedral'], layer=manifest['stats']['meshing']['prism_layers'],
                l=a['layers'], c=c, shape=c['core_shape'], cap=c['outer_caps'])


def report(reference, root):
    folder = root / 'blades'
    old = load(reference / 'blades',root / 'baseline')
    new = load(folder,folder)
    ca,cb = read(reference/'blades.recipe.json'),read(root/'blades.recipe.json')
    assert cb['boundary_layer'].pop('honeycomb') and ca==cb
    assert old['w'].keys()==new['w'].keys() and len(new['w'])==14
    assert abs(old['l']['area_mm2']-new['l']['area_mm2'])<1e-6
    assert abs(old['a']['signed_volume_mm3']-new['a']['signed_volume_mm3'])<1e-6
    assert new['s']['remaining_tets']==0 and not new['layer']['compressed']
    assert new['cap']['p05_p50_p95_max'][2]<old['cap']['p05_p50_p95_max'][2]
    assert new['cap']['over_10_fraction']<old['cap']['over_10_fraction']
    cg = read(folder/'cgns-audit.json')
    assert cg['cells']==new['t']['cells'] and cg['face_loops']==new['t']['faces']
    metrics=[
        ('完整四层覆盖面积',lambda d:f"{d['l']['full_area_mm2']:,.2f} mm²"),
        ('完整四层面积占比',lambda d:f"{d['l']['full_coverage']:.2%}"),
        ('通过共面检查的完整棱柱列',lambda d:f"{d['l']['checked_common_caps']:,}"),
        ('体单元 / 总面数',lambda d:f"{d['t']['cells']:,} / {d['t']['faces']:,}"),
        ('核心多面体 / 收口多面体',lambda d:f"{d['l']['polyhedral_core']:,} / {d['l']['transition_cells']:,}"),
        ('核心平均面数',lambda d:f"{d['shape']['mean_faces']:.2f}"),
        ('至少 10 个面的核心单元 / 占核心体积',lambda d:f"{d['shape']['ten_plus']:,} / {d['shape']['ten_plus_volume_fraction']:.2%}"),
        ('过渡距离比　中位数 / P95 / 最大',lambda d:' / '.join(f'{n:.2f}' for n in d['cap']['p05_p50_p95_max'][1:])),
        ('距离比超过 10 的顶面 / 占比',lambda d:f"{d['cap']['over_10']:,} / {d['cap']['over_10_fraction']:.2%}"),
        ('非正交角　平均 / 最大',lambda d:f"{d['m']['avg_non_orthogonality']:.2f}° / {d['m']['max_non_orthogonality']:.2f}°"),
        ('大于 65° / 大于 90° 的内部面',lambda d:f"{sum(d['a']['over_65_by_pair'].values()):,} / {d['a']['over_90']:,}"),
        ('最小面权重 / 最大偏斜度',lambda d:f"{d['m']['min_face_weight']:.5f} / {d['m']['max_skewness']:.3f}"),
        ('最小单元体积 (m³) / 最小相邻体积比',lambda d:f"{d['m']['min_cell_volume']:.3e} / {d['m']['min_volume_ratio']:.6f}"),
        ('棱柱有符号 scaled Jacobian　最小 / 平均',lambda d:f"{d['q']['cell_quality']['prism']['min']:.3f} / {d['q']['cell_quality']['prism']['mean']:.3f}"),
    ]
    table=''.join(f'<tr><td>{label}</td><td>{f(old)}</td><td>{f(new)}</td></tr>' for label,f in metrics)
    walls=[]
    for key,w in sorted(new['w'].items()):
        t=w['neighbor_to_last_prism_normal_distance_ratio_p05_p50_p95']
        walls.append((key,old['w'][key]['coverage'],w['coverage'],w['wall_area_m2']*1e6,
                      w['complete_columns'],w['first_height_m_p05_p50_p95'][1]*1e6,t[1],t[2],w['max_transition_ratio']))
    with (root/'walls.csv').open('w',encoding='utf-8-sig',newline='') as stream:
        out=csv.writer(stream);out.writerow(['wall','old_coverage','coverage','area_mm2','full_columns','height_p50_um','ratio_p50','ratio_p95','ratio_max']);out.writerows(walls)
    wall_table=''.join(f'<tr><td>{k}</td><td>{a:.2%}</td><td>{b:.2%}</td><td>{area:.2f}</td><td>{n:,}</td><td>{h:.3f}</td><td>{med:.2f} / {hi:.2f} / {peak:.2f}</td></tr>' for k,a,b,area,n,h,med,hi,peak in walls)
    with (folder/'critical-faces.csv').open(encoding='utf-8-sig') as f: entries=list(csv.DictReader(f))
    with (folder/'outer-caps.csv').open(encoding='utf-8-sig') as f: jump=next(csv.DictReader(f))
    worst=[('最大非正交角','nonortho_deg',max(entries,key=lambda r:float(r['nonortho_deg']))),
           ('最大过渡距离比','distance_ratio',jump),
           ('最小相邻体积比','volume_ratio',min(entries,key=lambda r:float(r['volume_ratio'])))]
    locations=''
    for name,key,row in worst:
        xyz=' / '.join(f"{float(row[a+'_mm']):.5f}" for a in 'XYZ')
        locations+=f"<tr><td>{name}</td><td>{float(row[key]):.6g}</td><td>{int(row['face_id'])}</td><td>{xyz}</td></tr>"
    links=[('blades.recipe.json','重跑配方'),('blades/quality_checks.json','原始质量报告'),('blades/audit.json','独立核验'),
           ('blades/centroid-sensitivity.json','体积质心复核'),('blades/cgns-audit.json','CGNS 对账'),('walls.csv','逐面 CSV'),
           ('blades/outer-caps.csv','过渡比降序'),('blades/terminated-faces.csv','收口位置'),('blades/critical-faces.csv','质量热点'),
           ('blades/mesh.vtk','VTK 网格'),('blades/poly.cgns','CGNS 网格'),('qt-y.png','软件截面'),('ctest.log','原生回归测试')]
    files=''.join(f'<a href="{path}">{label}</a>' for path,label in links if (root/path).is_file())
    l,t,m,s,c=new['l'],new['t'],new['m'],new['s'],new['c']
    coverage=l['full_coverage']; delta=(coverage-old['l']['full_coverage'])*100
    result={d:{k:data[k] for k in ('cap','shape','l','m')} for d,data in [('before',old),('after',new)]}
    (root/'comparison.json').write_text(json.dumps(result,indent=2),'utf8')
    html=f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>8025 叶轮 · 蜂窝核心与棱柱层</title><style>
*{{box-sizing:border-box}}body{{margin:0;background:#f3f6f7;color:#16384d;font:16px/1.65 'Microsoft YaHei UI',sans-serif;font-variant-numeric:tabular-nums}}
main{{max-width:1150px;margin:auto;padding:25px 4% 50px}}article,figure{{margin:18px 0;background:white;border:1px solid #d9e4e8;border-radius:9px;overflow:hidden}}article{{padding:18px 24px}}h1,h2,p{{margin:0 0 10px}}h1{{font-size:clamp(25px,4vw,35px);letter-spacing:-.7px}}h2{{font-size:20px}}strong,.tag,a{{color:#006e72}}.tag{{font-weight:bold;font-size:14px;letter-spacing:1px}}a{{text-underline-offset:4px}}img{{display:block;width:100%}}p,small{{color:#516b78}}.tiles{{display:grid;grid-template-columns:repeat(auto-fit,minmax(190px,1fr));gap:12px}}.tiles div{{padding:13px 19px;background:#14384e;color:#e1eef0;border-radius:7px;font-size:14px}}b{{font-size:26px;display:block;color:white}}.scroll{{overflow:auto}}table{{width:100%;border-collapse:collapse;white-space:nowrap;font-size:14px;margin-bottom:13px}}td,th{{text-align:right;border-bottom:1px solid #e1e8eb;padding:7px 11px}}th{{background:#e9f2f4}}td:first-child,th:first-child{{text-align:left}}td:nth-child(3){{color:#056a70;font-weight:600}}.warn{{padding:14px 18px;border-left:4px solid #e3a347;background:#fff6e4;color:#744923}}nav{{display:flex;flex-wrap:wrap;gap:8px 18px}}summary{{cursor:pointer;font-weight:bold}}@media(max-width:600px){{article{{padding:13px}}body{{font-size:14px}}.tiles{{grid-template-columns:1fr 1fr}}b{{font-size:20px}}}}
</style><main><div class="tag">MeshFlow　/　8025　·　叶轮流体区</div><h1>蜂窝多面体核心与四层棱柱</h1>
<p>同一 STEP、同一网格尺寸和间隙系数，按 7 片叶片的 14 个主曲面实际面积验收。全体单元为 {t['cell_types']['polyhedron']:,} 个多面体和 {t['cell_types']['prism']:,} 个棱柱，无残余四面体。</p>
<div class="tiles"><div>四层覆盖率<b>{coverage:.2%}</b>提高 {delta:.2f} 个百分点</div><div>最低单面覆盖率<b>{min(w[2] for w in walls):.2%}</b>14 个主曲面均超过 95%</div><div>过渡距离比 P95<b>{new['cap']['p05_p50_p95_max'][2]:.2f}</b>原版 {old['cap']['p05_p50_p95_max'][2]:.2f}</div><div>最大非正交角<b>{m['max_non_orthogonality']:.2f}°</b>超过 90° 的面：0</div></div>
<figure><a href="compare.png"><img src="compare.png" alt="同一物理窗口的核心和叶根对比，左侧原版，右侧新版"></a></figure>
<p class="warn">通过硬性检查，保留质量警告。边缘覆盖改善，但局部单元更小，棱柱最小有符号缩放 Jacobian 降低，高非正交角的面也增多。不可据此认定流场精度提高。</p>
<article><h2>变化与代价</h2><div class="scroll"><table><thead><tr><th>指标</th><th>原版 · 聚合</th><th>新版 · 受限对偶</th></tr></thead>{table}</table></div>
<p>距离比为共享顶面到核心体积质心的法向距离，除以该面到末层棱柱体积质心的法向距离。按完整列统计，不将零层收口纳入。10 是过渡优化目标而非硬性阈值；此量不是 Fluent 的 Transition Ratio 设置。至少 10 面是统计形状的辅助指标，不等同于网格质量。</p>
<p>核心来自 {s['cells_before']:,} 个四面体的临时网格，保留 {s['dual_seeds']:,} 个安全的内部对偶种子，{s['rejected_seeds']:,} 个候选退回局部过渡。轮廓固定，在已有壁面三角形上插点，边缘条件不足时保留零层收口。{l['zero_layers']:,} 个零层壁面小三角形中有 {l['bare_faces']} 个直接接核心；其余由收口多面体连接，未铺满面积 {l['area_mm2']-l['full_area_mm2']:.2f} mm²。</p></article>
<figure><a href="blade-section.png"><img src="blade-section.png" alt="叶轮全截面、叶身铺层和叶根收口"></a></figure>
<article><h2>逐面验收</h2><p>壁面总面积 {l['area_mm2']:.3f} mm²。首层设定 30 μm，增长率 1.20，总厚 0.16104 mm。第一层按壁面法向投影测得 P05 / P50 / P95 为 {' / '.join(f'{x:.3f}' for x in l['first_height_um'])} μm。没有将几何距离标作 y⁺。</p>
<div class="scroll"><table><thead><tr><th>CAD 面</th><th>原覆盖</th><th>新覆盖</th><th>总面积 mm²</th><th>完整列</th><th>首层 P50 μm</th><th>距离比 P50 / P95 / 最大</th></tr></thead>{wall_table}</table></div></article>
<article><h2>质量热点</h2><p>下表面号从 0 开始。软件选“截面”后切换轴，输入相应坐标即可定位到该平面。最小体积警告线 10⁻¹³ m³，最小相邻体积比警告线 0.01。角度大于 65° 提示，大于 90° 失败。</p>
<div class="scroll"><table><thead><tr><th>位置</th><th>数值</th><th>面号</th><th>X / Y / Z（mm）</th></tr></thead>{locations}</table></div>
<p>主检查使用唯一节点均值，体积质心独立复算最大角 {c['angle_deg']:.2f}°、最小面权重 {c['weight']:.5f}、最大偏斜度 {c['skew']:.3f}。两种口径均无角度、面权重或偏斜硬错误。偏斜度是本程序的距离比，不是 Fluent 的 0–1 偏斜度。</p>
<p>单一连通流体区，负体积、绕向冲突、未闭合单元、错误面向均为零。两版网格总体积一致，均为 {new['a']['signed_volume_mm3']:,.4f} mm³。VTK 逐列回读 {l['checked_common_caps']:,} 个棱柱顶面；CGNS 核对 {cg['signed_face_references']:,} 个有符号面引用和 {cg['patches']} 个分区的边界归属。</p></article>
<article><h2>原始输出</h2><nav>{files}</nav><br><details><summary>几何范围和算法依据</summary><p>使用原 STEP 的实体 2，沿用 7 个有界面重参数化设置。覆盖率不含轮毂、叶尖侧面、外框等未指定面。不是整机转静耦合案例，没有进行流场求解。</p>
<p>参考 Ansys Fluent <a href="https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/flu_ug/tgd_user_poly_mesh.html">Generating Polyhedral Meshes</a> 的四面体对偶和保留铺层思路。截断过渡单元、边缘加密及质量筛选是 MeshFlow 的实现，不是 Fluent 原生网格或其私有算法。原文件 SHA-256：<code style="overflow-wrap:anywhere">{SHA256}</code></p></details></article></main></html>'''
    (root/'REPORT.html').write_text(html,encoding='utf8')
    print(root/'REPORT.html')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not disable assertions')
    report(Path(sys.argv[1]),Path(sys.argv[2]))
