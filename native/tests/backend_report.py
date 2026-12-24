"""Summarize the backend matrix without treating unsupported, partial or failed cases as passed."""
import argparse,csv,collections,html,math,re,sys,json
from pathlib import Path
from statistics import median
from backend_matrix import load,save,digest


def esc(x):return html.escape(str(x))
def records(f):
    if not f.is_file():return []
    with f.open(encoding='utf-8-sig') as stream:return list(csv.DictReader(stream))


def write(f,rows):
    with f.open('w',encoding='utf-8-sig',newline='') as stream:
        w=csv.DictWriter(stream,list(dict.fromkeys(k for r in rows for k in r)));w.writeheader();w.writerows(rows)


def oflog(p):
    if not p.exists():return {}
    log=p.read_text('utf8','replace')
    def num(rx,default=None):
        m=re.search(rx,log);return float(m[1]) if m else default
    return dict(of_status='ok' if 'Mesh OK.' in log and 'Failed ' not in log and re.search(r'^End\s*$',log,re.M) else 'failed',of_max=num(r'non-orthogonality Max: ([\d.eE+-]+)'),of_skew=num(r'Max skewness = ([\d.eE+-]+)'),of65=num(r'65 degrees\) faces: (\d+)',0),of_log=str(p))


def classify(root,job):
    code=job['profile'];case=job['model'];mode=job['mode'];tag=f'{code}-{case}-{mode}';s=job.copy();s.update(source=s['status'],case=case+'/'+mode)
    if job['status']=='unsupported':return s
    path=Path(job['path']);m=path/'mesh';s['status']='pending'
    if not (path/'receipt.json').exists():return s
    s.update(load(path/'receipt.json'));s['profile']=code;s['path']=str(path)
    for k in ('inspection','rejected'):
        f=root/k/(tag+'.json')
        if f.is_file():s.update(load(f))
    if s['source']=='auto':log=path.parents[1]/'foam14'/f'{case}-{mode}.log'
    else:log=root/'foam14'/(tag+'.log')
    s.update(oflog(log))
    if log.is_file():
        entries=[r for r in records(log.with_name('results.csv')) if r.get('profile',code)==code and r['model']==case and r['mode']==mode]
        if len(entries)!=1 or entries[0]['exit']!='0' or entries[0]['verdict']!='ok':s['of_status']='failed'
    if (m/'manifest.json').is_file() and (m/'quality_checks.json').is_file():
        mani=load(m/'manifest.json');q=load(m/'quality_checks.json');t=q['topology'];v=q['metrics'];b=mani['stats']['meshing']['backend']
        s.update({k:b.get(k) for k in ('surface','volume','dual','optimizer','parent_tets','parent_sha256','skin_sha256','skin_triangles','fallback')})
        s.update(cells=t['cells'],faces=t['faces'],negative=v['negative_volumes'],unclosed=t['non_closed_cells'],orientation=t['orientation_errors'],winding=t['winding_conflict_cells'],native=q['status'],polyhedra=t['cell_types'].get('polyhedron',0),weight=v['min_face_weight'],angle=v['max_non_orthogonality'],skew=v['max_skewness'],min_v=v['min_cell_volume'],frozen_verified=b.get('fill',{}).get('frozen_verified'))
        if not q['pass']:
            s['status']='failed';s['reason']='; '.join(str(x['check'])+'='+format(x['value'],'.6g') for x in q['violations'] if x['severity']=='error')
        if s['source']!='auto' and s['run_exit']==0 and s['status'] not in ['ok','warning']:s['reason']='backend trace verification failed: '+str(s.get('reason'))
        if code in 'DE' and not b.get('foam',{}).get('check_ok'):s['status']='failed';s['reason']='missing polyDualMesh evidence'
        if code in 'CE' and not s['frozen_verified']:s['status']='failed';s['reason']='missing frozen volume proof'
        if code=='F' and (b.get('gmsh_version') or not b.get('occ',{}).get('ok')):s['status']='failed';s['reason']='missing standalone OCC evidence'
        if s.get('fallback'):s['status']='failed';s['reason']='engine fallback'
    elif s['status']=='failed' and (m/'backend_failure.json').is_file():s['reason']=load(m/'backend_failure.json')['error'][:1350]
    if s['status']=='failed' and (m/'backend_failure.json').is_file():
        error=load(m/'backend_failure.json')['error']
        try:
            data=json.loads(error[error.index('{'):]);source=data.get('check_log_tail','');lines=[line.strip() for line in source.splitlines() if '***' in line or 'Failed ' in line]
            s['reason']=' · '.join(lines) or data.get('error',error)[:320]
            if source:
                s['producer_check']='failed' if not data.get('check_ok') else 'ok'
                s['producer_check_tail']=source
        except (ValueError,TypeError):s['reason']=error[:320]
    if s.get('audit_error'):s['reason']=str(s.get('reason') or '')+'; audit: '+s['audit_error']
    return s


def size(r,key,prec=2):
    x=r.get(key)
    if x is None:return '—'
    if isinstance(x,(float,int)):return f'{x:,.{prec}f}'
    return esc(x)


def pairs(root,rows):
    index={(r['profile'],r['case']):r for r in rows};compare=[];fv=[]
    for r in rows:
        profile=r['profile'];case=r['case'];mode=r['mode']
        if r['status']=='unsupported':continue
        ref=index['B' if mode=='poly' else 'A',case]
        if profile in 'DE':ref=index[('A' if profile=='D' else 'C'),case]
        if profile!='F' and r.get('skin_sha256') and ref.get('skin_sha256'):r['same_surface']=int(r['skin_sha256']==ref['skin_sha256'])
        if profile in 'DE' and ref.get('parent_sha256') and r.get('parent_sha256'):r['same_parent']=int(r['parent_sha256']==ref['parent_sha256'])
        r['reference']=ref['profile']
        if ref is r:continue
        if r.get('cells') and ref.get('cells'):
            r['cells_ratio']=r['cells']/ref['cells'];r['within20pct']=int(.8<=r['cells_ratio']<=1.2)
            for k in ['cells','faces','max_fv_angle','max_fv_skew','fv_nonortho65','fv_over80','vc_bad','h_p95','shared_area_pct','fitted_columns','r_area_p95','E_p95','cover4']:
                if r.get(k) is not None and ref.get(k) is not None:r['delta_'+k]=r[k]-ref[k]
        if mode!='prism' or not r.get('fitted_columns'):continue
        def wall(a):return {u['wall_sha256']:u for u in records(root/'inspection'/a['profile']/a['model']/mode/'linear.csv')}
        old=wall(ref);new=wall(r);both=old.keys()&new.keys();r.update(paired_cols=len(both),missing_old=len(old)-len(both),extra_new=len(new)-len(both))
        for key in sorted(both):
            a=old[key];b=new[key];e=float(b['E'])-float(a['E'])
            fv.append(dict(case=case,profile=profile,reference=ref['profile'],wall=key,old_top=a['top'],new_top=b['top'],old_E=a['E'],new_E=b['E'],delta_E=e,old_core=a['core_E_max'],new_core=b['core_E_max'],old_pieces=a['pieces'],new_pieces=b['pieces'],core_ids=b['core_ids'],x=b['x_mm'],y=b['y_mm'],z=b['z_mm']))
        r['worse_001']=sum(float(new[x]['E'])-float(old[x]['E'])>.01 for x in both)
    write(root/'fv-paired.csv',fv)


def table(header,rows):
    return '<div class="grid"><table><thead><tr>'+''.join('<th>'+x+'</th>' for x in header)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+str(x)+'</td>' for x in row)+'</tr>' for row in rows)+'</tbody></table></div>'


def link(path,label):return '<a href="'+esc(Path(path).resolve().as_uri())+'">'+esc(label)+'</a>'


def status(u):
    return '<b class="'+esc(u)+'">'+{'warning':'警告','ok':'通过','failed':'失败','timeout':'超时','pending':'待验','error':'错误','unsupported':'不适用'}.get(u,'—')+'</b>'


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('matrix',type=Path);p.add_argument('base',type=Path);p.add_argument('fan',type=Path);p.add_argument('report',type=Path);a=p.parse_args();root=a.matrix;out=a.report.parent
    # The HTML contains reviewed, batch-specific explanations. Reuse the CSV
    # and FV calculations, but never publish those conclusions for another build.
    provider01_html=(digest(root/'inventory.json')=='ccbbaeb4d0858e46560e9ab20a653c3dd8f6bbb0bf257acc2a04a9b37d57c881'
        and (out/'fan-C/inventory.json').is_file() and digest(out/'fan-C/inventory.json')=='600aec6a2714cbaef3635d1b3bb1165823bf33d5269469d157aca72bc5e48358'
        and a.base.name=='provider01' and a.fan.name=='MeshFlow-8025-jointcaps' and out.resolve()==root.resolve().parent)
    rows=[classify(root,j) for j in load(root/'inventory.json')];assert len(rows)==156
    pairs(root,rows);write(root/'cases.csv',rows)
    texts=[];totals=[];summary=[]
    desc={'A':'Delaunay · 自研对偶','B':'Frontal · 自研对偶','C':'独立 Netgen · 自研对偶','D':'Delaunay · OF14 对偶','E':'独立 Netgen · OF14 对偶','F':'Netgen OCC · 自研对偶'}
    for mode in ['poly','prism']:
        for code in 'ABCDEF':
            sub=[s for s in rows if s['profile']==code and s['mode']==mode];f=[s for s in sub if s['status']!='unsupported'];s=collections.Counter(r['status'] for r in sub);num=len(f)
            if not num:continue
            keys=['native','audit','of_status'];data={k:sum(r.get(k)=='ok' for r in f) for k in keys};data.update({k:s[k] for k in ['ok','warning','failed','timeout','pending','unsupported','error']});data.update(outputs=sum('native' in r for r in f),cli_check=sum(r.get('check_exit')==0 for r in f),of_ran=sum('of_status' in r for r in f))
            data.update(same_skin=sum(r.get('same_surface')==1 for r in f),skin_known=sum('same_surface' in r for r in f),same_tets=sum(r.get('same_parent')==1 for r in f),tets_known=sum('same_parent' in r for r in f),accepted=sum(r['status'] in ['ok','warning'] and r.get('audit')=='ok' and r.get('check_exit')==0 and r.get('of_status')=='ok' and r.get('same_parent',1)==1 and r.get('same_surface',1)==1 for r in f))
            summary.append(dict(mode=mode,profile=code,eligible=num,**data));t=f"{data['same_tets']}/{data['tets_known']}" if code in 'DE' else '—'
            totals.append(['无层' if mode=='poly' else '带层',code+' '+desc[code],num,data['outputs'],data['cli_check'],data['audit'],s['ok'],s['warning'],s['failed']+s['error'],s['timeout'],s['pending'],f"{data['of_status']}/{data['of_ran']}",f"{data['same_skin']}/{data['skin_known']}" if code!='F' else '独立',t])
    save(root/'totals.json',summary)
    if not provider01_html:
        print('Wrote cases.csv, fv-paired.csv and totals.json only. Reviewed HTML is specific to provider01.')
        return
    text='''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>MeshFlow · 独立后端实测</title><style>
    *{box-sizing:border-box} body{margin:0;background:#edf3f4;color:#15354a;font:15px/1.7 'Microsoft YaHei',sans-serif}header{background:#133448;color:#fff;padding:30px 4%;border-bottom:6px solid #1eb6a0}main{max-width:1550px;margin:auto;padding:20px 3%}h1{line-height:1.3;margin:6px 0}h2{margin:22px 0 8px}section{background:#fff;padding:20px 24px;margin:20px auto;border-radius:6px}a,.ok{color:#007c70}.warning,.timeout{color:#a95a05}.failed,.error{color:#ba3545}aside{background:#fff6e6;border-left:4px solid #d4901a;padding:12px} .grid{overflow:auto;max-height:65vh}table{border-collapse:collapse;white-space:nowrap;width:100%;font-size:13px;font-variant-numeric:tabular-nums}th{position:sticky;top:0;background:#234960;color:white}td,th{padding:7px 10px;text-align:right}td:first-child,th:first-child{text-align:left}tr:nth-child(even){background:#f1f5f7}summary{cursor:pointer;font-weight:bold;padding:8px}img{max-width:100%;display:block}nav a{margin-right:18px}small{color:#577}td:last-child{max-width:480px;white-space:normal;overflow-wrap:anywhere}code{font-size:14px}</style>
    <header>MESHFLOW　/　PROVIDER 01　·　2026-12-21<h1>同一几何，分开比较填芯和对偶</h1>固定 13 个 STEP · 26 组默认回归 · 六种候选组合 · 8025 四区</header><main><nav><a href="#matrix">后端矩阵</a><a href="#fan">风扇对比</a><a href="#cases">逐例数据</a><a href="#linear">线性场</a><a href="#proof">复现</a></nav>'''
    text+=f'''<section><h2>默认路径没有改变</h2><p>建议保持 <b>auto</b>。独立 Netgen 提高了叶片共面面积率，但在转子保留了 3 个四面体且面权重不合格，未替换原方案。原配方默认网格和 jointcaps 的点、面、owner/neighbour、边界、已有层记录及质量数据 26/26 相同。原生 13 组无警告、13 组警告；独立回读与 OF14 均 26/26。56 个 &gt;80° 核心内面仍在，05 带层 48、04 带层 5、09 无层 3。不能用换后端的结果冲抵。</p>
    {link(a.base/'REPORT.html','默认配方 26 组回归')}　{link(a.fan/'REPORT.html','8025 基线、13 例逐项前后对比')}　{link(out/'identical.csv','逐文件一致性')}　{link(out/'ui-tests.log','GUI 与全套单测')}　{link(out/'extreme.csv','56 个面定位')}</section>'''
    text+='<section id="matrix"><h2>生成、回读、质量与求解器网格检查</h2>'+table(['模式','填芯 → 对偶','适用','已出网格','CLI 通过','独立通过','无警告','警告','失败','超时','待跑','OF 通过/已查','同表面/可验','同母网格/可验'],totals)
    text+='''<p>无层 B、自由曲面带层 A 取自同一冻结构建的默认运行。适用共 102 个组合，21 个复用默认结果，81 个单独运行；另 54 项不支持。5 个专用铺层案例保留原路径，D/E 不碰已铺层网格，F 不接受冻结层顶。未导出最终网格的 OF14 生成器拒收项不列入末端 OF 分母，保留生成器诊断。已出网格包含写出文件后质量失败的诊断样本；独立通过指三格式审计，不能抵消原生质量失败。OF 是最终网格独立检查，不是内置优化器。</p>
    <aside>A/B/C 对照同一三角表面或层顶，只有三角坐标与标签哈希相等才算同表面。D 对 A、E 对 C 还比较母网格点坐标和四面体连接；未生成清单不计作可验。F 从 BREP 独立生成，不能当作同表面。对照不自动换引擎。单元量差超 ±20% 的行不得当成等预算对比，完整比值在 CSV。</aside></section>'''
    counts=collections.Counter(r['status'] for r in rows)
    text+='<p>适用 102 项：无警告 %d、原生警告 %d、失败 %d、生成超时 %d。87 项实际输出成品或诊断网格，86 项通过三格式回读，84 项通过成品 OF14，81 项同时通过 CLI、独立回读和 OF14 且无原生失败（包含警告）。失败中包含产物已写出但原生拒收、前置外部检查未通过和 CAD 面匹配不唯一。C 的 13 号针尖无层案例虽为原生警告，OF14 有 1 个面偏斜 4.184 仍不合格。C 的 03 无层存在朝向错误；C 或 B 的 09 带层面权重低，不替换默认。D、E 的拒收主要因对偶后面锥反向，F 的 08、09 拒绝猜测中心与面积不唯一的面。详见下表和原始日志。</p>'%(counts['ok'],counts['warning'],counts['failed']+counts['error'],counts['timeout'])
    text+='<section><h2>冻结同一层顶后，坏面去了哪里？</h2>'
    region=records(root/'zones/regions.csv');rtable=[]
    for name in sorted(set(x['case'] for x in region if x['case'].endswith('/prism'))):
        for prof in 'ABC':
            u=next((x for x in region if x['case']==name and x['profile']==prof),None)
            if u and not u.get('missing'):rtable.append([name,prof]+[u[k] for k in ['all80','shared_cols','split_cols','split_bad','shared_65','split_65','cap65','back65','rim65']])
    if rtable:
        text+='<p>独立 Netgen 在 04、05 带层样本中将 &gt;80° 面从 5、48 分别降到 0，但两个样本的共享顶面面积率均下降。06 弯管反而有更多完整顶面，R 面积 P95 却提高。09 机翼两种显式替换的带层结果均被拒收。05 高角层顶由 578 增至 830，说明局部退化不能靠总数掩盖。各组共用相同输入三角面壳，成品多边形分组未必一致，对比这 8 例的 38 个指定壁面，B/C 相对 A 的完整覆盖率差均小于 0.00025 个百分点。首高 P50 降幅最大的是 12 号燃烧室 face_4：A 为 0.13000 mm，B 为 0.12736 mm，C 为 0.12802 mm。下表含失败样本用于定位；面号不能跨拓扑使用。</p>'
        text+=table(['工况','路径','>80°','整面柱','分片柱','高角分片柱','整面 >65°','分片 >65°','全部层顶 >65°','核心 >65°','收口 >65°'],rtable)
        text+='　'.join(link(root/'zones'/f,l) for f,l in [('walls.csv','逐壁面核对'),('extremes.csv','严重面与邻域'),('paired.csv','极端物理面环匹配'),('split_contacts.csv','高角层顶坐标')])
    text+='</section>'
    for img in ('06-sbend','05-obstacle'):
        if (root/(img+'.png')).exists(): text+='<details><summary>'+img+' · 同位置剖面</summary><img src="matrix/'+img+'.png"></details>'
    text+='<section id="fan"><h2>8025 / 实际四区及静子检查</h2>'
    fd=out/'fan-C/verified-C';trial=load(fd/'data.json') if (fd/'data.json').is_file() else {};fanrows=[];fans=[];basegrowth=load(a.fan/'QFlux/growth.json')
    for z in ['inlet','blades','stator','outlet']:
        mode='prism' if z=='blades' else 'poly';sub=out/'fan-C/C'/('8025-'+z)/mode;old=a.fan/('blades' if z=='blades' else 'run/'+z);before=load(old/'quality_checks.json');new=sub/'mesh';q=load(new/'quality_checks.json') if (new/'quality_checks.json').is_file() else {};v=trial.get(z,{})
        f=oflog(out/'fan-C/foam14'/('C-8025-'+z+'-'+mode+'.log'));receipt=load(sub/'receipt.json') if (sub/'receipt.json').is_file() else {};fans.append(dict(zone=z,**{**receipt,**v,**f}));m=before['metrics'];b=q.get('metrics',{});tag=receipt.get('status','pending')
        fanrows.append([link(sub,z),size(before['topology'],'cells',0),size(q.get('topology',{}),'cells',0),f"{m['min_cell_volume']:.3e}",f"{b['min_cell_volume']:.3e}" if b else '—',size(m,'max_non_orthogonality'),size(b,'max_non_orthogonality'),status(tag),'通过' if v.get('verified') else '未确认',status(f.get('of_status')),size(receipt,'seconds',1)])
    write(root/'fan.csv',fans);text+=table(['分区','默认单元','C 单元','默认最小 m³','C 最小 m³','默认原生角度','C 原生角度','C 原生','C 独立','C OF14','生成秒'],fanrows)
    text+='<p>默认主叶片 14 面完整四层覆盖 97.77%，7,454/11,355 根多边形柱共享整面。默认转子 OF14 仍有 31 张高偏斜面。独立 Netgen 使转子 &gt;65° 面从 8,527 降至 5,762，但 &gt;80° 从 40 增至 61，最大非正交角从 83.96° 增至 85.82°。独立 Netgen 静子最小体积变小，因此不能据此推荐替换。</p>'
    if (fd/'QFlux/growth.json').exists():
        grow=load(fd/'QFlux/growth.json');text+='<p>独立 C 四区 CGNS 已生成并复核。'+link(fd/'QFlux/audit-zones.json','边界与区域复核')+'</p>'
        text+=table(['接口 Y/mm','基线 P95','C P95','基线最大','C 最大'],[[k,size(v,'p95',3),size(grow['interfaces'][k],'p95',3),size(v,'maximum',3),size(grow['interfaces'][k],'maximum',3)] for k,v in basegrowth['interfaces'].items()])
    else:text+='<aside>C 转子未通过，已阻止这组四区导出。没有用默认网格替换失败区域。</aside>'
    if (out/'candidate-caps.json').exists():
        c=trial.get('blades',{});c.update(load(out/'candidate-caps.json'));old=load(a.fan/'rotor-metrics.json')
        text+='<h3>同一份叶片配方｜整面更多，过渡未必更好</h3>'+table(['转子','完整共面','分片柱','分片三角','共面面积 %','R 面积 P95','层顶 H>2','全区 H>2'],[[name,*[size(d,k,n) for k,n in [('fitted_columns',0),('split_columns',0),('split_triangles',0),('shared_area_pct',3),('r_area_p95',3),('h_cap_gt2',0),('h_gt2',0)]]] for name,d in [('默认',old),('C · 拒收',c)]])
        text+='<aside>独立 Netgen 成品中有 3 个残留四面体，不符合转子只保留多面体和棱柱的要求。面 1397511、1282642 权重低于 0.05，最小 0.047623。OF14 两版均有 31 个偏斜 &gt;4 的面。失败版本只用于诊断，未拼装为四区交付件。</aside>'
    if (out/'raw-contact.json').exists():
        v=load(out/'raw-contact.json');text+='<h3>静子极小单元与转静接口｜原始网格，未裁切</h3>'
        text+=table(['方案','静子单元','最小 m³','<10⁻¹³','最小单元号','位置近似 mm','H P95','最大 H','H>2 面积 %','覆盖 mm²'],[[title,size(v[s],'cells',0),f"{v[s]['minimum_m3']:.4e}",v[s]['low_count'],v[s]['min_cell'],', '.join(f'{z:.3f}' for z in v[s]['min_position_mm']),size(v[k],'p95',3),size(v[k],'maximum',3),f"{v[k]['over_2']*100:.3f}",size(v[k],'area_mm2',3)] for title,k,s in [('默认','baseline','baseline_S'),('仅静子 B','B_stator','B_S'),('仅静子 C · 几何试配','C_stator','C_S'),('转静均 C · 拒收','C','C_S')]])
        text+='<p>H 取相邻体积立方根之比，≥1。转静 H 按 Y = −19 mm 两侧多边形相交面积加权；极小位置是单元顶点平均值。原始面和 CGNS 边缘裁切后的最差值可能略有差异，需在同一口径下比较。'+link(out/'raw-contact.json','最坏重叠面积、坐标和两侧单元号')+'</p>'
    if (out/'fan-of/results.csv').exists():
        fanof=[]
        for receipt in records(out/'fan-of/results.csv'):
            if receipt['degrees']!='65':continue
            code,z=receipt['profile'],receipt['zone'];prefix=out/'fan-of'/(code+'-'+z+'-');o=oflog(Path(str(prefix)+'65.log'));l=Path(str(prefix)+'80.log');value=None
            if l.is_file():
                lines=l.read_text('utf8','replace');match=re.search(r'80 degrees\) faces: (\d+)',lines);value=int(match[1]) if match else 0 if 'End' in lines and 'non-orthogonality Max:' in lines else None
            fanof.append([code,link(str(prefix)+'65.log',z),status(receipt['verdict']),size(o,'of65',0),link(l,str(value)) if value is not None else '—',size(o,'of_max',3),size(o,'of_skew',3)])
        text+='<h3>原始 OF14 复核</h3>'+table(['方案','分区','原始 OF14','>65°','>80°','最大非正交角','最大偏斜'],fanof)
    if trial.get('blades',{}).get('coverage_pct'):
        c=trial['blades'];text+=f"<p>C 主曲面四层覆盖 {size(c,'coverage_pct')}%，最差单面 {size(c,'worst_pct')}%，完整共面 {size(c,'fitted_columns',0)} 根，面积率 {size(c,'shared_area_pct')}%。R 为核心体心至层顶的法向距离除以末层体心至层顶的法向距离；H 为相邻体积立方根之比（取大比小）。</p>"
    bpath=out/'stator-B';mixed=bpath/'QFlux/growth.json'
    if (bpath/'stator.json').exists():
        q=load(bpath/'stator.json');text+='<p>补充：只切换静子至 B、其余三区不变。'+link(bpath/'stator.json','静子单元')+f" {q['cells']:,}，最小体积 {q['min_m3']:.4e} m³，最大原生角度 {q['max_angle']:.3f}°。"
        if mixed.exists():
            i=load(mixed)['interfaces']['-19'];text+=f"转静接口 H 面积 P95 {i['p95']:.3f}、最大 {i['maximum']:.3f}（原 1.777、5.711）。"
        text+='</p>'
    elif (bpath/'B/8025-stator/poly/run.log').exists():text+='<p>静子 B 补充试验尚无通过凭证：'+link(bpath/'B/8025-stator/poly/run.log','原始生成记录')+'</p>'
    text+='<p>风扇以完整旧配方四区与 C 逐区对比，B 只补测静子。没有给未测的 B 其他区域打分。D、E 不能对铺层转子作全体对偶；F 不能直接保留层顶和入口出口圆盘场。基线与 C 没有通过后端接口导出相同母网格的证明，不作为同母网格对照。</p>'
    if (bpath/'foam14/results.csv').is_file():text+=link(bpath/'foam14/results.csv','B 静子 OF14')+'　'
    if (out/'fan-C/foam14/results.csv').is_file():text+=link(out/'fan-C/foam14/results.csv','C 各区 OF14')
    if (fd/'QFlux/fan8025.cgns').exists() and (fd/'QFlux/audit-zones.json').exists():text+='　'+link(fd/'QFlux/fan8025.cgns','C 四区 CGNS（对照）')
    for image in ['blades','stator']:
        if (fd/(image+'.png')).is_file():text+=f'<img src="fan-C/verified-C/{image}.png">'
    text+='</section><section id="cases"><h2>逐组结果与回退项</h2><p>角度、偏斜取独立 FV 体心；误差和尺寸分位数基于真实接触。D/E 的变化相对于 A/C，其他行相对默认 B（无层）或 A（带层）。负增量不是对每种指标都更好。点击编号查看目录。缺数据留空，不按 0 统计。</p>'
    text+=link(root/'cases.csv','全部 156 行 · 含失败、指纹、首层实测、VC、几何偏差、原生及增量')+'　'+link(root/'fan.csv','风扇各区')+'　'+link(root/'foam14/results.csv','候选最终 OF14')
    for mode in ('poly','prism'):
        sub=sorted([r for r in rows if r['mode']==mode and r['status']!='unsupported'],key=lambda r:(r['model'],r['profile']));trs=[]
        for r in sub:
            nums=[size(r,k,p) for k,p in [('cells',0),('cells_ratio',2),('max_fv_angle',2),('fv_nonortho65',0),('delta_fv_nonortho65',0),('fv_over80',0),('max_fv_skew',2),('weight',3),('vc_bad',0),('h_p95',2),('shared_area_pct',2),('r_area_p95',2),('cover4',2),('seconds',1),('cli_peak_mib',0)]]
            reason=str(r.get('reason') or r.get('extra_error') or '')
            if r.get('same_parent')==0 or r.get('same_surface')==0:reason='不可配对，哈希不同。'+reason
            trs.append([link(r['path'],r['model'])+' '+r['profile'],status(r['status']),status(r.get('audit')),status(r.get('of_status')),*nums,esc(reason[:150])])
        text+='<h3>'+('无层' if mode=='poly' else '四层')+'</h3>'+table(['案例 / 引擎','原生','审计','OF14','单元','量比','角度','>65','Δ>65','>80','偏斜','权重','VC异常','H95','整面%','R95','覆盖%','秒','MiB','异常 / 原始原因摘要'],trs)
    text+='</section><section id="linear"><h2>同一壁面配对的线性场</h2><p>未校正 Green–Gauss：E=‖G−I‖F/√3。按物理坐标而非单元号配对。ΔE &gt; 0.01 另列，三角层和专用扫掠不混入。绝不把线性检查当成流场验证。</p>'+link(root/'fv-paired.csv','每根配对柱、相邻核心、坐标及误差')
    text+=table(['带层','引擎','整面柱','分片','E50','E95','ΔE95','面心参考 P95','邻核 E95','可配','旧未配','新未配','显著变差'],[[r['model'],r['profile'],*[size(r,k,n) for k,n in [('fitted_columns',0),('split_columns',0),('E_p50',4),('E_p95',4),('delta_E_p95',4),('reference_p95',5),('core_E_max_p95',4),('paired_cols',0),('missing_old',0),('extra_new',0),('worse_001',0)]]] for r in rows if r.get('fitted_columns')])
    text+='</section><section id="proof"><h2>复现与限制</h2><p>固定参数与 CAD 面号。240 秒/30 秒生成与 CLI 回读限时仅针对 STEP，风扇为 1800/180 秒。并发时间不可直接用于性能结论。MiB 为候选主 CLI 峰值，不含子进程与 WSL。独立 OF14 通过不豁免原生失败。未验证真实求解、y+ 或 QFlux 界面再导入。</p>'+'　'.join(link(out/k,v) for k,v in [('native/backends/README.md','上游版本与替换'),('provider01-src.zip','源码快照'),('fan-of/results.csv','风扇 65° / 80° 双检查'),('frozen.json','冻结二进制'),('matrix/inventory.json','矩阵清单'),('matrix/totals.json','计数'),('matrix.log','生成日志'),('inspection.log','导出回读'),('rejected.log','失败复检'),('checkfan.log','四区复检')])+'</section></main></html>'
    a.report.write_text(text,'utf8');print(*totals,sep='\n');print('hash mismatch',[(r['case'],r['profile']) for r in rows if r.get('same_parent')==0 or r.get('same_surface')==0]);print('diagnostic errors',[(r['case'],r['profile'],r.get('extra_error') or r.get('audit_error')) for r in rows if r.get('extra_error') or r.get('audit_error')])
if __name__=='__main__':main()
