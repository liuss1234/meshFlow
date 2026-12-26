"""Fixed 13 STEP × 2 mode gate. Use a trusted, unmodified STEP kit in a separate directory."""
import argparse, csv, hashlib, html, json, os, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from contextlib import redirect_stdout
from pathlib import Path
import strict_readback


def load(path):
    return json.loads(path.read_text('utf-8-sig'))


def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def name(s):
    if not re.fullmatch('[a-zA-Z0-9_-]+',s):raise argparse.ArgumentTypeError('Use a new ASCII batch name')
    return s


def verify_inputs(kit,exe,items):
    cases={(item['model'],item['mode']) for item in items}
    if len(items)!=26 or {(int(k[:2]),m) for k,m in cases}!={(k,m) for k in range(1,14) for m in ('poly','prism')}:
        raise ValueError('Exactly 13 models in both modes are required')
    for item in items:
        model=kit/'models'/item['model'];mode=item['mode'];r=model/(mode+'.json')
        if digest(model/'fluid.step')!=item['model_sha256'] or digest(r)!=item['recipe_sha256']:
            raise ValueError('STEP or recipe changed: '+str(r))
        recipe=load(r)
        if recipe['units']!='mm' or recipe.get('boundary_layer',{}).get('layers')!=(4 if mode=='prism' else None):
            raise ValueError('units/layer configuration mismatch: '+str(r))
        if mode!='poly':continue
        run=subprocess.run([str(exe),'inspect','fluid.step'],cwd=model,capture_output=True,timeout=90,check=True)
        def signature(text):
            return [s.strip() for s in text.splitlines() if s.strip().startswith(('unit ','faces ','face ','solids ','solid ','bbox '))]
        ref=signature((model/'inspect.txt').read_text('utf-8-sig'))
        if 'solids 1' not in ref or 'unit MM length_unit_m 0.001' not in ref or ref!=signature(run.stdout.decode('utf8','replace')):
            raise ValueError('Recheck CAD selection IDs/areas/centroids/units: '+str(model))


def metrics(folder,item,engine):
    d=folder/item['model']/item['mode'];receipt=load(d/'receipt.json')
    if receipt['engine_sha256']!=engine['cli_sha256'] or any(receipt[k]!=item[k] for k in ('model','mode','recipe_sha256','model_sha256')):
        raise ValueError('receipt fingerprint mismatch')
    if digest(d/'recipe.json')!=item['recipe_sha256'] or digest(d/'fluid.step')!=item['model_sha256']:
        raise ValueError('batch input modified')
    if (d/'audit_error.json').exists():raise ValueError(load(d/'audit_error.json')['error'])
    if receipt.get('run_exit')!=0:raise ValueError('generation failed: '+str(receipt.get('run_exit')))
    if receipt.get('check_exit')!=0:raise ValueError('polyMesh check failed')
    q=load(d/'mesh/quality_checks.json');a=load(d/'audit.json');m=q['metrics'];t=q['topology']
    if not (a['cgns_polyMesh_match'] and a['vtk_counts_and_coordinates'] and a['cells']==t['cells']==receipt['cells']):
        raise ValueError('audit incomplete')
    if q['status']!=receipt['status'] or not q['pass']:raise ValueError('native checks failed')
    boundary=load(d/'recipe.json').get('boundary_layer',{})
    walls={key:q['wall_layers'][key]['first_height_m_p05_p50_p95'] for key in a['layer_wall_patches']}
    if boundary and (not walls or not a['coverage_pct']):raise ValueError('missing prism evidence')
    heights=[v[1]*1000 for v in walls.values() if v and len(v)==3]
    err=sum(t[k] for k in ('non_closed_cells','orientation_errors','winding_conflict_cells','degenerate_faces'))
    if m['negative_volumes'] or err or a['min_volume']<=0:raise ValueError('negative volume or topology error')
    return dict(status=q['status'],audit='ok',cells=t['cells'],faces=t['faces'],sec=receipt['seconds'],
                nonpositive=m['negative_volumes'],unclosed=t['non_closed_cells'],winding=t['winding_conflict_cells'],orientation=t['orientation_errors'],
                max_deg=m['max_non_orthogonality'],warn_faces=a['warning_counts'].get('non_orthogonality',0),fail_faces=m['non_orthogonality_faces_over_limit'],
                max_skew=m['max_skewness'],weight=m['min_face_weight'],twist=m['min_face_twist'],vc_min=a['vc_min'],vc_bad=a['vc_le_001'],
                cover4_pct=a['coverage_pct'],first_target_mm=boundary.get('first_layer_height'),
                first_p50_min_mm=min(heights,default=None),first_p50_max_mm=max(heights,default=None),
                first_m_by_patch=json.dumps(walls,separators=(',',':')),warnings='; '.join(a['warning_counts']),
                poly=t['cell_types'].get('polyhedron',0),prism=t['cell_types'].get('prism',0),min_m3=a['min_volume'])


def parallel_runs(kit,exe,out,ref,jobs,log):
    # Same trusted kit API, same 240 s timeout; subprocesses never share case folders.
    os.environ['MESHFLOW_EXE']=str(exe)
    sys.path.insert(0,str(kit))
    import try_mesh as m
    if m.EXE.resolve()!=exe or m.P.resolve()!=kit:raise ValueError('wrong runner or CLI')
    out.mkdir(parents=True,exist_ok=False)
    lib=exe.with_name('gmsh.dll')
    if not lib.is_file():lib=exe.with_name('libgmsh.dll')
    m.write(out/'engine.json',dict(cli=str(exe),cli_sha256=digest(exe),
                                   gmsh_dll_sha256=digest(lib) if lib.is_file() else None))
    def run(item):
        model,mode=item['model'],item['mode']
        recipe=load(kit/'models'/model/(mode+'.json'))
        return m.run_one(model,mode,recipe,out,timeout=240)
    with redirect_stdout(log),ThreadPoolExecutor(max_workers=jobs) as pool:
        rows=list(pool.map(run,ref))
    m.write(out/'results.json',rows)


def foam14(out,distro):
    script=Path(__file__).with_name('check_foam14.sh').resolve()
    dest=out/'foam14'
    if os.name=='nt':
        prefix=['wsl.exe','-d',distro,'--exec']
        def path(p):
            return subprocess.check_output(prefix+['wslpath','-a',p.as_posix()],encoding='utf8').strip()
    else:
        prefix=[]
        path=str
    return subprocess.run(prefix+['bash',path(script),path(out),path(dest)]).returncode


def report(folder,items,previous,require_foam=False,tag=''):
    suffix='-'+tag if tag else ''
    if tag and any((folder/(k+suffix+ext)).exists() for k,ext in [('gate','.json'),('comparison','.csv'),('REPORT','.html')]):
        raise ValueError('use a fresh report tag')
    engine=load(folder/'engine.json'); rows=[];summary={};failures=[]
    logs=folder/'foam14'/'results.csv'
    external={}
    missing=set()
    if require_foam or logs.exists():
        if logs.exists():
            with logs.open(encoding='utf8',newline='') as f:
                for record in csv.DictReader(f):
                    k=record['model']+'/'+record['mode']
                    if k in external:raise ValueError('duplicate OpenFOAM receipt')
                    if record['verdict']=='missing':missing.add(k)
                    external[k]=strict_readback.verified_external(folder/k,logs.parent,k,record)
        summary['foam14']={'checked':len(external)-len(missing),'passed':sum(external.values()),'missing':len(missing)}
        if len(external)!=26 or missing:failures.append('incomplete OpenFOAM checks')
    for item in items:
        key=item['model']+'/'+item['mode'];d=folder/key
        r=dict(case=key,engine_sha256=engine['cli_sha256'],recipe_sha256=item['recipe_sha256'],model_sha256=item['model_sha256'])
        try:
            r.update(run_exit=load(d/'receipt.json').get('run_exit'),check_exit=load(d/'receipt.json').get('check_exit'))
            r.update(metrics(folder,item,engine))
        except Exception as e:
            r.update(status='failed',audit='failed',error=str(e));failures.append(key)
        try:
            r['product']=strict_readback.verify(d,engine['cli_sha256'])
        except Exception as e:
            r.update(product='failed',product_error=str(e));failures.append(key+': product')
        if 'foam14' in summary:
            r['foam14']='ok' if external.get(key) else 'missing' if key in missing or key not in external else 'failed'
            if not external.get(key):failures.append(key+': OpenFOAM')
        if previous:
            try:
                old=metrics(previous,item,load(previous/'engine.json'))
                r.update({'old_'+k:v for k,v in old.items()})
                if old['status']=='ok' and r['status']!='ok':failures.append(key+': lost clean pass')
                if old['cover4_pct'] is not None and (r.get('cover4_pct') or 0)<old['cover4_pct']-1e-6:failures.append(key+': layer coverage decreased')
                if item['mode']=='prism' and r['audit']=='ok':
                    before=json.loads(old['first_m_by_patch']);after=json.loads(r['first_m_by_patch'])
                    if not before.keys()==after.keys():failures.append(key+': wall patches changed')
                    for patch in before.keys() & after.keys():
                        target=r['first_target_mm']/1000
                        if not after[patch] or not before[patch] or abs(after[patch][1]-target)>abs(before[patch][1]-target)+target*1e-6:
                            failures.append(key+': first height median worsened at '+patch)
                if r.get('vc_bad',0)>old['vc_bad']:failures.append(key+': additional VC outliers')
            except Exception as e:
                r['comparison_error']=str(e);failures.append(key+': invalid comparison')
        rows.append(r)
    for mode in ('poly','prism'):
        batch=[r for r in rows if r['case'].endswith('/'+mode)]
        summary[mode]={s:sum(r['status']==s for r in batch) for s in ['ok','warning','failed']}
        summary[mode].update(generated=sum(r.get('run_exit')==0 for r in batch),audited=sum(r['audit']=='ok' for r in batch))
    summary['product']={v:sum(r['product']==v for r in rows) for v in ('ok','warning','failed')}
    summary.update(failures=failures,engine=engine,baseline=previous.name if previous else None)
    (folder/('gate'+suffix+'.json')).write_text(json.dumps(summary,indent=2,ensure_ascii=False),'utf8')
    with (folder/('comparison'+suffix+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,dict.fromkeys(k for row in rows for k in row));w.writeheader();w.writerows(rows)
    columns={'status':'原生/文件','product':'产品复检','audit':'回读','cells':'单元','max_deg':'最大角 °','warn_faces':'>65°','fail_faces':'>90°',
             'weight':'最小权重','max_skew':'最大偏斜','twist':'最小扭曲','vc_bad':'VC≤0.01','vc_min':'最小 VC',
             'cover4_pct':'完整四层 %','first_p50_min_mm':'首层 P50 下限 mm','first_p50_max_mm':'首层 P50 上限 mm','sec':'划分 s'}
    if 'foam14' in summary:columns['foam14']='OF14 原网格'
    def fmt(v):return '—' if v is None else f'{v:.5g}' if isinstance(v,float) else html.escape(str(v))
    def cell(r,k):
        v,o=r.get(k),r.get('old_'+k);s=fmt(v)
        if previous and 'old_'+k in r and fmt(o)!=s:s=fmt(o)+' → '+s
        return '<td>'+s+'</td>'
    body=''.join('<tr class="'+r['status']+'"><th><a href="'+r['case']+'/run.log">'+r['case']+'</a></th>'+''.join(cell(r,k) for k in columns)+'</tr>' for r in rows)
    page='''<!doctype html><meta charset="utf-8"><title>MeshFlow · 13 例回归</title><style>body{font:14px/1.6 'Microsoft YaHei',sans-serif;color:#18354a;margin:28px}table{border-spacing:0;font-variant-numeric:tabular-nums;font-size:13px}td,th{white-space:nowrap;padding:6px 10px;text-align:right;border-bottom:1px solid #dbe5eb}th{background:#e9f1f5;position:sticky;left:0;text-align:left}thead th{top:0;z-index:1}a{color:#155987}.ok td:nth-child(2){color:#007347}.warning td:nth-child(2){background:#fff1ce}.failed{background:#ffd4d4}</style>'''
    page+=f'<h1>MeshFlow　/　13 例 × 2 模式　{folder.name}</h1><p>旧 → 新；相同值只显示一次。VC 为单元体积与最大邻居体积之比，上限 1。首层列是指定各壁面的 P50 范围。时间受并发负载影响。<br>单击例名看日志。<a href="comparison{suffix}.csv">详细 CSV（含拓扑与各壁面首高）</a> · <a href="gate{suffix}.json">核验记录</a></p>'
    for mode in ('poly','prism'):
        q=summary[mode];page+=f'<p><b>{mode}</b>：生成 {q["generated"]}，独立回读 {q["audited"]}，无警告 {q["ok"]}，有警告 {q["warning"]}，失败 {q["failed"]}。</p>'
    if 'foam14' in summary:page+=f'<p>OpenFOAM 14 原网格 <b>{summary["foam14"]["passed"]}/26</b> 通过，<a href="foam14/results.csv">复核记录</a>（未改写网格）。</p>'
    if failures:page+='<p>需处理：'+html.escape(', '.join(failures))+'</p>'
    page+='<table><thead><tr><th>模型 / 模式</th>'+''.join('<th>'+x+'</th>' for x in columns.values())+'</tr></thead><tbody>'+body+'</tbody></table>'
    (folder/('REPORT'+suffix+'.html')).write_text(page,'utf8');print(summary,flush=True)
    if failures:raise SystemExit(1)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('kit',type=Path);p.add_argument('batch',type=name)
    p.add_argument('--exe',required=True,type=Path);p.add_argument('--compare',type=name);p.add_argument('--collect',action='store_true')
    p.add_argument('--jobs',type=int,choices=range(1,5),default=1,help='independent meshing subprocesses (default: sequential)')
    p.add_argument('--foam14',metavar='DISTRO',help='require all 26 raw meshes to pass Foundation checkMesh 14; WSL distro on Windows')
    p.add_argument('--report-tag',type=name,default=None,help='new filenames for an independent collection, without changing old receipts')
    a=p.parse_args();kit=a.kit.resolve(strict=True);exe=a.exe.resolve(strict=True);out=kit/'runs'/a.batch
    ref=load(kit/'selected.json')['cases'];old=kit/'runs'/a.compare if a.compare else None
    if old and (not (old/'engine.json').exists() or old==out):p.error('use a distinct complete comparison batch')
    if out.exists() and not a.collect:p.error('batch exists: use a fresh name')
    verify_inputs(kit,exe,ref)
    if not a.collect:
        env=dict(os.environ,MESHFLOW_EXE=str(exe))
        if a.jobs>1:
            with (kit/(a.batch+'-run.log')).open('x',encoding='utf8') as log:
                parallel_runs(kit,exe,out,ref,a.jobs,log)
        else:
            with (kit/(a.batch+'-run.log')).open('xb') as log:
                subprocess.run([sys.executable,'-B','-X','utf8','run_selected.py',a.batch,'--timeout','240'],cwd=kit,env=env,stdout=log,stderr=subprocess.STDOUT)
    if load(out/'engine.json')['cli_sha256']!=digest(exe):raise ValueError('wrong executable')
    if not a.collect:
        # Run the kit's independent reader only on this batch, never change old receipts.
        strict_readback.run_batch(out,exe)
        sys.path.insert(0,str(kit));import audit
        for item in ref:
            d=out/item['model']/item['mode']
            if not (d/'receipt.json').exists():continue
            try:record=audit.audit(d);dest='audit.json'
            except Exception as e:record={'error':str(e)};dest='audit_error.json'
            (d/dest).write_text(json.dumps(record,indent=2),'utf8')
    # With --collect an explicit --foam14 can finish a missing validation stage.
    # Do not overwrite partial checks; missing records must keep the batch red.
    rc=0
    if a.foam14 and not (out/'foam14').exists():
        try:rc=foam14(out,a.foam14)
        except (OSError,subprocess.CalledProcessError) as e:
            print('OpenFOAM validation unavailable:',e,file=sys.stderr);rc=2
    report(out,ref,old,bool(a.foam14),a.report_tag or '')
    if rc:raise SystemExit(rc)

if __name__=='__main__':main()
