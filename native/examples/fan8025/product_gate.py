"""Reconcile clipped zone FV checks, matched OF14 logs and both file readbacks.
Run after check_ports.sh even on OF failure. No exit-code-only acceptance.
"""
from pathlib import Path
import argparse,hashlib,csv,json,re


def sha(f):
    with f.open('rb') as fp:return hashlib.file_digest(fp,'sha256').hexdigest()


def load(f):return json.loads(f.read_text('utf-8-sig'))


def valid_product(facts, *, generated=False):
    """Require the actual product verdict, not just the legacy native flag."""
    allowed=('ok','warning')
    if facts['pass'] is not True or facts['status'] not in allowed:return False
    if not generated and (facts['product_status']!=facts['status'] or facts['native_status'] not in allowed):return False
    if facts['fv_convention']!='projected-area/signed-pyramids/mean-of-face-centres/v1':return False
    q=facts['criteria']; st=facts['fv_stencil']; sk=facts['fv_skew']; metrics=facts['metrics']
    if any(q[k]!=v for k,v in {'min_face_weight':.05,'skewness_fail':4,'min_volume_ratio':.01,
                               'non_orthogonal_warn':65,'non_orthogonal_fail':90}.items()):return False
    if st['deficient']!=0 or st['direction_tolerance']!=1.e-10 or st['sample']:return False
    if not (0<=st['interior_cells']<=facts['topology']['cells']):return False
    if sk['threshold']!=4 or sk['external_verdict']!='not_evaluated' or sk['pass'] is not True:return False
    if not (metrics['low_weight_faces']==metrics['negative_volumes']==0 and
            metrics['min_face_weight']>=q['min_face_weight'] and metrics['min_cell_volume']>0):return False
    return all(sk[z]['invalid']==0 and sk[z]['over_limit']==0 and 0<=sk[z]['maximum']<=4
               for z in ('internal','boundary'))


def mesh_signatures(poly):
    names=['points','faces','owner','neighbour','boundary']
    if (poly/'meshflowLayers').exists():names.append('meshflowLayers')
    return {k:sha(poly/k) for k in names}


def check(zone,logs,key,name,replies):
    generated=key=='generated'
    facts=load(zone/('product_checks.json' if generated else 'quality_checks.json'));sk=facts['fv_skew']
    result=dict(native=facts['status'],fv_skew=sk,external={},pass_all=False)
    fn=key+'-'+name
    signatures={line[1]:line[0] for row in (logs/(fn+'.sha256')).read_text().splitlines() if (line:=row.split())}  # hashes, paths
    if signatures!=mesh_signatures(zone/'constant/polyMesh'):raise ValueError('different polyMesh in external test')
    if sha(zone/('product_checks.json' if generated else 'quality_checks.json'))!=(logs/(fn+'.quality.sha256')).read_text().split()[0]:
        raise ValueError('stale quality report')
    if generated:
        manifest=load(zone/'manifest.json')
        trace=manifest['stats']['meshing']['backend']
        if trace['skip_optional_repairs'] is not True or trace['fallback'] or manifest['product_status']!=facts['status']:
            raise ValueError('incorrect generated OFF profile')
        signed={Path(a['path'].replace('\\','/')).name:a['sha256'] for a in manifest['artifacts']}
        if any(signed.get(k)!=v for k,v in {**signatures,'product_checks.json':sha(zone/'product_checks.json')}.items()):
            raise ValueError('different generated product')
    result['fv_stencil']=facts['fv_stencil']
    ok=valid_product(facts,generated=generated)
    for limit in [65,80]:
        file=logs/f'{fn}-{limit}.log';log=file.read_text(encoding='utf-8',errors='replace')
        if sha(file)!=(logs/(file.name+'.sha256')).read_text().split()[0]:raise ValueError('invalid log hash')
        if not re.search(r'Version:\s+14\s*$',log,re.M) or not re.search(r'^Exec\s*:\s*checkMesh\b[^\n]*-nonOrthThreshold\s+'+str(limit)+r'\s*$',log,re.M):
            raise ValueError('wrong OpenFOAM version or nonOrthThreshold')
        receipt,=[r for r in replies if r['profile']==key and r['zone']==name and int(r['degrees'])==limit]
        passed=bool(receipt['exit']=='0' and receipt['verdict']=='ok' and re.search(r'^\s*Mesh OK\.\s*$',log,re.M) and
                    re.search(r'^End\s*$',log,re.M) and not re.search(r'Failed \d+ mesh checks?|FOAM FATAL',log))
        bad=re.search(r'(\d+) highly skew faces',log)
        result['external'][limit]=dict(exit=int(receipt['exit']),passed=passed,skew=int(bad[1]) if bad else 0)
        ok=ok and passed and not bad
    result['pass_all']=ok
    return result


def collect(job,logs,off=False):
    zones4=['inlet','rotor','stator','outlet']
    profiles=[('generated',zones4) if off else ('matched',['rotor','stator']),('assembled',zones4)]
    required=sum(len(z) for _,z in profiles)
    q=job/'QFlux';result=dict(verified=False,regions={},missing_or_invalid=[])
    try:
        with (logs/'results.csv').open(encoding='utf-8-sig') as f:replies=list(csv.DictReader(f))
        if len(replies)!=2*required:raise ValueError('incomplete 65/80 receipt set for selected profile')
    except Exception as e:replies=[];result['missing_or_invalid'].append(str(e))
    for key,zones in profiles:
        for zone in zones:
            tag=key+'/'+zone
            path=(q if key=='assembled' else q/key)/zone
            if key=='generated':path=job/('blades' if zone=='rotor' else 'run/'+zone)
            try:result['regions'][tag]=check(path,logs,key,zone,replies)
            except Exception as e:result['missing_or_invalid'].append(tag+': '+str(e))
    try:
        a=load(q/'audit-zones.json');b=load(q/'qflux-readback.json');save=load(q/'qflux-save.json')
        result['readback']=False
        for zone,record in a['zones'].items():
            facts=load(q/zone.removeprefix('fluid_')/'quality_checks.json')['topology']
            if any(record[k]!=facts[k] for k in ('cells','faces','boundary_faces')):raise ValueError('readback counts differ from '+zone)
        if not (a['verified'] and b['verified'] and save['verified'] and b['pid']!=save['pid'] and
                len(b['boundaries'])==54 and len(b['zones'])==len(a['zones'])==4 and len(b['interface_groups'])==len(a['interfaces'])==10 and
                a['mesh_sha256']==b['mesh_sha256']==save['mesh_sha256']==sha(q/'fan8025.cgns') and
                b['qfx_sha256']==save['qfx_sha256']==sha(q/'fan8025.qfx')):raise ValueError('missing or mismatched readbacks')
        result['readback']=True
    except Exception as e:result['missing_or_invalid'].append(str(e))
    result['verified']=not result['missing_or_invalid'] and len(result['regions'])==required and all(v['pass_all'] for v in result['regions'].values())
    return result


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('job',type=Path);ap.add_argument('logs',type=Path);ap.add_argument('report',type=Path)
    ap.add_argument('--off',action='store_true',help='require four original OFF + four assembled zones')
    a=ap.parse_args();result=collect(a.job,a.logs,a.off)
    with a.report.open('x',encoding='utf8') as dest:json.dump(result,dest,indent=2)
    print('Product acceptance:',result['verified'],'invalid:',result['missing_or_invalid'])
    raise SystemExit(0 if result['verified'] else 1)
