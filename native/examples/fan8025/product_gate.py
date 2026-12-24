"""Reconcile clipped zone FV checks, matched OF14 logs and both file readbacks.
Run after check_ports.sh even on OF failure. No exit-code-only acceptance.
"""
from pathlib import Path
import argparse,hashlib,csv,json,re


def sha(f):
    with f.open('rb') as fp:return hashlib.file_digest(fp,'sha256').hexdigest()


def load(f):return json.loads(f.read_text('utf-8-sig'))


def check(zone,logs,key,name,replies):
    facts=load(zone/'quality_checks.json');sk=facts['fv_skew']
    result=dict(native=facts['status'],fv_skew=sk,external={},pass_all=False)
    fn=key+'-'+name
    signatures={line[1]:line[0] for row in (logs/(fn+'.sha256')).read_text().splitlines() if (line:=row.split())}  # hashes, paths
    files=['points','faces','owner','neighbour','boundary']
    if signatures!={k:sha(zone/'constant/polyMesh'/k) for k in files}:raise ValueError('different polyMesh in external test')
    if sk['threshold']!=4 or sk['external_verdict']!='not_evaluated':raise ValueError('unrecognized FV skew profile')
    clean=all(sk[z]['invalid']==0 and sk[z]['over_limit']==0 and 0<=sk[z]['maximum']<=4 for z in ['internal','boundary'])
    ok=bool(facts['pass'] and sk['pass'] and clean)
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


def collect(job,logs):
    q=job/'QFlux';result=dict(verified=False,regions={},missing_or_invalid=[])
    try:
        with (logs/'results.csv').open(encoding='utf-8-sig') as f:replies=list(csv.DictReader(f))
        if len(replies)!=12:raise ValueError('need 2 matched and 4 assembled zones at 65 and 80')
    except Exception as e:replies=[];result['missing_or_invalid'].append(str(e))
    for key,zones in [('matched',['rotor','stator']),('assembled',['inlet','rotor','stator','outlet'])]:
        for zone in zones:
            tag=key+'/'+zone
            try:result['regions'][tag]=check((q if key=='assembled' else q/key)/zone,logs,key,zone,replies)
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
    result['verified']=not result['missing_or_invalid'] and len(result['regions'])==6 and all(v['pass_all'] for v in result['regions'].values())
    return result


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('job',type=Path);ap.add_argument('logs',type=Path);ap.add_argument('report',type=Path)
    a=ap.parse_args();result=collect(a.job,a.logs)
    with a.report.open('x',encoding='utf8') as dest:json.dump(result,dest,indent=2)
    print('Product acceptance:',result['verified'],'invalid:',result['missing_or_invalid'])
    raise SystemExit(0 if result['verified'] else 1)
