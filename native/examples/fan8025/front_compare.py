"""Compare real 8025 fronts. No cell/face ID correspondence across versions.

Inputs are pre-assembly rotor folders, not viewport geometry. This report is
not a product gate; run product_gate.py on the assembled job separately.
"""
import argparse
import csv
import json
from pathlib import Path
from statistics import mean, median


WALLS = {'main': (28,30), 'fillet': (29,31), 'tip': (33,)}


def read(path):
    return json.loads(path.read_text('utf-8-sig'))


def rotor(folder):
    manifest = read(folder/'manifest.json')
    checks = read(folder/'quality_checks.json')
    backend = manifest['stats']['meshing']['backend']
    if backend['fallback'] or not checks['pass']:
        raise ValueError(str(folder)+': failed or fallback rotor')
    meta = manifest['stats']['polyhedral']
    n = meta['polygon_wall_columns']
    if n <= 0 or meta['fitted_columns'] + meta['split_columns'] != n:
        raise ValueError('incomplete polygon column counts')
    summary = dict(source=str(folder), step=manifest['input_sha256'], recipe=manifest['recipe_sha256'],
                   parent=backend['parent_sha256'], off=backend['skip_optional_repairs'],
                   seconds=backend['meshing_seconds'], optimizer=backend['optimizer'],
                   rails=backend.get('front_rails'), sites=backend.get('port_front'),
                   native=checks['status'], topology=checks['topology'], metrics=checks['metrics'],
                   caps=meta, shared_area_pct=100*meta['shared_polygon_area_m2']/meta['polygon_cap_area_m2'],
                   shared_count_pct=100*meta['fitted_columns']/n, coverage={})
    rows=[]
    for band, ids in WALLS.items():
        faces=[]
        for blade in range(7):
            for seed in ids:
                name='face_'+str(seed+blade*10)
                a=checks['wall_layers'][name]
                if a['target_layers'] != 4 or a['wall_area_m2']<=0:
                    raise ValueError('not a measured four-layer wall: '+name)
                r=dict(group=band,blade=blade+1,face=name,area_mm2=a['wall_area_m2']*1e6,
                       full_mm2=a['full_layer_area_m2']*1e6,coverage_pct=100*a['coverage'])
                for label,field,scale in [('height_um','first_height_m',1e6),
                                           ('centre_um','normal_center_distance_m',1e6),
                                           ('R','neighbor_to_last_prism_normal_distance_ratio',1)]:
                    vals=a[field+'_p05_p50_p95']
                    if len(vals)!=3:raise ValueError('missing quantiles for '+name)
                    for q,v in zip(('05','50','95'),vals):r[label+'_p'+q]=scale*v
                r['R_max']=a['max_transition_ratio']
                faces.append(r);rows.append(r)
        summary['coverage'][band]=dict(faces=len(faces),min_pct=min(i['coverage_pct'] for i in faces),
            area_pct=100*sum(i['full_mm2'] for i in faces)/sum(i['area_mm2'] for i in faces),
            mean_face_p50_um=mean(i['height_um_p50'] for i in faces),
            mean_centre_p50_um=mean(i['centre_um_p50'] for i in faces),
            mean_R_p95=mean(i['R_p95'] for i in faces),max_R=max(i['R_max'] for i in faces))
    return summary, rows


def gap(path):
    with path.open(encoding='utf-8-sig', newline='') as fp:rows=list(csv.DictReader(fp))
    if len(rows)!=21 or len(set((r['ray'],r['Y_mm']) for r in rows))!=21:
        raise ValueError('expected all 21 independent rays')
    nums=[int(r['core_cells']) for r in rows]
    return dict(full=sum(int(r['full']) for r in rows), total=len(rows),
                core_cells=[min(nums),median(nums),max(nums)],min_gap_mm=min(float(r['gap_mm']) for r in rows))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for key in ('before','after','out'):ap.add_argument(key,type=Path)
    ap.add_argument('--rays',nargs=2,type=Path)
    a=ap.parse_args();summary={};walls=[]
    for i,(profile,folder) in enumerate([('before',a.before),('after',a.after)]):
        result,rows=rotor(folder)
        if a.rays:result['rays']=gap(a.rays[i])
        summary[profile]=result
        walls.extend(dict(profile=profile,**r) for r in rows)
    for key in ['step','recipe','off','optimizer']:
        if summary['before'][key]!=summary['after'][key]:raise ValueError('different '+key)
    a.out.mkdir(parents=True,exist_ok=False)
    (a.out/'rotor.json').write_text(json.dumps(summary,indent=2,allow_nan=False),'utf8')
    with (a.out/'walls.csv').open('x',newline='',encoding='utf-8-sig') as fp:
        writer=csv.DictWriter(fp,fieldnames=list(walls[0]));writer.writeheader();writer.writerows(walls)
    print('Matched 35 wall patches; coverage area-weighted; heights and R averaged per wall quantile.')


if __name__=='__main__':main()
