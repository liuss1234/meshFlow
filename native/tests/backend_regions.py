"""Reclassify each topology independently. Match only identical position+ring.
When tet sites change, an unmatched ring is NOT proof of an absorbed cell.
"""
import sys,collections,argparse,json,csv,math,gc
from pathlib import Path
from backend_matrix import load
from backend_report import records
from joint_zones import write,classify


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('matrix',type=Path);p.add_argument('out',type=Path);a=p.parse_args();out=a.out;out.mkdir(exist_ok=False)
    groups=[];tops=[];bad=[];maps=[];walls=[];by={}
    for j in load(a.matrix/'inventory.json'):
        g=j['profile'];case=j['model'];mode=j['mode'];key=case+'/'+mode
        if g not in 'ABC' or j['status']=='unsupported':continue
        d=Path(j['path']);folder=a.matrix/'inspection'/g/case/mode;info=folder/'hot.json';rec=dict(profile=g,case=key)
        if not info.is_file():groups.append(dict(**rec,missing=True));continue
        t=load(info);high={int(r['face_id']):r for r in records(folder/f'{case}-{mode}.csv') if float(r['fv_angle_deg'])>65.}
        assert len(high)==int(t['fv_nonortho65']);rec.update(all65=len(high),all80=sum(float(x['fv_angle_deg'])>80 for x in high.values()))
        top=[];ext=[];classify(d/'mesh',high,rec,top,ext)
        assert len(ext)==rec['all80'];groups.append(rec);bad.extend(dict(profile=g,**i) for i in ext);tops.extend(dict(profile=g,**i) for i in top)
        rings={x['ring']:x for x in ext};assert len(rings)==len(ext);by[(key,g)]=rings
        if mode=='prism':
            q=load(d/'mesh/quality_checks.json');r=load(d/'recipe.json');assert r['boundary_layer']['layers']==4
            for name,v in q['wall_layers'].items():
                walls.append(dict(profile=g,case=key,wall=name,columns=v['columns'],complete=v['complete_columns'],coverage=v['coverage'],height=v['first_height_m_p05_p50_p95'],normal_distance=next((u for k,u in v.items() if k.startswith('normal_cent')),None)))
        gc.collect()
    for (key,g),hot in by.items():
        base='A' if key.endswith('/prism') else 'B'
        if g==base:continue
        old=by[key,base]
        for ring in sorted(old.keys()|hot.keys()):
            before=old.get(ring,{});after=hot.get(ring,{})
            result='same_hot_ring' if before and after else ('no_longer_hot_or_retessellated' if before else 'new_hot_or_retessellated')
            maps.append(dict(case=key,profile=g,ref=base,status=result,ring=ring,**{p+k:i.get(k) for p,i in [('old_',before),('new_',after)] for k in ('face_id','owner','neighbour','x_mm','y_mm','z_mm','fv_angle_deg')}))
    for f,values in [('regions',groups),('split_contacts',tops),('extremes',bad),('paired',maps),('walls',walls)]:write(out/(f+'.csv'),values)
    for g in 'ABC':
        rows=[x for x in groups if x['profile']==g and x['case'].endswith('/prism')];print(g,len(rows),{k:sum(r.get(k,0) for r in rows) for k in ['all80','all65','shared_cols','split_cols','cap65','back65','rim65','shared_65','split_65','split_bad']},flush=True)
    idx={(w['case'],w['profile'],w['wall']):w for w in walls}
    for g in 'BC':
        diffs=collections.Counter()
        for (k,h,name),b in idx.items():
            if h!='A':continue
            c=idx.get((k,g,name))
            if not c:diffs['missing']+=1;continue
            diffs['compared']+=1
            for key in ('columns','complete','coverage','height','normal_distance'):
                if b[key]!=c[key]:diffs[key]+=1
        print(g,dict(diffs))
if __name__=='__main__':main()
