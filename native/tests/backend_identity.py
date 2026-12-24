"""Proof of whether an architecture-only change reproduces the exact discrete meshes."""
import argparse,json,sys,hashlib,csv
from pathlib import Path
from backend_matrix import load,digest

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ['old','new','out']:p.add_argument(key,type=Path)
    a=p.parse_args();rows=[]
    for f in sorted(a.new.glob('*/*/mesh/quality_checks.json')):
        dst=f.parent;src=a.old/dst.relative_to(a.new);before=load(src/'quality_checks.json');after=load(f)
        row=dict(case=dst.parent.relative_to(a.new).as_posix(),status=after['status'],old_status=before['status'],same_metrics=int(before['metrics']==after['metrics']),same_layers=int(before.get('wall_layers')==after.get('wall_layers')),same_cad=int(load(src/'manifest.json')['input_sha256']==load(dst/'manifest.json')['input_sha256']))
        for k in ('points','faces','owner','neighbour','boundary','meshflowLayers'):
            def sha(dir):
                path=dir/'constant/polyMesh'/k
                if k=='meshflowLayers' and not path.exists():return None
                return digest(path)
            row[k]=sha(dst);row['same_'+k]=int(row[k]==sha(src))
        row['same']=int(all(row[k] for k in row if k.startswith('same_')) and row['status']==row['old_status']);rows.append(row)
        if not row['same']:print(row['case'],[k for k in row if k.startswith('same_') and not row[k]])
    with a.out.open('x',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,rows[0]);w.writeheader();w.writerows(rows)
    print(sum(r['same'] for r in rows),'identical /',len(rows))
    if len(rows)!=26 or not all(r['same'] for r in rows):raise SystemExit(1)
if __name__=='__main__':main()
