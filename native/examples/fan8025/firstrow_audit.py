"""Independently inventory FV outliers on both sides of the final 8025 split.

Input: two assemble.py output trees, not the pre-clip engine exports. Use a
fresh output folder and --probe, or --reuse for existing end-*-*.csv files.
Exit 1 means FV skew >4 survives. Never treat successful CGNS import as a
geometry verdict. Coordinates identify hot locations, not topology lineage.
"""
import argparse
import csv
import json
import re
import subprocess
from collections import Counter
from pathlib import Path


def read(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def write(path, records, fields):
    with path.open('x', encoding='utf-8-sig', newline='') as f:
        out = csv.DictWriter(f, fields)
        out.writeheader()
        out.writerows(records)


def boundary(poly, n, expected):
    labels = {}
    for name, block in re.findall(r'([\w.-]+)\s*\{([^{}]*)\}', (poly/'boundary').read_text('utf-8')):
        start = re.search(r'\bstartFace\s+(\d+);', block)
        count = re.search(r'\bnFaces\s+(\d+);', block)
        if not start or not count:
            continue
        if int(start[1]) != n or name in labels:
            raise ValueError(f'{poly}: ambiguous or non-contiguous patches')
        n += int(count[1])
        labels[name] = range(int(start[1]), n)
    if n != expected:
        raise ValueError(f'{poly}: boundary and inventory disagree')
    return labels


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('old', type=Path)
    p.add_argument('new', type=Path)
    p.add_argument('output', type=Path)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument('--probe', type=Path)
    mode.add_argument('--reuse', action='store_true')
    a = p.parse_args()
    out = a.output
    if a.probe:
        out.mkdir(parents=True, exist_ok=False)
    mats = {'before': a.old, 'after': a.new}
    inventory = {k: json.loads((v/'inventory.json').read_text('utf-8-sig'))['regions'] for k,v in mats.items()}
    if set(inventory['before']) != set(inventory['after']) or len(inventory['after']) != 4:
        raise ValueError('8025: expected four identical region names')
    summary = []
    points = []
    for label in inventory['after']:
        zone = label.removeprefix('fluid_')
        stem = 'end-'+zone
        dirs = {k: root/zone/'constant/polyMesh' for k,root in mats.items()}
        if a.probe:
            subprocess.run([a.probe, dirs['before'], dirs['after'], out/stem], check=True)
        hot = read(out/(stem+'-hot.csv'))
        bands = read(out/(stem+'-zones.csv'))
        for run, mesh in dirs.items():
            r = inventory[run][label]
            labels = boundary(mesh, r['internal_faces'], r['faces'])
            groups = {e['zone']: e for e in bands if e['run'] == run}
            which = [e for e in hot if e['run'] == run]
            total = 0
            for name, count in [('internal', r['internal_faces']), ('boundary', r['faces']-r['internal_faces'])]:
                group = groups[name]
                if int(group['faces']) != count:
                    raise ValueError(f'{zone} {run}: incompatible probe mesh')
                total += int(group['skew4'])
                summary.append(dict(region=label, **group))
            if total != sum(float(e['skew'])>4 for e in which):
                raise ValueError(f'{zone} {run}: inconsistent skew list')
            for e in which:
                face = int(e['id'])
                patch = next((k for k,v in labels.items() if face in v), '')
                if bool(patch) != (e['zone']=='boundary'):
                    raise ValueError(f'{mesh}: invalid hot face {face}')
                key = (label, patch, *(round(float(e[k]),7) for k in ['x_mm','y_mm','z_mm']))
                points.append(dict(region=label,patch=patch,**e,key=key))
    location = Counter((e['run'],e['key']) for e in points)
    for e in points:
        other = 'before' if e['run']=='after' else 'after'
        key = e.pop('key')
        e['same_hot_position'] = int(location[other,key] == location[e['run'],key] == 1)
    write(out/'product-zones.csv',summary,summary[0].keys())
    write(out/'product-hot.csv',points,'region patch run zone id owner neighbour x_mm y_mm z_mm deg skew same_hot_position'.split())
    skew = sum(int(row['skew4']) for row in summary if row['run']=='after')
    print('Final FV skew > 4:',skew,'(internal and split boundary; see product-hot.csv)')
    return int(skew > 0)


if __name__=='__main__':
    raise SystemExit(main())
