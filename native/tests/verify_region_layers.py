"""Compare a one-region mesh to its representation in a multi-region case.

Usage: python verify_region_layers.py EXE SINGLE/constant/polyMesh
       MULTI/regions/wing/constant/polyMesh OUTPUT_DIRECTORY
Requires identical inputs and boundary labels, not identical face numbering.
"""
from pathlib import Path
import argparse
import collections
import hashlib
import json
import re
import subprocess


def read(path):
    data = path.read_text(encoding='ascii')
    match = re.search(r'\n\s*(\d+)\s*\n\s*\(\s*\n', data)
    if not match:
        raise ValueError(f'{path}: no OpenFOAM list')
    rows = data[match.end():].splitlines()[:int(match[1])]
    if len(rows) != int(match[1]):
        raise ValueError(f'{path}: truncated')
    return rows


def oriented(loop):
    i = loop.index(min(loop))
    return tuple(loop[i:] + loop[:i])


def inspect(exe, path, log):
    with log.open('xb') as output:
        subprocess.run([exe, 'check', path, '--product'], stdout=output,
                       stderr=subprocess.STDOUT, check=True, timeout=180)
    files = {f: hashlib.sha256((path/f).read_bytes()).hexdigest()
             for f in ('points', 'owner', 'neighbour', 'faces', 'boundary', 'meshflowLayers')}
    points = read(path/'points')
    faces = []
    for line in read(path/'faces'):
        size, *nodes = map(int, re.findall(r'\d+', line))
        if len(nodes) != size:
            raise ValueError('bad face')
        faces.append(oriented(nodes))
    own, nbr = [list(map(int, read(path/f))) for f in ('owner', 'neighbour')]
    data = (path/'meshflowLayers').read_text('ascii').splitlines()
    version, *counts = data[0].split()
    nf, nc, depth, nw, nt = map(int, counts)
    if version != 'meshflowLayers-v3' or len(faces) != len(own) or nf != len(faces) or len(data) != 1+nw+nt:
        raise ValueError('incomplete v3 layer table')
    stacks = {}
    for record in data[1:1+nw]:
        face, layers, owner, *ring = map(int, record.split())
        if face < len(nbr) or own[face] != owner or faces[face] != oriented(ring):
            raise ValueError('wall not attached to recorded cell')
        if len(ring) >= 5:
            if layers != depth or oriented(ring) in stacks:
                raise ValueError('duplicate or incomplete polygonal stack')
            stacks[oriented(ring)] = (layers, owner)
    if not stacks:
        raise ValueError('no polygonal stacks')
    key = collections.Counter((loop, own[i], nbr[i] if i<len(nbr) else -1) for i, loop in enumerate(faces))
    audit = dict(format=version, faces=nf, cells=nc, layers=depth, walls=nw,
                 stacks=len(stacks), polygon_cells=sum(n for n, _ in stacks.values()),
                 transitions=nt, sha256=files)
    return (points, key, stacks, sorted(map(int, data[1+nw:]))), audit


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ('exe', 'single', 'multi', 'output'):
        p.add_argument(key, type=Path)
    args = p.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    a, first = inspect(args.exe, args.single, args.output/'single.log')
    b, second = inspect(args.exe, args.multi, args.output/'multi.log')
    metrics = dict(single=first, multi=second, matched=a==b,
                   exe_sha256=hashlib.sha256(args.exe.read_bytes()).hexdigest())
    (args.output/'audit.json').write_text(json.dumps(metrics, indent=2), encoding='utf8')
    if not metrics['matched']:
        raise SystemExit('different geometry, oriented adjacency, polygonal stacks or transitions')
    print('Matched:', first['faces'], 'oriented faces;', first['stacks'], 'stacks;',
          first['polygon_cells'], 'polygonal layer cells')


if __name__ == '__main__':
    main()
