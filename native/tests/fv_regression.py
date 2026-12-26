"""Offline FV checks on the 13 x 2 STEP receipts, not a flow solution.

Usage: python fv_regression.py KIT/runs/BATCH NEW_DIRECTORY
Reads the actual ASCII polyMesh files. Vector moments follow OpenFOAM's
projected-area and signed pyramid conventions. The QR experiment follows the
independent 2026-12-26 MeshFlow review (Frobenius-normalized Hessian basis).
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import numpy as np


def dot(a, b):
    return np.einsum('ij,ij->i', a, b)


def summarize(x):
    if not len(x):
        return None, None, None
    return tuple(np.quantile(x, [.5, .95, .99]).tolist())


def reconstruction(centres, faces, owner, neighbour, vol):
    # Each interior neighbour counts once even if contact was triangulated.
    # Boundaries supply an exact Dirichlet sample at each face centroid.
    nc, ni = len(centres), len(neighbour)
    samples = np.vstack([centres, faces[ni:]])
    key = np.r_[owner, neighbour].astype(np.int64) * len(samples)
    key += np.r_[neighbour, np.arange(nc, len(samples)), owner[:ni]]
    row, col = np.divmod(np.unique(key), len(samples))
    deg = np.bincount(row, minlength=nc)
    starts = np.r_[0, deg.cumsum()]
    errors = np.full((nc, 2), np.nan)
    cond = np.full(nc, np.inf)
    heights = np.cbrt(vol)
    for width in np.unique(deg):
        if width < 3:
            continue
        group = np.flatnonzero(deg == width)
        for start in range(0, len(group), 1024):
            cells = group[start:start+1024]
            x = samples[col[starts[cells, None] + np.arange(width)]] - centres[cells, None, :]
            x /= heights[cells, None, None]
            d = np.linalg.norm(x, axis=2, keepdims=True)
            nonzero = (d > 0).all(axis=(1, 2))
            x, d, cells = x[nonzero], d[nonzero], cells[nonzero]
            if not len(cells):
                continue
            terms = np.concatenate([.5*x*x, x*np.roll(x, -1, axis=2)/np.sqrt(2)], axis=2)
            for method, (design, field) in enumerate(((x, terms), (x/d, terms/d))):
                singular = np.linalg.svd(design, compute_uv=False)
                good = singular[:, -1] > 1.e-10*singular[:, 0]
                if not good.any():
                    continue
                relevant = cells[good]
                if method:
                    cond[relevant] = singular[good, 0]/singular[good, -1]
                q, r = np.linalg.qr(design[good], mode='reduced')
                gradients = np.linalg.solve(r, q.transpose(0, 2, 1) @ field[good])
                errors[relevant, method] = np.linalg.norm(gradients, axis=(1, 2))/np.sqrt(6)
    return errors, cond


def measure(folder):
    digest = hashlib.sha256()
    def payload(name):
        data = (folder/name).read_bytes()
        digest.update(data)
        return data.replace(b'\r', b'').split(b'\n(\n', 1)[1].rsplit(b'\n)', 1)[0]
    owner, nbr = [np.fromstring(payload(name), dtype=np.int32, sep=' ') for name in ('owner','neighbour')]
    nc, nf, ni = int(max(owner.max(), nbr.max()))+1, len(owner), len(nbr)
    p = np.fromstring(payload('points').translate(None,b'()'), sep=' ').reshape(-1,3)
    rings = payload('faces')
    digest.update((folder/'boundary').read_bytes())
    count = np.fromiter((int(i) for i in re.findall(rb'(?m)^(\d+)\(',rings)), dtype=np.int64)
    node = np.fromstring(re.sub(rb'\d+\(',b' ',rings).replace(b')',b' '), dtype=np.int32, sep=' ')
    if count.size != nf or count.sum()!=len(node) or count.min()<3:
        raise ValueError('malformed face list')
    start = np.r_[0, count.cumsum()[:-1]]
    face = np.repeat(np.arange(nf),count)
    nxt = np.roll(node,-1)
    nxt[start+count-1] = node[start]
    def total(v):
        return np.add.reduceat(v,start,axis=0)
    mid = total(p[node])/count[:, None]
    a, b = p[node]-mid[face], p[nxt]-mid[face]
    tri = np.cross(a,b)*.5
    area_vec = total(tri)
    area = np.linalg.norm(area_vec,axis=1)
    if area.min()<=0:
        raise ValueError('zero-area face')
    unit = area_vec/area[:,None]
    f = mid + total((a+b)*dot(tri,unit[face])[:,None])/(3*area[:,None])
    del a,b,p,node,nxt,rings,tri,face,mid
    def accumulate(v):
        return np.bincount(owner, weights=v, minlength=nc) - np.bincount(nbr, weights=v[:ni], minlength=nc)
    def assemble(v):
        return np.column_stack([accumulate(col) for col in v.T])
    ref = np.column_stack([np.bincount(owner, weights=v, minlength=nc) + np.bincount(nbr, weights=v[:ni], minlength=nc) for v in f.T])
    ref /= np.bincount(np.r_[owner,nbr], minlength=nc)[:,None]
    def moment(face_ids, cells):
        arm = f[face_ids]-ref[cells]
        v = dot(area_vec[face_ids],arm)/3
        return np.bincount(cells, weights=v, minlength=nc), np.column_stack([np.bincount(cells,weights=v*x,minlength=nc) for x in arm.T])
    vp, mp = moment(slice(None),owner)
    vn, mn = moment(slice(ni),nbr)
    volume = vp-vn
    if not np.all(volume>0):
        raise ValueError('nonpositive volume')
    c = ref + .75*(mp-mn)/volume[:,None]
    left = dot(f-c[owner],unit)
    right = dot(c[nbr]-f[:ni],unit[:ni])
    delta = c[nbr]-c[owner[:ni]]
    gap = left[:ni]+right
    cosine = gap/np.linalg.norm(delta,axis=1)
    angle = np.rad2deg(np.arccos(np.clip(cosine,-1,1)))
    unsupported = left<=0
    unsupported[:ni] |= right<=0
    if (np.abs(left[:ni])+np.abs(right)==0).any():
        raise ValueError('undefined interpolation weights')
    weight = np.abs(left[:ni])/(np.abs(left[:ni])+np.abs(right))
    interp = f.copy()
    interp[:ni] = c[owner[:ni]]+weight[:,None]*delta
    def gg(sample):
        # Affine x,y,z gradient error. Shift origins for numerical stability.
        loss = np.zeros(nc)
        for dim in range(3):
            grad = assemble(area_vec*(sample[:,dim]-ref[:,dim].mean())[:,None])/volume[:,None]
            grad[:,dim] -= 1
            loss += dot(grad,grad)
        return np.sqrt(loss/3)
    error, exact = gg(interp), gg(f)
    qr, cond = reconstruction(c,f,owner,nbr,volume)
    mask = np.isfinite(qr).all(axis=1)
    worst = int(error.argmax())
    metrics = dict(mesh_sha256=digest.hexdigest(), cells=nc, orientation_invalid=int(unsupported.sum()),
                   over65=int((angle>65).sum()), over80=int((angle>80).sum()),
                   area65_pct=100*area[:ni][angle>65].sum()/area[:ni].sum(), angle_max=angle.max(),
                   min_volume=volume.min(), min_owner_distance=left.min(),min_neighbour_distance=right.min(),
                   valid_qr=int(mask.sum()), deficient=int((~mask).sum()), deficient_ids=' '.join(map(str,np.flatnonzero(~mask)[:128])),
                   gg_worst=worst,gg_max=error[worst],gg_worst_xyz_mm=json.dumps((1000*c[worst]).tolist()))
    for name, values in [('gg',error),('exact_face',exact),('ls',qr[mask,0]),('wls',qr[mask,1]),('wls_cond',cond[mask])]:
        for percentile, value in zip([50,95,99],summarize(values)):
            metrics[f'{name}_p{percentile}'] = value
    return metrics


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('batch', type=Path)
    ap.add_argument('output', type=Path)
    args = ap.parse_args()
    items = json.loads((args.batch.parent.parent/'selected.json').read_bytes())['cases']
    engine = json.loads((args.batch/'engine.json').read_bytes())['cli_sha256']
    args.output.mkdir(parents=True,exist_ok=False)
    rows = []
    for item in items:
        key = item['model']+'/'+item['mode']
        row = dict(case=key,cli_sha256=engine,status='error',reason='')
        try:
            d = args.batch/key
            receipt = json.loads((d/'receipt.json').read_bytes())
            if any(receipt[k]!=item[k] for k in ('model_sha256','recipe_sha256')) or receipt['engine_sha256']!=engine:
                raise ValueError('input or engine changed')
            if receipt['run_exit']=='timeout':
                raise ValueError('timeout: mesh unavailable')
            row.update(measure(d/'mesh'/'constant'/'polyMesh'))
            row['status']='measured'
        except Exception as error:
            row['reason']=str(error)
        rows.append(row)
        print(key,row['status'],row['reason'],row.get('deficient'),flush=True)
    with (args.output/'fv.csv').open('x',encoding='utf-8-sig',newline='') as stream:
        columns = list(dict.fromkeys(k for row in rows for k in row))
        writer = csv.DictWriter(stream,columns)
        writer.writeheader()
        writer.writerows(rows)
    if any(row['status']!='measured' for row in rows):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
