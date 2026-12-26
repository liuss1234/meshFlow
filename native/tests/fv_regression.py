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


def check_exports(mesh,points,owner,nbr,count,nodes,cells):
    """Independent signed connectivity check; no execution or rewriting of kit scripts."""
    import h5py
    from vtkmodules.vtkIOLegacy import vtkUnstructuredGridReader
    from vtkmodules.util.numpy_support import vtk_to_numpy
    nf,ni=len(owner),len(nbr)
    def require(condition,label):
        if not condition:raise ValueError('export: '+label)
    require(len(count)==nf and np.all(owner[:ni]<nbr),'addressing')
    with h5py.File(mesh/'mesh.cgns','r') as data:
        zone=data['base/Zone1']
        def values(key):return zone[key+'/ data'][...].ravel()
        require(list(zone[' data'][...].ravel())==[len(points),cells,0],'zone size')
        for d,axis in enumerate('XYZ'):
            require(np.array_equal(points[:,d],values('GridCoordinates/Coordinate'+axis)),'points')
        start=values('NGON_n/ElementStartOffset')
        require(start[0]==0 and np.array_equal(np.diff(start),count),'NGON offsets')
        require(np.array_equal(values('NGON_n/ElementConnectivity')-1,nodes),'NGON winding')
        refs=values('NFACE_n/ElementConnectivity').astype(np.int64)
        index=values('NFACE_n/ElementStartOffset').astype(np.int64)
        require(index[0]==0 and index[-1]==len(refs)==nf+ni and len(index)==cells+1 and
                np.all(np.diff(index)>=4),'NFACE offsets')
        cell=np.repeat(np.arange(cells),np.diff(index))
        for sign,expected in [(1,owner),(-1,nbr)]:
            use=sign*refs>0
            ids=sign*refs[use]-1
            require(np.array_equal(np.sort(ids),np.arange(len(expected))) and
                    np.array_equal(expected[ids],cell[use]),'NFACE signs or multiplicity')
        covered=np.zeros(nf-ni,dtype=np.int32)
        for name in zone['ZoneBC']:
            i,j=map(int,values('ZoneBC/'+name+'/PointRange'))
            require(ni<i<=j<=nf,'boundary range')
            covered[i-ni-1:j-ni]+=1
        require(np.all(covered==1),'boundary coverage')
        cad=mesh.parents[3].parent/'models'/mesh.parent.parent.name/'geometry.json'
        require(len(zone['ZoneBC'])==len(json.loads(cad.read_bytes())['faces']),'CAD patches')
    reader=vtkUnstructuredGridReader();reader.SetFileName(str(mesh/'mesh.vtk'));reader.Update()
    output=reader.GetOutput()
    require(output.GetNumberOfCells()==cells and output.GetNumberOfPoints()==len(points),'VTK counts')
    require(np.allclose(vtk_to_numpy(output.GetPoints().GetData()),points,atol=1.e-12,rtol=1.e-7),'VTK coordinates')


def measure(folder, *, exports=False):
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
    if (folder/'meshflowLayers').is_file():digest.update((folder/'meshflowLayers').read_bytes())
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
    legacy_volume=dot(mid[ni:]-p.mean(0),area_vec[ni:]).sum()/3
    if exports:
        check_exports(folder.parent.parent,p,owner,nbr,count,node,nc)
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
    if exports:
        declared = json.loads((folder.parent.parent/'quality.json').read_bytes())['total_volume']
        if not np.isclose(volume.sum(),declared,rtol=1.e-7,atol=1.e-16):
            raise ValueError('projected FV volume mismatch')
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
    # Invalid supports have no positive interpolation weight. Retain a finite
    # diagnostic for GG only and flag every sign failure explicitly.
    supported = ~unsupported[:ni]
    fraction = np.minimum(left[:ni][supported],right[supported])/gap[supported]
    weight = np.divide(left[:ni],gap,out=np.full(ni,.5),where=supported)
    ratios = np.minimum(volume[owner[:ni]],volume[nbr])/np.maximum(volume[owner[:ni]],volume[nbr])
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
                   low_weights=int((fraction<.05).sum()), min_weight=float(fraction.min()) if len(fraction) else None,
                   min_volume_ratio=float(ratios.min()), volume_ratio_lt001=int((ratios<.01).sum()),
                   low_ids=' '.join(map(str,np.flatnonzero(supported)[fraction<.05][:128])),
                   over65=int((angle>65).sum()), over80=int((angle>80).sum()),
                   area65_pct=100*area[:ni][angle>65].sum()/area[:ni].sum(), angle_max=angle.max(),
                   min_volume=volume.min(), min_owner_distance=left.min(),min_neighbour_distance=right.min(),
                   valid_qr=int(mask.sum()), deficient=int((~mask).sum()), deficient_ids=' '.join(map(str,np.flatnonzero(~mask)[:128])),
                   gg_worst=worst,gg_max=error[worst],gg_worst_xyz_mm=json.dumps((1000*c[worst]).tolist()))
    if exports:
        metrics.update(exports_verified=True,projected_volume=volume.sum(),declared_volume=declared,
                       legacy_volume=legacy_volume,legacy_relative_difference=abs(legacy_volume/declared-1),
                       projected_relative_difference=abs(volume.sum()/declared-1))
    for name, values in [('gg',error),('exact_face',exact),('ls',qr[mask,0]),('wls',qr[mask,1]),('wls_cond',cond[mask])]:
        for percentile, value in zip([50,95,99],summarize(values)):
            metrics[f'{name}_p{percentile}'] = value
    return metrics


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('batch', type=Path)
    ap.add_argument('output', type=Path)
    ap.add_argument('--exports',action='store_true',help='verify CGNS/VTK against polyMesh and signed FV volume')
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
            row.update(measure(d/'mesh'/'constant'/'polyMesh',exports=args.exports))
            row['status']='failed' if (row['orientation_invalid'] or row['low_weights'] or row['deficient']) else 'measured'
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
