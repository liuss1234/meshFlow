"""Independent, fixed radial bands for the seven-blade 8025 rotor (Y axis)."""
from pathlib import Path
import argparse, csv, json
import numpy as np
from readfoam import foam, layer_data
from verify import check_vtk

BANDS = {'root': (18., 22.), 'tip': (33., 37.5), 'all': (0., 100.)}

def flat_screen(p, a, b, start, N, pairs, pair_kind, ratio):
    """Read-only core/core seam screening. Never modify the mesh or credit a VC fix."""
    order = np.argsort(pairs)
    first = np.flatnonzero(np.r_[True, np.diff(pairs[order]) != 0])
    two = first[np.diff(np.r_[first, len(order)]) == 2]
    ij = order[two[:, None] + [0, 1]]
    ij = ij[(pair_kind[ij[:, 0]] == 0) & (N[ij] == 3).all(1)]
    stats = dict(two_triangles=len(ij), candidates=0, with_volume_jump=0)
    if not len(ij): return stats
    left, right = (a[start[f, None] + np.arange(3)] for f in ij.T)
    shared = left[:, :, None] == right[:, None, :]
    # Rotate each triangle to start at its non-shared vertex.
    def rotate(t, common):
        return np.take_along_axis(t, (common.argmin(1)[:,None] + np.arange(3)) % 3, axis=1)
    l = rotate(left, shared.any(2)); r = rotate(right, shared.any(1))
    ok = (shared.sum((1,2)) == 2) & (l[:,1:] == r[:,2:0:-1]).all(1)
    stats['opposite_seam'] = int(ok.sum())
    q = p[np.c_[l[:,0], l[:,1], r[:,0], l[:,2]]]
    edges = np.roll(q, -1, axis=1) - q
    scale = np.linalg.norm(edges,axis=2).max(1)
    normals = np.cross(edges, np.roll(edges,-1,axis=1))
    normal = normals[:,3] / np.maximum(np.linalg.norm(normals[:,3],axis=1), 1.e-30)[:,None]
    ok &= np.abs(np.sum((q[:,2]-q[:,0])*normal, axis=1)) <= 1.e-10*scale
    stats['coplanar'] = int(ok.sum())
    ok &= (np.einsum('ijk,ik->ij',normals,normal) > 1.e-12*scale[:,None]**2).all(1)
    stats['convex'] = int(ok.sum())
    def key(x,y): return np.minimum(x,y).astype(np.int64)*len(p) + np.maximum(x,y)
    keys = np.sort(key(a,b)); seam = key(l[:,1],l[:,2])
    ok &= keys.searchsorted(seam,'right') - keys.searchsorted(seam,'left') == 2
    stats.update(candidates=int(ok.sum()), with_volume_jump=int((ratio[ij[ok,0]] < .01).sum()))
    return stats


def cap_metrics(folder, out, types, records, stacks, o, n, N, patch, walls, theta):
    """Follow the v2 triangular and v3 polygon columns to their real common caps."""
    ends = {}
    for addr in (o,n):
        for f in np.flatnonzero((types[addr] == 13) & (N[:len(addr)] == 3)):
            ends.setdefault(addr[f], []).append(f)
    tag = np.zeros(len(n),dtype=np.int32)
    for f,depth,cell in records:
        if depth == 0: continue
        if f in stacks:
            caps = stacks[f][2]
        else:
            cap = f
            for _ in range(depth):
                i,j = ends[cell]; assert cap in (i,j)
                cap = j if cap == i else i
                cell = n[cap] if o[cap] == cell else o[cap]
            caps = [cap]
        assert not tag[caps].any()
        tag[caps] = patch[f]
    data = np.loadtxt(folder/'outer-caps.csv', delimiter=',', skiprows=1)
    ids = data[:,0].astype(int)
    assert np.array_equal(np.sort(ids),np.flatnonzero(tag))
    labels = tag[ids]; distance = data[:,4]; angle = data[:,5]
    def stats(mask):
        return dict(samples=int(mask.sum()), p95=float(np.percentile(distance[mask],95)),
                    maximum=float(distance[mask].max()), over_10=int((distance[mask]>10).sum()),
                    centroid_over_65=int((angle[mask]>65).sum()), vertex_over_65=int((theta[ids[mask]]>65).sum()))
    with (out/'transition-by-wall.csv').open('w',newline='',encoding='utf-8-sig') as stream:
        writer = csv.writer(stream)
        for i,k in enumerate(sorted(np.unique(labels))):
            part = stats(labels==k); w = walls[f'face_{k}']
            assert part['samples']==w['transition_samples'] and np.isclose(part['maximum'],w['max_transition_ratio'])
            if i==0: writer.writerow(['patch','zero_layers','full_layers','four_area_fraction',*[f'{metric}_um_p{z}' for metric in ('height','center_distance') for z in (5,50,95)],*part.keys()])
            writer.writerow([k,w['depth_histogram'].get('0',0),w['complete_columns'],w['coverage'],
                             *[v*1.e6 for key in ('first_height','normal_center_distance') for v in w[key+'_m_p05_p50_p95']], *part.values()])
    return stats(np.isin(labels,[i+10*j for i in (28,30) for j in range(7)]))


def measure(folder, out, screen=False):
    out.mkdir(parents=True, exist_ok=True)
    p,a,b,start,N,ids,o,n,nc,patch = foam(folder)
    ni = len(n); cut = start[ni]
    center = np.add.reduceat(p[a],start,axis=0)/N[:,None]
    vec = np.add.reduceat(np.cross(p[a]-center[ids],p[b]-center[ids]),start,axis=0)*.5
    s = (center*vec).sum(1)/3
    V = np.bincount(o,s,minlength=nc)-np.bincount(n,s[:ni],minlength=nc)
    assert V.min()>0
    unique = np.unique(np.r_[o[ids].astype(np.int64)*len(p)+a,n[ids[:cut]].astype(np.int64)*len(p)+a[:cut]])
    c = np.add.reduceat(p[unique%len(p)],np.flatnonzero(np.r_[1,np.diff(unique//len(p))]),axis=0)/np.bincount(unique//len(p))[:,None]
    u = o[:ni]; d = c[n]-c[u]
    cos = (vec[:ni]*d).sum(1)/(np.linalg.norm(vec[:ni],axis=1)*np.linalg.norm(d,axis=1))
    theta = np.degrees(np.arccos(np.clip(cos,-1,1)))
    ratio = np.minimum(V[u],V[n])/np.maximum(V[u],V[n])
    counts = np.bincount(np.r_[o,n]); del unique, d
    q = json.loads((folder/'quality_checks.json').read_text('utf8'))
    types,grid = check_vtk(folder,p,q['topology']); del grid
    assert set(np.unique(types))=={13,42}
    records,rim,poly,stacks=layer_data(folder,a,start,N,o,n,nc)
    kind = np.zeros(nc,dtype=int); kind[(types==13)|poly]=1; kind[rim]=2
    names = ['core','layer','rim']
    pair = 3*np.minimum(kind[u],kind[n])+np.maximum(kind[u],kind[n])
    R = np.hypot(c[:,0],c[:,2]); r = np.hypot(center[:,0],center[:,2])
    blade = np.isin(patch,[i+10*j for i in (28,30) for j in range(7)])
    print('blade range:',r[blade].min(),r[blade].max())
    assert (u < n).all()
    max_neighbour = V.copy()
    np.maximum.at(max_neighbour,u,V[n]); np.maximum.at(max_neighbour,n,V[u])
    vc = V/max_neighbour
    assert np.isclose(vc.min(),ratio.min(),rtol=1e-10,atol=0)
    pairs = u.astype(np.int64)*len(V)+n
    result = {'main_caps': cap_metrics(folder,out,types,records,stacks,o,n,N,patch,q['wall_layers'],theta)}
    if screen: result['flat_screen'] = flat_screen(p,a,b,start,N,pairs,pair,ratio)
    print(result,flush=True)
    for name,(lo,hi) in BANDS.items():
        f = np.flatnonzero((r[:ni]>=lo)&(r[:ni]<hi)); cells = np.flatnonzero((R>=lo)&(R<hi))
        worst = f[ratio[f].argmin()]; vmin = cells[V[cells].argmin()]; jumps = f[ratio[f]<.01]
        row = dict(radial_mm=[lo,hi],cells=len(cells),faces=len(f),vmin_mm3=float(V[vmin]),
                   vmin_xyz=c[vmin].tolist(),vmin_type=names[kind[vmin]],vmin_cell=int(vmin),
                   tiny=int((V[cells]<1.e-4).sum()),under_5e4=int((V[cells]<5.e-4).sum()),
                   p001_mm3=float(np.percentile(V[cells],.1)),min_ratio=float(ratio[worst]),
                   worst_face=int(worst),worst_xyz=center[worst].tolist(),jumps=len(jumps),
                   adjacent_pairs=len(np.unique(pairs[f])),jump_neighbours=len(np.unique(pairs[jumps])),
                   vc_le_001=int((vc[cells]<=.01).sum()),vc_le_0001=int((vc[cells]<=.001).sum()),
                   vc_low_by_kind={label:int(((vc[cells]<=.01)&(kind[cells]==i)).sum()) for i,label in enumerate(names)},
                   below_005=int((ratio[f]<.05).sum()),max_angle=float(theta[f].max()),
                   over_65=int((theta[f]>65).sum()),over_70=int((theta[f]>70).sum()),
                   jump_pairs={names[k//3]+'-'+names[k%3]:int((pair[jumps]==k).sum()) for k in np.unique(pair[jumps])})
        result[name] = row; print(name,row,flush=True)
    with (out/'volume-jumps.csv').open('w',encoding='utf-8-sig',newline='') as f:
        rows=csv.writer(f); rows.writerow(['face_id','x_mm','y_mm','z_mm','r_mm','ratio','angle_deg','smaller','larger','small_kind','large_kind','small_mm3','large_mm3','small_faces','large_faces'])
        for i in np.argsort(ratio)[:max(100,result['all']['jumps'])]:
            small,large = sorted((u[i],n[i]),key=lambda j: V[j])
            rows.writerow([i,*center[i],r[i],ratio[i],theta[i],small,large,names[kind[small]],names[kind[large]],V[small],V[large],counts[small],counts[large]])
    (out/'bands.json').write_text(json.dumps(result,indent=2),'utf8')

if __name__ == '__main__':
    if not __debug__: raise RuntimeError('Do not disable assertions')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('folder',type=Path); ap.add_argument('out',type=Path)
    ap.add_argument('--screen-flat',action='store_true',help='Count strictly coplanar core candidates without merging')
    args=ap.parse_args(); measure(args.folder,args.out,args.screen_flat)
