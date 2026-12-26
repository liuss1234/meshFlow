"""Build four non-conformal fluid zones from the verified 8025 STEP mesh outputs.

Only the planar contact faces are clipped. An edge split is propagated to every
incident face in that zone. No interpolation, cell merging or solver setup here.
Requirements: NumPy and Shapely >=2.1. All geometry operations below are in mm.
"""
from collections import defaultdict
from pathlib import Path
import argparse
import hashlib
import json
import shutil
import subprocess
import numpy as np
import shapely as sh
from readfoam import foam
from run import SHA256

# Local numbering is valid ONLY for this STEP revision (see verify_source).
PORTS = (53, 55, 57, 72, 120, 123, 153, 169)
SOLIDS = {'inlet': (3, 2), 'rotor': (2, 93), 'stator': (4, 202), 'outlet': (1, 3)}
# plane y, upstream local patch (outward -Y), downstream local patch (outward +Y)
PAIRS = [(0., ('inlet', 1), ('rotor', 12), 'ir'),
         (-19., ('rotor', 1), ('stator', 190), 'rs')] + [
         (-25., ('stator', k), ('outlet', 2), f'so_{j:02d}') for j, k in enumerate(PORTS, 1)]
REMAINDERS = {('inlet', 1): 'wall_upstream_plate', ('rotor', 1): 'wall_rs_inner',
              ('stator', 190): 'wall_rs_outer', ('outlet', 2): 'wall_downstream_plate'}


def require(test, msg):
    if not test:
        raise ValueError(msg)


def digest(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def read_json(path):
    return json.loads(path.read_text(encoding='utf8'))


def verify_source(zone, src):
    m = read_json(src/'manifest.json')
    recipe = read_json(src/'recipe.json')
    solid, count = SOLIDS[zone]
    require(m['input_sha256'] == SHA256 and m['units'] == 'm' and
            recipe['geometry']['solid_id'] == solid and len(m['patches']) == count,
            f'{zone}: wrong geometry, units or patch count')
    from product_gate import valid_product
    require(read_json(src/'quality_checks.json')['pass'] and
            valid_product(read_json(src/'product_checks.json'), generated=True) and
            m['product_status'] in ('ok','warning'), f'{zone}: failed product quality')
    hashes = {Path(item['path'].replace('\\','/')).name: item['sha256'] for item in m['artifacts']}
    require(hashes.get('product_checks.json')==digest(src/'product_checks.json'), f'{zone}: stale product check')
    names = ['points', 'faces', 'owner', 'neighbour', 'boundary']
    if zone == 'rotor':
        names.append('meshflowLayers')
    for name in names:
        require(digest(src/'constant/polyMesh'/name) == hashes[name], f'{zone}: modified {name}')
    return {k: hashes[k] for k in names}


def patch_name(zone, k):
    if zone == 'inlet' and k == 2:
        return 'inlet'
    if zone == 'outlet':
        return {1: 'outlet', 3: 'wall_duct'}[k]
    if zone == 'stator':
        return 'wall_motor' if k in (1,2,3,4,9,10,11,12) else 'wall_stator'
    if zone == 'rotor':
        if k <= 20:
            return 'wall_shroud' if k in (2, 3) else 'wall_bellmouth'
        if k <= 23:
            return 'wall_hub_side' if k == 21 else 'wall_hub_front'
        blade, part = divmod(k - 24, 10)
        suffix = '_tip' if part == 9 else ('' if 4 <= part <= 7 else '_edges')
        return f'wall_blade_{blade+1:02d}{suffix}'
    raise ValueError((zone, k))


def plane_map():
    return {key: (y, i == 0) for y, left, right, _ in PAIRS for i, key in enumerate((left, right))}


def outlines(zone, src):
    p, a, _, start, size, _, _, _, _, tags = foam(src)
    areas = {}
    for key, (y, ccw) in plane_map().items():
        if key[0] != zone:
            continue
        faces = np.flatnonzero(tags == key[1])
        loops = [p[a[start[f]:start[f]+size[f]]] for f in faces]
        delta = max(float(abs(q[:,1]-y).max()) for q in loops)
        require(delta < .02, f'{key}: not the expected CAD plane, delta={delta} mm')
        facets = [sh.Polygon(q[:,[0,2]]) for q in loops]
        require(all(g.is_valid and g.exterior.is_ccw == ccw for g in facets), f'{key}: winding')
        poly = sh.union_all(facets)
        require(poly.geom_type == 'Polygon' and abs(poly.area - sum(g.area for g in facets)) < 1e-6,
                f'{key}: disconnected or overlapping surface')
        areas[key] = poly
    return areas


def polygon_parts(g):
    if g.is_empty or not g.area:
        return
    if g.geom_type != 'Polygon':
        for part in g.geoms:
            yield from polygon_parts(part)
    elif g.interiors or g.area < .85 * g.convex_hull.area:
        # Foam faces cannot have holes. Respect concave port corners as well.
        yield from sh.constrained_delaunay_triangles(g).geoms
    else:
        yield g


class Cuts:
    """Local edge insertions; vertex identity is not shared across zones."""
    def __init__(self, points):
        self.p = points
        self.added = []
        self.edges = defaultdict(dict)
        self.nodes = {}
        self.max_shift = 0.

    @staticmethod
    def key(x, y, z):
        return (round(float(x), 9), y, round(float(z), 9))

    def register(self, indices, y):
        delta = float(abs(self.p[indices,1]-y).max())
        require(delta < .02, 'unexpected interface distortion')
        self.max_shift = max(self.max_shift, delta)
        self.p[indices,1] = y
        for i in indices:
            k = self.key(*self.p[i])
            require(self.nodes.setdefault(k, int(i)) == i, 'coincident interface vertices')

    def vertex(self, x, y, z, loop):
        k = self.key(x, y, z)
        if k not in self.nodes:
            self.nodes[k] = len(self.p) + len(self.added)
            self.added.append((x, y, z))
        idx = self.nodes[k]
        if idx not in loop:
            for v, w in zip(loop, loop[1:]+loop[:1]):
                i, j = sorted((v, w))
                d = self.p[j]-self.p[i]
                u = np.array([x, y, z])-self.p[i]
                t = (u@d)/(d@d)
                if 0 < t < 1 and np.linalg.norm(u-t*d) < 1e-9:
                    self.edges[i,j][idx] = t
        return idx

    def split(self, loop, y, targets, wall):
        poly = sh.Polygon(self.p[loop][:,[0,2]])
        rest = poly
        emitted = []
        for label, mask in targets:
            if mask.disjoint(rest):
                continue
            if mask.covers(rest):
                emitted.append((label, rest))
                rest = None
                break
            emitted.append((label, rest.intersection(mask)))
            rest = rest.difference(mask)
        if rest is not None and rest.area:
            require(wall, 'unmatched open face')
            emitted.append((wall, rest))
        require(abs(sum(g.area for _, g in emitted) - poly.area) < 1e-8, 'area lost in split')
        for label, g in emitted:
            if g is poly:
                yield label, loop
                continue
            for piece in polygon_parts(g):
                vertices = [self.vertex(x, y, z, loop) for x,z in piece.exterior.coords[:-1]]
                # GEOS may emit both a crossing and its coincident endpoint.
                # Canonicalise only consecutive copies of THE SAME vertex ID;
                # keep the original tolerance, edge propagation and area gates.
                if len(set(vertices)) != len(vertices):
                    vertices=[v for i,v in enumerate(vertices) if v!=vertices[i-1]]
                require(len(set(vertices)) == len(vertices) >= 3,
                        f'degenerate port fragment {label}: {piece.wkt} -> {vertices}')
                if piece.exterior.is_ccw != poly.exterior.is_ccw:
                    vertices.reverse()
                yield label, vertices

    def propagate(self, loop):
        result = []
        for v, w in zip(loop, loop[1:]+loop[:1]):
            result.append(v)
            e = self.edges.get((min(v,w), max(v,w)))
            if e:
                result.extend(sorted(e, key=e.get, reverse=v>w))
        return result


def write_list(folder, name, n, kind):
    f = (folder/name).open('w', encoding='ascii', newline='\n')
    f.write('FoamFile\n{\n    version 2.0;\n    format ascii;\n    class '+kind+
            ';\n    location "constant/polyMesh";\n    object '+name+';\n}\n\n'+str(n)+'\n(\n')
    return f


def face_text(row):
    return f'{len(row)}('+' '.join(map(str, row))+')\n'


def remap_layers(src, dst, total, old_to_new):
    with (src/'meshflowLayers').open() as f, (dst/'meshflowLayers').open('w', newline='\n') as g:
        version, _, nc, layers, count, transitions = f.readline().split()
        g.write(f'{version} {total} {nc} {layers} {count} {transitions}\n')
        for _ in range(int(count)):
            face, data = next(f).split(' ', 1)
            new, loop = old_to_new[int(face)]
            require(loop == list(map(int, data.split()[2:])), 'would change a layer face')
            g.write(f'{new} {data}')
        shutil.copyfileobj(f, g)


def separate_crossings(p, a, b, ids, tags, k, targets, tol, locked=()):
    """Keep the new cut away from near-coincident vertices, without moving any rim.

    Move only vertices strictly inside a planar CAD patch. The other grid's
    footprint stays fixed. Avoid a short subedge both when a face vertex lies
    near the cut and when a contour corner nearly coincides with a mesh edge.
    """
    use = tags[ids] == k
    edge = np.stack([a[use], b[use]],axis=1)
    edge, count = np.unique(np.sort(edge,axis=1),axis=0,return_counts=True)
    fixed = np.unique(edge[count==1]); edge = edge[count==2]
    if locked:fixed=np.union1d(fixed,list(locked))
    free = np.setdiff1d(edge, fixed)
    xy = p[:,[0,2]].copy()
    original = xy[free].copy()
    rim = sh.union_all([mask.boundary for _,mask in targets])
    corners = sh.points(sh.get_coordinates(rim))
    # Limit in-plane displacement to 10% of the shortest local edge.
    limit = np.full(len(p), np.inf)
    np.minimum.at(limit,edge.ravel(),np.repeat(.1*np.linalg.norm(xy[edge[:,0]]-xy[edge[:,1]],axis=1),2))
    limit[fixed] = 0
    for _ in range(3):
        pts = sh.points(xy[free])
        near = np.flatnonzero(sh.dwithin(pts,rim,tol))
        changes = {}
        def repel(nodes, segment):
            q = sh.get_coordinates(segment)
            v = q[0]-q[-1]; d = np.linalg.norm(v)
            if d <= 1e-10:
                return
            for node in nodes:
                if limit[node] > 0 and (node not in changes or d < changes[node][0]):
                    changes[node] = (d, v*((1.2*tol-d)/d))
        for i in near:
            repel([free[i]], sh.shortest_line(pts[i],rim))
        lines = sh.linestrings(xy[edge])
        for j,i in sh.STRtree(lines).query(corners,predicate='dwithin',distance=tol).T:
            repel(edge[i], sh.shortest_line(lines[i],corners[j]))
        if not changes:
            break
        for node,(_,v) in changes.items():
            base = p[node,[0,2]]
            step = xy[node]+v-base
            xy[node] = base + step*min(1., limit[node]/max(np.linalg.norm(step),1e-15))
    # A short motion can still cross a very thin return in a concave dual
    # face. Backtrack only incident vertices. Never heal by deleting fragments,
    # changing the clip tolerance or flattening a concave face.
    rows=np.split(a[use],np.flatnonzero(np.diff(ids[use]))+1)
    if len(rows) and len(rows[0]):
        orig=p[:,[0,2]]
        groups=np.unique(ids[use],return_inverse=True)[1]
        def polygons(v):return sh.polygons(sh.linearrings(v[a[use]],indices=groups))
        old=polygons(orig)
        require(bool(np.all(sh.is_valid(old))), 'invalid source port footprint')
        orientation=sh.is_ccw(sh.get_exterior_ring(old))
        for iteration in range(18):
            trial=polygons(xy)
            bad=np.flatnonzero(~sh.is_valid(trial) | (sh.is_ccw(sh.get_exterior_ring(trial))!=orientation))
            if not len(bad):break
            nodes=np.unique(np.concatenate([rows[j] for j in bad]))
            xy[nodes]=orig[nodes]+(xy[nodes]-orig[nodes])*.5
        else:raise ValueError('no valid in-plane crossing displacement')
        if iteration:print('backtracked crossing displacement:',k,iteration,flush=True)
    p[free,0],p[free,2] = xy[free].T
    return float(np.linalg.norm(xy[free]-original,axis=1).max(initial=0.))


def write_zone(zone, src, out, targets, precut=False, support=False):
    p, a, b, start, size, ids, o, n, nc, tags = foam(src)
    def loop(f):
        return a[start[f]:start[f]+size[f]].tolist()
    cuts = Cuts(p)
    planes = plane_map()
    tangent = 0.
    fitting = {}
    moments = {}
    fitted_faces = set()
    locked=set()
    if precut and (src/'constant/polyMesh/meshflowLayers').is_file():
        # Freeze every node of the layer, including all stair-termination
        # polyhedra, not just the wall faces recorded in the sidecar.
        from readfoam import layer_data
        records,rim,poly,_=layer_data(src,a,start,size,o,n,nc)
        arity=np.bincount(np.r_[o,n]);quad=np.bincount(np.r_[o,n],weights=np.r_[size==4,size[:len(n)]==4])
        poly[(arity==5)&(quad==3)]=True;poly[rim]=True;poly[records[:,2]]=True
        lockface=poly[o];lockface[:len(n)]|=poly[n]
        locked.update(np.unique(a[lockface[ids]]))
    for (z,k), (y, _) in planes.items():
        if z == zone:
            key = (z,k)
            nodes=np.unique(a[tags[ids]==k])
            if precut and key in REMAINDERS:
                original=p[nodes].copy()
                pin=locked.intersection(nodes)
                require(not pin or np.all(p[list(pin),1]==y), 'port plane intersects a frozen off-plane layer')
            if key in REMAINDERS:
                tol = {'inlet':.035,'outlet':.025,'rotor':.006,'stator':.014}[z]
                tangent = max(tangent, separate_crossings(p,a,b,ids,tags,k,targets[key],tol,pin if precut else ()))
            if precut and key in REMAINDERS:
                from precut import fit
                cuts.max_shift=max(cuts.max_shift,float(abs(p[nodes,1]-y).max()))
                p[nodes,1]=y
                fitted_faces.update(np.flatnonzero(tags==k))
                fitting[k]=fit(p,a,start,size,o,n,tags,k,y,targets[key],REMAINDERS[key],tol,Cuts,moments,pin,
                               before=dict(zip(nodes,original[:,[0,2]])))
                tangent=max(tangent,float(np.linalg.norm(p[nodes]-original,axis=1).max(initial=0.)))
            cuts.register(nodes, y)
    groups = defaultdict(list)
    origins = defaultdict(set)
    for f in range(len(n), len(o)):
        k = int(tags[f])
        key = (zone,k)
        if key in planes:
            y = planes[key][0]
            pieces = cuts.split(loop(f), y, targets[key], REMAINDERS.get(key))
        else:
            pieces = [(patch_name(zone, k), loop(f))]
        for name, row in pieces:
            groups[name].append((f, row))
            origins[name].add(k)
    if cuts.added:
        p = np.vstack([p, cuts.added])
    covered={f for rows in groups.values() for f,row in rows}
    require(len(covered)==len(o)-len(n), 'missing boundary coverage')
    if moments:
        from precut import coalesce
        fitting['joined']=coalesce(groups,o,p,moments,fitted_faces)
        if support:
            from precut import fit_support
            fitting['support']=fit_support(p,a,start,size,o,n,groups,cuts,moments,locked)
    dst = out/zone/'constant/polyMesh'
    dst.mkdir(parents=True)
    with write_list(dst, 'points', len(p), 'vectorField') as file:
        np.savetxt(file, p*.001, fmt='(%.17g %.17g %.17g)')
        file.write(')\n')
    old = src/'constant/polyMesh'
    shutil.copyfile(old/'neighbour', dst/'neighbour')
    total = len(n) + sum(map(len,groups.values()))
    order, remap = [], {}
    with write_list(dst, 'faces', total, 'faceList') as file, \
            write_list(dst, 'boundary', len(groups), 'polyBoundaryMesh') as bc:
        # Keep internal orientation/indices and insert split nodes on all incident faces.
        touched = set()
        if cuts.edges:
            code = len(p)*a.astype(np.int64) + b
            wanted = [u*len(p)+v for i,j in cuts.edges for u,v in ((i,j),(j,i))]
            touched = set(ids[np.isin(code, wanted)].tolist())
        with (old/'faces').open() as stream:
            while next(stream).strip() != '(':
                pass
            for f in range(len(n)):
                line = next(stream)
                file.write(face_text(cuts.propagate(loop(f))) if f in touched else line)
        for label, rows in sorted(groups.items()):
            kind = 'wall' if label.startswith('wall_') else 'patch'
            phys = {'inlet':'inflow','outlet':'outflow'}.get(label, 'wall' if kind=='wall' else 'generic')
            bc.write(f'    {label}\n    {{\n        type {kind};\n        physicalType {phys};\n'
                     f'        nFaces {len(rows)};\n        startFace {len(n)+len(order)};\n    }}\n')
            for f, row in rows:
                if f in touched:
                    row = cuts.propagate(row)
                if zone == 'rotor' and (zone,int(tags[f])) not in planes:
                    remap[f] = (len(n)+len(order), row)
                order.append(f)
                file.write(face_text(row))
        bc.write(')\n'); file.write(')\n')
    with write_list(dst, 'owner', total, 'labelList') as file:
        np.savetxt(file, np.r_[o[:len(n)], o[order]], fmt='%d')
        file.write(')\n')
    if zone == 'rotor':
        remap_layers(old, dst, total, remap)
    require(len(order)+fitting.get('joined',0)>=len(covered),'missing boundary owner')
    return dict(precut=fitting,cells=int(nc), nodes=len(p), internal_faces=len(n), faces=total,
                bbox_m=[(p.min(0)*.001).tolist(), (p.max(0)*.001).tolist()],
                max_in_plane_shift_mm=tangent, new_points=len(cuts.added), extra_faces=total-len(o), max_plane_shift_mm=cuts.max_shift,
                boundaries={k:len(v) for k,v in groups.items()},
                source_patches={k:sorted(v) for k,v in origins.items()})


def assemble(inputs, out, exe, joint_sizes=False, precut=False):
    out.mkdir(parents=True, exist_ok=False)
    sources = {k:verify_source(k,v) for k,v in inputs.items()}
    masks = {}
    for z, src in inputs.items():
        print('Reading plane footprints:', z, flush=True)
        masks.update(outlines(z, src))
    targets, pairs = defaultdict(list), []
    for y,left,right,code in PAIRS:
        a,b = masks[left],masks[right]
        if code=='ir':
            require(a.covers(b), 'inlet must cover rotor')
        if code.startswith('so_'):
            require(b.covers(a), 'outlet must cover all stator ports')
        # Clip against the OTHER footprint (not a rounded common bounding circle).
        area = a.intersection(b).area
        require(area>0, f'no overlap for {code}')
        # QFlux infers pressure BCs from *substrings*, even in a wall name.
        suffix = {'inlet':'upstream','outlet':'downstream','rotor':'rotor','stator':'stator'}
        names = [f'interface_{code}_{suffix[side[0]]}' for side in (left,right)]
        pairs.append(dict(y_mm=y, names=names, area_mm2=area))
        targets[left].append((names[0],b)); targets[right].append((names[1],a))
    require(abs(sum(masks['stator', k].area for k in PORTS) -
                sh.union_all([masks['stator',k] for k in PORTS]).area) < 1e-6, 'overlapping stator ports')
    for mask in masks.values():
        sh.prepare(mask)
    if joint_sizes:
        from couple import couple
        inputs = couple(inputs, out/'matched', exe, next(pair for pair in PAIRS if pair[3]=='rs'))
    regions = {}
    failed = []
    cmd = [exe, 'export-zones', out/'fan8025.cgns']
    for z,src in inputs.items():
        name = 'fluid_'+z
        print('Splitting:', name, flush=True)
        r = write_zone(z, src, out, targets, precut, precut and joint_sizes)
        (out/z/'precut.json').write_text(json.dumps(r,indent=2),encoding='utf8')
        print(z,r['cells'],r['faces'],len(r['boundaries']),flush=True)
        regions[name] = r
        path = out/z/'constant/polyMesh'
        with (out/z/'quality.log').open('wb') as log:
            check = subprocess.run([exe,'quality',path,'--product','--json',out/z/'quality_checks.json'],
                           stdout=log,stderr=subprocess.STDOUT)
            if check.returncode:
                failed.append(z)
        cmd.extend([name, path])
    require(not failed, f'Quality check failed: {failed}')
    subprocess.run(cmd, check=True)
    data = dict(units='m',input_sha256=SHA256,source_hashes=sources,regions=regions,
                interfaces=pairs, mesh_sha256=digest(out/'fan8025.cgns'))
    (out/'inventory.json').write_text(json.dumps(data,indent=2),encoding='utf8')
    zones = [{'name':'fluid_'+k,'folder':k} for k in ('rotor','stator','inlet','outlet')]
    (out/'meshflow-zones.json').write_text(json.dumps({'zones':zones},indent=2),encoding='utf8')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    parser.add_argument('--near',type=Path,required=True,help='parent of inlet, outlet, stator')
    parser.add_argument('--rotor',type=Path,required=True,help='graded blades job, not rotor control')
    parser.add_argument('--exe',type=Path,required=True)
    parser.add_argument('--joint-sizes',action='store_true',help='Fit opposite-side cell volumes using actual rotor/stator overlap')
    parser.add_argument('--precut',action='store_true',help='Trial-clip, evaluate the two-sided volume stencil and refit the receiving plane first; with joint sizes also fit the interior supports')
    args = parser.parse_args()
    cases = {z: (args.rotor if z=='rotor' else args.near/z) for z in SOLIDS}
    assemble(cases,args.output,args.exe.resolve(),args.joint_sizes,args.precut)
