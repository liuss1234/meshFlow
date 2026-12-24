"""Audit the final CGNS without the MeshFlow or QFlux libraries. NumPy/h5py/Shapely."""
from pathlib import Path
import argparse
import hashlib
import json
import numpy as np
import h5py
import shapely as sh


def require(ok, message):
    if not ok:
        raise ValueError(message)


def data(group, key):
    return group[key+'/ data'][...].ravel()


def text(group, key):
    return data(group, key).tobytes().decode('ascii')


def sections(z):
    for key, sec in z.items():
        if not isinstance(sec, h5py.Group) or sec.attrs['label'] != b'Elements_t':
            continue
        kind = int(sec[' data'][0])
        lo, hi = data(sec,'ElementRange')
        off = data(sec,'ElementStartOffset')
        conn = data(sec,'ElementConnectivity')
        require(len(off)==hi-lo+2 and off[0]==0 and off[-1]==len(conn) and
                (np.diff(off)>=(3 if kind==22 else 4)).all(), 'invalid CSR: '+key)
        yield key, kind, int(lo), int(hi), off, conn


def read_labels(folder, key):
    text = (folder/key).read_text('ascii').split('\n(\n',1)[1].rsplit('\n)',1)[0]
    return np.fromstring(text, sep=' ', dtype=np.int32)


def xyz(z):
    return np.column_stack([data(z,'GridCoordinates/Coordinate'+axis) for axis in 'XYZ'])*1000


def audit_zone(z, name, src, root, planes, masks):
    p = xyz(z)
    nf,ni,nc = (src[k] for k in ('faces','internal_faces','cells'))
    require(list(z[' data'][...].ravel()) == [len(p),nc,0] and len(p)==src['nodes'], 'zone size')
    d = root/name.removeprefix('fluid_')/'constant/polyMesh'
    require(np.allclose(np.array(src['bbox_m'])*1000,[p.min(0),p.max(0)],rtol=0,atol=1e-10),'unit change')
    own,other = (read_labels(d,k) for k in ['owner','neighbour'])
    require(len(own)==nf and len(other)==ni, 'wrong face counts')
    require(set(z['ZoneBC'])==set(src['boundaries']), 'ZoneBC name list')
    sizes = np.zeros(nf, np.int32)
    bc_areas = {}
    nface = 0
    for label,kind,lo,hi,off,conn in sections(z):
        if kind == 23:
            nface += 1
            require(label==name and (lo,hi)==(nf+1,nf+nc) and len(conn)==nf+ni, 'NFACE range')
            require(np.min(conn)>=-ni and np.max(conn)<=nf and np.all(conn!=0), 'illegal face ID')
            cells = np.repeat(np.arange(nc,dtype=np.int32),np.diff(off))
            pos = conn>0
            for sign,vec,want in ((1,pos,own),(-1,~pos,other)):
                idx = sign*conn[vec]-1
                require(np.all(np.bincount(idx,minlength=len(want))==1), 'missing/duplicate face')
                require(np.array_equal(cells[vec],want[idx]), 'wrong owner or NFACE sign')
            continue
        require(kind==22 and 1<=lo<=hi<=nf and not sizes[lo-1:hi].any(), 'face section overlap')
        require(1<=conn.min() and conn.max()<=len(p),'invalid point')
        sizes[lo-1:hi] = np.diff(off)
        if label=='InternalFaces':
            require((lo,hi)==(1,ni), 'internal range')
            continue
        bc = z['ZoneBC'][label]
        require(lo>ni and hi-lo+1==src['boundaries'][label] and list(data(bc,'PointRange'))==[lo,hi],
                'BC and section mismatch: '+label)
        require(text(bc,'GridLocation')=='FaceCenter' and text(bc,'FamilyName')==label,'BC location/family')
        expected = {'inlet':'BCInflow','outlet':'BCOutflow'}.get(label,
                    'BCWall' if label.startswith('wall_') else 'BCGeneral')
        require(bc[' data'][...].tobytes().decode()==expected,'BC type: '+label)
        q = p[conn-1]
        nxt = np.roll(q,-1,axis=0); nxt[off[1:]-1] = q[off[:-1]]
        normals = np.add.reduceat(np.cross(q,nxt),off[:-1],axis=0)*.5
        area = np.linalg.norm(normals,axis=1)
        require(np.all(area>0),'degenerate face')
        bc_areas[label] = float(area.sum())
        if label not in planes:
            continue
        y, sign = planes[label]
        require(abs(q[:,1]-y).max()<1e-9 and np.all(sign*normals[:,1]>0), 'interface plane/winding')
        polygons = [sh.Polygon(q[i:j][:,[0,2]]) for i,j in zip(off,off[1:])]
        require(np.all(sh.is_valid(polygons)), 'self-intersecting face: '+label)
        footprint = sh.union_all(polygons)
        require(abs(footprint.area - area.sum()) < 1e-6, 'overlap: '+label)
        masks[label] = footprint
    require(nface==1 and sizes.min()>=3 and set(bc_areas)==set(src['boundaries']), 'incomplete partitions')
    return dict(cells=nc, faces=nf, signed_incidence=nf+ni, boundary_faces=nf-ni,
                boundaries=len(bc_areas), boundary_area_mm2=bc_areas)


def audit(root):
    inv = json.loads((root/'inventory.json').read_text())
    path = root/'fan8025.cgns'
    with path.open('rb') as f:
        require(hashlib.file_digest(f,'sha256').hexdigest()==inv['mesh_sha256'], 'mesh changed')
    masks, stats, comparisons = {}, {}, []
    planes = {label:(pair['y_mm'], sign) for pair in inv['interfaces']
              for label,sign in zip(pair['names'],(-1,1))}
    with h5py.File(path) as h:
        base = h['base']
        require(b'Meter' in data(base,'DimensionalUnits').tobytes(),'SI units missing')
        zones = {k for k,v in base.items() if v.attrs.get('label')==b'Zone_t'}
        require(zones==set(inv['regions']),'zone names differ')
        for name,src in inv['regions'].items():
            stats[name] = audit_zone(base[name], name, src, root, planes, masks)
    require(set(masks)==set(planes), 'endpoint missing')
    for item in inv['interfaces']:
        a,b = (masks[k] for k in item['names'])
        error = a.symmetric_difference(b).area
        require(error<1e-6 and abs(a.area-item['area_mm2'])<1e-6,'unmatched interface '+str(item))
        comparisons.append(dict(names=item['names'], area_mm2=a.area,symmetric_difference_mm2=error))
    ports = [masks[p['names'][0]] for p in inv['interfaces'] if p['y_mm']==-25]
    require(len(ports)==8 and abs(sh.union_all(ports).area - sum(p.area for p in ports))<1e-6,
            'eight distinct exhaust windows required')
    result = dict(verified=True, mesh_sha256=inv['mesh_sha256'],zones=stats,interfaces=comparisons)
    (root/'audit-zones.json').write_text(json.dumps(result,indent=2),encoding='utf8')
    print('Verified',sum(s['cells'] for s in stats.values()),'cells,',sum(s['signed_incidence'] for s in stats.values()),
          'signed face references. Max unmatched projected area (mm2):',max(i['symmetric_difference_mm2'] for i in comparisons))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory',type=Path)
    audit(parser.parse_args().directory)
