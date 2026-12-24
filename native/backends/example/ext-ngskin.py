"""Reference third-party *surface only* provider. No MeshFlow or Gmsh imports."""
from pathlib import Path
import hashlib
import json
import sys
import time


def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def surface(root,req):
    import numpy as np
    import netgen
    from netgen import libngpy
    from netgen.occ import OCCGeometry
    from netgen.meshing import MeshingStep,MeshingParameters
    shape_path=root/'cad.brep'
    if req['protocol']!='meshflow.stage/1' or req['op']!='surface' or sha(shape_path)!=req['brep_sha256']:
        raise ValueError('input fingerprint or contract mismatch')
    s=req['size']; h=s['max']
    if s.get('contract')!='meshflow.spatial/1' or not 0<s['grading']<=1 or not 0<s['min']<=h:
        raise ValueError('unsupported size field')
    scale=req['parameters'].get('surface_scale',1.)
    if not 0.65<=scale<=1. or h*scale<s['min']:raise ValueError('invalid surface_scale')
    shape=OCCGeometry(str(shape_path)).shape
    pending={int(i):(a,np.array(xyz)) for i,a,*xyz in req['faces']}
    for face in shape.faces:
        a=face.mass; x=np.array(list(face.center))
        scores=sorted((abs(a-y)/max(a,1.e-20)+np.linalg.norm(x-z)/max(h,a**.5),i) for i,(y,z) in pending.items())
        if not scores or scores[0][0]>1e-4 or (len(scores)>1 and scores[1][0]-scores[0][0]<1e-10):
            raise ValueError('CAD identification is not unique')
        i=scores[0][1];del pending[i];face.name='mf_'+str(i)
        if str(i) in s['local']:face.maxh=max(s['min'],s['local'][str(i)]*scale)
    if pending:raise ValueError('incomplete CAD map')
    mp=MeshingParameters(maxh=h*scale,minh=s['min'],grading=s['grading'],
              perfstepsend=MeshingStep.MESHSURFACE,secondorder=False,quad_dominated=False)
    sites=s['sites'];disk=s['disk_samples']
    if s['disks'] and not disk:raise ValueError('missing disk restrictions')
    for x,y,z,h0 in sites+disk:mp.RestrictH(x,y,z,h0)
    mesh=OCCGeometry(shape).GenerateMesh(mp=mp)
    pts=np.array([list(p.p) for p in mesh.Points()],dtype='<f8')
    b=mesh.Elements2D().NumPy()
    if len(mesh.Elements3D()) or not len(b) or np.any(b['type']!=10):
        raise ValueError('only first-order surface triangles are allowed')
    name={int(i):int(mesh.GetBCName(int(i)-1).removeprefix('mf_')) for i in np.unique(b['index'])}
    faces=np.column_stack((b['nodes'].astype('<i4')-1,[name[int(i)] for i in b['index']]))
    if set(name.values())!=set(req['patch_labels'].values()) or not np.isfinite(pts).all():raise ValueError('lost label or invalid coordinates')
    with (root/'skin.bin').open('wb') as f:
        np.array([len(pts),len(faces),0],dtype='<i4').tofile(f)
        pts.tofile(f);faces.astype('<i4').tofile(f)
    return dict(port_sites=len(sites),site_sha256=s['site_sha256'],disk_samples=len(disk),surface_points=len(pts),triangles=len(faces),tets=0,netgen=netgen.__version__,
                library_sha256=sha(Path(libngpy.__file__)),maxh=h*scale,meters_per_unit=req['meters_per_unit'])


def main():
    root=Path(sys.argv[1]);req=json.loads((root/'request.json').read_text('utf8'))
    r=dict(protocol='meshflow.stage/1',plugin='ext-ngskin',version='1.1',operation='surface',
           engine='Netgen OCC MESHSURFACE',fallback=False,ok=False)
    t=time.perf_counter()
    try:
        r.update(diagnostics=surface(root,req),ok=True)
    except Exception as err:
        r['error']=str(err);raise
    finally:
        r['seconds']=time.perf_counter()-t
        (root/'result.json').write_text(json.dumps(r,allow_nan=False),'utf8')


if __name__=='__main__':main()
