"""Isolated MeshFlow provider. Invoked by backend.cpp, never by CAD input.
Binary arrays use little endian 0-based int32 connectivity and float64 points.
No implicit fallback. Native Netgen and OF runtimes are separate installations.
"""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time


def digest(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def netgen_job(work,req,info):
    import numpy as np
    import netgen
    import netgen.meshing as ng
    from netgen import libngpy as _meshing
    lib=Path(_meshing.__file__)
    info.update(engine='netgen-mesher',version=netgen.__version__,binary=str(lib),binary_sha256=digest(lib),
                optimizer='Netgen OptimizeVolumeMesh',mapping=req['size'])
    s=req['size'];h=s['max'];slope=s['grading']
    if not 0<slope<=1:raise ValueError('Netgen requires 0 < grading <= 1; no implicit clipping')
    if not 0<s['min']<=h:raise ValueError('bad size interval')
    local={int(k):v for k,v in s['local'].items()}
    # minh is a sizing request, not a lower bound on actual resulting edges.
    pars=dict(maxh=h,minh=s['min'],grading=slope,optsteps3d=0,secondorder=False,quad_dominated=False)
    mp=ng.MeshingParameters(**pars)
    t=time.perf_counter()
    if req['op']=='occ':
        from netgen.occ import OCCGeometry
        geo=OCCGeometry(str(work/'cad.brep'))
        shape=geo.shape
        faces=req['faces'];unmatched=set(range(len(faces)))
        if len(shape.faces)!=len(faces):raise ValueError('BREP face count differs from MeshFlow CAD')
        for f in shape.faces:
            x=np.array(list(f.center));area=float(f.mass)
            scores=[(abs(area-faces[i][1])/max(area,1.e-20)+np.linalg.norm(x-faces[i][2:])/max(h,area**.5),i) for i in unmatched]
            scores.sort()
            if scores[0][0]>1.e-4 or len(scores)>1 and scores[1][0]<scores[0][0]+1.e-10:
                raise ValueError('ambiguous BREP face: centroid and area are not unique')
            i=scores[0][1];unmatched.remove(i);label=faces[i][0]
            f.name='mf_'+str(label)
            if label in local:f.maxh=local[label]
        mesh=OCCGeometry(shape).GenerateMesh(mp=mp)
        info.update(surface='Netgen OCC',cad_faces=len(faces),optimizer='Netgen OCC + OptimizeVolumeMesh')
    else:
        with (work/'skin.bin').open('rb') as f:
            npnt,ntri=map(int,np.fromfile(f,'<i4',2))
            points=np.fromfile(f,'<f8',3*npnt).reshape(-1,3)
            skin=np.fromfile(f,'<i4',4*ntri).reshape(-1,4)
            if f.read(1) or len(points)!=npnt or len(skin)!=ntri:raise ValueError('invalid frozen surface length')
        tr=skin[:,:3]
        if not np.isfinite(points).all() or tr.min()<0 or tr.max()>=len(points):raise ValueError('invalid input triangle')
        if np.any(np.diff(np.sort(tr),axis=1)==0):raise ValueError('repeated triangle vertex')
        mesh=ng.Mesh(dim=3);mesh.AddPoints(points)
        labels={}
        for i,label in enumerate(np.unique(skin[:,3]),1):
            j=mesh.Add(ng.FaceDescriptor(surfnr=i,domin=1,domout=0,bc=i))
            labels[j]=int(label)
            mesh.AddElements(2,j,np.ascontiguousarray(tr[skin[:,3]==label]),0)
        mesh.CalcLocalH(slope,1)
        # Local labels apply only at the frozen skin. Near-interface disks
        # provide additional sampled size restrictions with Netgen grading.
        for label,target in local.items():
            for v in np.unique(tr[skin[:,3]==label]):mesh.RestrictLocalH(ng.Pnt(*points[v]),target)
        cloud=s.get('disk_samples',[]);sites=s.get('sites',[])
        if s['disks'] and not cloud:raise ValueError('missing disk constraints')
        for x,y,z,target in cloud+sites:mesh.RestrictLocalH(ng.Pnt(x,y,z),target)
        samples=len(cloud);info.update(port_sites=len(sites),site_sha256=s.get('site_sha256',''))
        info.update(surface='frozen',surface_file_sha256=digest(work/'skin.bin'),disk_samples=samples,
                    surface_points=npnt,surface_triangles=ntri)
        mesh.GenerateVolumeMesh(mp)
    info['fill_s']=time.perf_counter()-t
    t=time.perf_counter();mesh.OptimizeVolumeMesh(ng.MeshingParameters(**{**pars,'optsteps3d':3}))
    info['optimization_s']=time.perf_counter()-t
    x=np.array([list(pt.p) for pt in mesh.Points()],dtype='<f8')
    b=mesh.Elements2D().NumPy();cells=mesh.Elements3D().NumPy()
    if not len(cells) or np.any(cells['type']!=20) or np.any(b['type']!=10):
        raise ValueError('backend did not produce first-order triangles and tetrahedra')
    tris=b['nodes'].astype('<i4')-1;tets=cells['nodes'].astype('<i4')-1
    if req['op']=='occ':
        labels={int(i):int(mesh.GetBCName(int(i)-1).removeprefix('mf_')) for i in np.unique(b['index'])}
        if set(labels.values())!={a[0] for a in faces}:raise ValueError('missing OCC patch')
    result=np.column_stack((tris,np.array([labels[int(i)] for i in b['index']],dtype='<i4')))
    if req['op']=='fill':
        def canonical(arr):
            a=np.column_stack((np.sort(arr[:,:3],axis=1),arr[:,3]))
            return a[np.lexsort(a.T)]
        if not np.array_equal(points,x[:npnt]) or not np.array_equal(canonical(skin),canonical(result)):
            raise ValueError('Netgen changed frozen vertices, connectivity or patch labels')
        info['frozen_verified']=True
    if not np.isfinite(x).all() or tets.min()<0 or tets.max()>=len(x):raise ValueError('invalid netgen result')
    info.update(points=len(x),tets=len(tets),triangles=len(result))
    with (work/'tet.bin').open('wb') as f:
        np.array([len(x),len(result),len(tets)],dtype='<i4').tofile(f)
        x.tofile(f);result.astype('<i4').tofile(f);tets.tofile(f)


def foam_job(work,req,info):
    if os.name!='nt':raise RuntimeError('this provider is configured for the local FanOF14 WSL distribution')
    wsl=Path(os.environ['SystemRoot'])/'System32/wsl.exe'
    prefix=[str(wsl),'-d','FanOF14','--exec']
    def path(p):return subprocess.check_output(prefix+['wslpath','-a',p.as_posix()],timeout=40,encoding='utf8').strip()
    sh=Path(__file__).with_name('poly_dual.sh')
    info.update(engine='OpenFOAM',algorithm='polyDualMesh',feature_angle=60,script_sha256=digest(sh))
    with (work/'dual.log').open('wb') as log:
        rc=subprocess.run(prefix+['bash',path(sh),path(work)],stdout=log,stderr=subprocess.STDOUT,timeout=500).returncode
    text=(work/'dual.log').read_text('utf8',errors='replace')
    info.update(log_tail=text[-1400:],exit=rc)
    if rc or not (work/'identity.txt').is_file():raise RuntimeError('polyDualMesh failed: '+text[-600:])
    version,binary,check=(work/'identity.txt').read_text().splitlines()
    chk=(work/'check.log').read_text('utf8',errors='replace')
    info.update(version=version,binary_sha256=binary,check_sha256=check,check_log_tail=chk[-1300:],
                check_ok='Mesh OK.' in chk and 'Failed ' not in chk and 'End' in chk)
    if not info['check_ok']:raise ValueError('OpenFOAM rejected its converted dual: '+chk[-650:])


def main():
    work=Path(sys.argv[1]);req=json.loads((work/'request.json').read_text('utf8'))
    threads=int(req.get('threads',0) or 0)
    if threads>0:
        for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
            os.environ[key]=str(threads)
    start=time.perf_counter();info={'operation':req['op'],'worker_sha256':digest(__file__),'fallback':False}
    if threads>0:info['threads']=threads
    try:
        if req['op']=='foam':foam_job(work,req,info)
        elif req['op'] in ('fill','occ'):netgen_job(work,req,info)
        else:raise ValueError('unknown provider')
    except Exception as e:
        info.update(error=str(e),ok=False);raise
    else:info.update(ok=True)
    finally:
        info['seconds']=time.perf_counter()-start
        (work/'result.json').write_text(json.dumps(info,ensure_ascii=False,allow_nan=False,indent=2),'utf8')


if __name__=='__main__':main()

