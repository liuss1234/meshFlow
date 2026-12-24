"""Run: py -3.14 tests/verify_round.py build/curve-1220/{pipe,annulus}
Needs h5py, numpy and vtk. Also checks reread.cgns/vtk if present.
"""
import sys
import math
from pathlib import Path
import json
from vtkmodules.vtkFiltersVerdict import vtkMeshQuality
from collections import Counter
import h5py, numpy as np
from vtkmodules.vtkIOLegacy import vtkUnstructuredGridReader

def check_cgns(path, patches_by_name, inner=0, check_patch=None):
    with h5py.File(path, 'r') as f:
        z = f['base/Zone1']
        points, cells, _ = z[' data'][:].flatten()
        def read(name):
            section = z[name]
            ids = section['ElementRange/ data'][:].flatten()
            off = section['ElementStartOffset/ data'][:].flatten()
            v = section['ElementConnectivity/ data'][:].flatten()
            assert off[0]==0 and off[-1]==len(v) and np.all(np.diff(off)>=3)
            assert len(off)==ids[1]-ids[0]+2
            return ids, [list(map(int, v[i:j])) for i,j in zip(off,off[1:])]
        fr,faces = read('NGON_n')
        cr,volumes = read('NFACE_n')
        assert len(volumes)==cells and fr[0]==1 and fr[1]<cr[0]
        assert all(min(f)>0 and max(f)<=points and len(f)==len(set(f)) for f in faces)
        refs=Counter(fid for c in volumes for fid in c)
        assert all(0<abs(k)<=len(faces) for k in refs)
        assert all(refs[k]==1 and refs[-k]<=1 for k in range(1,len(faces)+1))
        patches=[]
        coords=np.array([z['GridCoordinates/Coordinate'+d+'/ data'][:].flatten() for d in 'XYZ']).T
        assert set(z['ZoneBC']) == set(patches_by_name)
        radii=[]
        for name,bc in z['ZoneBC'].items():
            start,end=bc['PointRange/ data'][:].flatten()
            patches.extend(range(start,end+1))
            patch=patches_by_name[name]
            assert (start,end)==(patch['startFace']+1,patch['startFace']+patch['nFaces'])
            label={'wall':b'BCWall','inflow':b'BCInflow','outflow':b'BCOutflow'}[patch['bc']]
            assert bc[' data'][:].tobytes()==label and bc['GridLocation/ data'][:].tobytes()==b'FaceCenter'
            assert bc['FamilyName/ data'][:].tobytes()==name.encode()
            assert f['base/'+name+'/FamilyBC/ data'][:].tobytes()==label
            ids=np.unique([n-1 for k in range(start,end+1) for n in faces[k-1]])
            p=coords[ids]
            if check_patch is not None:
                check_patch(name,patch['bc'],p)
            elif label==b'BCWall':
                r=np.hypot(p[:,1],p[:,2]); assert np.ptp(r)<1e-11
                radii.append(round(float(r[0]),9))
            else:
                assert np.max(abs(p[:,0]-(0.012 if label==b'BCOutflow' else 0)))<1e-11
        if check_patch is None:
            assert sorted(radii)==([inner,0.006] if inner else [0.006])
        assert sorted(patches)==[k for k in range(1,len(faces)+1) if not refs[-k]]
        for i,volume in enumerate(volumes):
            edges=Counter()
            for k in volume:
                face=faces[abs(k)-1]
                if k<0: face=face[::-1]
                edges.update(zip(face,face[1:]+face[:1]))
            assert all(count==1 and edges[b,a]==1 for (a,b),count in edges.items()), ('open or inverted',i)
        print(path, 'points/cells/faces:', points,cells,len(faces), 'boundary polygons >=5:',sum(len(faces[k-1])>=5 for k in patches),'all cell shells closed and oriented')
        return int(cells),len(faces)


def verify(folder, stem):
    data=json.loads((folder/'manifest.json').read_text(encoding='utf-8'))
    quality=json.loads((folder/'quality_checks.json').read_text(encoding='utf-8'))
    assert quality['status']=='ok' and not data['warnings']
    stats=data['stats']; layers=stats['meshing']['prism_layers']
    assert layers['method']=='radial' and layers['layers']==5 and not layers['compressed']
    patches={p['name']:p for p in data['patches']}
    inner=0.0025 if folder.name=='annulus' else 0.
    path=folder/stem
    n,nf=check_cgns(path.with_suffix('.cgns'),patches,inner)
    vtk=vtkUnstructuredGridReader()
    vtk.SetFileName(str(path.with_suffix('.vtk'))); vtk.Update()
    m=vtk.GetOutput()
    types=Counter(m.GetCellType(i) for i in range(n))
    assert m.GetNumberOfCells()==n and types=={13:layers['prisms'],42:stats['cell_types']['polyhedron']}
    assert nf==stats['faces']
    vols=[]; jac=[]; measured=Counter(); xyzset=set()
    for i in range(n):
        if m.GetCellType(i)!=13: continue
        c=m.GetCell(i)
        assert c.GetNumberOfPoints()==6 and c.GetNumberOfFaces()==5
        vols.append(vtkMeshQuality.WedgeVolume(c)); jac.append(vtkMeshQuality.WedgeScaledJacobian(c))
        xyz=np.array([m.GetPoint(c.GetPointId(j)) for j in range(6)])
        r=np.hypot(xyz[:,1],xyz[:,2]).reshape(2,3)
        assert np.max(np.ptp(r,axis=1))<1e-10
        if abs(r.max()-.006)<1e-10:
            for p in xyz:
                if abs(p[0])<1e-10 and abs(np.hypot(*p[1:])-.006)<1e-10: xyzset.add(tuple(p[1:]))
        wall='inner' if r.mean()<.004 else 'outer'
        a,b=r.mean(axis=1); measured[(wall,round(abs(a-b),12))]+=1
    assert min(jac)>0 and min(vols)>0
    walls=['outer','inner'] if inner else ['outer']
    cols=layers['interface_faces']//len(walls)
    assert measured==Counter({(w,round(.00008*1.2**k,12)):cols for w in walls for k in range(5)})
    segments=len(xyzset); assert segments>=48
    area_factor=.5*segments*math.sin(2*math.pi/segments)
    h=.000595328
    expected=.012*area_factor*(.006**2-(.006-h)**2+((inner+h)**2-inner**2 if inner else 0))
    assert abs(sum(vols)-expected)<1e-14
    v=.012*area_factor*(.006**2-inner**2)
    assert abs(quality['metrics']['total_volume']-v)<1e-14
    print('VTK types',types,'minimum VTK wedge SJ',min(jac),'minimum wedge volume m3',min(vols))
    print('layer thickness mm per side:',[round(.08*1.2**k,6) for k in range(5)], 'verified columns per wall',cols)
    print('sectors',segments,'faceted vs analytic CAD volume error %',100*(area_factor/math.pi-1))
    print('BC labels, locations, radii, families and cap positions verified')

if __name__=='__main__':
    assert len(sys.argv)>1
    for arg in sys.argv[1:]:
        folder=Path(arg)
        verify(folder,'mesh')
        if (folder/'reread.cgns').exists(): verify(folder,'reread')
