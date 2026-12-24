"""Run: py -3.14 -B tests/verify_freeform.py build/freeform-1220/release/freeform
Independent h5py/VTK traversal of a generated and optionally re-exported double throat.
"""
from collections import Counter, defaultdict
from pathlib import Path
import json, sys
import h5py
import numpy as np
from vtkmodules.vtkFiltersVerdict import vtkMeshQuality as Q
from vtkmodules.vtkIOLegacy import vtkUnstructuredGridReader
from vtkmodules.util.numpy_support import vtk_to_numpy
from verify_round import check_cgns


def patch_check(name, bc, p):
    if name in ('face_2','face_4'):
        assert bc==('inflow' if name=='face_2' else 'outflow')
        assert np.max(abs(p[:,1]-(0 if bc=='inflow' else .010)))<1e-10
    elif name in ('face_5','face_6'):
        assert bc=='wall' and np.max(abs(p[:,0]-(0 if name=='face_5' else .0056)))<1e-10
    else:
        assert name in ('face_1','face_3') and bc=='wall'
        assert np.min(p[:,2]*(-1 if name=='face_1' else 1))>0 and np.ptp(p[:,2])>.0006


def clearance(sides, nodes, offsets, xyz, label):
    # Intersect each triangle with the mid-span plane. Z(Y) is piecewise
    # linear on each side here, so its difference is extremal at a breakpoint.
    curves=[]
    for wall in ('face_1','face_3'):
        segments=[]
        for i in sides[wall]:
            a,b,c=xyz[nodes[offsets[i]:offsets[i+1]]]*1000
            if min(a[0],b[0],c[0])>2.8 or max(a[0],b[0],c[0])<2.8:continue
            pts=[]
            for p,q in ((a,b),(b,c),(c,a)):
                if (p[0]<=2.8)!=(q[0]<=2.8):
                    val=p+(q-p)*((2.8-p[0])/(q[0]-p[0]));pts.append(tuple(val[1:]))
            if len(pts)==2 and abs(pts[0][0]-pts[1][0])>1e-10:segments.append(sorted(pts))
        seg=np.array(sorted(segments))
        assert np.max(abs(seg[:-1,1]-seg[1:,0]))<1e-8 and abs(seg[0,0,0])<1e-8 and abs(seg[-1,1,0]-10)<1e-8
        curves.append(np.vstack((seg[:,0],seg[-1,1])))
    y=np.unique(np.concatenate([c[:,0] for c in curves]))
    lo,hi=[np.interp(y,c[:,0],c[:,1]) for c in curves];gap=hi-lo
    assert gap.min()>0
    for mask in (y<5,y>=5):
        i=np.where(mask)[0][np.argmin(gap[mask])]
        print('%s X=2.8 mm: min Z clearance %.6f mm at Y=%.6f mm'%(label,gap[i],y[i]))
    return y,gap


def verify(folder,stem):
    data=json.loads((folder/'manifest.json').read_text(encoding='utf8'))
    qa=json.loads((folder/('quality_checks.json' if stem=='mesh' else 'reread.json')).read_text(encoding='utf8'))
    s=data['stats']; layers=s['meshing']['prism_layers']; top=qa['topology']
    assert qa['status']=='ok' and not qa['violations'] and layers['method']=='surface-front'
    assert not any(top[k] for k in ('orientation_errors','boundary_edges','non_closed_cells','duplicate_points'))
    patches={p['name']:p for p in data['patches']}
    assert set(patches)=={f'face_{i}' for i in range(1,7)}
    path=folder/stem
    n,nf=check_cgns(path.with_suffix('.cgns'),patches,check_patch=patch_check)
    assert (n,nf)==(s['cells'],s['faces'])
    with h5py.File(path.with_suffix('.cgns'),'r') as f:
        zone=f['base/Zone1']; sec=zone['NGON_n']
        off=sec['ElementStartOffset/ data'][:].ravel()
        ids=sec['ElementConnectivity/ data'][:].ravel()-1
        nface=zone['NFACE_n']
        starts=nface['ElementStartOffset/ data'][:].ravel();refs=nface['ElementConnectivity/ data'][:].ravel()
        coords=np.array([zone['GridCoordinates/Coordinate'+d+'/ data'][:].ravel() for d in 'XYZ']).T
    reader=vtkUnstructuredGridReader();reader.SetFileName(str(path.with_suffix('.vtk')));reader.Update()
    mesh=reader.GetOutput()
    assert mesh.GetNumberOfCells()==n and mesh.GetNumberOfPoints()==top['points']
    assert np.max(abs(vtk_to_numpy(mesh.GetPoints().GetData())-coords))<1e-12
    types=[mesh.GetCellType(i) for i in range(n)]
    codes={'prism':13,'polyhedron':42,'tet':10,'pyramid':14}
    assert Counter(types)=={codes[k]:v for k,v in top['cell_types'].items()}
    plan={};transitions=set()
    with (folder/'constant/polyMesh/meshflowLayers').open() as f:
        tag,faces,cells,request,cols,steps=f.readline().split()
        assert tag=='meshflowLayers-v1' and (int(faces),int(cells))==(nf,n)
        for _ in range(int(cols)):
            i,count,c,*v=map(int,f.readline().split());plan[i]=(count,c,tuple(sorted(v)))
        transitions={int(row) for row in f}
    assert len(transitions)==int(steps) and len(plan)==int(cols)
    assert Counter(types[i] for i in transitions)=={10:layers['transition_tets'],14:layers['transition_pyramids']}
    caps=defaultdict(list); opposite={}; terminal=defaultdict(set); height={};vol=[];sj=[]
    for i,t in enumerate(types):
        if t==42: continue
        c=mesh.GetCell(i); v=[c.GetPointId(k) for k in range(c.GetNumberOfPoints())]
        vol.append({10:Q.TetVolume,13:Q.WedgeVolume,14:Q.PyramidVolume}[t](c))
        if t==13:
            sj.append(Q.WedgeScaledJacobian(c))
            a,b=tuple(sorted(v[:3])),tuple(sorted(v[3:]))
            caps[a].append(i);caps[b].append(i);opposite[i,a]=b;opposite[i,b]=a
            height[i]=np.linalg.norm(coords[v[:3]]-coords[v[3:]],axis=1)
        elif i in transitions:
            for j in range(c.GetNumberOfFaces()):
                g=c.GetFace(j)
                if g.GetNumberOfPoints()==3: terminal[tuple(sorted(g.GetPointId(k) for k in range(3)))].add(i)
    assert min(vol)>0 and min(sj)>0 and all(len(v)<=2 for v in caps.values())
    side={}; walls=defaultdict(set); front=defaultdict(set)
    seen=set(); matched=set();hist=Counter();edges={};first=[]
    for name in layers['walls']:
        p=patches[name]; actual=Counter(); areas=Counter()
        for i in range(p['startFace'],p['startFace']+p['nFaces']):
            face=tuple(sorted(map(int,ids[off[i]:off[i+1]])))
            walls[name].add(i)
            planned,owner,key=plan[i]
            assert face==key and caps[face]==[owner]
            a,b,c=coords[list(face)];area=.5*np.linalg.norm(np.cross(b-a,c-a))
            count=0;prev=-1;cap=face
            while True:
                nxt=[j for j in caps[cap] if j!=prev]
                if not nxt: break
                assert len(nxt)==1 and nxt[0] not in seen
                prev=nxt[0];side[prev]=name;seen.add(prev);count+=1;cap=opposite[prev,cap]
            assert count==planned and layers['min_layers']<=count<=int(request)
            for j in terminal[cap]:side[j]=name
            first.extend(height[owner]);actual[count]+=1;hist[count]+=1;areas[count]+=area
            for a,b in zip(face,face[1:]+face[:1]):
                edge=tuple(sorted((a,b)));assert abs(edges.setdefault(edge,count)-count)<=1
            assert len(terminal[cap])<=1 and not matched.intersection(terminal[cap]);matched.update(terminal[cap])
        wall=qa['wall_layers'][name]
        assert wall['planned_coverage']==1 and not wall['missing_face_sample']
        assert dict(actual)=={int(k):v for k,v in wall['depth_histogram'].items()}
        assert abs(areas[int(request)]/sum(areas.values())-wall['coverage'])<1e-10
        print(name,'columns',dict(sorted(actual.items())),'full area %.5f%%'%(wall['coverage']*100))
    assert matched==transitions and len(seen)==types.count(13)==layers['prisms']
    # Count incidences of internal NGONs on the entire non-core cell set.
    # Two incidences cancel, one means the frozen interface with the fill.
    for i,name in side.items():
        for fid in refs[starts[i]:starts[i+1]]:
            k=abs(int(fid))-1
            if k<top['internal_faces']:front[name].symmetric_difference_update([k])
    assert all(len(front[name])==len(walls[name]) for name in layers['walls'])
    y,w=clearance(walls,ids,off,coords,'wall');t,g=clearance(front,ids,off,coords,'core')
    for mask in (y<5,y>=5):
        i=np.where(mask)[0][np.argmin(w[mask])]
        print('throat Y=%.6f mm: wall %.6f mm, core at same Y %.6f mm'%(y[i],w[i],np.interp(y[i],t,g)))
    assert dict(hist)=={int(k):v for k,v in layers['depth_histogram'].items()}
    assert np.max(abs(np.array(first)-.000085))<1e-12
    print(stem,'verified',len(seen),'wedges,',len(matched),'transitions; first edges (um)',np.round(np.quantile(first,[0,.5,1])*1e6,9))
    print('VTK min signed tet/pyramid/wedge volume',min(vol),'min Verdict wedge scaled Jacobian',min(sj))
    print('CAD volume difference (%)',100*(qa['metrics']['total_volume']*1e9/104.94247407781265-1))


if __name__=='__main__':
    for arg in sys.argv[1:]:
        folder=Path(arg);verify(folder,'mesh')
        if (folder/'reread.cgns').exists():verify(folder,'reread')
