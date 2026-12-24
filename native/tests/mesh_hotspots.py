"""Write per-face CSV and VTK overlays from an audited STEP regression. Does not edit the meshes."""
import argparse, csv, json, math, re
from pathlib import Path
import h5py
import numpy as np


def load(path):
    return json.loads(path.read_text('utf-8-sig'))


def labels(path):
    body=path.read_text('ascii').split('\n(\n',1)[1].rsplit('\n)',1)[0]
    return np.fromstring(body,dtype=np.int32,sep=' ')


def vtk_overlay(path,points,loops,starts,ids,fields):
    # Keep actual polygons and metre coordinates for overlay on mesh.vtk.
    from vtkmodules.vtkCommonCore import vtkPoints
    from vtkmodules.vtkCommonDataModel import vtkPolyData,vtkCellArray
    from vtkmodules.util.numpy_support import numpy_to_vtk
    from vtkmodules.vtkIOLegacy import vtkPolyDataWriter,vtkPolyDataReader
    grid=vtkPolyData();pts=vtkPoints();cells=vtkCellArray();mapped={}
    pts.SetDataTypeToDouble()
    for i in ids:
        ring=loops[starts[i]:starts[i+1]]
        cells.InsertNextCell(len(ring))
        for v in ring:
            if v not in mapped:mapped[v]=pts.InsertNextPoint(*points[v])
            cells.InsertCellPoint(mapped[v])
    grid.SetPoints(pts);grid.SetPolys(cells)
    for k,arr in fields.items():
        data=numpy_to_vtk(arr,deep=True);data.SetName(k);grid.GetCellData().AddArray(data)
    grid.GetCellData().SetActiveScalars('issue_mask')
    writer=vtkPolyDataWriter();writer.SetFileName(str(path));writer.SetInputData(grid);writer.SetFileTypeToBinary()
    if not writer.Write():raise IOError(str(path))
    reader=vtkPolyDataReader();reader.SetFileName(str(path));reader.Update()
    result=reader.GetOutput()
    if result.GetNumberOfCells()!=len(ids) or not result.GetCellData().HasArray('face_id'):
        raise ValueError('VTK overlay read-back failed: '+str(path))


def extract(folder,out,logs):
    model,mode=folder.parent.name,folder.name
    tag=model+'-'+mode
    m=folder/'mesh';p=m/'constant/polyMesh';audit=load(folder/'audit.json')
    if not audit['cgns_polyMesh_match']:raise ValueError('needs audited CGNS')
    q=load(m/'quality_checks.json');threshold=q['criteria']
    own=labels(p/'owner');nei=labels(p/'neighbour');nf=len(own);ni=len(nei);nc=audit['cells']
    with h5py.File(m/'mesh.cgns','r') as h:
        def data(k):return h['base/Zone1/'+k+'/ data'][...].ravel()
        points=np.column_stack([data('GridCoordinates/Coordinate'+axis) for axis in 'XYZ'])
        s=data('NGON_n/ElementStartOffset').astype(np.int64)
        v=(data('NGON_n/ElementConnectivity')-1).astype(np.int32)
    depth=np.full(nf,-1,dtype=np.int32);short=np.zeros(nf,dtype=bool)
    if (p/'meshflowLayers').is_file():
        with (p/'meshflowLayers').open() as f:
            _,faces,cells,requested,count,_=f.readline().split()
            if (int(faces),int(cells))!=(nf,nc):raise ValueError('wrong layer numbering')
            for _ in range(int(count)):
                i,d,c,*ring=map(int,f.readline().split())
                if not (ni<=i<nf and c==own[i] and np.array_equal(ring,v[s[i]:s[i+1]])):
                    raise ValueError('mismatched wall loop')
                depth[i]=d;short[i]=d<int(requested)
    patches={}
    for name,count,start in re.findall(r'(?ms)^\s*(\S+)\s*\{[^{}]*?nFaces\s+(\d+);\s*startFace\s+(\d+);',(p/'boundary').read_text()):
        for f in range(int(start),int(start)+int(count)):patches[f]=name
    if len(patches)!=nf-ni:raise ValueError('incomplete patch map')
    # Projected first moments about local face and cell origins. Use the
    # actual support radius of each face for finite-volume skewness.
    def dot(a,b):return np.einsum('ij,ij->i',a,b)
    def norm(a):return np.linalg.norm(a,axis=1)
    def group(a):return np.add.reduceat(a,s[:-1],axis=0)
    n=np.diff(s);i=np.repeat(np.arange(nf,dtype=np.int32),n)
    j=np.roll(v,-1);j[s[1:]-1]=v[s[:-1]]
    ref=group(points[v])/n[:,None]
    u=points[v]-ref[i];w=points[j]-ref[i];cross=np.cross(u,w)
    area=group(cross)*.5;mag=norm(area);normal=area/mag[:,None]
    projection=dot(cross,normal[i]);length=norm(cross)
    twist=np.minimum.reduceat(np.divide(projection,length,out=np.ones_like(length),where=length>0),s[:-1])
    cf=ref+group((u+w)*projection[:,None])/(6*mag[:,None])
    del u,w,cross,projection,length,j,ref
    nb=np.r_[own,nei];fi=np.r_[np.arange(nf),np.arange(ni)]
    def accum(x):
        y=np.zeros((nc,3));np.add.at(y,nb,x);return y
    seed=accum(cf[fi])/np.bincount(nb)[:,None];offset=cf[fi]-seed[nb]
    pyr=dot(area[fi],offset);pyr[nf:]*=-1
    cc=seed+.75*accum(offset*pyr[:,None])/np.bincount(nb,weights=pyr)[:,None]
    co=cf-cc[own];ho=dot(normal,co);span=cc[nei]-cc[own[:ni]];gap=dot(normal[:ni],span)
    invalid=ho<=0;invalid[:ni]|=gap<=ho[:ni]
    angle=np.full(nf,-1.);angle[:ni]=np.degrees(np.arccos(np.clip(gap/norm(span),-1,1)))
    tangent=co-normal*ho[:,None];tangent[:ni]=co[:ni]-span*(ho[:ni]/gap)[:,None]
    distance=norm(tangent)
    support=np.maximum.reduceat(np.abs(dot(points[v]-cf[i],tangent[i])),s[:-1])
    radius=np.r_[.2*norm(span),.4*np.abs(ho[ni:])]
    denom=np.maximum(support,radius*distance)
    skew=np.divide(distance**2,denom,out=np.zeros(nf),where=denom>0)
    high=angle>threshold['non_orthogonal_warn'];fold=twist<threshold['min_twist']
    # 3.5 only marks a review band; it does not change a pass/fail criterion.
    mask=high.astype(np.int32)+2*fold+4*short+8*(skew>=3.5)+16*invalid
    ids=np.flatnonzero(mask);adj=np.r_[nei,np.full(nf-ni,-1,dtype=np.int32)]
    fields=dict(issue_mask=mask[ids],face_id=ids.astype(np.int32),owner=own[ids],neighbour=adj[ids],
                fv_angle_deg=angle[ids],fv_skew=skew[ids],fan_twist=twist[ids],depth_plan=depth[ids])
    if len(ids):
        with (out/(tag+'.csv')).open('x',encoding='utf-8-sig',newline='') as f:
            writer=csv.writer(f);writer.writerow([*fields,'patch','x_mm','y_mm','z_mm'])
            for k,face in enumerate(ids):
                writer.writerow([*(a[k] for a in fields.values()),patches.get(face,''),*(cf[face]*1000)])
        vtk_overlay(out/(tag+'.vtk'),points,v,s,ids,fields)
    summary=dict(case=model+'/'+mode,flagged=len(ids),fv_nonortho65=high.sum(),twist_below_002=fold.sum(),
                 short_plans=short.sum(),skew_review=(skew>=3.5).sum(),skew_above4=(skew>4).sum(),
                 unsupported=invalid.sum(),max_fv_skew=skew.max(),max_fv_angle=angle.max(),
                 worst_angle_face=angle.argmax(),worst_skew_face=skew.argmax(),cad_delta_pct=audit['volume_delta_pct'])
    if logs:
        text=(logs/(tag+'.log')).read_text('utf8',errors='replace')
        def val(pattern,default='0'):
            a=re.search(pattern,text);return a[1] if a else default
        summary.update(order_error=int('not in upper triangular order' in text),
                       of_pyramid=int(val(r'Error in face pyramids: (\d+)')),
                       of_skew4=int(val(r'(\d+) highly skew faces')),
                       of_over65=int(val(r'65 degrees\) faces: (\d+)')),
                       of_max_skew=float(val(r'Max skewness = ([0-9.eE+-]+)','nan')),
                       of_max_angle=float(val(r'Mesh non-orthogonality Max: ([0-9.eE+-]+)','nan')),
                       of_ok=int('Mesh OK.' in text and 'Failed ' not in text and 'End' in text))
        summary['of_reproduced']=int(summary['of_over65']==high.sum() and summary['of_pyramid']==invalid.sum()
            and summary['of_skew4']==(skew>4).sum() and math.isclose(summary['of_max_skew'],skew.max(),rel_tol=1e-5)
            and math.isclose(summary['of_max_angle'],angle.max(),rel_tol=1e-5))
    return summary


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('batch',type=Path);ap.add_argument('out',type=Path);ap.add_argument('--logs',type=Path)
    args=ap.parse_args();args.out.mkdir(parents=True,exist_ok=False)
    rows=[]
    for p in sorted(args.batch.glob('*/*/audit.json')):
        row=extract(p.parent,args.out,args.logs);rows.append(row)
        print(row['case'],row['flagged'],row.get('of_reproduced','-'),flush=True)
    if len(rows)!=26:raise ValueError('expected 26 audited cases')
    with (args.out/'summary.csv').open('x',encoding='utf-8-sig',newline='') as f:
        writer=csv.DictWriter(f,rows[0].keys());writer.writeheader();writer.writerows(rows)
    if args.logs and any(not x['of_reproduced'] for x in rows):raise ValueError('inspect mismatched OF14 metrics')


if __name__=='__main__':main()
