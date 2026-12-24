"""8025 regression: independent face arithmetic, layer traversal and VTK readback.
Run with normal Python (assertions enabled), numpy and vtk. No CFD solve.
"""
from pathlib import Path
import argparse,hashlib,json,subprocess
import numpy as np
from readfoam import foam, layer_data
from run import CASES,SHA256

def check_edges(a,b,ids,own,nbr,nc,npnt,stop):
    # Index each undirected edge within its cell, respecting the opposite
    # orientation for neighbours. Count incidence separately from winding.
    e=np.minimum(a,b).astype('int64')*npnt+np.maximum(a,b)
    key=np.r_[e*nc+own[ids],e[:stop]*nc+nbr[ids[:stop]]]
    sign=np.r_[a<b,a[:stop]>b[:stop]]
    order=key.argsort();pairs=key[order].reshape(-1,2)
    assert np.all(pairs[:,0]==pairs[:,1]) and np.all(pairs[1:,0]!=pairs[:-1,0])
    assert np.all(sign[order[::2]]!=sign[order[1::2]])


def check_vtk(folder,p,top):
    from vtkmodules.vtkIOLegacy import vtkUnstructuredGridReader
    from vtkmodules.util.numpy_support import vtk_to_numpy
    reader=vtkUnstructuredGridReader();reader.SetFileName(str(folder/'mesh.vtk'));reader.Update()
    grid=reader.GetOutput();points=vtk_to_numpy(grid.GetPoints().GetData())
    assert len(points)==len(p) and grid.GetNumberOfCells()==top['cells']
    assert abs(points*1000-p).max()<1e-8
    tags={10:'tet',12:'hex',13:'prism',14:'pyramid',42:'polyhedron'}
    try: cell_types=grid.GetCellTypes()
    except TypeError: cell_types=grid.GetCellTypesArray()
    types=vtk_to_numpy(cell_types).copy()
    assert {tags[k]:int(v) for k,v in zip(*np.unique(types,return_counts=True))}==top['cell_types']
    return types,grid


def layers(folder,q,types,area,center,normal,own,nbr,patch,N,grid,points,start):
    # Check an actual common triangular cap in BOTH VTK cells as well as the
    # single internal polyMesh face. Never infer this from cell counts.
    def cap_order(cell,ids):
        el=grid.GetCell(int(cell))
        for i in range(el.GetNumberOfFaces()):
            face=el.GetFace(i)
            if face.GetNumberOfPoints()!=len(ids):continue
            loop=[face.GetPointId(j) for j in range(len(ids))]
            if set(loop)==set(ids):
                k=loop.index(ids[0]);order=loop[k:]+loop[:k]
                if order==ids:return True
                assert order==[ids[0],*ids[:0:-1]], 'VTK changed the polygon cyclic order'
                return False
        raise ValueError(f'VTK cell {cell} has no cap {ids}')
    assert set(np.unique(types))=={13,42},'8025 requires ONLY prisms + polyhedra'
    assert q['topology']['disconnected_regions']==1
    rows,trans,poly,stacks=layer_data(folder,points,start,N,own,nbr,len(types))
    assert np.all(types[trans]==42) and np.all(types[poly]==42)
    faces,levels=rows[:,:2].T
    spec=json.loads((folder/'recipe.json').read_text('utf8'))
    selected=next(s['selector']['face_ids'] for s in spec['selections'] if s['name']==spec['boundary_layer']['selection'])
    assert np.array_equal(np.sort(faces),np.flatnonzero(np.isin(patch,selected)))
    assert np.all((levels>=0)&(levels<=4))
    caps={};seen=set();height=[];matched=set();core=set();rims=set(trans)
    for addr in [own,nbr]:
        for i in np.flatnonzero((types[addr]==13)&(N[:len(addr)]==3)):
            caps.setdefault(addr[i],[]).append(i)
    for f,d in zip(faces,levels):
        if f in stacks:
            cells,bases,contacts=stacks[f]
            height.append((center[f]-center[bases[1]])@normal[f]*1000)
            for k,base in enumerate(bases):
                ids=list(points[start[base]:start[base]+N[base]])
                assert cap_order(cells[k],ids)==(own[base]==cells[k]), 'VTK wall/base orientation'
                if k: assert cap_order(cells[k-1],ids)==(own[base]==cells[k-1]), 'VTK other side'
            for cap in contacts:
                last=cells[-1];cell=own[cap] if nbr[cap]==last else nbr[cap]
                assert cell not in rims and not poly[cell] and types[cell]==42 and cap not in matched
                ids=list(points[start[cap]:start[cap]+N[cap]]);assert len(set(ids))==N[cap]
                assert cap_order(last,ids)==(own[cap]==last) and cap_order(cell,ids)==(own[cap]==cell), 'VTK opposed cap winding'
                matched.add(cap);core.add(cell)
            continue
        cell=own[f];cap=f
        for k in range(d):
            assert cell>=0 and types[cell]==13 and cell not in seen
            seen.add(cell);i,j=caps[cell];assert cap in (i,j);cap=j if cap==i else i
            assert cap<len(nbr)
            if k==0:height.append((center[f]-center[cap])@normal[f]*1000)
            last=cell
            cell=own[cap] if nbr[cap]==cell else nbr[cap]
        assert cell>=0 and types[cell]==42
        if d==4:
            assert cell not in rims and cap not in matched
            ids=list(points[start[cap]:start[cap]+3]);assert len(set(ids))==3
            assert cap_order(last,ids)!=cap_order(cell,ids), 'VTK cap loops must be opposed'
            matched.add(cap);core.add(cell)
    assert len(seen)==int((types==13).sum())==levels.sum()-poly.sum()
    for tag in selected:
        row=q['wall_layers'][f'face_{tag}'];s=patch[faces]==tag
        assert abs(row['coverage']-area[faces[s&(levels==4)]].sum()/area[faces[s]].sum())<1e-10
        assert not row['missing_face_sample'] and row['terminated_facets']==sum(s&(levels==0))
    bare=(levels==0)&~np.isin(own[faces],trans)
    assert len(matched)==sum(w['transition_samples'] for w in q['wall_layers'].values()) and set(np.unique(levels))=={0,4}
    return dict(checked_common_caps=len(matched),direct_core_cells=len(core),
                polyhedral_core=int((types==42).sum())-len(trans)-int(poly.sum()),
                fitted_columns=sum(len(s[2])==1 for s in stacks.values()),
                polygon_wall_faces=len(stacks),polyhedral_layers=int(poly.sum()),
                polygon_area_fraction=float(area[faces[N[faces]>=5]].sum()/area[faces].sum()),verified_prisms=len(seen),wall_faces=len(faces),four_layers=int(sum(levels==4)),
                zero_layers=int(sum(levels==0)),bare_faces=int(bare.sum()),transition_cells=len(trans),
                full_area_mm2=float(area[faces[levels==4]].sum()),area_mm2=float(area[faces].sum()),
                full_coverage=float(area[faces[levels==4]].sum()/area[faces].sum()),
                first_height_um=np.percentile(height,[5,50,95]).tolist())


def verify(folder,exe=None):
    def data(name):return json.loads((folder/name).read_text(encoding='utf-8'))
    q=data('quality_checks.json');m=q['metrics'];top=q['topology'];manifest=data('manifest.json')
    assert manifest['input_sha256']==SHA256 and manifest['quality_status']==q['status']
    assert manifest['status']==('ok' if q['pass'] else 'quality_failed')
    for a in manifest['artifacts']:
        file=Path(a['path']);assert file.stat().st_size==a['bytes'] and hashlib.sha256(file.read_bytes()).hexdigest()==a['sha256']
    if exe:
        path=folder/'constant/polyMesh'
        for mode in ['check','quality']:
            extra=['--json',folder/'recheck.json'] if mode=='quality' else []
            with (folder/(mode+'-readback.txt')).open('wb') as log:
                rc=subprocess.run([exe,mode,path,*extra],stdout=log,stderr=subprocess.STDOUT).returncode
            assert rc==(0 if q['pass'] else 1),(folder,mode,rc)
        reread=data('recheck.json');assert reread['status']==q['status'] and reread['topology']==top
        for name in ['min_cell_volume','total_volume','max_non_orthogonality','min_face_weight','max_skewness']:
            assert np.isclose(m[name],reread['metrics'][name],rtol=1e-8,atol=1e-19)
    p,a,b,start,N,ids,o,n,nc,patch=foam(folder);ni=len(n);cut=start[ni]
    assert not any(top[k] for k in ('orientation_errors','winding_conflict_cells','non_closed_cells','boundary_edges','duplicate_points','degenerate_faces'))
    assert len(p)==top['points'] and len(o)==top['faces'] and nc==top['cells']
    assert (o[:ni]<n).all() and np.array_equal(np.unique(a),np.arange(len(p)))
    check_edges(a,b,ids,o,n,nc,len(p),cut)
    center=np.add.reduceat(p[a],start,axis=0)/N[:,None]
    vec=np.add.reduceat(np.cross(p[a]-center[ids],p[b]-center[ids]),start,axis=0)*.5
    def collect(x,sign=-1):
        out=np.zeros((nc,)+x.shape[1:]);np.add.at(out,o,x);np.add.at(out,n,sign*x[:ni]);return out
    V=collect((center*vec).sum(1))/3;residual=collect(vec);area=np.linalg.norm(vec,axis=1)
    closure=np.linalg.norm(residual,axis=1)/collect(area,1)
    assert closure.max()<1e-10 and V.min()>0 and (V-residual@np.array([50.,-22.,50.])/3).min()>0
    assert m['negative_volumes']==0
    assert np.isclose(V.sum(),m['total_volume']*1e9,rtol=1e-10) and abs(V.min()-m['min_cell_volume']*1e9)<1e-7
    unique=np.unique(np.r_[o[ids].astype(np.int64)*len(p)+a,n[ids[:cut]].astype(np.int64)*len(p)+a[:cut]])
    c=np.add.reduceat(p[unique%len(p)],np.flatnonzero(np.r_[1,np.diff(unique//len(p))]),axis=0)/np.bincount(unique//len(p))[:,None]
    normal=vec/area[:,None];d=c[n]-c[o[:ni]];length=np.linalg.norm(d,axis=1);dot=(d*normal[:ni]).sum(1)
    assert (dot>0).all()
    angle=np.degrees(np.arccos(np.clip(dot/length,-1,1)));r=center[:ni]-c[o[:ni]]
    alpha=(r*normal[:ni]).sum(1)/dot;weight=np.clip(np.minimum(alpha,1-alpha),0,.5)
    skew=np.linalg.norm(r-d*alpha[:,None],axis=1)/length
    assert np.allclose([angle.max(),weight.min(),skew.max()],[m['max_non_orthogonality'],m['min_face_weight'],m['max_skewness']],rtol=1e-7,atol=1e-9)
    assert q['criteria']['non_orthogonal_fail']==90 and q['criteria']['min_face_weight']==.05 and q['criteria']['skewness_fail']==4
    assert sum(angle>90)==m['non_orthogonality_faces_over_limit'] and sum(weight<.05)==m['low_weight_faces'] and sum(skew>4)==m['skew_faces_over_limit']
    types,grid=check_vtk(folder,p,top)
    result=dict(cells=int(nc),signed_volume_mm3=float(V.sum()),min_volume_mm3=float(V.min()),max_relative_closure=float(closure.max()),
                same_direction_edges=0,over_90=int(sum(angle>90)),over_70=int(sum(angle>70)),low_weight=int(sum(weight<.05)),skew_over_4=int(sum(skew>4)),
                vtk='coordinates and types verified',manifest='hashes verified',quality=q['status'])
    if folder.name=='blades':
        result['layers']=layers(folder,q,types,area,center,normal,o,n,patch,N,grid,a,start)
        info=result['layers'];core=manifest['stats']['polyhedral']
        assert core['remaining_tets']==0 and core['polyhedra']==info['polyhedral_core']==core['cells_after']
        dual=data('recipe.json')['boundary_layer'].get('honeycomb',False)
        assert core['strategy']==('freeform-dual' if dual else 'freeform-graph') and not top['orientation_errors']
        if dual:
            assert core['dual_seeds']>0 and core['fill']=='restricted-vertex-dual'
            assert info['full_coverage']>.95
            assert all(q['wall_layers'][f'face_{tag+10*j}']['coverage']>.95 for tag in (28,30) for j in range(7))
            if data('recipe.json')['boundary_layer'].get('polygon_walls'):
                assert info['polygon_area_fraction']>.5 and info['polygon_wall_faces']==core['polygon_wall_columns']
                assert info['polyhedral_layers']==core['polygon_layer_cells']
                if 'fitted_columns' in core:
                    assert info['fitted_columns']==core['fitted_columns']>0
                    assert info['checked_common_caps']==core['final_interface_faces']
                assert all(q['wall_layers'][f'face_{33+10*j}']['coverage']>.95 for j in range(7))
            assert m['min_face_twist']>=q['criteria']['min_twist']
        from collections import Counter
        import csv
        kind=np.where(types==13,'prism','core');kind=kind.astype('U12')
        records,rim,poly,_=layer_data(folder,a,start,N,o,n,nc)
        kind[rim]='rim';kind[poly]='poly_layer'
        counts=np.bincount(np.r_[o,n],minlength=int(nc))[kind=='core']
        assert len(counts)==info['polyhedral_core'] and counts.min()>=6
        result['core_face_count_histogram']={int(k):int(v) for k,v in zip(*np.unique(counts,return_counts=True))}
        part=np.zeros(nc,dtype=np.int32)
        for addr in (o,n):np.add.at(part,addr,N[:len(addr)]>=5)
        volume=V[kind=='core']
        result['core_shape']=dict(mean_faces=float(counts.mean()),ten_plus=int((counts>=10).sum()),
            ten_plus_volume_fraction=float(volume[counts>=10].sum()/volume.sum()),
            polygon_face_cells=int((part[kind=='core']>0).sum()),
            polygon_face_volume_fraction=float(volume[part[kind=='core']>0].sum()/volume.sum()))
        if dual:assert result['core_shape']['ten_plus_volume_fraction']>.5
        with (folder/'terminated-faces.csv').open('w',encoding='utf-8-sig',newline='') as f:
            out=csv.writer(f);out.writerow(['face_id','patch','owner','adjacent_cell','X_mm','Y_mm','Z_mm','area_mm2'])
            for i,depth,owner in records:
                if not depth:out.writerow([i,f'face_{patch[i]}',owner,kind[owner],*center[i],area[i]])
        def category(i):return '/'.join(sorted((kind[o[i]],kind[n[i]])))
        warnings=np.flatnonzero(angle>q['criteria']['non_orthogonal_warn'])
        ratio=np.minimum(V[o[:ni]],V[n])/np.maximum(V[o[:ni]],V[n]);assert abs(ratio.min()-m['min_volume_ratio'])<1e-8
        result['over_65_by_pair']=dict(Counter(category(i) for i in warnings))
        result['angle_p50_p95_p99_deg']=np.percentile(angle,[50,95,99]).tolist()
        result['max_angle_face']=int(angle.argmax());result['min_weight_face']=int(weight.argmin())
        with (folder/'critical-faces.csv').open('w',encoding='utf-8-sig',newline='') as f:
            out=csv.writer(f);out.writerow(['face_id','owner','neighbour','type','X_mm','Y_mm','Z_mm','nonortho_deg','face_weight','skew','volume_ratio'])
            extrema=[weight.argmin(),skew.argmax(),ratio.argmin()]
            extrema.extend(r['max_transition_face'] for r in q['wall_layers'].values())
            for i in np.union1d(warnings,np.array(extrema)):
                out.writerow([i,o[i],n[i],category(i),*center[i],angle[i],weight[i],skew[i],ratio[i]])
        assert q['cell_quality']['prism']['min']>0 and result['layers']['full_coverage']>=.85
    print(folder.name,result,flush=True)
    (folder/'audit.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    return q['pass']

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Do not disable assertions')
    ap=argparse.ArgumentParser();ap.add_argument('output',type=Path);ap.add_argument('--exe',type=Path)
    ap.add_argument('--cases',nargs='+',choices=CASES,default=CASES);args=ap.parse_args()
    results=[verify(args.output.resolve()/name,args.exe.resolve() if args.exe else None) for name in args.cases]
    if not all(results):raise SystemExit('One or more quality gates failed')
