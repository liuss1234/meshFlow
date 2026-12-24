"""Secondary diagnostic: volume centroids vs vertex means. Not Fluent metrics."""
from pathlib import Path
import sys,json,csv
import numpy as np
from readfoam import foam, layer_data

def measure(folder,output=None):
    output=output or folder
    output.mkdir(exist_ok=True,parents=True)
    p,a,b,start,N,ids,o,n,nc,patch=foam(folder);ni=len(n)
    center=np.add.reduceat(p[a],start,axis=0)/N[:,None]
    # Centroid fan for warped faces, signed tetrahedra for volume moments.
    area_normal=.5*np.cross(p[a]-center[ids],p[b]-center[ids]);A=np.add.reduceat(area_normal,start,axis=0)
    normal=A/np.linalg.norm(A,axis=1)[:,None]
    def sum_cells(x):
        y=np.zeros((nc,)+x.shape[1:]);np.add.at(y,o,x);np.add.at(y,n,-x[:ni]);return y
    def moments(ref):
        V=(area_normal*(center[ids]-ref)).sum(1)/3
        M=(p[a]+p[b]+center[ids]+ref)*(V[:,None]*.25)
        vols=sum_cells(np.add.reduceat(V,start));assert vols.min()>0
        return sum_cells(np.add.reduceat(M,start,axis=0))/vols[:,None]
    c=moments(np.zeros(3));delta=np.abs(moments(np.array([40.,-10.,-40.]))-c).max()
    assert delta<1e-6
    v=c[n]-c[o[:ni]];L=np.linalg.norm(v,axis=1);h=(normal[:ni]*v).sum(1);assert (h>0).all()
    theta=np.degrees(np.arccos(np.clip(h/L,-1,1)))
    r=center[:ni]-c[o[:ni]];alpha=(normal[:ni]*r).sum(1)/h;w=np.minimum(alpha,1-alpha)
    skew=np.linalg.norm(r-v*alpha[:,None],axis=1)/L
    hot=np.flatnonzero((w<.05)|(theta>70)|(skew>4))
    with (output/'centroid-sensitivity.csv').open('w',encoding='utf-8-sig',newline='') as f:
        out=csv.writer(f);out.writerow(['face_id','owner','neighbour','X_mm','Y_mm','Z_mm','angle_deg','weight','skew'])
        for i in hot:out.writerow([i,o[i],n[i],*center[i],theta[i],w[i],skew[i]])
    result=dict(centers='signed first volume moments',origin_delta_mm=float(delta),angle_deg=float(theta.max()),weight=float(w.min()),skew=float(skew.max()),over_70=int(sum(theta>70)),over_90=int(sum(theta>90)),low_weight=int(sum(w<.05)),over_4=int(sum(skew>4)),faces=len(hot))
    # Identify the last cap from the reconstructed layer set and real face connectivity.
    # This fixture has only prisms and polyhedra and no prism on the inlet.
    if (folder/'constant/polyMesh/meshflowLayers').exists():
        counts=np.bincount(np.r_[o,n]);quads=np.bincount(np.r_[o,n],weights=np.r_[N==4,N[:ni]==4])
        prism=(counts==5)&(quads==3)&(np.bincount(np.r_[o,n],weights=np.r_[N==3,N[:len(n)]==3])==2)
        _,rim,poly,_=layer_data(folder,a,start,N,o,n,nc)
        prism |= poly
        core=~prism;core[rim]=False
        volume=sum_cells((A*center).sum(1)/3)
        high=core&(counts>=10)
        result['core_shape']=dict(cells=int(core.sum()),mean_faces=float(counts[core].mean()),
            ten_plus=int(high.sum()),ten_plus_volume_fraction=float(volume[high].sum()/volume[core].sum()))
        caps=np.flatnonzero((N[:ni]!=4)&(prism[o[:ni]]!=prism[n]))
        cap_prism=prism[o[caps]]
        ratio=np.where(cap_prism,(1-alpha[caps])/alpha[caps],alpha[caps]/(1-alpha[caps]))
        walls=json.loads((folder/'quality_checks.json').read_text('utf8'))['wall_layers']
        assert len(caps)==sum(w['transition_samples'] for w in walls.values()) and (ratio>0).all()
        assert np.isclose(ratio.max(),max(w['max_transition_ratio'] for w in walls.values()))
        result['outer_caps']={'samples':len(caps),'p05_p50_p95_max':np.percentile(ratio,[5,50,95,100]).tolist(),
                              'over_10':int((ratio>10).sum()),'over_10_fraction':float((ratio>10).mean())}
        # Count per-contact alerts, but also integrate exposed area, so replacing
        # six triangles by a single face cannot hide the original footprint.
        area=np.linalg.norm(A[caps],axis=1)
        def metrics(mask):
            i=caps[mask];weight=area[mask];angles=theta[i];r=ratio[mask]
            def p95(v):
                order=np.argsort(v);j=np.searchsorted(np.cumsum(weight[order]),weight.sum()*.95)
                return float(v[order[j]])
            return dict(contacts=len(i), area_mm2=float(weight.sum()),over_65=int((angles>65).sum()),
                        hot_fraction=float(weight[angles>65].sum()/weight.sum()),
                        over_10_fraction=float(weight[r>10].sum()/weight.sum()),
                        p95_deg=p95(angles),p95_ratio=p95(r),max_deg=float(angles.max()),max_ratio=float(r.max()))
        polygon=poly[np.where(cap_prism,o[caps],n[caps])]
        fitted=N[caps]>=5
        assert np.all(polygon[fitted])
        result['cap_area']={key:metrics(mask) for key,mask in [('all',ratio>0),('polygon',polygon),
            ('fitted',fitted),('split',polygon&~fitted)] if mask.any()}
        result['core_over_65']=int(((theta>65)&core[n]&core[o[:ni]]).sum())
        result['over_65']=int((theta>65).sum())
        with (output/'outer-caps.csv').open('w',encoding='utf-8-sig',newline='') as f:
            out=csv.writer(f);out.writerow(['face_id','X_mm','Y_mm','Z_mm','distance_ratio','angle_deg','weight'])
            for j in np.argsort(-ratio):
                i=caps[j];out.writerow([i,*center[i],ratio[j],theta[i],w[i]])
    print(result);(output/'centroid-sensitivity.json').write_text(json.dumps(result,indent=2),'utf8')
    assert not any(result[k] for k in ('over_90','low_weight','over_4')),result
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Do not disable assertions')
    measure(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else None)
