"""Independent checks on MeshFlow ASCII output (IDs zero based, coordinates in mm)."""
from pathlib import Path
import re
import numpy as np

def foam(folder, *, named=False):
    d=Path(folder)/'constant'/'polyMesh'
    def payload(f):
        s=(d/f).read_text('utf-8');return s.split('\n(\n',1)[1].rsplit('\n)',1)[0]
    p=np.fromstring(payload('points').replace('(','').replace(')',''),dtype=float,sep=' ').reshape(-1,3)*1000
    own=np.fromstring(payload('owner'),dtype=np.int32,sep=' '); other=np.fromstring(payload('neighbour'),dtype=np.int32,sep=' ')
    text=payload('faces'); size=np.fromiter((int(k) for k in re.findall(r'(?m)^(\d+)\(',text)),dtype=np.int64)
    v=np.fromstring(re.sub(r'\d+\(',' ',text).replace(')',' '),dtype=np.int32,sep=' ')
    assert len(v)==size.sum() and len(own)==len(size)
    start=np.cumsum(size)-size; vnext=np.roll(v,-1);vnext[start+size-1]=v[start]
    ids=np.repeat(np.arange(len(size),dtype=np.int32),size); nc=max(own.max(),other.max())+1
    patch=np.zeros(len(size),dtype=int)
    for k,count,idx in re.findall(r'face_(\d+)\s*\{[^}]*?nFaces\s+(\d+);[^}]*?startFace\s+(\d+);',payload('boundary')):
        patch[int(idx):int(idx)+int(count)]=int(k)
    if named:
        # Assembled zone names are not face_N. Do not fabricate CAD IDs:
        # this array is only a contiguous boundary-block index in this mode.
        cursor=len(other)
        entries=re.findall(r'([A-Za-z_]\w*)\s*\{[^}]*?nFaces\s+(\d+);[^}]*?startFace\s+(\d+);',payload('boundary'))
        for j,(_,count,idx) in enumerate(entries,1):
            if int(idx)!=cursor:raise ValueError('noncontiguous named patches')
            patch[cursor:cursor+int(count)]=j;cursor+=int(count)
        if cursor!=len(own):raise ValueError('incomplete named patches')
    if not (patch[len(other):]>0).all():raise ValueError('unmapped CAD patch')
    return p,v,vnext,start,size,ids,own,other,nc,patch



def layer_data(folder, a, start, size, owner, nbr, nc):
    """Verify v2/v3 wall records and recover polygon columns from real face incidence."""
    with (Path(folder)/'constant/polyMesh/meshflowLayers').open() as stream:
        magic,nf,ntotal,target,nb,nt=stream.readline().split()
        assert magic in ('meshflowLayers-v2','meshflowLayers-v3') and int(target)==4
        assert (int(nf),int(ntotal))==(len(owner),nc)
        rows=[]
        for _ in range(int(nb)):
            f,d,c,*loop=map(int,next(stream).split())
            assert len(nbr)<=f<len(owner) and c==owner[f] and d in range(5)
            assert len(loop)==3 or (magic.endswith('v3') and len(loop)>=5 and d==4)
            assert np.array_equal(loop,a[start[f]:start[f]+size[f]])
            rows.append((f,d,c))
        rim=np.fromstring(stream.read(),dtype=int,sep=' ')
    rows=np.asarray(rows);assert len(np.unique(rows[:,0]))==len(rows)
    assert len(rim)==len(np.unique(rim))==int(nt) and np.all((rim>=0)&(rim<nc))
    poly=np.zeros(nc,bool);stacks={}
    walls=rows[size[rows[:,0]]>=5]
    if len(walls):
        # CSR incidence. Each side must be a quadrilateral, leaving a single
        # same-size internal base or the original split contacts to the core.
        addr=np.r_[owner,nbr];order=addr.argsort();end=np.cumsum(np.bincount(addr))
        def opposite(i,c):
            assert i<len(nbr)
            return nbr[i] if owner[i]==c else owner[i]
        for wall,depth,c in walls:
            base=wall;cells=[];bases=[]
            for k in range(depth):
                assert not poly[c];poly[c]=True;cells.append(c);bases.append(base)
                ids=order[(end[c-1] if c else 0):end[c]]%len(owner)
                assert base in ids and (size[ids]==4).sum()==size[wall]
                tops=ids[(ids!=base)&(size[ids]!=4)]
                if k+1<depth:
                    assert len(tops)==1 and size[tops[0]]==size[wall]
                    base=tops[0];c=opposite(base,c)
                else:
                    if len(tops)==1:
                        assert size[tops[0]]==size[wall] and tops[0]<len(nbr)
                        # Reconstruct the upper perimeter from the lateral quads.
                        def loop(j):return a[start[j]:start[j]+size[j]].tolist()
                        low=set(loop(base));edges=set()
                        for j in ids[size[ids]==4]:
                            q=loop(j);side=[tuple(sorted((u,v))) for u,v in zip(q,q[1:]+q[:1]) if u not in low and v not in low]
                            assert len(side)==1;edges.update(side)
                        q=loop(tops[0]);assert edges=={tuple(sorted((u,v))) for u,v in zip(q,q[1:]+q[:1])}
                    else:
                        assert len(tops) in (size[wall],size[wall]-2) and np.all(size[tops]==3)
                    stacks[wall]=(cells,bases,tops)
        assert not poly[rim].any()
    return rows,rim,poly,stacks
