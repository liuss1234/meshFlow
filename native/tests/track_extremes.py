"""Follow extreme FV faces across two independently audited STEP batches.

An intra-mesh ID is a locator only. Match unmoved coordinates in mm, use
reciprocal fixed-edge stencils for moved vertices, then look up the physical
face and confirm removals by containment in the same new cell. Refuse to
infer a match from a nearby centre alone. Inputs: joint_zones.py outputs.
"""
import argparse
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
from compare_dual import read_mesh
from joint_zones import rows, write


def dot(a,b):return np.einsum('ij,ij->i',a,b)


class Mesh:
    def __init__(self, folder):
        self.p,self.o,self.n,size,self.v = read_mesh(folder)
        self.p*=1000.
        self.s=np.r_[0,size.cumsum()]
        self.ni=len(self.n);self.nf=len(self.o)
        self.side=np.r_[self.o,self.n]
        self.cf=np.argsort(self.side)%self.nf
        self.idx=np.r_[0,np.bincount(self.side).cumsum()]
        self.next=np.roll(self.v,-1);self.next[self.s[1:]-1]=self.v[self.s[:-1]]
        self.by_vertex=np.argsort(self.v)
        self.vs=np.r_[0,np.bincount(self.v,minlength=len(self.p)).cumsum()]
        self.face=np.repeat(np.arange(self.nf,dtype=np.int32),size)
        self.angles(size)

    def angles(self,size):
        # Full projected moment integration, including faces now below 65°
        # and therefore absent from the overlay. No use of old face IDs.
        groups=lambda x:np.add.reduceat(x,self.s[:-1],axis=0)
        ref=groups(self.p[self.v])/size[:,None]
        u=self.p[self.v]-ref[self.face];v=self.p[self.next]-ref[self.face]
        cr=np.cross(u,v);vec=.5*groups(cr);area=np.linalg.norm(vec,axis=1)
        normal=vec/area[:,None]
        self.fc=ref+groups((u+v)*dot(cr,normal[self.face])[:,None])/(6*area[:,None])
        ids=np.r_[np.arange(self.nf),np.arange(self.ni)]
        def accum(vals):
            result=np.zeros((len(self.idx)-1,3));np.add.at(result,self.side,vals);return result
        seed=accum(self.fc[ids])/np.bincount(self.side)[:,None]
        shift=self.fc[ids]-seed[self.side]
        w=dot(vec[ids],shift);w[self.nf:]*=-1
        assert np.all(np.bincount(self.side,weights=w)>0), 'nonpositive volume'
        c=seed+.75*accum(shift*w[:,None])/np.bincount(self.side,weights=w)[:,None]
        # The auxiliary face-centre mean need not be in the kernel.
        # The FV check is signed support at the final integrated centre.
        assert np.all(dot(vec,self.fc-c[self.o])>0), 'reversed owner pyramid'
        assert np.all(dot(vec[:self.ni],c[self.n]-self.fc[:self.ni])>0), 'reversed neighbour pyramid'
        self.area=vec;self.centres=c;self.volume=np.bincount(self.side,weights=w)/3.
        d=c[self.n]-c[self.o[:self.ni]]
        self.theta=np.degrees(np.arccos(np.clip(dot(d,normal[:self.ni])/np.linalg.norm(d,axis=1),-1,1)))

    def vertices(self,i):return self.v[self.s[i]:self.s[i+1]]
    def incident(self,a):return self.by_vertex[self.vs[a]:self.vs[a+1]]
    def ring(self,a):return set(self.next[self.incident(a)])
    def faces(self,a):return self.face[self.incident(a)]
    def cells(self,a):
        ids=self.faces(a);return set(self.o[ids])|set(self.n[ids[ids<self.ni]])
    def nodes(self,c):return {a for i in self.cf[self.idx[c]:self.idx[c+1]] for a in self.vertices(i)}


def vertex_pairs(old,new):
    def coords(p):
        keys={tuple(row):i for i,row in enumerate(np.round(p,9))}
        if len(keys)!=len(p):raise ValueError('ambiguous physical coordinates')
        return keys
    a,b=coords(old.p),coords(new.p)
    pairs={k:b[p] for p,k in a.items() if p in b}
    free=set(range(len(new.p)))-set(pairs.values());unmapped=set(range(len(old.p)))-pairs.keys()
    # Require at least three identical unmoved one-ring anchors, a short
    # displacement and unambiguous mutual best overlap in each direction.
    links=defaultdict(list);back=defaultdict(list)
    for i in unmapped:
        anchors={pairs[u] for u in old.ring(i) if u in pairs}
        candidates={v for u in anchors for v in new.ring(u) if v in free}
        for j in candidates:
            same=anchors & new.ring(j)
            if len(same)<3:continue
            radius=np.median(np.linalg.norm(new.p[list(same)]-old.p[i],axis=1))
            d=np.linalg.norm(new.p[j]-old.p[i]);score=len(same)
            if d<.6*radius:
                links[i].append((score,j));back[j].append((score,i))
    def choice(lst):
        order=sorted(lst,reverse=True)
        return order[0][1] if len(order)==1 or order[0][0]>order[1][0] else None
    moved=set()
    for i,c in links.items():
        j=choice(c)
        if j is not None and choice(back[j])==i:pairs[i]=j;moved.add(i)
    return pairs,moved


def match_face(a,b,i,pairs):
    ring=a.vertices(i)
    if any(v not in pairs for v in ring):return 'unresolved',None,None
    points={pairs[v] for v in ring}
    found=[f for f in b.faces(min(points)) if f<b.ni and set(b.vertices(f))==points]
    if len(found)==1:
        k=found[0]
        return ('residual' if b.theta[k]>80 else 'improved'),k,None
    if found:return 'unresolved',None,None
    l,r=a.nodes(a.o[i]),a.nodes(a.n[i]);both=l|r
    if any(v not in pairs for v in both):return 'unresolved',None,None
    overlap=set.intersection(*(b.cells(pairs[v]) for v in ring))
    # Require proof that *both complete old cell footprints* are in one
    # new polyhedron, not just absence of the original face in the CSV.
    cells=[c for c in overlap if {pairs[v] for v in both}<=b.nodes(c)]
    if len(cells)==1:return 'absorbed',None,cells[0]
    return 'unresolved',None,None


def track(before,after,control,out,review=None):
    old=rows(control/'extreme.csv');new=rows(out/'extreme.csv')
    def key(r):return r['case'],*(round(float(r[k]),7) for k in ['x_mm','y_mm','z_mm'])
    if review:
        independent={key(r):r for r in rows(review)}
        assert len(independent)==len(old) and all(key(r) in independent and abs(float(independent[key(r)]['capcore_deg'])-float(r['fv_angle_deg']))<1.e-7 for r in old)
    trace=[];used=set()
    for name in sorted({r['case'] for r in old+new}):
        a=Mesh(before/name/'mesh');b=Mesh(after/name/'mesh')
        for m,table in ((a,old),(b,new)):
            subset={int(r['face_id']):r for r in table if r['case']==name}
            assert set(subset)==set(np.flatnonzero(m.theta>80)),name
            for i,r in subset.items():
                assert abs(float(r['fv_angle_deg'])-m.theta[i])<1.e-7
                assert np.linalg.norm(m.fc[i]-[float(r[k]) for k in ['x_mm','y_mm','z_mm']])<1.e-6
        pairs,moved=vertex_pairs(a,b)
        count=Counter()
        for r in (r for r in old if r['case']==name):
            i=int(r['face_id']);status,j,cell=match_face(a,b,i,pairs)
            row=dict(case=name,result=status,old_face=i,old_deg=a.theta[i],old_group=r['group'],
                     old_x_mm=r['x_mm'],old_y_mm=r['y_mm'],old_z_mm=r['z_mm'],
                     moved_nodes=sum(v in moved for v in a.vertices(i)),union_cell=cell)
            count[status]+=1
            if j is not None:
                assert (name,j) not in used;used.add((name,j))
                row.update(new_face=j,new_deg=b.theta[j],new_x_mm=b.fc[j,0],new_y_mm=b.fc[j,1],
                           new_z_mm=b.fc[j,2],shift_mm=np.linalg.norm(a.fc[i]-b.fc[j]),
                           new_owner=b.o[j],new_neighbour=b.n[j])
            trace.append(row)
        for r in (r for r in new if r['case']==name and (name,int(r['face_id'])) not in used):
            j=int(r['face_id']);status='unpaired_new' if count['unresolved'] else 'new'
            trace.append(dict(case=name,result=status,new_face=j,new_deg=b.theta[j],new_x_mm=b.fc[j,0],
                              new_y_mm=b.fc[j,1],new_z_mm=b.fc[j,2],new_owner=b.o[j],new_neighbour=b.n[j]))
            count[status]+=1
        print(name,dict(count),len(moved),'moved points',len(a.p)-len(pairs),'not mapped',flush=True)
        del a,b
    write(out/'tracked.csv',trace)
    print('Total',Counter(t['result'] for t in trace))


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    for key in ('before','after','control','out'):ap.add_argument(key,type=Path)
    ap.add_argument('--review',type=Path,help='optional independent capcore position CSV')
    track(**vars(ap.parse_args()))


