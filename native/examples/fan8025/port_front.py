"""Fit a row of primal sites to the opposite zone's actual opening perimeter.
No changes to the surface size recipe, patch grouping or clipping tolerances.
This example is bound to the verified 8025 STEP; the port/1 reader is generic.
"""
import argparse
from collections import defaultdict
import json
import math
from pathlib import Path
import numpy as np
import shapely as sh
from assemble import PAIRS, REMAINDERS, outlines, verify_source, digest


def stations(polys, h, rows):
    # A primal site becomes a dual cell. With the contour through the site,
    # both resulting owner fragments are closer to its projected centre.
    bins = defaultdict(list)
    sites = []
    def add(x):
        a,b = np.floor(x/h).astype(int)
        if any(np.linalg.norm(v-x)<.72*h for i in range(a-1,a+2) for j in range(b-1,b+2) for v in bins[i,j]):
            return
        sites.append(x);bins[a,b].append(x)
    curves=[]
    for poly in polys:
        for ring in (poly.exterior,*poly.interiors):
            n=max(3,round(ring.length/h));ds=ring.length/n
            q=sh.get_coordinates(sh.line_interpolate_point(ring,ds*np.arange(n)))
            curves.append(q)
            for v in q:add(v)
    center=len(sites)
    if rows:
        for q in curves:
            ends=np.roll(q,-1,axis=0);mid=.5*(q+ends);edge=ends-q
            normal=np.c_[-edge[:,1],edge[:,0]]
            norm=np.linalg.norm(normal,axis=1)
            for v,u,w in zip(mid,normal,norm):
                if w<.55*h:continue
                for sign in (-1,1):add(v+sign*.8660254*h*u/w)
    return sites,center


def emit(zone,source,recipe,dest,rows):
    edges=[(y,b if b[0]==zone else a,a if b[0]==zone else b) for y,a,b,_ in PAIRS if zone in (a[0],b[0])]
    if zone not in ('inlet','outlet') or len({v for y,v,k in edges})!=1:raise ValueError('requires one receiving disk')
    y,(_,face),(opposite,_)=edges[0]
    actual=verify_source(opposite,source);mask=outlines(opposite,source)
    shapes=[mask[k] for _,_,k in edges];rim=sh.union_all(shapes)
    if not rim.is_valid or abs(rim.area-sum(g.area for g in shapes))>1.e-6:raise ValueError('overlapping openings')
    cfg=json.loads(recipe.read_text('utf8'));disk,=cfg['sizing']['disks'];h=disk['size']
    if cfg['units']!='mm' or disk['center'][1]!=y:raise ValueError('wrong unit or plane')
    sites,n=stations(shapes,h,rows)
    def within(v):return np.linalg.norm(v-np.array(disk['center'])[::2])<=disk['radius']
    if not all(map(within,sites[:n])):raise ValueError('rim outside size control disk')
    retained=sites[:n]+[v for v in sites[n:] if within(v)]
    beyond=len(sites)-len(retained);sites=retained
    obj=dict(protocol='meshflow.port/1',units='m',cad_face=face,opposite=opposite,inputs=actual,
             target_recipe_sha256=digest(recipe),open_area_mm2=rim.area,rim_length_mm=rim.length,
             side_outside_disk=beyond,center_count=n,side_count=len(sites)-n,sites=[[x*.001,y*.001,z*.001,h*.001] for x,z in sites])
    with dest.open('x',encoding='utf8') as f:json.dump(obj,f,allow_nan=False)
    print(zone,'sites:',n,len(sites)-n,'area:',rim.area,flush=True)


def annulus(zone,source,recipe,dest):
    y,left,right,_=next(t for t in PAIRS if t[3]=='rs')
    if zone not in (left[0],right[0]):raise ValueError(zone)
    (_,face),other=(left,right) if zone==left[0] else (right,left)
    cfg=json.loads(recipe.read_text('utf8'))
    if cfg['units']!='mm':raise ValueError('requires mm')
    actual=verify_source(other[0],source);remote=outlines(other[0],source)[other]
    hole,=remote.interiors
    curve=hole if zone==left[0] else remote.exterior
    h=min(i['size'] for i in cfg['sizing']['local'])
    shape=sh.Polygon(curve)
    if zone==left[0]:
        # A frozen triangular front has NO boundary dual. A site on the
        # outline would generate two short, nearly tangent cut edges. Use
        # staggered rails half an equilateral row apart on either side.
        n=max(3,int(math.ceil(curve.length/h)));pitch=curve.length/n
        def xy_at(s):return sh.get_coordinates(sh.line_interpolate_point(curve,s%curve.length))
        rails=[]
        for sign in (-1,1):
            s=(np.arange(n)+.25*sign)*pitch
            tangent=xy_at(s+.35*pitch)-xy_at(s-.35*pitch)
            lengths=np.linalg.norm(tangent,axis=1)
            if np.any(lengths<.45*pitch):raise ValueError('annulus too sharp for offset sites')
            normal=np.column_stack((-tangent[:,1],tangent[:,0]))/lengths[:,None]
            rails.append(xy_at(s)+sign*np.sqrt(3.)*.25*pitch*normal)
        sites=np.concatenate(rails);n=0
    else:
        # Outer opening: use an arclength bound, not rounding to the
        # nearest number of samples. Anchor phase at a geometric extremum.
        n=4*int(math.ceil(curve.length/(4*h)))
        start=sh.get_coordinates(curve);base=start[np.lexsort((start[:,1],-start[:,0]))[0]]
        phase=sh.line_locate_point(curve,sh.Point(base))
        sites=sh.get_coordinates(sh.line_interpolate_point(curve,(phase+np.arange(n)*curve.length/n)%curve.length))
    print('opposite',remote.bounds,'rim',shape.bounds,'sites',len(sites))
    obj=dict(protocol='meshflow.port/1',units='m',cad_face=face,opposite=other[0],inputs=actual,
             target_recipe_sha256=digest(recipe),rim_length_mm=curve.length,center_count=n,side_count=len(sites)-n,
             sites=[[x*.001,y*.001,z*.001,h*.001] for x,z in sites])
    with dest.open('x',encoding='utf8') as f:json.dump(obj,f,allow_nan=False)

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('zone',choices=['inlet','outlet','rotor','stator']);ap.add_argument('opposite',type=Path)
    ap.add_argument('recipe',type=Path);ap.add_argument('output',type=Path);ap.add_argument('--rows',action='store_true')
    args=ap.parse_args()
    if args.zone in ('rotor','stator'):annulus(args.zone,args.opposite,args.recipe,args.output)
    else:emit(args.zone,args.opposite,args.recipe,args.output,args.rows)
