"""Alternating interface-size fit before clipping. All lengths in m at CLI boundary."""
import json
import subprocess
from pathlib import Path
import numpy as np
import shapely as sh
from readfoam import foam
from growth_audit import face_data, stats


def skin(folder, tag, y):
    p, a, b, start, count, ids, owner, nb, nc, tags = foam(folder)
    del b, ids
    flux = np.empty(len(owner))
    for sl, _, f in face_data(p, np.r_[start, len(a)], a+1):
        flux[sl] = f
    vol = np.bincount(owner, flux, nc) - np.bincount(nb, flux[:len(nb)], nc)
    idx = np.flatnonzero(tags == tag)
    if not idx.size or not np.all(vol > 0):
        raise ValueError('Missing interface or non-positive volume')
    v = np.concatenate([a[start[i]:start[i]+count[i]] for i in idx])
    if np.max(abs(p[v, 1] - y)) > 1.e-5:
        raise ValueError('Contact outside prescribed plane')
    poly = sh.polygons(sh.linearrings(p[v][:, [0,2]], indices=np.repeat(np.arange(len(idx)),count[idx])))
    if not np.all(sh.is_valid(poly)):
        raise ValueError('Non-simple interface polygons')
    return poly, idx, np.cbrt(vol[owner[idx]])*.001, dict(cells=int(nc), minimum_m3=float(vol.min()*1.e-9), tiny=int((vol<.0004).sum()))


def couple(inputs, dest, exe, pair):
    y, left, right, _ = pair
    desc = [left, right]
    zones = dict(inputs)
    dest.mkdir(exist_ok=False)
    data = [skin(zones[z], k, y) for z,k in desc]
    a,b = data[0][0], data[1][0]
    i,j = sh.STRtree(b).query(a,predicate='intersects')
    weights = sh.area(sh.intersection(a[i], b[j]))
    keep = weights > 0
    if not keep.any():
        raise ValueError('No overlap')
    ids = (i[keep], j[keep]); weights=weights[keep]
    def scores():
        h = data[0][2][ids[0]]/data[1][2][ids[1]]
        return dict(**stats(np.maximum(h,1/h), weights), sides=[x[3] for x in data])
    history = [scores()]
    for t in (1,0):
        z,tag = desc[t]
        src = zones[z]
        recipe = src.parent/(src.name+'.recipe.json')
        budget = json.loads(recipe.read_text('utf-8-sig')).get('polyhedral',{}).get('max_faces',16)
        links = dest/(z+'.tsv')
        np.savetxt(links, np.c_[data[t][1][ids[t]], data[1-t][2][ids[1-t]], weights*1.e-6],fmt=['%d','%.17g','%.17g'])
        folder = dest/z
        poly = folder/'constant/polyMesh'
        subprocess.run([exe,'match-size',src/'constant/polyMesh',links,poly,str(budget)],check=True)
        with (folder/'check.log').open('wb') as log:
            subprocess.run([exe,'quality',poly,'--product','--json',folder/'quality_checks.json'],stdout=log,stderr=subprocess.STDOUT,check=True)
        new = skin(folder,tag,y)
        if len(new[0])!=len(data[t][0]) or not sh.equals_exact(new[0], data[t][0], 1.e-10).all():
            raise ValueError('Interface footprint/ordering changed')
        data[t], zones[z] = new,folder
        record = scores()
        if any(record[k] > history[-1][k]+1.e-7 for k in ('maximum','over_2')):
            raise ValueError('Tail worsened; stop before export')
        history.append(record)
    (dest/'balance.json').write_text(json.dumps(dict(area_mm2=float(weights.sum()),sequence=[right[0],left[0]],history=history),indent=2),encoding='utf8')
    return zones
