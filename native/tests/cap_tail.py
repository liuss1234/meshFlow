from pathlib import Path
import csv,json,sys
from compare_caps import compare
import numpy as np
from compare_dual import read_mesh, load, moments

def pieces(folder):
    p,o,n,s,v=read_mesh(folder);ni=len(n);nc=int(max(o.max(),n.max()))+1
    start=np.r_[0,np.cumsum(s)]
    _,_,vol,_=moments(folder,load(folder/'quality_checks.json'),p,o,n,s,v)
    left=o[:ni];right=n;classes=np.zeros(nc,int);a=np.r_[o,n];dims=np.r_[s,s[:ni]]
    wedge=(np.bincount(a)==5)&(np.bincount(a,weights=dims==4)==3)&(np.bincount(a,weights=dims==3)==2)
    from readfoam import layer_data
    _,rim,poly,stacks=layer_data(folder,v,start[:-1],s,o,n,nc);classes[wedge|poly]=1;classes[rim]=2
    codes=3*np.minimum(classes[left],classes[right])+np.maximum(classes[left],classes[right]);ratio=np.maximum(vol[right]/vol[left],vol[left]/vol[right]);result={}
    for k,name in [(0,'core_core'),(1,'core_layer'),(2,'core_rim'),(4,'layer_layer'),(5,'layer_rim'),(8,'rim_rim')]:
        mask=codes==k;result[name+'_h_gt2']=int((mask & (ratio>8)).sum());result[name+'_triangles']=int((mask&(s[:ni]==3)).sum())
    result['boundary_triangles']=int((s[ni:]==3).sum());result['all_triangles']=int((s==3).sum())
    return result

def run(old,new,root):
    rows=[]
    for folder in sorted(new.glob('*/prism/mesh')):
        if not (folder/'constant/polyMesh/meshflowLayers').exists():continue
        f=folder.relative_to(new);a=pieces(old/f);b=pieces(folder)
        rows.append({'case':f.parent.as_posix(),**{'old_'+k:v for k,v in a.items()},**b})
    with (root/'tail.csv').open('w',encoding='utf-8-sig',newline='') as f:
        writer=csv.DictWriter(f,list(rows[0]));writer.writeheader();writer.writerows(rows)
    print('paired profiles:',len(rows))

def rotor(old,new,root):
    r=compare(old,new)
    for folder,key in [(old,'old_'),(new,'')]:
        values=pieces(folder)
        assert sum(v for k,v in values.items() if k.endswith('_h_gt2'))==r[key+'h_gt2']
        r.update({key+k:v for k,v in values.items()})
    (root/'rotor-metrics.json').write_text(json.dumps(r,indent=2),'utf8');print(r)

if __name__=='__main__':
    (rotor if sys.argv[1]=='rotor' else run)(*map(Path,sys.argv[2:5]))
