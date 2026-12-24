"""Compare CGNS (NGON, signed NFACE, boundary conditions) to the 8025 polyMesh."""
from pathlib import Path
import hashlib
import json
import sys
import h5py
import numpy as np
from readfoam import foam


def compare(folder):
    mesh=folder/'poly.cgns'
    p,a,b,start,N,ids,o,n,nc,patch=foam(folder)
    with h5py.File(mesh,'r') as h:
        z=h['base/Zone1']
        def data(name):return z[name+'/ data'][...].ravel()
        def text(name):return data(name).tobytes().decode('ascii')
        assert list(z[' data'][...].ravel())==[len(p),nc,0]
        for i,axis in enumerate('XYZ'):
            assert np.array_equal(p[:,i],1000*data('GridCoordinates/Coordinate'+axis))
        assert list(data('NGON_n/ElementRange'))==[1,len(o)]
        assert np.array_equal(data('NGON_n/ElementStartOffset'),np.r_[start,len(a)])
        assert np.array_equal(data('NGON_n/ElementConnectivity'),a+1)
        assert list(data('NFACE_n/ElementRange'))==[len(o)+1,len(o)+nc]
        f=data('NFACE_n/ElementConnectivity');off=data('NFACE_n/ElementStartOffset')
        assert len(f)==len(o)+len(n) and off[0]==0 and off[-1]==len(f) and len(off)==nc+1
        cell=np.repeat(np.arange(nc),np.diff(off));pos=f>0
        assert np.array_equal(np.sort(f[pos]),np.arange(1,len(o)+1))
        assert np.array_equal(np.sort(-f[~pos]),np.arange(1,len(n)+1))
        assert np.array_equal(cell[pos],o[f[pos]-1]) and np.array_equal(cell[~pos],n[-f[~pos]-1])
        checked=np.zeros(len(o),int)
        for name in z['ZoneBC']:
            key='ZoneBC/'+name
            assert text(key+'/GridLocation')=='FaceCenter' and text(key+'/FamilyName')==name
            i,j=data(key+'/PointRange');tag=int(name.split('_')[1])
            assert i>len(n) and j>=i and np.all(patch[i-1:j]==tag)
            checked[i-1:j]+=1
            assert text(key)==('BCGeneral' if tag in (1,12) else 'BCWall')
        assert np.all(checked[len(n):]==1) and not checked[:len(n)].any()
        result={'cells':int(nc),'face_loops':len(o),'signed_face_references':len(f),
                'boundary_faces':int(sum(checked)),'patches':len(z['ZoneBC']),
                'sha256':hashlib.sha256(mesh.read_bytes()).hexdigest()}
    (folder/'cgns-audit.json').write_text(json.dumps(result,indent=2),encoding='utf8')
    print('Signed CGNS and patch ownership verified',result)


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Do not disable assertions')
    compare(Path(sys.argv[1]).resolve())
