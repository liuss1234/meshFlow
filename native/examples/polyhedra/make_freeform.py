"""Generate a doubly curved two-throat test channel; dimensions in mm."""
from math import exp
from pathlib import Path
import gmsh


def build():
    occ = gmsh.model.occ
    width, length, height = 5.6, 10., 2.2
    nu, nv = 13, 23
    faces = []
    for sign in (-1, 1):
        pts = []
        for j in range(nv):
            for i in range(nu):
                x, y = width*i/(nu-1), length*j/(nv-1)
                def bump(cx, cy, a, b):
                    return exp(-((x-cx)/a)**2 - ((y-cy)/b)**2)
                depth = .79*bump(2.7+.12*sign,3.2,1.55,1.38) + .68*bump(3.24-.15*sign,6.85,1.45,1.42)
                depth += .09*sign*bump(2.5,5.,1.6,2.)
                if i in (0,1,nu-2,nu-1) or j in (0,1,nv-2,nv-1):
                    depth = 0.
                pts.append(occ.addPoint(x,y,sign*(height/2-depth)))
        faces.append(occ.addBSplineSurface(pts,nu))
    for corner, delta in [((0,0,0),(width,0,0)), ((0,length,0),(width,0,0)),
                          ((0,0,0),(0,length,0)), ((width,0,0),(0,length,0))]:
        pts = [occ.addPoint(corner[0]+u*delta[0],corner[1]+u*delta[1],z*height/2)
               for u,z in [(0,-1),(1,-1),(1,1),(0,1)]]
        wire = occ.addCurveLoop([occ.addLine(pts[i-1],pts[i]) for i in range(4)])
        faces.append(occ.addPlaneSurface([wire]))
    volume = occ.addVolume([occ.addSurfaceLoop(faces,sewing=True)])
    occ.synchronize()
    # Export only the sewn solid, not the construction entities.
    gmsh.model.setVisibility(gmsh.model.getEntities(), 0)
    gmsh.model.setVisibility([(3,volume)], 1, True)
    gmsh.option.setNumber('Geometry.OCCExportOnlyVisible',1)
    gmsh.write(str(Path(__file__).with_name('freeform.step')))
    print('Volume mm3:', occ.getMass(3,volume))


if __name__ == '__main__':
    gmsh.initialize()
    try:
        gmsh.option.setNumber('General.Terminal',0)
        build()
    finally:
        gmsh.finalize()
