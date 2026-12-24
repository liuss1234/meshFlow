"""Rebuild only the two demonstration STEP files (Gmsh 4.15, mm)."""
from pathlib import Path
from math import pi
import gmsh


def save(name):
    occ.synchronize()
    gmsh.write(str(Path(__file__).with_name(name + '.step')))
    for _, tag in gmsh.model.getEntities(2):
        print(name, tag, gmsh.model.getType(2, tag), occ.getCenterOfMass(2, tag))
    gmsh.clear()


if __name__ == '__main__':
    gmsh.initialize()
    try:
        gmsh.option.setNumber('General.Terminal', 0)
        occ = gmsh.model.occ
        elbow = occ.addTorus(0, 0, 0, 10, 3, angle=pi / 2)
        occ.rotate([(3, elbow)], 0, 0, 0, 0, 1, 0, pi / 2)
        save('elbow')
        duct = occ.addBox(0, 0, 0, 1.6, 14, 9)
        pins = [(3, 2.3), (3, 6.7), (7, 3.2), (7, 5.8), (11, 2.3), (11, 6.7)]
        tools = [(3, occ.addCylinder(-1, y, z, 3.6, 0, 0, 1)) for y, z in pins]
        occ.cut([(3, duct)], tools)
        save('pins')
    finally:
        gmsh.finalize()
