"""Independent readback: py -3.14 tests/verify_bend_pins.py <elbow folder> <pins folder>."""
from pathlib import Path
import json
import math
import sys
from collections import Counter, defaultdict
import numpy as np
from vtkmodules.vtkFiltersVerdict import vtkMeshQuality
from vtkmodules.vtkIOLegacy import vtkUnstructuredGridReader
from verify_round import check_cgns


# All analytic geometry checks below are in mm, not model display coordinates.
pins = np.array([(3., 2.3), (3., 6.7), (7., 3.2), (7., 5.8), (11., 2.3), (11., 6.7)])


def close(a, b):
    np.testing.assert_allclose(a, b, rtol=1e-8, atol=1e-9)


def pipe_radius(p):
    return np.hypot(np.hypot(p[..., 1], p[..., 2]) - 10, p[..., 0])


def verify(folder, stem):
    bank = folder.name == 'pins'
    load = lambda name: json.loads((folder / (name + '.json')).read_text(encoding='utf-8'))
    data = load('manifest')
    q = load('quality_checks' if stem == 'mesh' else 'reread')
    assert q['status'] == 'ok' and not q['violations']
    stats = data['stats']
    layers = stats['meshing']['prism_layers']
    assert layers['layers'] == 5 and layers['compressed'] == bank
    assert len(layers['walls']) == (6 if bank else 1)
    patches = {p['name']: p for p in data['patches']}
    assert Counter(p['bc'] for p in patches.values()) == {'wall': 10 if bank else 1, 'inflow': 1, 'outflow': 1}
    seen = {}
    planes = set()

    def check_patch(name, bc, points):
        p = 1000 * points
        if bank:
            if name in layers['walls']:
                assert bc == 'wall'
                idx = np.argmin(abs(np.linalg.norm(p[0, 1:] - pins, axis=1) - 1))
                close(np.linalg.norm(p[:, 1:] - pins[idx], axis=1), 1.)
                seen[int(idx)] = name
            else:
                axis = int(np.argmin(np.ptp(p, axis=0)))
                value = round(float(p[0, axis]), 8)
                close(p[:, axis], value)
                assert (axis, value) not in planes
                planes.add((axis, value))
                assert bc == ('wall' if axis != 1 else 'outflow' if value else 'inflow')
        else:
            assert np.min(p[:, 1]) > -1e-8 and np.max(p[:, 2]) < 1e-8
            if bc == 'wall':
                close(pipe_radius(p), 3.)
            else:
                close(p[:, 1 if bc == 'inflow' else 2], 0.)
                assert np.max(pipe_radius(p)) < 3.0000001

    count, nf = check_cgns(folder / (stem + '.cgns'), patches, check_patch=check_patch)
    if bank:
        assert set(seen) == set(range(6)) and {seen[2], seen[3]} == set(layers['limiting_walls'])
        assert planes == {(0, 0.), (0, 1.6), (1, 0.), (1, 14.), (2, 0.), (2, 9.)}
    reader = vtkUnstructuredGridReader()
    reader.SetFileName(str(folder / (stem + '.vtk')))
    reader.Update()
    grid = reader.GetOutput()
    assert grid.GetNumberOfCells() == count and stats['faces'] == nf
    types = Counter(grid.GetCellType(i) for i in range(count))
    assert types == Counter({13: layers['prisms'], 42: stats['cell_types']['polyhedron'], 12: stats['cell_types'].get('hex', 0)})
    vertices = np.array([grid.GetPoint(i) for i in range(grid.GetNumberOfPoints())]) * 1000.
    wedges, sj, vol = [], [], []
    for i in range(count):
        if grid.GetCellType(i) == 12:
            assert vtkMeshQuality.HexScaledJacobian(grid.GetCell(i)) > 0
        if grid.GetCellType(i) != 13:
            continue
        cell = grid.GetCell(i)
        sj.append(vtkMeshQuality.WedgeScaledJacobian(cell))
        vol.append(vtkMeshQuality.WedgeVolume(cell))
        wedges.append([cell.GetPointId(k) for k in range(6)])
    assert min(sj) > 0 and min(vol) > 0
    print('VTK cell types', types, 'minimum VTK wedge SJ', min(sj), 'minimum wedge volume m3', min(vol))
    xyz = vertices[np.array(wedges)].reshape(-1, 2, 3, 3)
    cols = layers['interface_faces']
    assert len(sj) == cols * 5
    if not bank:
        depths = np.sort(3 - pipe_radius(xyz), axis=1)
        expected = np.cumsum([0] + [.06 * 1.22**i for i in range(5)])
        close(np.ptp(depths, axis=2), 0.)
        for d in (0, 1):
            close(np.sort(depths[:, d, 0]), np.repeat(expected[d:d+5], cols))
        exact = math.pi * 3**2 * 10 * math.pi/2
        print('Elbow: verified all five radial depths, cumulative mm', expected[1:])
    else:
        yz = xyz[..., 1:]
        nearest = np.argmin(np.linalg.norm(yz.mean(axis=(1, 2))[:, None] - pins, axis=2), axis=1)
        rays = yz - pins[nearest, None, None, :]
        radius = np.linalg.norm(rays, axis=-1)
        unit = rays / radius[..., None]
        close(unit[:, 0], unit[:, 1])
        close(xyz[:, 0, :, 0], xyz[:, 1, :, 0])
        depths = np.sort(radius - 1., axis=1)
        wall = np.max(abs(depths[:, 0]), axis=1) < 1e-8
        assert wall.sum() == cols
        close(depths[wall, 1], .04)
        # Along every ray, reconstruct the chain from actual radial coordinates.
        profiles = defaultdict(set)
        for pin, dirs, ds in zip(nearest, unit[:, 0], depths):
            for direction, a, b in zip(dirs, *ds):
                key = (int(pin), round(math.atan2(*direction[::-1]) % (2 * math.pi), 8) % round(2 * math.pi, 8))
                profiles[key].update((round(float(a), 10), round(float(b), 10)))
        assert len(profiles) == 192
        tops = defaultdict(list)
        for (pin, angle), values in profiles.items():
            assert len(values) == 6
            h = np.diff(sorted(values))
            close(h[0], .04)
            assert min(h) >= .04 - 1e-9
            close(h[1:] / h[:-1], h[1] / h[0])
            tops[pin].append((angle, max(values)))
        for pin, ring in tops.items():
            assert len(ring) == 32
            t = np.array([v for _, v in sorted(ring)])
            close(max(t), .361724)
            close(min(t), .24 if pin in (2, 3) else .361724)
            assert np.max(abs(t - np.roll(t, 1))) <= .16 * 2 * np.sin(np.pi / len(ring)) + 1e-9
        # No angular sample or interpolated chord may pass the separating plane.
        gap = yz[nearest == 3, ..., 1].min() - yz[nearest == 2, ..., 1].max()
        close(gap, .12)
        # Only count the fifth wedge, using its position in the reconstructed chain.
        final = np.array([max(profiles[(int(pin),round(math.atan2(*ray[::-1]) % (2*math.pi),8) % round(2*math.pi,8))])
                          for pin,ray in zip(nearest,unit[:,0,0])])
        top = abs(depths[:,1,0]-final) < 1e-8
        assert top.sum() == cols
        adjusted = Counter(seen[int(pin)] for pin in nearest[top & (np.min(depths[:, 1],axis=1) < .361724 - 1e-9)])
        assert adjusted == layers['adjusted_columns_by_wall']
        print('Pins: radial profiles', len(profiles), 'min core clearance mm', gap, 'adjusted columns', adjusted)
        exact = 1.6 * (14*9 - 6*math.pi)
    error = (q['metrics']['total_volume']*1e9 / exact - 1) * 100
    assert abs(error) < .5
    print('All BC positions, layer heights and facet topology verified; CAD volume error %', error)


if __name__ == '__main__':
    assert len(sys.argv) > 1
    for arg in sys.argv[1:]:
        case = Path(arg)
        verify(case, 'mesh')
        if (case / 'reread.cgns').is_file():
            verify(case, 'reread')
