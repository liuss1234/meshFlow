from __future__ import annotations

import numpy as np
import pysmesh
import pytest

from meshflow.polymesh import HEX, TET, Cell, PolyMesh

HEX_POINTS = np.asarray(
    [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
    ]
)

TET_POINTS = np.asarray(
    [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
    ]
)


@pytest.fixture()
def twin_cubes(tmp_path):
    paths = []
    for name, origin in (("left", (0.0, 0.0, 0.0)), ("right", (1.0, 0.0, 0.0))):
        session = pysmesh.Session()
        session.add_box(1.0, 1.0, 1.0, origin=origin)
        path = tmp_path / f"{name}.brep"
        path.write_bytes(session.export_handoff().brep)
        paths.append(path)
    return paths


@pytest.fixture()
def hex_mesh() -> PolyMesh:
    cell = Cell(HEX, list(range(8)))
    lookup = {tuple(sorted(face)): "wall" for face in cell.local_faces()}
    return PolyMesh.from_cells(
        HEX_POINTS, [cell], boundary_lookup=lookup, patch_types={"wall": ("wall", "wall")}
    )


@pytest.fixture()
def two_tet_mesh() -> PolyMesh:
    cells = [Cell(TET, [0, 1, 2, 4]), Cell(TET, [0, 2, 3, 4])]
    return PolyMesh.from_cells(TET_POINTS, cells)
