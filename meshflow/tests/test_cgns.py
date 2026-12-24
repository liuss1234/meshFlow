from __future__ import annotations

import h5py
import numpy as np
import pytest

from meshflow.cgns import CGNSError, write_cgns
from meshflow.polymesh import POLY, Cell, PolyMesh


def _base(f: h5py.File) -> h5py.Group:
    for _, obj in f.items():
        if isinstance(obj, h5py.Group) and bytes(obj.attrs["label"]).startswith(b"CGNSBase_t"):
            return obj
    raise AssertionError("CGNS base node not found")


def test_poly_cgns_layout(hex_mesh: PolyMesh, tmp_path) -> None:
    path = tmp_path / "hex.cgns"
    write_cgns(hex_mesh, path, "poly")

    with h5py.File(path, "r") as f:
        assert " format" in f
        assert " hdf5version" in f
        assert float(f["CGNSLibraryVersion"][" data"][0]) == pytest.approx(3.4)

        base = _base(f)
        zone = base["Zone1"]
        assert zone[" data"][()].ravel().tolist() == [8, 1, 0]

        ngon = zone["NGON_n"]
        assert ngon[" data"][()].ravel().tolist() == [22, 0]
        assert ngon["ElementRange"][" data"][()].ravel().tolist() == [1, 6]
        assert ngon["ElementStartOffset"][" data"].shape == (7,)
        assert int(ngon["ElementStartOffset"][" data"][-1]) == 24

        nface = zone["NFACE_n"]
        assert nface[" data"][()].ravel().tolist() == [23, 0]
        assert nface["ElementRange"][" data"][()].ravel().tolist() == [1, 1]
        conn = nface["ElementConnectivity"][" data"][()].ravel().tolist()
        assert len(conn) == 6
        assert all(1 <= abs(index) <= 6 for index in conn)
        assert int(nface["ElementStartOffset"][" data"][-1]) == 6

        bc = zone["ZoneBC"]["wall"]
        assert bytes(bc[" data"][()]).decode("ascii") == "FamilySpecified"
        assert bc["PointRange"][" data"][()].ravel().tolist() == [1, 6]
        assert bytes(bc["GridLocation"][" data"][()]).decode("ascii") == "FaceCenter"
        assert "wall" in base

        label = bc.attrs.get_id("label")
        assert label.dtype == np.dtype("S33")


def test_compat_cgns_layout(hex_mesh: PolyMesh, tmp_path) -> None:
    path = tmp_path / "hex_compat.cgns"
    write_cgns(hex_mesh, path, "compat")

    with h5py.File(path, "r") as f:
        zone = _base(f)["Zone1"]
        boundary = zone["Boundary_wall_4"]
        assert boundary[" data"][()].ravel().tolist() == [7, 0]
        assert boundary["ElementRange"][" data"][()].ravel().tolist() == [1, 6]

        volume = zone["Elements_hex"]
        assert volume[" data"][()].ravel().tolist() == [17, 0]
        assert volume["ElementRange"][" data"][()].ravel().tolist() == [7, 7]

        assert zone["ZoneBC"]["wall"]["PointRange"][" data"][()].ravel().tolist() == [1, 6]


def test_vtk_reads_poly_cgns(hex_mesh: PolyMesh, tmp_path) -> None:
    pytest.importorskip("vtkmodules.vtkIOCGNSReader")
    from vtkmodules.vtkIOCGNSReader import vtkCGNSReader

    path = tmp_path / "hex.cgns"
    write_cgns(hex_mesh, path, "poly")

    reader = vtkCGNSReader()
    reader.SetFileName(str(path))
    reader.SetLoadBndPatch(0)
    reader.Update()
    root = reader.GetOutput()
    assert root.GetNumberOfBlocks() == 1
    block = root.GetBlock(0)
    while block.IsA("vtkMultiBlockDataSet"):
        block = block.GetBlock(0)
    assert block.GetNumberOfPoints() == 8
    assert block.GetNumberOfCells() == 1
    assert block.GetCell(0).GetNumberOfPoints() == 8


def test_compat_mode_rejects_polyhedra(tmp_path) -> None:
    points = np.asarray(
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
    faces = [
        [0, 1, 2, 3],
        [4, 5, 6, 7],
        [0, 1, 5, 4],
        [1, 2, 6, 5],
        [2, 3, 7, 6],
        [3, 0, 4, 7],
    ]
    lookup = {tuple(sorted(face)): "wall" for face in faces}
    mesh = PolyMesh.from_cells(
        points,
        [Cell(POLY, list(range(8)), faces)],
        boundary_lookup=lookup,
        patch_types={"wall": ("wall", "wall")},
    )

    target = tmp_path / "poly_compat.cgns"
    with pytest.raises(CGNSError):
        write_cgns(mesh, target, "compat")
    assert not target.exists()


def test_gmsh_reads_compat_cgns(hex_mesh: PolyMesh, tmp_path) -> None:
    pytest.importorskip("gmsh")
    import gmsh

    path = tmp_path / "hex_compat.cgns"
    write_cgns(hex_mesh, path, "compat")

    gmsh.initialize()
    try:
        gmsh.open(str(path))
        assert len(gmsh.model.mesh.getNodes()[0]) == 8
        types, _, _ = gmsh.model.mesh.getElements(3)
        assert 5 in types
        tags, _ = gmsh.model.mesh.getElementsByType(5)
        assert len(tags) == 1
    finally:
        gmsh.finalize()
