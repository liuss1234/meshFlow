"""Minimal CGNS/HDF5 writer.

Two modes are provided:

``poly``
    Arbitrary polyhedra as ``NGON_n`` + ``NFACE_n``.  Boundary patches become
    ``BC_t`` nodes whose ``PointRange`` points at the boundary face elements.

``compat``
    Fixed-cell sections (tet / prism / hex / pyramid) plus boundary face
    sections.  This is the mode to use for Fluent or any solver that does not
    understand polyhedral CGNS.  Polyhedra must be agglomerated only after this
    export, or use ``poly`` mode.
"""

from __future__ import annotations

import re
from pathlib import Path

import h5py
import numpy as np

from .polymesh import HEX, POLY, PRISM, PYRAMID, TET, PolyMesh

CGNS_VERSION = 3.4
TYPE_NGON = 22
TYPE_NFACE = 23
TYPE_TRI = 5
TYPE_QUAD = 7
TYPE_TET = 10
TYPE_PYRAMID = 12
TYPE_PRISM = 14
TYPE_HEX = 17

_CELL_TYPE_CODE = {TET: TYPE_TET, PRISM: TYPE_PRISM, HEX: TYPE_HEX, PYRAMID: TYPE_PYRAMID}


class CGNSError(RuntimeError):
    pass


def _safe_name(name: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9_.-]", "_", name)
    if not cleaned or cleaned[0].isdigit():
        cleaned = f"patch_{cleaned}"
    return cleaned[:32]


def _node(parent, name, label, type_code, data=None, dtype=None):
    group = parent.create_group(name)
    group.attrs.create("flags", np.asarray([1], dtype=np.int32))
    # CGNS/HDF5 stores node names and labels as fixed 32-byte strings.  Some
    # readers (VTK, Gmsh) rely on the fixed width rather than the actual length.
    group.attrs.create("label", np.asarray(label.encode("ascii"), dtype="S33"))
    group.attrs.create("name", np.asarray(name.encode("ascii"), dtype="S33"))
    group.attrs.create("type", np.asarray(type_code.encode("ascii"), dtype="S3"))
    if data is not None:
        if isinstance(data, str):
            array = np.frombuffer(data.encode("ascii"), dtype=np.int8)
        else:
            array = np.asarray(data, dtype=dtype)
        group.create_dataset(" data", data=array)
    return group


def _root(f: h5py.File) -> None:
    f.create_dataset(" format", data=np.frombuffer(b"IEEE_LITTLE_32\x00", dtype=np.int8))
    version = b"HDF5 Version 1.10.5".ljust(33, b"\x00")
    f.create_dataset(" hdf5version", data=np.frombuffer(version, dtype=np.int8))
    _node(
        f,
        "CGNSLibraryVersion",
        "CGNSLibraryVersion_t",
        "R4",
        np.asarray([CGNS_VERSION], dtype=np.float32),
    )


def _write_poly(zone, mesh: PolyMesh) -> None:
    faces = mesh.face_nodes
    ngon_conn: list[int] = []
    ngon_offsets = [0]
    for face in faces:
        ngon_conn.extend(int(i) + 1 for i in face)
        ngon_offsets.append(len(ngon_conn))

    ngon = _node(zone, "NGON_n", "Elements_t", "I4", np.asarray([TYPE_NGON, 0], dtype=np.int32))
    _node(ngon, "ElementRange", "IndexRange_t", "I4", np.asarray([1, len(faces)], dtype=np.int32))
    _node(ngon, "ElementConnectivity", "DataArray_t", "I4", np.asarray(ngon_conn, dtype=np.int32))
    _node(ngon, "ElementStartOffset", "DataArray_t", "I4", np.asarray(ngon_offsets, dtype=np.int32))

    nface_conn: list[int] = []
    nface_offsets = [0]
    for cell_index, face_indices in enumerate(mesh.cell_face_indices):
        for face_index in face_indices:
            sign = 1 if int(mesh.face_owner[face_index]) == cell_index else -1
            nface_conn.append(sign * (int(face_index) + 1))
        nface_offsets.append(len(nface_conn))

    nface = _node(zone, "NFACE_n", "Elements_t", "I4", np.asarray([TYPE_NFACE, 0], dtype=np.int32))
    _node(nface, "ElementRange", "IndexRange_t", "I4", np.asarray([1, mesh.n_cells], dtype=np.int32))
    _node(nface, "ElementConnectivity", "DataArray_t", "I4", np.asarray(nface_conn, dtype=np.int32))
    _node(nface, "ElementStartOffset", "DataArray_t", "I4", np.asarray(nface_offsets, dtype=np.int32))


def _write_compat(zone, mesh: PolyMesh) -> dict[str, list[int]]:
    if any(cell.type == POLY for cell in mesh.cells):
        raise CGNSError(
            "compat mode cannot write polyhedra; disable polyhedral agglomeration "
            "or use CGNS poly mode"
        )

    # CGNS readers (notably Gmsh) expect lower-dimensional element sections
    # before the volume section.  Keep boundary ids first, then volumes.
    patch_ids: dict[str, list[int]] = {}
    next_id = 1
    for patch in mesh.patches:
        ids: list[int] = []
        by_size: dict[int, list[list[int]]] = {}
        for face_index in range(patch.start, patch.start + patch.n_faces):
            face = mesh.face_nodes[face_index]
            by_size.setdefault(len(face), []).append(face)
        for size, patch_faces in sorted(by_size.items()):
            code = TYPE_TRI if size == 3 else TYPE_QUAD if size == 4 else None
            if code is None:
                raise CGNSError(f"unsupported boundary face with {size} nodes in patch {patch.name}")
            conn = []
            for face in patch_faces:
                conn.extend(int(n) + 1 for n in face)
            start = next_id
            end = next_id + len(patch_faces) - 1
            section = _node(
                zone,
                f"Boundary_{_safe_name(patch.name)}_{size}",
                "Elements_t",
                "I4",
                np.asarray([code, 0], dtype=np.int32),
            )
            _node(section, "ElementRange", "IndexRange_t", "I4", np.asarray([start, end], dtype=np.int32))
            _node(section, "ElementConnectivity", "DataArray_t", "I4", np.asarray(conn, dtype=np.int32))
            ids.extend(range(start, end + 1))
            next_id = end + 1
        patch_ids[patch.name] = ids

    for cell_type, code in _CELL_TYPE_CODE.items():
        indices = [i for i, cell in enumerate(mesh.cells) if cell.type == cell_type]
        if not indices:
            continue
        conn: list[int] = []
        for i in indices:
            conn.extend(int(n) + 1 for n in mesh.cells[i].nodes)
        start, end = next_id, next_id + len(indices) - 1
        section = _node(zone, f"Elements_{cell_type}", "Elements_t", "I4", np.asarray([code, 0], dtype=np.int32))
        _node(section, "ElementRange", "IndexRange_t", "I4", np.asarray([start, end], dtype=np.int32))
        _node(section, "ElementConnectivity", "DataArray_t", "I4", np.asarray(conn, dtype=np.int32))
        next_id = end + 1
    return patch_ids


def _write_zone(base, zone_name: str, mesh: PolyMesh, mode: str) -> None:
    zone = _node(
        base,
        _safe_name(zone_name),
        "Zone_t",
        "I4",
        np.asarray([[mesh.points.shape[0]], [mesh.n_cells], [0]], dtype=np.int32),
    )
    _node(zone, "ZoneType", "ZoneType_t", "C1", "Unstructured")
    grid = _node(zone, "GridCoordinates", "GridCoordinates_t", "MT")
    _node(grid, "CoordinateX", "DataArray_t", "R8", mesh.points[:, 0], np.float64)
    _node(grid, "CoordinateY", "DataArray_t", "R8", mesh.points[:, 1], np.float64)
    _node(grid, "CoordinateZ", "DataArray_t", "R8", mesh.points[:, 2], np.float64)

    if mode == "poly":
        _write_poly(zone, mesh)
        compat_patch_ids: dict[str, list[int]] = {}
    else:
        compat_patch_ids = _write_compat(zone, mesh)

    zonebc = _node(zone, "ZoneBC", "ZoneBC_t", "MT")
    for patch in mesh.patches:
        name = _safe_name(patch.name)
        bc = _node(zonebc, name, "BC_t", "C1", "FamilySpecified")
        _node(bc, "GridLocation", "GridLocation_t", "C1", "FaceCenter")
        _node(bc, "FamilyName", "FamilyName_t", "C1", name)
        if mode == "poly":
            start = patch.start + 1
            end = patch.start + patch.n_faces
            _node(bc, "PointRange", "IndexRange_t", "I4", np.asarray([[start], [end]], dtype=np.int32))
        else:
            ids = compat_patch_ids.get(patch.name, [])
            if ids and ids == list(range(ids[0], ids[-1] + 1)):
                _node(
                    bc,
                    "PointRange",
                    "IndexRange_t",
                    "I4",
                    np.asarray([[ids[0]], [ids[-1]]], dtype=np.int32),
                )
            else:
                _node(bc, "PointList", "IndexList_t", "I4", np.asarray(ids, dtype=np.int32))
        if name not in base:
            _node(base, name, "Family_t", "MT")


def write_cgns(mesh: PolyMesh, path: str | Path, mode: str = "poly") -> Path:
    return write_cgns_zones({"Zone1": mesh}, path, mode)


def write_cgns_zones(
    meshes: dict[str, PolyMesh], path: str | Path, mode: str = "poly"
) -> Path:
    if mode not in {"poly", "compat"}:
        raise CGNSError(f"unknown CGNS mode: {mode}")
    if not meshes:
        raise CGNSError("at least one mesh zone is required")
    if mode == "compat" and any(
        cell.type == POLY for mesh in meshes.values() for cell in mesh.cells
    ):
        raise CGNSError(
            "compat mode cannot write polyhedra; disable polyhedral agglomeration "
            "or use CGNS poly mode"
        )
    zone_names = [_safe_name(name) for name in meshes]
    if len(zone_names) != len(set(zone_names)):
        raise CGNSError("CGNS zone names are not unique after sanitization")
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    with h5py.File(path, "w") as f:
        _root(f)
        base = _node(f, "base", "CGNSBase_t", "I4", np.asarray([3, 3], dtype=np.int32))
        _node(base, "About", "Descriptor_t", "C1", "Created by meshflow")
        for name, mesh in meshes.items():
            _write_zone(base, name, mesh, mode)
    return path
