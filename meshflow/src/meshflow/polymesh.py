"""OpenFOAM-style polyMesh data model, writer, reader and quality metrics."""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

try:
    from . import _meshflow_native
except ImportError:  # pragma: no cover - the pure Python path is the fallback
    _meshflow_native = None

TET = "tet"
PRISM = "prism"
HEX = "hex"
PYRAMID = "pyramid"
POLY = "polyhedron"

VOLUME_TYPES = {TET, PRISM, HEX, PYRAMID, POLY}

_TET_FACES = ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))
_PRISM_FACES = ((0, 1, 2), (3, 4, 5), (0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5))
_HEX_FACES = (
    (0, 1, 2, 3),
    (4, 5, 6, 7),
    (0, 1, 5, 4),
    (1, 2, 6, 5),
    (2, 3, 7, 6),
    (3, 0, 4, 7),
)
_PYRAMID_FACES = ((0, 1, 2, 3), (0, 1, 4), (1, 2, 4), (2, 3, 4), (3, 0, 4))

_LOCAL_FACES = {
    TET: _TET_FACES,
    PRISM: _PRISM_FACES,
    HEX: _HEX_FACES,
    PYRAMID: _PYRAMID_FACES,
}


@dataclass
class Cell:
    type: str
    nodes: list[int]
    faces: list[list[int]] | None = None

    def local_faces(self) -> list[list[int]]:
        if self.faces:
            return [list(f) for f in self.faces]
        if self.type == POLY:
            raise ValueError("polyhedron cell requires explicit faces")
        try:
            return [[self.nodes[i] for i in face] for face in _LOCAL_FACES[self.type]]
        except KeyError as exc:
            raise ValueError(f"unsupported cell type: {self.type}") from exc


@dataclass
class Patch:
    name: str
    patch_type: str = "patch"
    bc_type: str = "generic"
    start: int = 0
    n_faces: int = 0

    def as_dict(self) -> dict:
        return {
            "name": self.name,
            "type": self.patch_type,
            "bc_type": self.bc_type,
            "nFaces": self.n_faces,
            "startFace": self.start,
        }


@dataclass
class MeshQuality:
    cells: int
    faces: int
    internal_faces: int
    boundary_faces: int
    cell_types: dict[str, int]
    min_volume: float
    max_volume: float
    total_volume: float
    negative_volumes: int
    max_non_orthogonality: float
    avg_non_orthogonality: float
    max_skewness: float
    avg_skewness: float
    pass_check: bool

    def as_dict(self) -> dict:
        return {
            "cells": self.cells,
            "faces": self.faces,
            "internal_faces": self.internal_faces,
            "boundary_faces": self.boundary_faces,
            "cell_types": self.cell_types,
            "min_volume": self.min_volume,
            "max_volume": self.max_volume,
            "total_volume": self.total_volume,
            "negative_volumes": self.negative_volumes,
            "max_non_orthogonality": self.max_non_orthogonality,
            "avg_non_orthogonality": self.avg_non_orthogonality,
            "max_skewness": self.max_skewness,
            "avg_skewness": self.avg_skewness,
            "pass": self.pass_check,
        }


def _face_geometry_python(
    points: np.ndarray, face: list[int]
) -> tuple[np.ndarray, np.ndarray, float]:
    pts = points[np.asarray(face, dtype=np.int64)]
    centroid = pts.mean(axis=0)
    normal = np.zeros(3, dtype=float)
    for i in range(len(face)):
        p = pts[i]
        q = pts[(i + 1) % len(face)]
        normal += np.cross(p, q)
    norm = float(np.linalg.norm(normal))
    area = 0.5 * norm
    if norm > 0.0:
        normal /= norm
    return centroid, normal, area


def face_geometry(points: np.ndarray, face: list[int]) -> tuple[np.ndarray, np.ndarray, float]:
    """Return (centroid, unit normal, area) using Newell's method."""
    if _meshflow_native is not None:
        centroid, normal, area = _meshflow_native.face_geometry(
            np.ascontiguousarray(points, dtype=np.float64), list(face)
        )
        return np.asarray(centroid, dtype=float), np.asarray(normal, dtype=float), float(area)
    return _face_geometry_python(points, face)


def orient_face(points: np.ndarray, face: list[int], cell_centroid: np.ndarray) -> list[int]:
    """把面绕向调整为“法向背离单元中心”。

    polyMesh/CGNS 都要求 owner 侧面的法向指向单元外；写成朝向单元内部会让
    求解器把单元读成负体积，因此这里必须外法向。
    """
    centroid, normal, _ = face_geometry(points, face)
    if float(np.dot(normal, cell_centroid - centroid)) > 0.0:
        return list(reversed(face))
    return list(face)


def _cell_centroid(points: np.ndarray, cell: Cell) -> np.ndarray:
    unique = np.unique(np.asarray(cell.nodes, dtype=np.int64))
    return points[unique].mean(axis=0)


def _cell_volume(points: np.ndarray, cell: Cell, faces: list[list[int]] | None = None) -> float:
    faces = faces or cell.local_faces()
    centroid = _cell_centroid(points, cell)
    volume = 0.0
    # 用 Newell 面积矢量与面心做散度定理，非平面多边形面上相邻单元对同一
    # 面的贡献大小完全相同、方向相反，总体积不会因三角剖分方式不同而对不上。
    for face in faces:
        oriented = orient_face(points, face, centroid)
        pts = points[np.asarray(oriented, dtype=np.int64)]
        nxt = np.roll(pts, -1, axis=0)
        area_vector = 0.5 * np.sum(np.cross(pts, nxt), axis=0)
        volume += float(np.dot(pts.mean(axis=0), area_vector)) / 3.0
    return abs(volume)


def _star_shaped(points: np.ndarray, cell: Cell) -> bool:
    faces = cell.local_faces()
    centroid = _cell_centroid(points, cell)
    for face in faces:
        fcentroid, normal, area = face_geometry(points, face)
        if area <= 0.0:
            return False
        if float(np.dot(normal, centroid - fcentroid)) <= 0.0:
            return False
    return True


def _infer_cell_type(faces: list[list[int]]) -> str:
    sizes = sorted(len(face) for face in faces)
    if sizes == [3, 3, 3, 3]:
        return TET
    if sizes == [3, 3, 3, 3, 4]:
        return PYRAMID
    if sizes == [3, 3, 4, 4, 4]:
        return PRISM
    if sizes == [4, 4, 4, 4, 4, 4]:
        return HEX
    return POLY


@dataclass
class PolyMesh:
    points: np.ndarray
    face_nodes: list[list[int]]
    face_owner: np.ndarray
    face_neighbour: np.ndarray
    patches: list[Patch]
    cells: list[Cell]
    cell_face_indices: list[list[int]] = field(default_factory=list)
    patch_types: dict[str, tuple[str, str]] = field(default_factory=dict)
    boundary_lookup: dict[tuple[int, ...], str] = field(default_factory=dict)

    @property
    def n_cells(self) -> int:
        return len(self.cells)

    @property
    def n_faces(self) -> int:
        return len(self.face_nodes)

    @property
    def n_internal_faces(self) -> int:
        return sum(1 for n in self.face_neighbour if n >= 0)

    @classmethod
    def from_cells(
        cls,
        points: np.ndarray,
        cells: list[Cell],
        boundary_lookup: dict[tuple[int, ...], str] | None = None,
        patch_types: dict[str, tuple[str, str]] | None = None,
    ) -> "PolyMesh":
        boundary_lookup = boundary_lookup or {}
        patch_types = patch_types or {}
        points = np.asarray(points, dtype=float)

        # key -> [oriented nodes, owner, neighbour, cell-face list]
        face_map: dict[tuple[int, ...], dict] = {}
        cell_faces_all: list[list[list[int]]] = []

        for cell_index, cell in enumerate(cells):
            centroid = _cell_centroid(points, cell)
            local = [orient_face(points, f, centroid) for f in cell.local_faces()]
            cell_faces_all.append(local)
            for face in local:
                key = tuple(sorted(face))
                entry = face_map.get(key)
                if entry is None:
                    face_map[key] = {"nodes": face, "owner": cell_index, "neighbour": -1}
                else:
                    if entry["neighbour"] != -1:
                        raise ValueError("non-manifold face detected")
                    entry["neighbour"] = cell_index

        internal: list[tuple[tuple[int, ...], dict]] = []
        boundary: list[tuple[tuple[int, ...], dict, str]] = []
        for key, entry in face_map.items():
            if entry["neighbour"] >= 0:
                internal.append((key, entry))
            else:
                patch = boundary_lookup.get(key, "default")
                boundary.append((key, entry, patch))

        boundary.sort(key=lambda item: item[2])
        ordered = internal + [(key, entry) for key, entry, _ in boundary]

        old_to_new: dict[tuple[int, ...], int] = {}
        face_nodes: list[list[int]] = []
        owner: list[int] = []
        neighbour: list[int] = []
        for new_index, (key, entry) in enumerate(ordered):
            old_to_new[key] = new_index
            face_nodes.append(entry["nodes"])
            owner.append(int(entry["owner"]))
            neighbour.append(int(entry["neighbour"]))

        patches: list[Patch] = []
        if internal:
            last_patch = None
            start = len(internal)
            count = 0
            for key, entry, patch_name in boundary:
                if last_patch is None:
                    last_patch = patch_name
                if patch_name != last_patch:
                    patch_type, bc_type = patch_types.get(last_patch, ("patch", "generic"))
                    patches.append(Patch(last_patch, patch_type, bc_type, start, count))
                    start += count
                    count = 0
                    last_patch = patch_name
                count += 1
            if last_patch is not None:
                patch_type, bc_type = patch_types.get(last_patch, ("patch", "generic"))
                patches.append(Patch(last_patch, patch_type, bc_type, start, count))
        elif boundary:
            start = 0
            count = 0
            last_patch = None
            for _, _, patch_name in boundary:
                if last_patch is None:
                    last_patch = patch_name
                if patch_name != last_patch:
                    patch_type, bc_type = patch_types.get(last_patch, ("patch", "generic"))
                    patches.append(Patch(last_patch, patch_type, bc_type, start, count))
                    start += count
                    count = 0
                    last_patch = patch_name
                count += 1
            if last_patch is not None:
                patch_type, bc_type = patch_types.get(last_patch, ("patch", "generic"))
                patches.append(Patch(last_patch, patch_type, bc_type, start, count))

        cell_face_indices: list[list[int]] = []
        for local_faces in cell_faces_all:
            cell_face_indices.append([old_to_new[tuple(sorted(f))] for f in local_faces])

        return cls(
            points=points,
            face_nodes=face_nodes,
            face_owner=np.asarray(owner, dtype=np.int64),
            face_neighbour=np.asarray(neighbour, dtype=np.int64),
            patches=patches,
            cells=cells,
            cell_face_indices=cell_face_indices,
            patch_types=patch_types,
            boundary_lookup=boundary_lookup,
        )

    def cell_centroids(self) -> np.ndarray:
        return np.asarray([_cell_centroid(self.points, c) for c in self.cells], dtype=float)

    def cell_volumes(self) -> np.ndarray:
        return np.asarray([_cell_volume(self.points, c) for c in self.cells], dtype=float)

    def face_geometry_all(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        centroids = np.zeros((self.n_faces, 3), dtype=float)
        normals = np.zeros((self.n_faces, 3), dtype=float)
        areas = np.zeros(self.n_faces, dtype=float)
        for i, face in enumerate(self.face_nodes):
            centroids[i], normals[i], areas[i] = face_geometry(self.points, face)
        return centroids, normals, areas

    def quality(self) -> MeshQuality:
        centroids, normals, areas = self.face_geometry_all()
        cell_centroids = self.cell_centroids()
        volumes = self.cell_volumes()

        internal = np.where(self.face_neighbour >= 0)[0]
        non_ortho: list[float] = []
        skewness: list[float] = []
        for f in internal:
            o = int(self.face_owner[f])
            n = int(self.face_neighbour[f])
            d = cell_centroids[n] - cell_centroids[o]
            dn = float(np.linalg.norm(d))
            if dn <= 0.0 or areas[f] <= 0.0:
                continue
            normal = normals[f]
            if float(np.dot(normal, d)) < 0.0:
                normal = -normal
            non_ortho.append(
                math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(normal, d)) / dn))))
            )
            line = d / dn
            rel = centroids[f] - cell_centroids[o]
            closest = cell_centroids[o] + line * float(np.dot(rel, line))
            skewness.append(float(np.linalg.norm(centroids[f] - closest)) / dn)

        counts: dict[str, int] = {}
        for cell in self.cells:
            counts[cell.type] = counts.get(cell.type, 0) + 1

        min_volume = float(volumes.min()) if len(volumes) else 0.0
        max_volume = float(volumes.max()) if len(volumes) else 0.0
        max_non_ortho = max(non_ortho) if non_ortho else 0.0
        max_skew = max(skewness) if skewness else 0.0
        pass_check = (
            min_volume > 0.0
            and int(np.sum(volumes <= 0.0)) == 0
            and max_non_ortho < 70.0
            and max_skew < 4.0
        )
        return MeshQuality(
            cells=self.n_cells,
            faces=self.n_faces,
            internal_faces=len(internal),
            boundary_faces=self.n_faces - len(internal),
            cell_types=counts,
            min_volume=min_volume,
            max_volume=max_volume,
            total_volume=float(volumes.sum()),
            negative_volumes=int(np.sum(volumes <= 0.0)),
            max_non_orthogonality=max_non_ortho,
            avg_non_orthogonality=float(np.mean(non_ortho)) if non_ortho else 0.0,
            max_skewness=max_skew,
            avg_skewness=float(np.mean(skewness)) if skewness else 0.0,
            pass_check=bool(pass_check),
        )

    # ------------------------------------------------------------------ I/O
    def write_polymesh(self, directory: str | Path) -> Path:
        directory = Path(directory)
        directory.mkdir(parents=True, exist_ok=True)
        _write_points(directory / "points", self.points)
        _write_faces(directory / "faces", self.face_nodes)
        _write_int_list(directory / "owner", self.face_owner.tolist(), "labelList")
        internal = [int(v) for v in self.face_neighbour if v >= 0]
        _write_int_list(directory / "neighbour", internal, "labelList")
        _write_boundary(directory / "boundary", self.patches)
        return directory

    def reconstruct_cells(self) -> None:
        """Rebuild cell topology from faces/owner/neighbour.

        The original generator type is lost, so the type is inferred from the
        face pattern when possible (tet, pyramid, prism, hex) and falls back to
        polyhedron.  Explicit face lists are kept for every cell.
        """
        if self.cells:
            return
        if self.n_faces == 0:
            return
        n_cells = int(max(self.face_owner.max(), self.face_neighbour.max())) + 1
        cell_faces: list[list[int]] = [[] for _ in range(n_cells)]
        for face_index, owner in enumerate(self.face_owner):
            cell_faces[int(owner)].append(face_index)
            neighbour = int(self.face_neighbour[face_index])
            if neighbour >= 0:
                cell_faces[neighbour].append(face_index)
        cells: list[Cell] = []
        for face_indices in cell_faces:
            nodes = sorted(
                {node for face_index in face_indices for node in self.face_nodes[face_index]}
            )
            faces = [self.face_nodes[face_index] for face_index in face_indices]
            cells.append(Cell(_infer_cell_type(faces), nodes, faces))
        self.cells = cells
        self.cell_face_indices = cell_faces

    @classmethod
    def read_polymesh(cls, directory: str | Path) -> "PolyMesh":
        directory = Path(directory)
        points = _read_points(directory / "points")
        faces = _read_faces(directory / "faces")
        owner = np.asarray(_read_ints(directory / "owner"), dtype=np.int64)
        neighbour_values = _read_ints(directory / "neighbour")
        neighbour = np.full(len(faces), -1, dtype=np.int64)
        neighbour[: len(neighbour_values)] = neighbour_values
        patches = _read_boundary(directory / "boundary")
        mesh = cls(
            points=points,
            face_nodes=faces,
            face_owner=owner,
            face_neighbour=neighbour,
            patches=patches,
            cells=[],
        )
        mesh.reconstruct_cells()
        return mesh


def _foam_header(class_name: str, object_name: str) -> str:
    return (
        "/*--------------------------------*- C++ -*----------------------------------*\\\n"
        "| =========                 |                                                 |\n"
        "\\*---------------------------------------------------------------------------*/\n"
        "FoamFile\n"
        "{\n"
        "    version     2.0;\n"
        "    format      ascii;\n"
        f"    class       {class_name};\n"
        "    location    \"constant/polyMesh\";\n"
        f"    object      {object_name};\n"
        "}\n"
        "// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //\n\n"
    )


def _write_points(path: Path, points: np.ndarray) -> None:
    with path.open("w", encoding="utf-8") as f:
        f.write(_foam_header("vectorField", "points"))
        f.write(f"{len(points)}\n(\n")
        for p in points:
            f.write(f"({p[0]:.12g} {p[1]:.12g} {p[2]:.12g})\n")
        f.write(")\n")


def _write_faces(path: Path, faces: list[list[int]]) -> None:
    with path.open("w", encoding="utf-8") as f:
        f.write(_foam_header("faceList", "faces"))
        f.write(f"{len(faces)}\n(\n")
        for face in faces:
            f.write(f"{len(face)}({' '.join(str(i) for i in face)})\n")
        f.write(")\n")


def _write_int_list(path: Path, values: list[int], class_name: str) -> None:
    with path.open("w", encoding="utf-8") as f:
        f.write(_foam_header(class_name, path.name))
        f.write(f"{len(values)}\n(\n")
        for value in values:
            f.write(f"{int(value)}\n")
        f.write(")\n")


def _write_boundary(path: Path, patches: list[Patch]) -> None:
    with path.open("w", encoding="utf-8") as f:
        f.write(_foam_header("polyBoundaryMesh", "boundary"))
        f.write(f"{len(patches)}\n(\n")
        for patch in patches:
            f.write(f"    {patch.name}\n    {{\n")
            f.write(f"        type {patch.patch_type};\n")
            f.write(f"        nFaces {patch.n_faces};\n")
            f.write(f"        startFace {patch.start};\n")
            f.write("    }\n")
        f.write(")\n")


def _strip_comments(text: str) -> str:
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.S)
    lines = [line.split("//", 1)[0] for line in text.splitlines()]
    return "\n".join(lines)


def _skip_foam_header(lines: list[str]) -> list[str]:
    out: list[str] = []
    i = 0
    while i < len(lines):
        if lines[i].strip() == "FoamFile":
            depth = 0
            i += 1
            while i < len(lines):
                depth += lines[i].count("{") - lines[i].count("}")
                i += 1
                if depth <= 0:
                    break
            continue
        out.append(lines[i])
        i += 1
    return out


def _read_points(path: Path) -> np.ndarray:
    lines = _skip_foam_header(_strip_comments(path.read_text(encoding="utf-8")).splitlines())
    lines = [line.strip() for line in lines if line.strip()]
    start = lines.index("(")
    values = []
    for line in lines[start + 1 :]:
        if line.startswith(")"):
            break
        match = re.match(r"\(\s*([^)]+)\)", line)
        if match:
            values.append([float(x) for x in match.group(1).split()])
    return np.asarray(values, dtype=float)


def _read_faces(path: Path) -> list[list[int]]:
    lines = _skip_foam_header(_strip_comments(path.read_text(encoding="utf-8")).splitlines())
    lines = [line.strip() for line in lines if line.strip()]
    start = lines.index("(")
    faces: list[list[int]] = []
    for line in lines[start + 1 :]:
        if line.startswith(")"):
            break
        match = re.match(r"(\d+)\(([^)]*)\)", line)
        if match:
            faces.append([int(x) for x in match.group(2).split()])
    return faces


def _read_ints(path: Path) -> list[int]:
    lines = _skip_foam_header(_strip_comments(path.read_text(encoding="utf-8")).splitlines())
    lines = [line.strip() for line in lines if line.strip()]
    start = lines.index("(")
    values = []
    for line in lines[start + 1 :]:
        if line.startswith(")"):
            break
        values.extend(int(x) for x in line.split())
    return values


def _read_boundary(path: Path) -> list[Patch]:
    text = _strip_comments(path.read_text(encoding="utf-8"))
    lines = _skip_foam_header(text.splitlines())
    body = "\n".join(line.strip() for line in lines if line.strip())
    body = body[body.index("(") + 1 : body.rindex(")")]
    patches: list[Patch] = []
    pattern = re.compile(r"([A-Za-z0-9_.-]+)\s*\{([^}]*)\}", re.S)
    for match in pattern.finditer(body):
        name = match.group(1)
        fields = dict(re.findall(r"(\w+)\s+([^;]+);", match.group(2)))
        patches.append(
            Patch(
                name=name,
                patch_type=fields.get("type", "patch").strip(),
                start=int(fields.get("startFace", 0)),
                n_faces=int(fields.get("nFaces", 0)),
            )
        )
    return patches
