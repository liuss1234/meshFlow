"""SMESH/Netgen meshing backend: STEP/BREP -> tets + prism boundary layers."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pysmesh
from pysmesh.mesher import (
    Cartesian3D,
    CartesianParameters3D,
    Mesher,
    Netgen1D2D3D,
    NetgenParameters,
    ViscousLayers,
)

from .geometry import GeometryModel
from .models import Recipe
from .polymesh import (
    HEX,
    POLY,
    PRISM,
    PYRAMID,
    TET,
    Cell,
    PolyMesh,
)

_ELEMENT_TO_CELL = {
    int(pysmesh.ElementType.TETRAHEDRON): TET,
    int(pysmesh.ElementType.PENTAHEDRON): PRISM,
    int(pysmesh.ElementType.HEXAHEDRON): HEX,
    int(pysmesh.ElementType.PYRAMID): PYRAMID,
    int(pysmesh.ElementType.POLYHEDRON): POLY,
}

_SURFACE_TYPES = {
    int(pysmesh.ElementType.TRIANGLE),
    int(pysmesh.ElementType.QUADRANGLE),
}


class MeshingError(RuntimeError):
    pass


@dataclass
class MeshResult:
    mesh: PolyMesh
    groups: dict[str, int] = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)
    info: dict = field(default_factory=dict)


def _default_size(model: GeometryModel) -> float:
    box = np.asarray(model.bbox(), dtype=float)
    diagonal = float(np.linalg.norm(box[3:] - box[:3]))
    return max(diagonal / 20.0, 1e-9)


def _total_thickness(recipe: Recipe) -> float:
    bl = recipe.boundary_layer
    if bl is None:
        return 0.0
    if bl.total_thickness is not None:
        return float(bl.total_thickness)
    if bl.first_layer_height is None:
        raise MeshingError("boundary_layer needs total_thickness or first_layer_height")
    if bl.layers < 1:
        raise MeshingError("boundary_layer.layers must be >= 1")
    ratio = float(bl.growth_ratio)
    if abs(ratio - 1.0) < 1e-12:
        return float(bl.first_layer_height) * bl.layers
    return float(bl.first_layer_height) * (ratio**bl.layers - 1.0) / (ratio - 1.0)


def _boundary_lookup(data, model: GeometryModel) -> dict[tuple[int, ...], str]:
    lookup: dict[tuple[int, ...], str] = {}
    for i in range(data.element_count):
        if int(data.element_type[i]) not in _SURFACE_TYPES:
            continue
        nodes = tuple(sorted(int(x) for x in data.nodes_of(i)))
        ordinal = int(data.element_ordinal[i])
        face = model.face_by_id.get(ordinal)
        lookup[nodes] = face.name if face is not None else f"face_{ordinal}"
    return lookup


def _cells(data) -> list[Cell]:
    cells: list[Cell] = []
    for i in range(data.element_count):
        cell_type = _ELEMENT_TO_CELL.get(int(data.element_type[i]))
        if cell_type is None:
            continue
        nodes = [int(x) for x in data.nodes_of(i)]
        if cell_type == POLY:
            sizes = [int(x) for x in data.face_sizes_of(i)]
            faces: list[list[int]] = []
            pos = 0
            for size in sizes:
                faces.append(nodes[pos : pos + size])
                pos += size
            cells.append(Cell(POLY, nodes, faces))
        else:
            cells.append(Cell(cell_type, nodes))
    return cells


def generate_mesh(
    model: GeometryModel,
    recipe: Recipe,
    resolved: dict[str, list[int]],
) -> MeshResult:
    mesher = Mesher(model.shape)
    size = float(recipe.sizing.global_size or _default_size(model))
    min_size = float(recipe.sizing.min_size or max(size / 10.0, 1e-12))

    if recipe.algorithm == "cartesian":
        spacing = f"{size:.12g}"
        mesher.assign(
            CartesianParameters3D(
                spacing_x=spacing,
                spacing_y=spacing,
                spacing_z=spacing,
                create_faces=True,
                add_edges=True,
            )
        )
        mesher.assign(Cartesian3D())
    else:
        mesher.assign(NetgenParameters(max_size=size, min_size=min_size))
        mesher.assign(Netgen1D2D3D())

    if recipe.boundary_layer is not None:
        selection = recipe.boundary_layer.selection
        face_ids = resolved.get(selection)
        if not face_ids:
            raise MeshingError(f"boundary layer selection '{selection}' resolves to no faces")
        thickness = _total_thickness(recipe)
        mesher.assign(
            ViscousLayers(
                total_thickness=thickness,
                layer_count=int(recipe.boundary_layer.layers),
                stretch_factor=float(recipe.boundary_layer.growth_ratio),
                boundary=tuple(int(x) for x in face_ids),
                group_name="bl",
            )
        )

    try:
        report = mesher.compute()
    except Exception as exc:  # pySMESH raises RuntimeError subclasses
        raise MeshingError(f"SMESH failed: {exc}") from exc

    data = mesher.mesh()
    boundary_lookup = _boundary_lookup(data, model)
    cells = _cells(data)
    if not cells:
        raise MeshingError("SMESH produced no volume cells")

    points = np.asarray(data.node_coords, dtype=float) * model.length_unit
    patch_types: dict[str, tuple[str, str]] = {}
    for selection in recipe.selections:
        for face_id in resolved.get(selection.name, []):
            face = model.face_by_id.get(int(face_id))
            if face is not None:
                patch_types[face.name] = (selection.patch_type, selection.bc_type)
    mesh = PolyMesh.from_cells(
        points=points,
        cells=cells,
        boundary_lookup=boundary_lookup,
        patch_types=patch_types,
    )

    groups: dict[str, int] = {}
    for name in mesher.group_names():
        try:
            groups[name] = int(len(mesher.group(name).element_ids))
        except Exception:
            groups[name] = 0

    warnings = [str(x) for x in getattr(report, "warnings", ())]
    info = {
        "algorithm": recipe.algorithm,
        "global_size": size,
        "min_size": min_size,
        "boundary_layer": recipe.boundary_layer.model_dump()
        if recipe.boundary_layer is not None
        else None,
    }
    return MeshResult(mesh=mesh, groups=groups, warnings=warnings, info=info)
