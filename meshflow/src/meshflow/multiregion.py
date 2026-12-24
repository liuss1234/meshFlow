"""区域独立网格生成与非共形交界面元数据。"""

from __future__ import annotations

import json
import os
import platform
import uuid
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

import h5py
import numpy as np
import pysmesh

from . import __version__
from .cgns import CGNSError, write_cgns
from .geometry import GeometryModel, load_geometry
from .meshing import MeshResult, generate_mesh
from .models import Artifact, Interface, InterfaceSide, Manifest, Recipe, Region
from .polyhedral import agglomerate_cells, dual_to_polyhedra
from .polymesh import POLY, Cell, PolyMesh, face_geometry
from .runner import _artifact, _names_file, _sha256, resolve_selection


class MultiRegionError(RuntimeError):
    pass


@dataclass
class RegionResult:
    name: str
    model: GeometryModel
    recipe: Recipe
    resolved: dict[str, list[int]]
    result: MeshResult
    mesh: PolyMesh
    polymesh_dir: Path
    cgns_path: Path | None = None


def _single_region_recipe(parent: Recipe, region: Region) -> Recipe:
    return Recipe(
        schema_version=parent.schema_version,
        units=parent.units,
        geometry=region.geometry,
        algorithm=region.algorithm,
        selections=region.selections,
        sizing=region.sizing,
        boundary_layer=region.boundary_layer,
        polyhedral=region.polyhedral,
    )


def _geometry_path(recipe_path: Path, region: Region) -> Path:
    path = Path(region.geometry.path)
    return path if path.is_absolute() else recipe_path.parent / path


def _patch_name(interface: Interface, side: str) -> str:
    return f"{interface.name}_{side}"


def _apply_polyhedral(mesh: PolyMesh, recipe: Recipe, warnings: list[str]):
    stats = None
    if not recipe.polyhedral.enabled:
        return mesh, stats
    if recipe.polyhedral.strategy == "agglomerate":
        mesh, stats = agglomerate_cells(mesh, recipe.polyhedral.max_faces)
        if stats.get("merged_pairs", 0) == 0:
            warnings.append(
                "polyhedral agglomeration merged no cells; "
                f"max_faces={recipe.polyhedral.max_faces} may be too small for this cell type"
            )
    elif recipe.polyhedral.strategy == "native":
        mesh, stats = dual_to_polyhedra(mesh)
    return mesh, stats


def _label_interface_patches(
    regions: dict[str, RegionResult], interfaces: list[Interface]
) -> dict[tuple[str, str], str]:
    labels: dict[tuple[str, str], str] = {}
    for interface in interfaces:
        for side_name, side in (("a", interface.side_a), ("b", interface.side_b)):
            key = (side.region, side.selection)
            if key in labels:
                raise MultiRegionError(f"interface selection '{side.region}/{side.selection}' is reused")
            labels[key] = _patch_name(interface, side_name)

    for region_name, region in regions.items():
        lookup = dict(region.mesh.boundary_lookup)
        patch_types = dict(region.mesh.patch_types)
        for (side_region, selection_name), patch_name in labels.items():
            if side_region != region_name:
                continue
            face_ids = region.resolved.get(selection_name, [])
            cad_names = {
                region.model.face_by_id[face_id].name
                for face_id in face_ids
                if face_id in region.model.face_by_id
            }
            for face_key, cad_name in tuple(lookup.items()):
                if cad_name in cad_names:
                    lookup[face_key] = patch_name
            patch_types[patch_name] = ("patch", "interface")
        region.mesh = PolyMesh.from_cells(
            region.mesh.points, region.mesh.cells, lookup, patch_types
        )

    for interface in interfaces:
        for side_name, side in (("a", interface.side_a), ("b", interface.side_b)):
            patch_name = labels[(side.region, side.selection)]
            mesh = regions[side.region].mesh
            if not any(patch.name == patch_name and patch.n_faces for patch in mesh.patches):
                raise MultiRegionError(
                    f"interface '{interface.name}' produced an empty patch '{patch_name}'"
                )
    return labels


def _patch_geometry(mesh: PolyMesh, patch_name: str):
    patch = next(patch for patch in mesh.patches if patch.name == patch_name)
    indices = range(patch.start, patch.start + patch.n_faces)
    faces = [mesh.face_nodes[index] for index in indices]
    centroids = []
    areas = []
    for face in faces:
        centroid, _, area = face_geometry(mesh.points, face)
        centroids.append(centroid)
        areas.append(area)
    return faces, np.asarray(centroids), np.asarray(areas)


def _point_surface_distances(
    source: np.ndarray, target_points: np.ndarray, target_faces: list[list[int]]
) -> np.ndarray:
    triangles = []
    for face in target_faces:
        for index in range(1, len(face) - 1):
            triangle = target_points[np.asarray([face[0], face[index], face[index + 1]])]
            if float(np.linalg.norm(np.cross(triangle[1] - triangle[0], triangle[2] - triangle[0]))) > 1e-20:
                triangles.append(triangle)
    if not triangles:
        return np.full(len(source), np.inf)
    triangles = np.asarray(triangles)
    a = triangles[:, 0]
    ab = triangles[:, 1] - a
    ac = triangles[:, 2] - a
    normals = np.cross(ab, ac)
    normal_sq = np.sum(normals * normals, axis=1)

    distances = np.zeros(len(source), dtype=float)
    for index, point in enumerate(source):
        ap = point - a
        signed = np.sum(ap * normals, axis=1) / normal_sq
        projection = point - signed[:, None] * normals
        v0 = ab
        v1 = ac
        v2 = projection - a
        d00 = np.sum(v0 * v0, axis=1)
        d01 = np.sum(v0 * v1, axis=1)
        d11 = np.sum(v1 * v1, axis=1)
        d20 = np.sum(v2 * v0, axis=1)
        d21 = np.sum(v2 * v1, axis=1)
        denominator = d00 * d11 - d01 * d01
        valid = np.abs(denominator) > 1e-24
        v = np.zeros(len(a))
        w = np.zeros(len(a))
        v[valid] = (d11[valid] * d20[valid] - d01[valid] * d21[valid]) / denominator[valid]
        w[valid] = (d00[valid] * d21[valid] - d01[valid] * d20[valid]) / denominator[valid]
        inside = valid & (v >= -1e-10) & (w >= -1e-10) & (v + w <= 1.0 + 1e-10)
        plane_distance = np.abs(signed) * np.sqrt(normal_sq)

        edge_distances = []
        for start, end in ((a, a + ab), (a + ab, a + ac), (a + ac, a)):
            direction = end - start
            length_sq = np.sum(direction * direction, axis=1)
            fraction = np.sum((point - start) * direction, axis=1) / length_sq
            fraction = np.clip(fraction, 0.0, 1.0)
            closest = start + fraction[:, None] * direction
            edge_distances.append(np.linalg.norm(point - closest, axis=1))
        distance = np.min(np.asarray(edge_distances), axis=0)
        distance[inside] = plane_distance[inside]
        distances[index] = float(distance.min())
    return distances


def diagnose_interface(mesh_a: PolyMesh, patch_a: str, mesh_b: PolyMesh, patch_b: str) -> dict:
    faces_a, centroids_a, areas_a = _patch_geometry(mesh_a, patch_a)
    faces_b, centroids_b, areas_b = _patch_geometry(mesh_b, patch_b)
    scale_a = float(np.sqrt(areas_a.sum() / len(areas_a)))
    scale_b = float(np.sqrt(areas_b.sum() / len(areas_b)))
    tolerance = max(1e-9, 0.1 * max(scale_a, scale_b))
    distance_a = _point_surface_distances(centroids_a, mesh_b.points, faces_b)
    distance_b = _point_surface_distances(centroids_b, mesh_a.points, faces_a)
    coverage_a = float(areas_a[distance_a <= tolerance].sum() / areas_a.sum())
    coverage_b = float(areas_b[distance_b <= tolerance].sum() / areas_b.sum())
    return {
        "method": "centroid_to_surface",
        "coverage_a": coverage_a,
        "coverage_b": coverage_b,
        "coverage": min(coverage_a, coverage_b),
        "max_gap_a": float(distance_a.max()),
        "max_gap_b": float(distance_b.max()),
        "mean_gap_a": float(np.average(distance_a, weights=areas_a)),
        "mean_gap_b": float(np.average(distance_b, weights=areas_b)),
        "tolerance": tolerance,
        "characteristic_size_a": scale_a,
        "characteristic_size_b": scale_b,
        "size_ratio": max(scale_a, scale_b) / max(min(scale_a, scale_b), 1e-30),
        "area_a": float(areas_a.sum()),
        "area_b": float(areas_b.sum()),
        "area_ratio": float(max(areas_a.sum(), areas_b.sum()) / max(min(areas_a.sum(), areas_b.sum()), 1e-30)),
    }


def _side_metadata(region: RegionResult, side: InterfaceSide, patch_name: str) -> dict:
    faces = [region.model.face_by_id[face_id] for face_id in region.resolved[side.selection]]
    return {
        "region": side.region,
        "selection": side.selection,
        "patch": patch_name,
        "geometry": {
            "surface_types": sorted({face.surface_type for face in faces}),
            "cad_face_ids": [face.id for face in faces],
            "cad_area": float(sum(face.area for face in faces)),
        },
    }


def _coordinate_faces(mesh: PolyMesh, patch_name: str, tolerance: float) -> list:
    patch = next(patch for patch in mesh.patches if patch.name == patch_name)
    result = []
    for face_index in range(patch.start, patch.start + patch.n_faces):
        coordinates = [
            tuple(int(value) for value in np.rint(mesh.points[node] / tolerance))
            for node in mesh.face_nodes[face_index]
        ]
        result.append(tuple(sorted(coordinates)))
    return sorted(result)


def _naturally_conformal(mesh_a: PolyMesh, patch_a: str, mesh_b: PolyMesh, patch_b: str) -> bool:
    diagonal = max(
        float(np.linalg.norm(mesh_a.points.max(axis=0) - mesh_a.points.min(axis=0))),
        float(np.linalg.norm(mesh_b.points.max(axis=0) - mesh_b.points.min(axis=0))),
        1.0,
    )
    tolerance = diagonal * 1e-8
    return _coordinate_faces(mesh_a, patch_a, tolerance) == _coordinate_faces(mesh_b, patch_b, tolerance)


def _resolved_conformity(
    interface: Interface, mesh_a: PolyMesh, patch_a: str, mesh_b: PolyMesh, patch_b: str
) -> str:
    if interface.conformity == "nonconformal" or interface.motion == "sliding":
        return "nonconformal"
    supported = _naturally_conformal(mesh_a, patch_a, mesh_b, patch_b)
    if interface.conformity == "conformal" and not supported:
        raise MultiRegionError(
            f"interface '{interface.name}' forces conformal mode, but its interface "
            "faces do not have naturally matching node/face topology"
        )
    return "conformal" if supported else "nonconformal"


def _assemble_conformal(
    recipe: Recipe, regions: dict[str, RegionResult], labels: dict[tuple[str, str], str]
) -> tuple[PolyMesh, dict]:
    all_points = np.concatenate([region.mesh.points for region in regions.values()])
    diagonal = max(float(np.linalg.norm(all_points.max(axis=0) - all_points.min(axis=0))), 1.0)
    tolerance = diagonal * 1e-8
    points: list[np.ndarray] = []
    point_lookup: dict[tuple[int, ...], int] = {}
    cells: list[Cell] = []
    boundary_lookup: dict[tuple[int, ...], str] = {}
    patch_types = {}
    cell_ranges = {}
    conformal_patches = set(labels.values())

    for region_name, region in regions.items():
        mesh = region.mesh
        node_map = np.zeros(len(mesh.points), dtype=np.int64)
        for index, point in enumerate(mesh.points):
            key = tuple(int(value) for value in np.rint(point / tolerance))
            mapped = point_lookup.get(key)
            if mapped is None:
                mapped = len(points)
                point_lookup[key] = mapped
                points.append(point)
            node_map[index] = mapped
        cell_start = len(cells)
        for cell in mesh.cells:
            faces = None
            if cell.faces is not None:
                faces = [[int(node_map[node]) for node in face] for face in cell.faces]
            cells.append(Cell(cell.type, [int(node_map[node]) for node in cell.nodes], faces))
        cell_ranges[region_name] = {"start": cell_start, "count": len(mesh.cells)}
        for key, patch_name in mesh.boundary_lookup.items():
            mapped_key = tuple(sorted(int(node_map[node]) for node in key))
            previous = boundary_lookup.get(mapped_key)
            if previous is not None and previous != patch_name:
                if previous not in conformal_patches or patch_name not in conformal_patches:
                    raise MultiRegionError(
                        f"unconfigured shared boundary between '{previous}' and '{patch_name}'"
                    )
            boundary_lookup[mapped_key] = patch_name
        patch_types.update(mesh.patch_types)

    assembly = PolyMesh.from_cells(np.asarray(points), cells, boundary_lookup, patch_types)
    expected_interfaces = 0
    for interface in recipe.interfaces:
        patch_name = labels[(interface.side_a.region, interface.side_a.selection)]
        patch = next(patch for patch in regions[interface.side_a.region].mesh.patches if patch.name == patch_name)
        expected_interfaces += patch.n_faces
    original_internal = sum(region.mesh.n_internal_faces for region in regions.values())
    added_internal = assembly.n_internal_faces - original_internal
    if added_internal != expected_interfaces:
        raise MultiRegionError(
            f"conformal assembly merged {added_internal} interfaces; expected {expected_interfaces}"
        )
    if any(patch.name in conformal_patches for patch in assembly.patches):
        raise MultiRegionError("conformal interface patches remained on the assembled boundary")
    return assembly, cell_ranges


def _interface_document(
    recipe: Recipe, regions: dict[str, RegionResult], labels: dict[tuple[str, str], str]
) -> dict:
    entries = []
    for interface in recipe.interfaces:
        patch_a = labels[(interface.side_a.region, interface.side_a.selection)]
        patch_b = labels[(interface.side_b.region, interface.side_b.selection)]
        mesh_a = regions[interface.side_a.region].mesh
        mesh_b = regions[interface.side_b.region].mesh
        entries.append(
            {
                "name": interface.name,
                "motion": interface.motion,
                "requested_conformity": interface.conformity,
                "resolved_conformity": _resolved_conformity(interface, mesh_a, patch_a, mesh_b, patch_b),
                "axis": interface.axis,
                "origin": interface.origin,
                "angular_velocity": interface.angular_velocity,
                "side_a": _side_metadata(regions[interface.side_a.region], interface.side_a, patch_a),
                "side_b": _side_metadata(regions[interface.side_b.region], interface.side_b, patch_b),
                "diagnostics": diagnose_interface(mesh_a, patch_a, mesh_b, patch_b),
            }
        )
    return {
        "schema_version": "1.0",
        "units": "m",
        "exchange": {
            "method": "ordinary_field_interpolation",
            "weights_owner": "solver",
            "face_intersection": False,
            "overlap_area_weighting": False,
        },
        "interfaces": entries,
    }


def _resolve_output(out: Path, value: str) -> Path:
    path = Path(value)
    return path if path.is_absolute() else out / path


def _region_target(base: Path, region_name: str) -> Path:
    text = str(base)
    if "{region}" in text:
        return Path(text.format(region=region_name))
    return base / region_name


def _cgns_target(base: Path, region_name: str) -> Path:
    text = str(base)
    if "{region}" in text:
        return Path(text.format(region=region_name))
    if len(text) == 0:
        return base / f"{region_name}.cgns"
    return base.with_name(f"{base.stem}_{region_name}{base.suffix or '.cgns'}")


def _write_solver_export(
    target: Path, regions: dict[str, RegionResult], interfaces: dict, out: Path
) -> None:
    target.mkdir(parents=True, exist_ok=True)
    (target / "interfaces.json").write_text(json.dumps(interfaces, indent=2), encoding="utf-8")
    case = {
        "schema_version": "1.0",
        "interfaces": "interfaces.json",
        "regions": [
            {
                "name": name,
                "polymesh": os.path.relpath(region.polymesh_dir, target),
                **({"cgns": os.path.relpath(region.cgns_path, target)} if region.cgns_path else {}),
            }
            for name, region in regions.items()
        ],
        "exchange": interfaces["exchange"],
    }
    if interfaces.get("assembly"):
        case["assembly"] = {
            key: os.path.relpath(out / value, target)
            for key, value in interfaces["assembly"].items()
        }
    (target / "case.json").write_text(json.dumps(case, indent=2), encoding="utf-8")


def run_multiregion(recipe_path: Path, recipe: Recipe, out: Path) -> Manifest:
    if len(recipe.regions) < 2:
        raise MultiRegionError("multi-region recipes require at least two regions")

    regions: dict[str, RegionResult] = {}
    warnings: list[str] = []
    poly_stats: dict[str, dict | None] = {}
    for region_spec in recipe.regions:
        region_recipe = _single_region_recipe(recipe, region_spec)
        geometry_path = _geometry_path(recipe_path, region_spec)
        model = load_geometry(geometry_path, recipe.units)
        resolved = {
            selection.name: resolve_selection(model, selection)
            for selection in region_spec.selections
        }
        result = generate_mesh(model, region_recipe, resolved)
        mesh, poly_stats[region_spec.name] = _apply_polyhedral(result.mesh, region_recipe, warnings)
        region_dir = out / "regions" / region_spec.name
        regions[region_spec.name] = RegionResult(
            name=region_spec.name,
            model=model,
            recipe=region_recipe,
            resolved=resolved,
            result=result,
            mesh=mesh,
            polymesh_dir=region_dir / "constant" / "polyMesh",
        )

    labels = _label_interface_patches(regions, recipe.interfaces)
    interfaces = _interface_document(recipe, regions, labels)
    assembly_mesh = None
    assembly_dir = out / "assembly" / "constant" / "polyMesh"
    if interfaces["interfaces"] and all(
        entry["resolved_conformity"] == "conformal" for entry in interfaces["interfaces"]
    ):
        assembly_mesh, cell_ranges = _assemble_conformal(recipe, regions, labels)
        interfaces["assembly"] = {
            "polymesh": os.path.relpath(assembly_dir, out),
            "cgns": os.path.join("assembly", "mesh.cgns"),
            "cell_regions": os.path.join("assembly", "cell_regions.json"),
        }
        (out / "assembly").mkdir(parents=True, exist_ok=True)
        (out / "assembly" / "cell_regions.json").write_text(
            json.dumps(cell_ranges, indent=2), encoding="utf-8"
        )

    out.mkdir(parents=True, exist_ok=True)
    (out / "recipe.json").write_text(recipe.model_dump_json(indent=2), encoding="utf-8")
    (out / "interfaces.json").write_text(json.dumps(interfaces, indent=2), encoding="utf-8")

    artifacts: list[Artifact] = []
    for name, region in regions.items():
        region.mesh.write_polymesh(region.polymesh_dir)
        names = _names_file(region.model, region.recipe, region.resolved)
        names_path = out / "regions" / name / "names.json"
        names_path.write_text(names.model_dump_json(indent=2), encoding="utf-8")
        artifacts.extend(_artifact(region.polymesh_dir))

    if assembly_mesh is not None:
        assembly_mesh.write_polymesh(assembly_dir)
        artifacts.extend(_artifact(assembly_dir))
        try:
            write_cgns(assembly_mesh, out / interfaces["assembly"]["cgns"], "poly")
        except CGNSError as exc:
            warnings.append(f"conformal assembly CGNS export skipped: {exc}")
        else:
            artifacts.extend(_artifact(out / interfaces["assembly"]["cgns"]))
        artifacts.extend(_artifact(out / interfaces["assembly"]["cell_regions"]))

    exports = recipe.export
    if not exports:
        from .models import ExportSpec

        exports = [
            ExportSpec(format="cgns", path="mesh.cgns"),
            ExportSpec(format="solver", path="solver"),
        ]

    for spec in exports:
        target = _resolve_output(out, spec.path)
        if spec.format == "polymesh":
            for name, region in regions.items():
                region_target = _region_target(target, name)
                if region_target.resolve() != region.polymesh_dir.resolve():
                    region.mesh.write_polymesh(region_target)
                artifacts.extend(_artifact(region_target))
        elif spec.format in {"cgns", "cgns_compat"}:
            mode = "poly" if spec.format == "cgns" else "compat"
            for name, region in regions.items():
                region_target = _cgns_target(target, name)
                try:
                    write_cgns(region.mesh, region_target, mode)
                except CGNSError as exc:
                    warnings.append(f"{spec.format} export for region '{name}' skipped: {exc}")
                else:
                    if spec.format == "cgns" and region.cgns_path is None:
                        region.cgns_path = region_target
                    artifacts.extend(_artifact(region_target))
        elif spec.format == "solver":
            _write_solver_export(target, regions, interfaces, out)
            artifacts.extend(_artifact(target))
        else:
            warnings.append(f"export format '{spec.format}' is not implemented for multi-region cases")

    quality = {
        "regions": {name: region.mesh.quality().as_dict() for name, region in regions.items()},
        "interfaces": {
            entry["name"]: entry["diagnostics"] for entry in interfaces["interfaces"]
        },
    }
    if assembly_mesh is not None:
        quality["assembly"] = assembly_mesh.quality().as_dict()
    quality["pass"] = (
        all(item["pass"] for item in quality["regions"].values())
        and all(item["coverage"] > 0.0 for item in quality["interfaces"].values())
        and (assembly_mesh is None or quality["assembly"]["pass"])
    )
    (out / "quality.json").write_text(json.dumps(quality, indent=2), encoding="utf-8")

    stats = {
        "mode": "multiregion",
        "cells": sum(region.mesh.n_cells for region in regions.values()),
        "faces": sum(region.mesh.n_faces for region in regions.values()),
        "regions": {
            name: {
                "cells": region.mesh.n_cells,
                "faces": region.mesh.n_faces,
                "points": len(region.mesh.points),
                "polymesh": os.path.relpath(region.polymesh_dir, out),
                "groups": region.result.groups,
                "meshing": region.result.info,
                "polyhedral": poly_stats[name],
                "input_sha256": _sha256(_geometry_path(recipe_path, next(r for r in recipe.regions if r.name == name))),
            }
            for name, region in regions.items()
        },
    }
    if assembly_mesh is not None:
        stats["assembly"] = {
            "cells": assembly_mesh.n_cells,
            "faces": assembly_mesh.n_faces,
            "internal_faces": assembly_mesh.n_internal_faces,
            "polymesh": os.path.relpath(assembly_dir, out),
            "cell_regions": interfaces["assembly"]["cell_regions"],
        }
    manifest = Manifest(
        job_id=datetime.now(timezone.utc).strftime("%Y%m%d-%H%M%S") + "-" + uuid.uuid4().hex[:8],
        status="ok",
        units="m",
        versions={
            "meshflow": __version__,
            "python": platform.python_version(),
            "pysmesh": getattr(pysmesh, "__version__", "unknown"),
            "numpy": np.__version__,
            "h5py": h5py.__version__,
        },
        recipe_sha256=_sha256(recipe_path),
        stats=stats,
        quality=quality,
        patches=[
            {"region": name, **patch.as_dict()}
            for name, region in regions.items()
            for patch in region.mesh.patches
        ],
        artifacts=artifacts,
        warnings=warnings + [warning for region in regions.values() for warning in region.result.warnings],
    )
    (out / "manifest.json").write_text(manifest.model_dump_json(indent=2), encoding="utf-8")
    return manifest


def validate_multiregion(case: Path, manifest: dict) -> dict:
    regions = manifest.get("stats", {}).get("regions", {})
    quality = {
        "regions": {
            name: PolyMesh.read_polymesh(case / data["polymesh"]).quality().as_dict()
            for name, data in regions.items()
        }
    }
    quality["pass"] = all(item["pass"] for item in quality["regions"].values())
    assembly = manifest.get("stats", {}).get("assembly")
    if assembly:
        quality["assembly"] = PolyMesh.read_polymesh(case / assembly["polymesh"]).quality().as_dict()
        quality["pass"] = quality["pass"] and quality["assembly"]["pass"]
    # 交界面覆盖度需要几何信息，复用生成阶段保存的诊断，避免 validate 报出与 quality.json 相反的结论。
    saved = case / "quality.json"
    if saved.exists():
        diagnostics = json.loads(saved.read_text(encoding="utf-8")).get("interfaces", {})
        quality["interfaces"] = diagnostics
        quality["pass"] = quality["pass"] and all(
            item.get("coverage", 0.0) > 0.0 for item in diagnostics.values()
        )
    return quality
