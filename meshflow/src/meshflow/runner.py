"""Recipe execution, selection resolution and case manifests."""

from __future__ import annotations

import hashlib
import json
import platform
import re
import uuid
from datetime import datetime, timezone
from pathlib import Path

import h5py
import numpy as np
import pysmesh

from . import __version__
from .cgns import CGNSError, write_cgns, write_cgns_zones
from .geometry import GeometryModel, load_geometry
from .meshing import MeshResult, generate_mesh
from .models import (
    Artifact,
    Fingerprint,
    Manifest,
    NamedSelection,
    NamesFile,
    Recipe,
    Selection,
)
from .polyhedral import agglomerate_cells, dual_to_polyhedra
from .polymesh import POLY, PolyMesh


class SelectionError(RuntimeError):
    pass


def _sha256(path: str | Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _export_name(name: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9_.-]", "_", name)
    if not cleaned or cleaned[0].isdigit():
        cleaned = f"patch_{cleaned}"
    return cleaned[:32]


def _face_candidates(model: GeometryModel) -> str:
    return ", ".join(f"{f.name}({f.surface_type})" for f in model.faces[:20])


def resolve_selection(model: GeometryModel, selection: Selection) -> list[int]:
    selector = selection.selector
    faces = model.faces
    box = np.asarray(model.bbox(), dtype=float)
    diagonal = float(np.linalg.norm(box[3:] - box[:3])) or 1.0

    if selector.kind == "cad_face":
        face_ids = selector.face_ids if selector.face_ids is not None else (
            [selector.face_id] if selector.face_id is not None else []
        )
        if not face_ids:
            raise SelectionError(f"selection '{selection.name}' has no face_id or face_ids")
        missing = [face_id for face_id in face_ids if face_id not in model.face_by_id]
        if missing:
            raise SelectionError(f"faces {missing} not found")
        return [int(face_id) for face_id in face_ids]

    matched = []
    for face in faces:
        if selector.surface_type and face.surface_type.lower() != selector.surface_type.lower():
            continue
        if selector.min_area is not None and face.area < selector.min_area:
            continue
        if selector.max_area is not None and face.area > selector.max_area:
            continue
        if selector.centroid is not None:
            target = np.asarray(selector.centroid, dtype=float)
            if float(np.linalg.norm(np.asarray(face.centroid) - target)) > (
                selector.centroid_tol * diagonal
            ):
                continue
        if selector.bbox is not None:
            bounds = np.asarray(selector.bbox, dtype=float)
            centroid = np.asarray(face.centroid, dtype=float)
            if not (
                bounds[0] <= centroid[0] <= bounds[3]
                and bounds[1] <= centroid[1] <= bounds[4]
                and bounds[2] <= centroid[2] <= bounds[5]
            ):
                continue
        matched.append(face.id)

    if not matched:
        raise SelectionError(
            f"selection '{selection.name}' matched no faces; available: {_face_candidates(model)}"
        )
    return matched


def _names_file(
    model: GeometryModel,
    recipe: Recipe,
    resolved: dict[str, list[int]],
) -> NamesFile:
    face_by_id = model.face_by_id
    selections = []
    for selection in recipe.selections:
        face_ids = resolved.get(selection.name, [])
        fingerprints = [
            Fingerprint(
                surface_type=face_by_id[face_id].surface_type,
                area=face_by_id[face_id].area,
                centroid=face_by_id[face_id].centroid,
                bbox=face_by_id[face_id].bbox,
                digest=face_by_id[face_id].digest,
            )
            for face_id in face_ids
            if face_id in face_by_id
        ]
        selections.append(
            NamedSelection(
                name=selection.name,
                face_ids=face_ids,
                fingerprints=fingerprints,
                patch_type=selection.patch_type,
                bc_type=selection.bc_type,
                export_name=_export_name(selection.name),
            )
        )
    return NamesFile(
        model={
            "source": model.source,
            "sha256": _sha256(model.source),
            "unit_name": model.unit_name,
            "length_unit_m": model.length_unit,
            "bbox": model.bbox(),
        },
        selections=selections,
    )


def _artifact(path: Path) -> list[Artifact]:
    if path.is_file():
        return [Artifact(path=str(path), sha256=_sha256(path), bytes=path.stat().st_size)]
    if path.is_dir():
        artifacts = []
        for child in sorted(path.rglob("*")):
            if child.is_file():
                artifacts.append(
                    Artifact(
                        path=str(child),
                        sha256=_sha256(child),
                        bytes=child.stat().st_size,
                    )
                )
        return artifacts
    return []


def run_recipe(recipe_path: str | Path, out_dir: str | Path) -> Manifest:
    recipe_path = Path(recipe_path)
    recipe = Recipe.model_validate_json(recipe_path.read_text(encoding="utf-8"))
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    if recipe.regions:
        from .multiregion import run_multiregion

        return run_multiregion(recipe_path, recipe, out)

    geometry_path = Path(recipe.geometry.path)
    if not geometry_path.is_absolute():
        geometry_path = recipe_path.parent / geometry_path
    model = load_geometry(geometry_path, recipe.units)
    resolved = {
        selection.name: resolve_selection(model, selection) for selection in recipe.selections
    }

    result: MeshResult = generate_mesh(model, recipe, resolved)
    mesh = result.mesh
    warnings = list(result.warnings)
    poly_stats = None
    if recipe.polyhedral.enabled:
        if recipe.polyhedral.strategy == "agglomerate":
            mesh, poly_stats = agglomerate_cells(mesh, recipe.polyhedral.max_faces)
            if poly_stats.get("merged_pairs", 0) == 0:
                warnings.append(
                    "polyhedral agglomeration merged no cells; "
                    f"max_faces={recipe.polyhedral.max_faces} may be too small for this cell type"
                )
        elif recipe.polyhedral.strategy == "native":
            mesh, poly_stats = dual_to_polyhedra(mesh)

    quality = mesh.quality().as_dict()
    polymesh_dir = out / "constant" / "polyMesh"
    mesh.write_polymesh(polymesh_dir)

    names = _names_file(model, recipe, resolved)
    (out / "names.json").write_text(names.model_dump_json(indent=2), encoding="utf-8")
    (out / "recipe.json").write_text(recipe.model_dump_json(indent=2), encoding="utf-8")

    exports = recipe.export or []
    if not exports:
        exports = []
        from .models import ExportSpec

        exports = [
            ExportSpec(format="polymesh", path=str(polymesh_dir)),
            ExportSpec(format="cgns", path=str(out / "mesh.cgns")),
        ]

    def resolve_output(value: str, default: Path) -> Path:
        if not value:
            return default
        path = Path(value)
        return path if path.is_absolute() else out / path

    artifacts: list[Artifact] = []
    for spec in exports:
        if spec.format == "polymesh":
            target = resolve_output(spec.path, polymesh_dir)
            if target.resolve() != polymesh_dir.resolve():
                mesh.write_polymesh(target)
            artifacts.extend(_artifact(target))
        elif spec.format in {"cgns", "cgns_compat"}:
            target = resolve_output(spec.path, out / "mesh.cgns")
            mode = "poly" if spec.format == "cgns" else "compat"
            try:
                write_cgns(mesh, target, mode)
            except CGNSError as exc:
                warnings.append(f"{spec.format} export skipped: {exc}")
            else:
                artifacts.extend(_artifact(target))
        else:
            warnings.append(f"export format '{spec.format}' is not implemented yet")

    stats = {
        "cells": mesh.n_cells,
        "faces": mesh.n_faces,
        "internal_faces": mesh.n_internal_faces,
        "boundary_faces": mesh.n_faces - mesh.n_internal_faces,
        "cell_types": {
            cell_type: sum(1 for cell in mesh.cells if cell.type == cell_type)
            for cell_type in {cell.type for cell in mesh.cells}
        },
        "polyhedral": poly_stats,
        "groups": result.groups,
        "meshing": result.info,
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
        input_sha256=_sha256(geometry_path),
        recipe_sha256=_sha256(recipe_path),
        stats=stats,
        quality=quality,
        patches=[patch.as_dict() for patch in mesh.patches],
        artifacts=artifacts,
        warnings=warnings,
    )
    (out / "manifest.json").write_text(manifest.model_dump_json(indent=2), encoding="utf-8")
    return manifest


def inspect_case(case_dir: str | Path) -> dict:
    case = Path(case_dir)
    manifest = case / "manifest.json"
    if not manifest.exists():
        raise FileNotFoundError(f"manifest.json not found under {case}")
    return json.loads(manifest.read_text(encoding="utf-8"))


def validate_case(case_dir: str | Path) -> dict:
    case = Path(case_dir)
    manifest_path = case / "manifest.json"
    if manifest_path.exists():
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        if manifest.get("stats", {}).get("mode") == "multiregion":
            from .multiregion import validate_multiregion

            return validate_multiregion(case, manifest)
    mesh = PolyMesh.read_polymesh(case / "constant" / "polyMesh")
    return mesh.quality().as_dict()


def export_case(case_dir: str | Path, target: str | Path, mode: str = "poly") -> Path:
    if mode not in {"poly", "compat"}:
        raise ValueError("CGNS mode must be 'poly' or 'compat'")
    case = Path(case_dir)
    manifest_path = case / "manifest.json"
    if manifest_path.exists():
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        stats = manifest.get("stats", {})
        if stats.get("mode") == "multiregion":
            if stats.get("assembly"):
                meshes = {
                    "assembly": PolyMesh.read_polymesh(case / stats["assembly"]["polymesh"])
                }
            else:
                meshes = {
                    name: PolyMesh.read_polymesh(case / data["polymesh"])
                    for name, data in stats["regions"].items()
                }
            return write_cgns_zones(meshes, target, mode)
    mesh = PolyMesh.read_polymesh(case / "constant" / "polyMesh")
    return write_cgns(mesh, target, mode)
