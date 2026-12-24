"""用于耦合验证的可复现合成转子/静子几何。"""

from __future__ import annotations

import json
import math
import os
from pathlib import Path

import pysmesh

from .geometry import GeometryModel, load_geometry


def _added_solid(session: pysmesh.Session, before: set[int]) -> int:
    added = set(int(x) for x in session.entities("SOLID", distinct=True)) - before
    if len(added) != 1:
        raise RuntimeError(f"expected one new solid, got {sorted(added)}")
    return added.pop()


def _rotor_brep(blade_count: int) -> bytes:
    session = pysmesh.Session()
    before = set(int(x) for x in session.entities("SOLID", distinct=True))
    session.add_cylinder(1.0, 1.0, origin=(0, 0, 0), axis=(1, 0, 0))
    fluid = _added_solid(session, before)

    before = set(int(x) for x in session.entities("SOLID", distinct=True))
    session.add_cylinder(0.24, 1.0, origin=(0, 0, 0), axis=(1, 0, 0))
    hub = _added_solid(session, before)
    tools = [hub]
    for index in range(blade_count):
        before = set(int(x) for x in session.entities("SOLID", distinct=True))
        session.add_box(0.64, 0.56, 0.075, origin=(0.18, 0.23, -0.0375))
        blade = _added_solid(session, before)
        session.rotate((0, 0, 0), (1, 0, 0), 2 * math.pi * index / blade_count, [blade])
        tools.append(blade)
    session.cut([fluid], tools)
    return session.export_handoff(allow_aliases=True).brep


def _stator_brep(vane_count: int) -> bytes:
    session = pysmesh.Session()
    before = set(int(x) for x in session.entities("SOLID", distinct=True))
    session.add_cylinder(1.45, 1.0, origin=(0, 0, 0), axis=(1, 0, 0))
    fluid = _added_solid(session, before)
    before = set(int(x) for x in session.entities("SOLID", distinct=True))
    session.add_cylinder(1.0, 1.0, origin=(0, 0, 0), axis=(1, 0, 0))
    inner = _added_solid(session, before)
    tools = [inner]
    for index in range(vane_count):
        before = set(int(x) for x in session.entities("SOLID", distinct=True))
        session.add_box(0.50, 0.34, 0.065, origin=(0.25, 1.055, -0.0325))
        vane = _added_solid(session, before)
        session.rotate((0, 0, 0), (1, 0, 0), 2 * math.pi * index / vane_count, [vane])
        tools.append(vane)
    session.cut([fluid], tools)
    return session.export_handoff(allow_aliases=True).brep


def _cylindrical_interface(model: GeometryModel, target_area: float | None = None) -> int:
    candidates = [face for face in model.faces if face.surface_type.lower() == "cylinder"]
    if not candidates:
        raise RuntimeError(f"no cylindrical interface face in {model.source}")
    if target_area is None:
        return max(candidates, key=lambda face: face.area).id
    return min(candidates, key=lambda face: abs(face.area - target_area)).id


def _blade_and_hub_faces(model: GeometryModel, interface_id: int) -> list[int]:
    bounds = model.bbox()
    tolerance = max(bounds[3] - bounds[0], 1.0) * 1e-7
    face_ids = []
    for face in model.faces:
        if face.id == interface_id:
            continue
        if face.surface_type.lower() == "cylinder":
            face_ids.append(face.id)
        elif (
            face.surface_type.lower() == "plane"
            and face.bbox[0] > bounds[0] + tolerance
            and face.bbox[3] < bounds[3] - tolerance
        ):
            face_ids.append(face.id)
    return face_ids


def synthetic_fan_recipe(
    rotor_path: Path,
    stator_path: Path,
    motion: str = "mrf",
    boundary_layer: bool = False,
) -> dict:
    rotor = load_geometry(rotor_path, "m")
    stator = load_geometry(stator_path, "m")
    rotor_interface = _cylindrical_interface(rotor)
    interface_area = rotor.face_by_id[rotor_interface].area
    stator_interface = _cylindrical_interface(stator, interface_area)
    blade_hub = _blade_and_hub_faces(rotor, rotor_interface)
    if not blade_hub:
        raise RuntimeError("synthetic fan blade/hub selection is empty")

    rotor_region = {
        "name": "rotor",
        "geometry": {"path": str(rotor_path), "format": "brep"},
        "algorithm": "netgen",
        "selections": [
            {"name": "rotor_walls", "selector": {"kind": "predicate"}, "patch_type": "wall", "bc_type": "wall"},
            {"name": "blade_hub", "selector": {"kind": "cad_face", "face_ids": blade_hub}, "patch_type": "wall", "bc_type": "wall"},
            {"name": "rotor_interface", "selector": {"kind": "cad_face", "face_id": rotor_interface}, "patch_type": "patch", "bc_type": "interface"},
        ],
        "sizing": {"global_size": 0.22 if boundary_layer else 0.30, "min_size": 0.04 if boundary_layer else 0.075},
        "polyhedral": {"enabled": False, "strategy": "none"},
    }
    if boundary_layer:
        rotor_region["boundary_layer"] = {
            "selection": "blade_hub",
            "first_layer_height": 0.01,
            "layers": 2,
            "growth_ratio": 1.2,
        }
    return {
        "schema_version": "1.0",
        "units": "m",
        "regions": [
            rotor_region,
            {
                "name": "stator",
                "geometry": {"path": str(stator_path), "format": "brep"},
                "algorithm": "netgen",
                "selections": [
                    {"name": "stator_walls", "selector": {"kind": "predicate"}, "patch_type": "wall", "bc_type": "wall"},
                    {"name": "stator_interface", "selector": {"kind": "cad_face", "face_id": stator_interface}, "patch_type": "patch", "bc_type": "interface"},
                ],
                "sizing": {"global_size": 0.36, "min_size": 0.09},
                "polyhedral": {"enabled": False, "strategy": "none"},
            },
        ],
        "interfaces": [
            {
                "name": "fan_interface",
                "side_a": {"region": "rotor", "selection": "rotor_interface"},
                "side_b": {"region": "stator", "selection": "stator_interface"},
                "motion": motion,
                "conformity": "auto",
                "axis": [1.0, 0.0, 0.0],
                "origin": [0.0, 0.0, 0.0],
                "angular_velocity": 20.0 if motion == "sliding" else 0.0,
            }
        ],
        "export": [{"format": "cgns", "path": "mesh.cgns"}, {"format": "solver", "path": "solver"}],
    }


def write_synthetic_fan(
    directory: str | Path,
    motion: str = "mrf",
    boundary_layer: bool = False,
    blade_count: int = 4,
    vane_count: int = 5,
) -> Path:
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    rotor_path = directory / "rotor.brep"
    stator_path = directory / "stator.brep"
    rotor_path.write_bytes(_rotor_brep(blade_count))
    stator_path.write_bytes(_stator_brep(vane_count))
    recipe = synthetic_fan_recipe(rotor_path, stator_path, motion, boundary_layer)
    recipe_path = directory / f"fan_{motion}.json"
    # 几何路径记录为相对 recipe 文件的位置，保证在任意工作目录下都能重跑。
    for region in recipe["regions"]:
        geometry = Path(region["geometry"]["path"]).resolve()
        region["geometry"]["path"] = os.path.relpath(geometry, recipe_path.parent.resolve()).replace(os.sep, "/")
    recipe_path.write_text(json.dumps(recipe, indent=2), encoding="utf-8")
    return recipe_path
