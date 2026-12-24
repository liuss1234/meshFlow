"""仅用于验收的交界面普通场值插值验证。"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

from .multiregion import _patch_geometry, _point_surface_distances
from .polymesh import PolyMesh


def _rotation(axis: np.ndarray, angle: float) -> np.ndarray:
    axis = axis / np.linalg.norm(axis)
    x, y, z = axis
    cross = np.asarray([[0.0, -z, y], [z, 0.0, -x], [-y, x, 0.0]])
    return np.eye(3) + math.sin(angle) * cross + (1.0 - math.cos(angle)) * (cross @ cross)


def _rotate(points: np.ndarray, axis, origin, angle_degrees: float) -> np.ndarray:
    axis = np.asarray(axis if axis is not None else [1.0, 0.0, 0.0], dtype=float)
    origin = np.asarray(origin if origin is not None else [0.0, 0.0, 0.0], dtype=float)
    matrix = _rotation(axis, math.radians(angle_degrees))
    return (points - origin) @ matrix.T + origin


def _interpolate(donor: np.ndarray, values: np.ndarray, target: np.ndarray) -> np.ndarray:
    distances = np.linalg.norm(target[:, None, :] - donor[None, :, :], axis=2)
    count = min(8, len(donor))
    nearest = np.argpartition(distances, count - 1, axis=1)[:, :count]
    selected = np.take_along_axis(distances, nearest, axis=1)
    weights = np.zeros_like(selected)
    exact = selected < 1e-12
    weights = np.where(exact, 1.0, 0.0)
    regular = ~exact.any(axis=1)
    weights[regular] = 1.0 / np.maximum(selected[regular], 1e-12) ** 2
    weights /= weights.sum(axis=1, keepdims=True)
    return np.sum(values[nearest] * weights, axis=1)


def _field(kind: str, points: np.ndarray) -> np.ndarray:
    if kind == "constant":
        return np.full(len(points), 2.5)
    if kind == "linear":
        return 1.0 + 0.3 * points[:, 0] - 0.2 * points[:, 1] + 0.1 * points[:, 2]
    raise ValueError(f"unknown verification field: {kind}")


def _transfer(donor_points, donor_areas, target_points, target_areas) -> dict:
    result = {}
    for kind in ("constant", "linear"):
        donor_values = _field(kind, donor_points)
        target_values = _interpolate(donor_points, donor_values, target_points)
        exact = _field(kind, target_points)
        error = target_values - exact
        denominator = max(float(np.linalg.norm(exact)), 1e-30)
        donor_flux = float(np.sum(donor_values * donor_areas))
        target_flux = float(np.sum(target_values * target_areas))
        result[kind] = {
            "max_abs_error": float(np.max(np.abs(error))),
            "relative_l2_error": float(np.linalg.norm(error) / denominator),
            "donor_flux": donor_flux,
            "target_flux": target_flux,
            "relative_flux_imbalance": abs(target_flux - donor_flux) / max(abs(donor_flux), 1e-30),
        }
    return result


def _angle_report(interface: dict, mesh_a: PolyMesh, mesh_b: PolyMesh, angle: float) -> dict:
    faces_a, centroids_a, areas_a = _patch_geometry(mesh_a, interface["side_a"]["patch"])
    faces_b, centroids_b, areas_b = _patch_geometry(mesh_b, interface["side_b"]["patch"])
    rotated_a_points = _rotate(mesh_a.points, interface.get("axis"), interface.get("origin"), angle)
    rotated_a = _rotate(centroids_a, interface.get("axis"), interface.get("origin"), angle)
    tolerance = float(interface["diagnostics"]["tolerance"])

    distance_a = _point_surface_distances(rotated_a, mesh_b.points, faces_b)
    distance_b = _point_surface_distances(centroids_b, rotated_a_points, faces_a)
    coverage_a = float(areas_a[distance_a <= tolerance].sum() / areas_a.sum())
    coverage_b = float(areas_b[distance_b <= tolerance].sum() / areas_b.sum())
    return {
        "angle_degrees": angle,
        "coverage_a_to_b": coverage_a,
        "coverage_b_to_a": coverage_b,
        "coverage": min(coverage_a, coverage_b),
        "max_gap_a_to_b": float(distance_a.max()),
        "max_gap_b_to_a": float(distance_b.max()),
        "a_to_b": _transfer(rotated_a, areas_a, centroids_b, areas_b),
        "b_to_a": _transfer(centroids_b, areas_b, rotated_a, areas_a),
    }


def verify_exchange(
    case_dir: str | Path,
    angles_degrees=(0.0, 15.0, 30.0, 45.0),
    motions: tuple[str, ...] | None = None,
    output: str | Path | None = None,
) -> dict:
    """执行合成插值检查；本函数不运行真实耦合求解器。"""
    case = Path(case_dir)
    document = json.loads((case / "interfaces.json").read_text(encoding="utf-8"))
    manifest = json.loads((case / "manifest.json").read_text(encoding="utf-8"))
    meshes = {
        name: PolyMesh.read_polymesh(case / data["polymesh"])
        for name, data in manifest["stats"]["regions"].items()
    }
    entries = []
    for interface in document["interfaces"]:
        mesh_a = meshes[interface["side_a"]["region"]]
        mesh_b = meshes[interface["side_b"]["region"]]
        scenarios = motions or (interface["motion"],)
        for motion in scenarios:
            angles = [0.0] if motion in {"fixed", "mrf"} else list(angles_degrees)
            reports = [_angle_report(interface, mesh_a, mesh_b, float(angle)) for angle in angles]
            constant_error = max(
                report[direction]["constant"]["relative_l2_error"]
                for report in reports
                for direction in ("a_to_b", "b_to_a")
            )
            constant_flux = max(
                report[direction]["constant"]["relative_flux_imbalance"]
                for report in reports
                for direction in ("a_to_b", "b_to_a")
            )
            linear_error = max(
                report[direction]["linear"]["relative_l2_error"]
                for report in reports
                for direction in ("a_to_b", "b_to_a")
            )
            coverage = min(report["coverage"] for report in reports)
            entries.append(
                {
                    "interface": interface["name"],
                    "configured_motion": interface["motion"],
                    "scenario_motion": motion,
                    "angles": reports,
                    "summary": {
                        "min_coverage": coverage,
                        "max_constant_relative_l2_error": constant_error,
                        "max_constant_relative_flux_imbalance": constant_flux,
                        "max_linear_relative_l2_error": linear_error,
                    },
                    "pass": coverage >= 0.98 and constant_error < 1e-10 and constant_flux < 5e-3 and linear_error < 0.25,
                }
            )
    result = {
        "schema_version": "1.0",
        "scope": "synthetic_field_exchange_only",
        "interpolation": "inverse_distance_verification_adapter",
        "weights_exported_to_mesh": False,
        "actual_solver_coupling_verified": False,
        "actual_solver_coupling_note": "No solver executable or solver API was supplied; this report does not claim a coupled CFD run.",
        "acceptance": {"min_coverage": 0.98, "max_constant_relative_l2_error": 1e-10, "max_constant_relative_flux_imbalance": 5e-3, "max_linear_relative_l2_error": 0.25},
        "cases": entries,
        "pass": all(entry["pass"] for entry in entries),
    }
    if output is not None:
        output = Path(output)
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(json.dumps(result, indent=2), encoding="utf-8")
    return result
