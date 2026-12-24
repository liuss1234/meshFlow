from __future__ import annotations

import numpy as np
import pytest

from meshflow.checks import Criteria, check_mesh, format_report
from meshflow.polymesh import HEX, TET, Cell, Patch, PolyMesh

CUBE = np.asarray(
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


def _hex_mesh(points: np.ndarray = CUBE) -> PolyMesh:
    cell = Cell(HEX, list(range(8)))
    lookup = {tuple(sorted(face)): "wall" for face in cell.local_faces()}
    return PolyMesh.from_cells(points, [cell], lookup, {"wall": ("wall", "wall")})


def test_unit_cube_metrics_match_analytic_values() -> None:
    report = check_mesh(_hex_mesh())
    metrics = report.as_dict()["metrics"]

    assert report.status == "ok"
    assert metrics["max_non_orthogonality"] == pytest.approx(0.0, abs=1e-9)
    assert metrics["max_skewness"] == pytest.approx(0.0, abs=1e-9)
    assert metrics["min_scaled_jacobian"] == pytest.approx(1.0, abs=1e-9)
    assert metrics["max_cell_concavity"] == pytest.approx(0.0, abs=1e-6)
    assert metrics["boundary_openness"] < 1e-9
    assert metrics["max_cell_openness"] < 1e-9
    assert metrics["min_cell_volume"] == pytest.approx(1.0, abs=1e-12)
    assert report.topology["cells"] == 1
    assert report.topology["disconnected_regions"] == 1
    assert report.topology["non_closed_cells"] == 0


def test_regular_tetrahedron_scaled_jacobian_is_one() -> None:
    points = np.asarray(
        [
            [1.0, 1.0, 1.0],
            [1.0, -1.0, -1.0],
            [-1.0, 1.0, -1.0],
            [-1.0, -1.0, 1.0],
        ]
    )
    cell = Cell(TET, [0, 1, 2, 3])
    lookup = {tuple(sorted(face)): "wall" for face in cell.local_faces()}
    mesh = PolyMesh.from_cells(points, [cell], lookup, {"wall": ("wall", "wall")})

    report = check_mesh(mesh)
    # 原始定义（Verdict/Cubit：|det|/三边长之积）下正四面体为 1/√2，六面体才是 1。
    assert report.as_dict()["metrics"]["min_scaled_jacobian"] == pytest.approx(1.0 / np.sqrt(2.0), abs=1e-9)
    assert report.as_dict()["metrics"]["min_hex_scaled_jacobian"] is None
    assert report.status == "ok"
    assert report.cell_quality["tet"]["count"] == 1
    assert report.cell_quality["tet"]["dihedral_min"] == pytest.approx(70.528779, abs=1e-4)


def test_sheared_hex_reports_jacobian_below_one() -> None:
    points = CUBE.copy()
    points[4:, 0] += 0.4 * points[4:, 2]
    report = check_mesh(_hex_mesh(points))
    value = report.as_dict()["metrics"]["min_scaled_jacobian"]

    assert value == pytest.approx(1.0 / np.sqrt(1.16), abs=1e-9)
    assert value < 0.95
    assert report.pass_check is True


def test_inverted_face_winding_is_rejected() -> None:
    cell = Cell(HEX, list(range(8)))
    inverted = [list(reversed(face)) for face in cell.local_faces()]
    mesh = PolyMesh(
        points=CUBE,
        face_nodes=inverted,
        face_owner=np.zeros(len(inverted), dtype=np.int64),
        face_neighbour=np.full(len(inverted), -1, dtype=np.int64),
        patches=[Patch("wall", "wall", "wall", 0, len(inverted))],
        cells=[cell],
    )

    report = check_mesh(mesh)
    assert report.status == "failed"
    assert any(item["check"] == "non_positive_volume" for item in report.violations)
    assert report.as_dict()["metrics"]["negative_volumes"] == 1


def test_degenerate_face_and_duplicate_points_are_detected() -> None:
    cell = Cell(HEX, list(range(8)))
    faces = [list(face) for face in cell.local_faces()]
    faces[5] = [3, 0, 4, 4]
    mesh = PolyMesh(
        points=np.vstack([CUBE, CUBE[0:1]]),
        face_nodes=faces,
        face_owner=np.zeros(len(faces), dtype=np.int64),
        face_neighbour=np.full(len(faces), -1, dtype=np.int64),
        patches=[Patch("wall", "wall", "wall", 0, len(faces))],
        cells=[cell],
    )

    report = check_mesh(mesh)
    topology = report.as_dict()["topology"]
    assert topology["degenerate_faces"] >= 1
    assert topology["duplicate_points"] == 1
    assert report.status == "failed"
    checks = {item["check"] for item in report.violations}
    assert {"degenerate_faces", "duplicate_points"} <= checks


def test_cell_must_be_closed_by_its_own_faces() -> None:
    points = np.asarray(
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, 1.0]]
    )
    faces = [[0, 1, 2], [1, 0, 3], [0, 1, 4]]
    cell = Cell("polyhedron", [0, 1, 2, 3, 4], faces)
    mesh = PolyMesh(
        points=points,
        face_nodes=[list(face) for face in faces],
        face_owner=np.zeros(3, dtype=np.int64),
        face_neighbour=np.full(3, -1, dtype=np.int64),
        patches=[Patch("wall", "wall", "wall", 0, 3)],
        cells=[cell],
    )

    report = check_mesh(mesh)
    assert report.status == "failed"
    assert report.topology["non_closed_cells"] == 1
    assert report.topology["max_edge_faces"] == 3
    assert any(item["check"] == "cell_edge_incidence" for item in report.violations)


def test_project_angle_limit() -> None:
    p = np.asarray([[0, 0, 0], [1, 0, 0], [0, 1, 0], [5, 0, 1], [-5, 0, -1]], dtype=float)
    mesh = PolyMesh.from_cells(p, [Cell(TET, [0, 1, 2, 3]), Cell(TET, [0, 2, 1, 4])])
    report = check_mesh(mesh)
    assert report.pass_check and report.status == "warning"
    angle = report.as_dict()["metrics"]["max_non_orthogonality"]
    assert 78.0 < angle < 79.0
    assert check_mesh(mesh, Criteria(non_orthogonal_fail=angle)).pass_check
    assert not check_mesh(mesh, Criteria(non_orthogonal_fail=70.0)).pass_check
    mesh.points[4, 2] = 1.0
    right = check_mesh(mesh)
    assert right.as_dict()["metrics"]["max_non_orthogonality"] == 90.0
    assert not right.pass_check and not right.topology["orientation_errors"]
    assert any(item["check"] == "undefined_face_projection" for item in right.violations)


def test_thresholds_are_configurable(two_tet_mesh: PolyMesh) -> None:
    relaxed = check_mesh(two_tet_mesh)
    assert relaxed.pass_check is True

    strict = check_mesh(two_tet_mesh, Criteria(non_orthogonal_fail=-1.0))
    assert strict.pass_check is False
    assert any(item["check"] == "non_orthogonality" for item in strict.violations)


def test_scaled_jacobian_survives_polymesh_roundtrip(hex_mesh: PolyMesh, tmp_path) -> None:
    hex_mesh.write_polymesh(tmp_path)
    restored = PolyMesh.read_polymesh(tmp_path)
    report = check_mesh(restored)

    # 读回后节点顺序被排序，入射边必须从面拓扑反推才能得到同样的雅可比。
    assert report.as_dict()["metrics"]["min_scaled_jacobian"] == pytest.approx(1.0, abs=1e-9)
    assert report.pass_check is True


def test_generated_faces_follow_outward_normal_convention(hex_mesh: PolyMesh, two_tet_mesh: PolyMesh) -> None:
    from meshflow.polymesh import face_geometry

    centroids, normals, _ = hex_mesh.face_geometry_all()
    cell_centroid = hex_mesh.cell_centroids()[0]
    for face_index in range(hex_mesh.n_faces):
        assert float(np.dot(normals[face_index], centroids[face_index] - cell_centroid)) > 0.0

    centroids, normals, _ = two_tet_mesh.face_geometry_all()
    cell_centroids = two_tet_mesh.cell_centroids()
    for face_index in range(two_tet_mesh.n_faces):
        if int(two_tet_mesh.face_neighbour[face_index]) < 0:
            continue
        owner = int(two_tet_mesh.face_owner[face_index])
        neighbour = int(two_tet_mesh.face_neighbour[face_index])
        assert float(np.dot(normals[face_index], cell_centroids[neighbour] - cell_centroids[owner])) > 0.0


def test_report_carries_sources_and_formatting() -> None:
    report = check_mesh(_hex_mesh())
    data = report.as_dict()
    assert data["sources"]
    assert any("openfoam" in item["url"] for item in data["sources"])
    assert data["criteria"]["non_orthogonal_fail"] == 90.0
    text = format_report(report)
    assert "non-orthogonality" in text
    assert "status: ok" in text
