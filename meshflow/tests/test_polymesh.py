from __future__ import annotations

import numpy as np

from meshflow.polymesh import PolyMesh


def test_hex_quality_and_boundary(hex_mesh: PolyMesh) -> None:
    quality = hex_mesh.quality()
    assert quality.cells == 1
    assert quality.faces == 6
    assert quality.cell_types == {"hex": 1}
    assert quality.min_volume > 0.99
    assert quality.negative_volumes == 0
    assert quality.max_non_orthogonality < 1e-6
    assert quality.max_skewness < 1e-6
    assert quality.pass_check

    assert len(hex_mesh.patches) == 1
    patch = hex_mesh.patches[0]
    assert patch.name == "wall"
    assert patch.n_faces == 6


def test_polymesh_roundtrip(hex_mesh: PolyMesh, tmp_path) -> None:
    hex_mesh.write_polymesh(tmp_path)
    restored = PolyMesh.read_polymesh(tmp_path)

    assert restored.n_cells == hex_mesh.n_cells
    assert restored.n_faces == hex_mesh.n_faces
    assert restored.n_internal_faces == hex_mesh.n_internal_faces
    assert [(p.name, p.n_faces) for p in restored.patches] == [
        (p.name, p.n_faces) for p in hex_mesh.patches
    ]
    np.testing.assert_allclose(restored.points, hex_mesh.points, atol=1e-12)

    quality = restored.quality()
    assert quality.cell_types == {"hex": 1}
    assert quality.min_volume > 0.99
    assert quality.pass_check


def test_internal_face_is_shared(two_tet_mesh: PolyMesh) -> None:
    assert two_tet_mesh.n_cells == 2
    assert two_tet_mesh.n_internal_faces == 1
    assert two_tet_mesh.n_faces - two_tet_mesh.n_internal_faces == 6
    assert all(cell.type == "tet" for cell in two_tet_mesh.cells)

    quality = two_tet_mesh.quality()
    assert quality.min_volume > 0.16
    assert quality.negative_volumes == 0
    assert quality.pass_check
