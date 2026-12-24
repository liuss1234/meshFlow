from __future__ import annotations

from pathlib import Path

import numpy as np
import pysmesh
import pytest

from meshflow.geometry import load_geometry
from meshflow.models import Selection, Selector
from meshflow.runner import resolve_selection

DEMO = Path(__file__).resolve().parents[1] / ".demo"


def test_step_import_keeps_face_names() -> None:
    path = DEMO / "box.step"
    if not path.exists():
        pytest.skip("demo box.step is not available")

    model = load_geometry(path, "mm")
    assert len(model.faces) == 6
    assert {face.name for face in model.faces} == {
        "inlet",
        "outlet",
        "wall_bottom",
        "wall_top",
        "wall_left",
        "wall_right",
    }
    assert model.length_unit == pytest.approx(0.001)
    np.testing.assert_allclose(model.bbox(), [0, 0, 0, 10, 10, 10], atol=1e-6)
    assert all(len(face.digest) == 16 for face in model.faces)


def test_brep_import_names_faces_by_id(tmp_path) -> None:
    session = pysmesh.Session()
    session.add_box(1.0, 1.0, 1.0)
    brep = session.export_handoff().brep
    path = tmp_path / "cube.brep"
    path.write_bytes(brep)

    model = load_geometry(path, "m")
    assert len(model.faces) == 6
    assert {face.name for face in model.faces} == {f"face_{i}" for i in range(1, 7)}
    assert model.length_unit == 1.0
    np.testing.assert_allclose(model.bbox(), [0, 0, 0, 1, 1, 1], atol=1e-6)


def test_selection_by_face_id_and_predicate() -> None:
    path = DEMO / "box.step"
    if not path.exists():
        pytest.skip("demo box.step is not available")
    model = load_geometry(path, "mm")

    inlet = Selection(
        name="inlet",
        selector=Selector(kind="cad_face", face_id=1),
        patch_type="patch",
        bc_type="inflow",
    )
    assert resolve_selection(model, inlet) == [1]

    planes = Selection(name="planes", selector=Selector(kind="predicate", surface_type="Plane"))
    assert sorted(resolve_selection(model, planes)) == [1, 2, 3, 4, 5, 6]
