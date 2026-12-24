from __future__ import annotations

import json
from pathlib import Path

import h5py

from meshflow.runner import run_recipe

DEMO = Path(__file__).resolve().parents[1] / ".demo"


def test_cartesian_recipe_end_to_end(tmp_path) -> None:
    geometry = DEMO / "box.step"
    recipe = {
        "schema_version": "1.0",
        "units": "mm",
        "geometry": {"path": str(geometry), "format": "step"},
        "algorithm": "cartesian",
        "selections": [
            {
                "name": "walls",
                "selector": {"kind": "predicate"},
                "patch_type": "wall",
                "bc_type": "wall",
            }
        ],
        "sizing": {"global_size": 10.0, "min_size": 2.0},
        "polyhedral": {"enabled": False, "strategy": "none", "max_faces": 16},
        "export": [
            {"format": "polymesh", "path": "constant/polyMesh"},
            {"format": "cgns", "path": "mesh.cgns"},
            {"format": "cgns_compat", "path": "mesh_compat.cgns"},
        ],
    }
    recipe_path = tmp_path / "box.recipe.json"
    recipe_path.write_text(json.dumps(recipe), encoding="utf-8")

    case = tmp_path / "case"
    manifest = run_recipe(recipe_path, case)

    assert manifest.status == "ok"
    assert manifest.stats["cells"] > 0
    assert manifest.quality["pass"] is True
    assert (case / "constant" / "polyMesh" / "points").exists()
    assert (case / "names.json").exists()
    assert (case / "mesh.cgns").stat().st_size > 0
    assert (case / "mesh_compat.cgns").stat().st_size > 0

    with h5py.File(case / "mesh.cgns", "r") as f:
        assert any(
            isinstance(obj, h5py.Group)
            and bytes(obj.attrs["label"]).startswith(b"CGNSBase_t")
            for obj in f.values()
        )
