from __future__ import annotations

import json

import numpy as np
import pytest
from pydantic import ValidationError

from meshflow.geometry import load_geometry
from meshflow.models import Recipe
from meshflow.multiregion import MultiRegionError
from meshflow.polymesh import PolyMesh
from meshflow.runner import run_recipe, validate_case


def twin_cube_recipe(twin_cubes) -> dict:
    regions = []
    for name, path, x in (
        ("left", twin_cubes[0], 1.0),
        ("right", twin_cubes[1], 1.0),
    ):
        regions.append(
            {
                "name": name,
                "geometry": {"path": str(path), "format": "brep"},
                "algorithm": "cartesian",
                "selections": [
                    {
                        "name": f"{name}_walls",
                        "selector": {"kind": "predicate"},
                        "patch_type": "wall",
                        "bc_type": "wall",
                    },
                    {
                        "name": f"{name}_interface",
                        "selector": {
                            "kind": "predicate",
                            "centroid": [x, 0.5, 0.5],
                        },
                        "patch_type": "patch",
                        "bc_type": "interface",
                    },
                ],
                "sizing": {"global_size": 0.5, "min_size": 0.1},
            }
        )
    return {
        "schema_version": "1.0",
        "units": "m",
        "regions": regions,
        "interfaces": [
            {
                "name": "rotor_stator",
                "side_a": {"region": "left", "selection": "left_interface"},
                "side_b": {"region": "right", "selection": "right_interface"},
                "motion": "mrf",
                "conformity": "auto",
                "axis": [1.0, 0.0, 0.0],
                "origin": [1.0, 0.5, 0.5],
                "angular_velocity": 10.0,
            }
        ],
        "export": [{"format": "solver", "path": "solver"}],
    }


def test_multiregion_recipe_roundtrip_and_fixture(twin_cubes) -> None:
    recipe = Recipe.model_validate(twin_cube_recipe(twin_cubes))
    restored = Recipe.model_validate_json(recipe.model_dump_json())

    assert recipe.geometry is None
    assert [region.name for region in restored.regions] == ["left", "right"]
    assert restored.interfaces[0].motion == "mrf"
    assert restored.interfaces[0].conformity == "auto"
    assert restored.export[0].format == "solver"

    left = load_geometry(twin_cubes[0], "m")
    right = load_geometry(twin_cubes[1], "m")
    np.testing.assert_allclose(left.bbox(), [0, 0, 0, 1, 1, 1], atol=1e-8)
    np.testing.assert_allclose(right.bbox(), [1, 0, 0, 2, 1, 1], atol=1e-8)


def test_single_region_recipe_remains_supported() -> None:
    recipe = Recipe.model_validate(
        {"geometry": {"path": "box.step"}, "algorithm": "cartesian"}
    )
    assert recipe.geometry is not None
    assert recipe.regions == []
    assert recipe.interfaces == []


@pytest.mark.parametrize(
    "change, message",
    [
        (lambda data: data["interfaces"][0]["side_a"].update(region="missing"), "unknown region"),
        (
            lambda data: data["interfaces"][0]["side_a"].update(selection="missing"),
            "unknown selection",
        ),
        (
            lambda data: data["interfaces"][0].update(motion="sliding", conformity="conformal"),
            "do not support forced conformal",
        ),
        (lambda data: data["interfaces"][0].update(axis=None), "requires a three-component axis"),
    ],
)
def test_invalid_interface_contracts_fail(twin_cubes, change, message) -> None:
    data = twin_cube_recipe(twin_cubes)
    change(data)
    with pytest.raises(ValidationError, match=message):
        Recipe.model_validate(data)


def test_recipe_requires_exactly_one_geometry_mode(twin_cubes) -> None:
    data = twin_cube_recipe(twin_cubes)
    data["geometry"] = {"path": str(twin_cubes[0])}
    with pytest.raises(ValidationError, match="either geometry or at least one region"):
        Recipe.model_validate(data)
    with pytest.raises(ValidationError, match="either geometry or at least one region"):
        Recipe.model_validate_json(json.dumps({"regions": []}))


def test_nonconformal_twin_cubes_end_to_end(twin_cubes, tmp_path) -> None:
    data = twin_cube_recipe(twin_cubes)
    data["regions"][1]["sizing"]["global_size"] = 0.25
    data["export"] = [
        {"format": "cgns", "path": "mesh.cgns"},
        {"format": "solver", "path": "solver"},
    ]
    recipe_path = tmp_path / "multiregion.json"
    recipe_path.write_text(json.dumps(data), encoding="utf-8")

    case = tmp_path / "case"
    manifest = run_recipe(recipe_path, case)

    assert manifest.status == "ok"
    assert manifest.stats["mode"] == "multiregion"
    assert manifest.stats["cells"] > 0
    assert manifest.quality["pass"] is True
    assert manifest.stats["regions"]["left"]["points"] != manifest.stats["regions"]["right"]["points"]

    left = PolyMesh.read_polymesh(case / "regions" / "left" / "constant" / "polyMesh")
    right = PolyMesh.read_polymesh(case / "regions" / "right" / "constant" / "polyMesh")
    left_patch = next(patch for patch in left.patches if patch.name == "rotor_stator_a")
    right_patch = next(patch for patch in right.patches if patch.name == "rotor_stator_b")
    assert left_patch.patch_type == "patch"
    assert right_patch.patch_type == "patch"
    manifest_patches = {patch["name"]: patch for patch in manifest.patches}
    assert manifest_patches["rotor_stator_a"]["bc_type"] == "interface"
    assert manifest_patches["rotor_stator_b"]["bc_type"] == "interface"
    assert left_patch.n_faces != right_patch.n_faces

    interfaces = json.loads((case / "interfaces.json").read_text(encoding="utf-8"))
    interface = interfaces["interfaces"][0]
    assert interface["resolved_conformity"] == "nonconformal"
    assert interface["side_a"]["patch"] == "rotor_stator_a"
    assert interface["side_b"]["patch"] == "rotor_stator_b"
    assert interface["diagnostics"]["coverage"] == pytest.approx(1.0)
    assert interface["diagnostics"]["size_ratio"] == pytest.approx(2.0)
    assert interfaces["exchange"]["face_intersection"] is False
    assert interfaces["exchange"]["overlap_area_weighting"] is False

    assert (case / "mesh_left.cgns").stat().st_size > 0
    assert (case / "mesh_right.cgns").stat().st_size > 0
    solver_case = json.loads((case / "solver" / "case.json").read_text(encoding="utf-8"))
    assert [region["name"] for region in solver_case["regions"]] == ["left", "right"]
    assert (case / "quality.json").exists()
    assert validate_case(case)["pass"] is True


def test_forced_conformal_fails_clearly(twin_cubes, tmp_path) -> None:
    data = twin_cube_recipe(twin_cubes)
    data["interfaces"][0]["conformity"] = "conformal"
    data["regions"][1]["sizing"]["global_size"] = 0.25
    recipe_path = tmp_path / "forced.json"
    recipe_path.write_text(json.dumps(data), encoding="utf-8")

    with pytest.raises(MultiRegionError, match="naturally matching node/face topology"):
        run_recipe(recipe_path, tmp_path / "case")


def test_cli_and_mcp_share_multiregion_runner(twin_cubes, tmp_path) -> None:
    from typer.testing import CliRunner

    from meshflow.cli import app
    from meshflow.mcp_server import mesh_generate

    data = twin_cube_recipe(twin_cubes)
    recipe_path = tmp_path / "shared.json"
    recipe_path.write_text(json.dumps(data), encoding="utf-8")

    cli_result = CliRunner().invoke(
        app, ["run", str(recipe_path), "--out", str(tmp_path / "cli_case")]
    )
    assert cli_result.exit_code == 0, cli_result.output

    generate = getattr(mesh_generate, "fn", mesh_generate)
    mcp_manifest = generate(str(recipe_path), str(tmp_path / "mcp_case"))
    assert mcp_manifest["stats"]["mode"] == "multiregion"
    assert (tmp_path / "mcp_case" / "interfaces.json").exists()


def test_natural_conformal_topology_builds_assembly(twin_cubes, tmp_path) -> None:
    data = twin_cube_recipe(twin_cubes)
    data["interfaces"][0]["motion"] = "fixed"
    data["interfaces"][0]["conformity"] = "auto"
    recipe_path = tmp_path / "conformal.json"
    recipe_path.write_text(json.dumps(data), encoding="utf-8")
    case = tmp_path / "conformal_case"

    manifest = run_recipe(recipe_path, case)
    interfaces = json.loads((case / "interfaces.json").read_text(encoding="utf-8"))
    assert interfaces["interfaces"][0]["resolved_conformity"] == "conformal"
    assert "assembly" in interfaces
    assert manifest.quality["assembly"]["pass"] is True

    assembly = PolyMesh.read_polymesh(case / "assembly" / "constant" / "polyMesh")
    left = PolyMesh.read_polymesh(case / "regions" / "left" / "constant" / "polyMesh")
    right = PolyMesh.read_polymesh(case / "regions" / "right" / "constant" / "polyMesh")
    assert assembly.n_cells == left.n_cells + right.n_cells
    assert len(assembly.points) < len(left.points) + len(right.points)
    assert assembly.n_internal_faces == left.n_internal_faces + right.n_internal_faces + 4
    assert not any(patch.name.startswith("rotor_stator_") for patch in assembly.patches)

    ranges = json.loads((case / "assembly" / "cell_regions.json").read_text(encoding="utf-8"))
    assert ranges["left"] == {"start": 0, "count": left.n_cells}
    assert ranges["right"]["start"] == left.n_cells
    assert (case / "assembly" / "mesh.cgns").exists()
    solver = json.loads((case / "solver" / "case.json").read_text(encoding="utf-8"))
    assert "assembly" in solver
    assert validate_case(case)["pass"] is True


def test_explicit_nonconformal_matching_mesh_is_not_assembled(twin_cubes, tmp_path) -> None:
    data = twin_cube_recipe(twin_cubes)
    data["interfaces"][0]["motion"] = "fixed"
    data["interfaces"][0]["conformity"] = "nonconformal"
    recipe_path = tmp_path / "explicit_nonconformal.json"
    recipe_path.write_text(json.dumps(data), encoding="utf-8")
    case = tmp_path / "explicit_nonconformal_case"

    run_recipe(recipe_path, case)
    interfaces = json.loads((case / "interfaces.json").read_text(encoding="utf-8"))
    assert interfaces["interfaces"][0]["resolved_conformity"] == "nonconformal"
    assert "assembly" not in interfaces
    assert not (case / "assembly").exists()
