from __future__ import annotations

import json

import pytest

from meshflow.exchange import verify_exchange
from meshflow.fan import write_synthetic_fan
from meshflow.runner import run_recipe


@pytest.fixture(scope="module")
def fan_case(tmp_path_factory):
    root = tmp_path_factory.mktemp("synthetic_fan")
    recipe = write_synthetic_fan(root / "input", motion="mrf", boundary_layer=True)
    case = root / "case"
    manifest = run_recipe(recipe, case)
    return case, manifest


def test_synthetic_fan_blade_hub_layers_and_cylindrical_interface(fan_case) -> None:
    case, manifest = fan_case
    rotor_quality = manifest.quality["regions"]["rotor"]
    assert manifest.quality["pass"] is True
    assert rotor_quality["cell_types"]["prism"] > 0
    assert rotor_quality["negative_volumes"] == 0
    assert manifest.stats["regions"]["rotor"]["groups"]["bl"] > 0

    interfaces = json.loads((case / "interfaces.json").read_text(encoding="utf-8"))
    interface = interfaces["interfaces"][0]
    assert interface["side_a"]["geometry"]["surface_types"] == ["Cylinder"]
    assert interface["side_b"]["geometry"]["surface_types"] == ["Cylinder"]
    assert interface["resolved_conformity"] == "nonconformal"
    assert interface["diagnostics"]["coverage"] == pytest.approx(1.0)
    assert (case / "mesh_rotor.cgns").exists()
    assert (case / "mesh_stator.cgns").exists()


def test_mrf_and_multiframe_sliding_exchange_report(fan_case) -> None:
    case, _ = fan_case
    output = case / "exchange_report.json"
    report = verify_exchange(case, motions=("mrf", "sliding"), output=output)

    assert report["pass"] is True
    assert report["actual_solver_coupling_verified"] is False
    assert report["weights_exported_to_mesh"] is False
    assert [entry["scenario_motion"] for entry in report["cases"]] == ["mrf", "sliding"]
    mrf, sliding = report["cases"]
    assert len(mrf["angles"]) == 1
    assert [entry["angle_degrees"] for entry in sliding["angles"]] == [0.0, 15.0, 30.0, 45.0]
    for entry in report["cases"]:
        summary = entry["summary"]
        assert summary["min_coverage"] >= 0.98
        assert summary["max_constant_relative_l2_error"] < 1e-10
        assert summary["max_constant_relative_flux_imbalance"] < 5e-3
        assert summary["max_linear_relative_l2_error"] < 0.25
        for angle in entry["angles"]:
            for direction in ("a_to_b", "b_to_a"):
                assert "donor_flux" in angle[direction]["constant"]
                assert "target_flux" in angle[direction]["linear"]
    assert output.exists()


def test_fan_passes_checkmesh_style_validation(fan_case) -> None:
    from meshflow.checks import check_case

    case, _ = fan_case
    result = check_case(case)

    assert result["pass"] is True
    rotor = result["regions"]["rotor"]
    stator = result["regions"]["stator"]
    assert rotor["status"] in {"ok", "warning"}
    assert rotor["metrics"]["max_non_orthogonality"] < 70.0
    assert rotor["topology"]["non_closed_cells"] == 0
    assert stator["metrics"]["max_non_orthogonality"] < 70.0
    assert all(
        item["severity"] != "error"
        for report in (rotor, stator)
        for item in report["violations"]
    )
