from __future__ import annotations

import ast
import json
from pathlib import Path

import h5py
import numpy as np
import pysmesh
import pytest
from typer.testing import CliRunner

from meshflow.cli import app
from meshflow.models import Recipe
from meshflow.runner import export_case, run_recipe
from test_multiregion import twin_cube_recipe


def _cgns_base(path: Path):
    with h5py.File(path, "r") as handle:
        return {
            name: bytes(obj.attrs["label"])
            for name, obj in handle["base"].items()
            if isinstance(obj, h5py.Group) and "label" in obj.attrs
        }


def test_multizone_export_and_mcp_alignment(twin_cubes, tmp_path) -> None:
    from meshflow.mcp_server import mesh_export, mesh_interfaces

    data = twin_cube_recipe(twin_cubes)
    data["regions"][1]["sizing"]["global_size"] = 0.25
    recipe = tmp_path / "recipe.json"
    recipe.write_text(json.dumps(data), encoding="utf-8")
    case = tmp_path / "case"
    run_recipe(recipe, case)

    combined = export_case(case, case / "combined.cgns", "poly")
    nodes = _cgns_base(combined)
    assert nodes["left"].startswith(b"Zone_t")
    assert nodes["right"].startswith(b"Zone_t")

    export = getattr(mesh_export, "fn", mesh_export)
    exported = export(str(case), str(case / "mcp.cgns"), "poly")
    assert Path(exported["path"]).exists()
    interfaces = getattr(mesh_interfaces, "fn", mesh_interfaces)
    document = interfaces(str(case))
    assert document["interfaces"][0]["side_a"]["region"] == "left"


def test_fan_demo_cli_and_mcp_write_same_contract(tmp_path) -> None:
    from meshflow.mcp_server import mesh_fan_demo

    result = CliRunner().invoke(app, ["fan-demo", str(tmp_path / "cli_fan"), "--motion", "sliding"])
    assert result.exit_code == 0, result.output
    cli_recipe = tmp_path / "cli_fan" / "fan_sliding.json"
    assert Recipe.model_validate_json(cli_recipe.read_text(encoding="utf-8")).interfaces[0].motion == "sliding"

    demo = getattr(mesh_fan_demo, "fn", mesh_fan_demo)
    value = demo(str(tmp_path / "mcp_fan"), motion="mrf", boundary_layer=False)
    recipe_path = Path(value["recipe"])
    assert Recipe.model_validate_json(recipe_path.read_text(encoding="utf-8")).interfaces[0].motion == "mrf"

    # 几何路径必须相对 recipe 文件本身，否则换工作目录后命令直接失败。
    for region in json.loads(recipe_path.read_text(encoding="utf-8"))["regions"]:
        path = region["geometry"]["path"]
        assert "/" not in path and "\\" not in path
        assert (recipe_path.parent / path).exists()


def test_gap_is_reported_without_fake_coverage(twin_cubes, tmp_path) -> None:
    session = pysmesh.Session()
    session.add_box(1.0, 1.0, 1.0, origin=(1.2, 0.0, 0.0))
    shifted = tmp_path / "shifted.brep"
    shifted.write_bytes(session.export_handoff().brep)
    data = twin_cube_recipe(twin_cubes)
    data["regions"][1]["geometry"]["path"] = str(shifted)
    data["regions"][1]["selections"][1]["selector"]["centroid"] = [1.2, 0.5, 0.5]
    recipe = tmp_path / "gap.json"
    recipe.write_text(json.dumps(data), encoding="utf-8")

    manifest = run_recipe(recipe, tmp_path / "gap_case")
    diagnostics = manifest.quality["interfaces"]["rotor_stator"]
    assert diagnostics["coverage"] == 0.0
    assert max(diagnostics["max_gap_a"], diagnostics["max_gap_b"]) > 0.19
    assert manifest.quality["pass"] is False
    from meshflow.runner import validate_case

    validation = validate_case(tmp_path / "gap_case")
    assert validation["pass"] is False
    assert validation["interfaces"]["rotor_stator"]["coverage"] == 0.0
    from meshflow.checks import check_case

    checked = check_case(tmp_path / "gap_case")
    assert checked["pass"] is False
    assert checked["interfaces"]["rotor_stator"]["coverage"] == 0.0


def test_freecad_macro_builds_multibody_contact_recipe(tmp_path) -> None:
    macro = Path(__file__).resolve().parents[1] / "freecad" / "MeshflowExport.FCMacro"
    tree = ast.parse(macro.read_text(encoding="utf-8"))
    names = {"_safe_name", "_region_names", "_contact_definitions", "_region_settings", "_build_recipe"}
    selected = [node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name in names]
    environment = {"Path": Path}
    exec(compile(ast.Module(body=selected, type_ignores=[]), str(macro), "exec"), environment)

    class Vector:
        def __init__(self, xyz):
            self.xyz = np.asarray(xyz, dtype=float)

        def sub(self, other):
            return Vector(self.xyz - other.xyz)

        @property
        def Length(self):
            return float(np.linalg.norm(self.xyz))

    class Face:
        Area = 1.0
        CenterOfMass = Vector((0.5, 0.5, 0.5))

        def distToShape(self, other):
            return (0.0,)

    class Shape:
        Faces = [Face()]

    class Body:
        def __init__(self, label):
            self.Label = label
            self.Shape = Shape()

    bodies = [Body("Rotor Body"), Body("Stator Body")]
    names = environment["_region_names"](bodies)
    paths = [tmp_path / "regions" / "rotor.brep", tmp_path / "regions" / "stator.brep"]
    recipe = environment["_build_recipe"](bodies, names, paths, diagonal=2.0, recipe_dir=tmp_path)
    validated = Recipe.model_validate(recipe)

    assert [region.name for region in validated.regions] == ["Rotor_Body", "Stator_Body"]
    assert len(validated.interfaces) == 1
    assert validated.interfaces[0].motion == "fixed"
    assert validated.regions[0].geometry.path == "regions/rotor.brep"
    assert validated.geometry is None
    assert (tmp_path / validated.regions[0].geometry.path).exists() is False

    single = environment["_build_recipe"](bodies[:1], names[:1], [tmp_path / "one.step"], 2.0, tmp_path)
    single_recipe = Recipe.model_validate(single)
    assert single_recipe.geometry is not None
    assert single_recipe.geometry.path == "one.step"


def test_check_cli_and_mcp_agree(twin_cubes, tmp_path) -> None:
    from meshflow.mcp_server import mesh_check

    data = twin_cube_recipe(twin_cubes)
    recipe = tmp_path / "check_recipe.json"
    recipe.write_text(json.dumps(data), encoding="utf-8")
    case = tmp_path / "check_case"
    run_recipe(recipe, case)

    result = CliRunner().invoke(app, ["check", str(case), "--json"])
    assert result.exit_code == 0, result.output
    payload = json.loads(getattr(result, "stdout", result.output))
    assert payload["pass"] is True
    assert set(payload["regions"]) == {"left", "right", "assembly"}
    assert payload["interfaces"]["rotor_stator"]["coverage"] > 0.999

    mcp = getattr(mesh_check, "fn", mesh_check)
    assert mcp(str(case))["pass"] is True


def test_check_fails_on_inverted_stored_winding(tmp_path) -> None:
    from meshflow.polymesh import HEX, Cell, Patch, PolyMesh

    points = np.asarray(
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
    cell = Cell(HEX, list(range(8)))
    faces = [list(reversed(face)) for face in cell.local_faces()]
    mesh = PolyMesh(
        points=points,
        face_nodes=faces,
        face_owner=np.zeros(len(faces), dtype=np.int64),
        face_neighbour=np.full(len(faces), -1, dtype=np.int64),
        patches=[Patch("wall", "wall", "wall", 0, len(faces))],
        cells=[cell],
    )
    case = tmp_path / "bad_case"
    mesh.write_polymesh(case / "constant" / "polyMesh")
    (case / "manifest.json").write_text(json.dumps({"stats": {}}), encoding="utf-8")

    result = CliRunner().invoke(app, ["check", str(case), "--json"])
    assert result.exit_code == 1
    payload = json.loads(getattr(result, "stdout", result.output))
    assert payload["pass"] is False
    checks = {item["check"] for item in payload["regions"]["region"]["violations"]}
    assert "non_positive_volume" in checks


def test_agglomeration_merges_and_passes_checks(tmp_path) -> None:
    demo = Path(__file__).resolve().parents[1] / ".demo" / "box.step"
    if not demo.exists():
        import pytest

        pytest.skip("demo box.step is not available")
    from meshflow.checks import check_case

    recipe = {
        "schema_version": "1.0",
        "units": "mm",
        "geometry": {"path": str(demo), "format": "step"},
        "algorithm": "netgen",
        "selections": [
            {"name": "walls", "selector": {"kind": "predicate"}, "patch_type": "wall", "bc_type": "wall"}
        ],
        "sizing": {"global_size": 3.0, "min_size": 0.8},
        "polyhedral": {"enabled": True, "strategy": "agglomerate", "max_faces": 8},
        "export": [{"format": "polymesh", "path": "constant/polyMesh"}],
    }
    path = tmp_path / "agglomerate.json"
    path.write_text(json.dumps(recipe), encoding="utf-8")
    case = tmp_path / "agglomerate_case"
    manifest = run_recipe(path, case)

    merged = manifest.stats["polyhedral"]["merged_pairs"]
    assert merged > 0, "朝向修正后凸包判定应能真正合并四面体"
    assert manifest.quality["pass"] is True
    assert manifest.stats["cell_types"].get("polyhedron") == merged
    assert check_case(case)["pass"] is True


def test_polyhedral_agglomeration_supports_cartesian_hex_mesh(tmp_path) -> None:
    """笛卡尔算法产出六面体，两两合并后应得到 10 面的多面体并通过校验。"""
    demo = Path(__file__).resolve().parents[1] / ".demo" / "box.step"
    if not demo.exists():
        import pytest

        pytest.skip("demo box.step is not available")
    from meshflow.checks import check_case

    recipe = {
        "schema_version": "1.0",
        "units": "mm",
        "geometry": {"path": str(demo), "format": "step"},
        "algorithm": "cartesian",
        "selections": [
            {"name": "walls", "selector": {"kind": "predicate"}, "patch_type": "wall", "bc_type": "wall"}
        ],
        "sizing": {"global_size": 5.0, "min_size": 1.0},
        "polyhedral": {"enabled": True, "strategy": "agglomerate", "max_faces": 16},
        "export": [
            {"format": "polymesh", "path": "constant/polyMesh"},
            {"format": "cgns", "path": "mesh.cgns"},
        ],
    }
    path = tmp_path / "poly_cartesian.json"
    path.write_text(json.dumps(recipe), encoding="utf-8")
    case = tmp_path / "poly_case"
    manifest = run_recipe(path, case)

    polyhedral = manifest.stats["polyhedral"]
    assert polyhedral["merged_pairs"] > 0, manifest.warnings
    assert polyhedral["cells_after"] < polyhedral["cells_before"]
    assert manifest.stats["cell_types"]["polyhedron"] == polyhedral["merged_pairs"]
    assert (case / "mesh.cgns").exists()
    assert check_case(case)["pass"] is True


def test_native_polyhedral_dual_conserves_volume(tmp_path) -> None:
    """native 策略把四面体网格转成节点对偶多面体，单元数与节点数一致、体积守恒。"""
    demo = Path(__file__).resolve().parents[1] / ".demo" / "box.step"
    if not demo.exists():
        pytest.skip("demo box.step is not available")
    from meshflow.checks import check_case
    from meshflow.polymesh import PolyMesh

    base = {
        "schema_version": "1.0",
        "units": "mm",
        "geometry": {"path": str(demo), "format": "step"},
        "algorithm": "netgen",
        "selections": [
            {"name": "walls", "selector": {"kind": "predicate"}, "patch_type": "wall", "bc_type": "wall"}
        ],
        "sizing": {"global_size": 5.0, "min_size": 1.0},
        "export": [{"format": "polymesh", "path": "constant/polyMesh"}],
    }
    reference = dict(base, polyhedral={"enabled": False, "strategy": "none", "max_faces": 16})
    ref_path = tmp_path / "ref.json"
    ref_path.write_text(json.dumps(reference), encoding="utf-8")
    ref_case = tmp_path / "ref_case"
    ref_manifest = run_recipe(ref_path, ref_case)

    native = dict(base, polyhedral={"enabled": True, "strategy": "native", "max_faces": 16})
    native_path = tmp_path / "native.json"
    native_path.write_text(json.dumps(native), encoding="utf-8")
    native_case = tmp_path / "native_case"
    manifest = run_recipe(native_path, native_case)

    dual = PolyMesh.read_polymesh(native_case / "constant" / "polyMesh")
    source_points = PolyMesh.read_polymesh(ref_case / "constant" / "polyMesh").points
    stats = manifest.stats["polyhedral"]

    assert stats["strategy"] == "native"
    assert stats["polyhedra"] == len(source_points)
    assert set(manifest.stats["cell_types"]) == {"polyhedron"}
    assert len(dual.cells) == len(source_points)
    # 对偶网格必须精确铺满原始区域，非平面面上的三角剖分不能带来体积漂移。
    assert manifest.quality["total_volume"] == pytest.approx(ref_manifest.quality["total_volume"], rel=1e-12)
    assert check_case(native_case)["pass"] is True


def test_native_polyhedral_rejects_non_tetrahedral_core(tmp_path) -> None:
    """六面体等非四面体核心的中位对偶会产生负体积，必须明确拒绝并给出替代方案。"""
    demo = Path(__file__).resolve().parents[1] / ".demo" / "box.step"
    if not demo.exists():
        pytest.skip("demo box.step is not available")
    from meshflow.polyhedral import PolyhedralError

    recipe = {
        "schema_version": "1.0",
        "units": "mm",
        "geometry": {"path": str(demo), "format": "step"},
        "algorithm": "cartesian",
        "selections": [
            {"name": "walls", "selector": {"kind": "predicate"}, "patch_type": "wall", "bc_type": "wall"}
        ],
        "sizing": {"global_size": 5.0, "min_size": 1.0},
        "polyhedral": {"enabled": True, "strategy": "native", "max_faces": 16},
        "export": [{"format": "polymesh", "path": "constant/polyMesh"}],
    }
    path = tmp_path / "native_hex.json"
    path.write_text(json.dumps(recipe), encoding="utf-8")

    with pytest.raises(PolyhedralError) as error:
        run_recipe(path, tmp_path / "native_hex_case")
    assert "all-tetrahedra" in str(error.value)


def test_windows_packaging_files_parse() -> None:
    root = Path(__file__).resolve().parents[1] / "packaging"
    compile((root / "meshflow_launcher.py").read_text(encoding="utf-8"), "meshflow_launcher.py", "exec")
    compile((root / "meshflow.spec").read_text(encoding="utf-8"), "meshflow.spec", "exec")
    script = (root / "build_windows.ps1").read_text(encoding="utf-8")
    assert "PyInstaller" in script
    assert "meshflow.spec" in script
