from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtCore import QEventLoop, QTimer
from PySide6.QtWidgets import QApplication
from test_multiregion import twin_cube_recipe

from meshflow.gui import MeshMainWindow
from meshflow.gui_worker import _atomic_run


def _application():
    return QApplication.instance() or QApplication([])


def test_gui_project_roundtrip(twin_cubes, tmp_path) -> None:
    _application()
    window = MeshMainWindow()
    data = twin_cube_recipe(twin_cubes)
    window.load_recipe_dict(data)
    window.output_edit.setText(str(tmp_path / "case"))

    assert window.workflow.count() == 7
    assert window.workflow.body(0).layout() is not None
    assert window.geometry_table.rowCount() == 2
    assert window.interface_table.rowCount() == 1
    assert window.recipe().interfaces[0].name == "rotor_stator"

    path = tmp_path / "project.meshflow.json"
    window._write_project(path)
    restored = json.loads(path.read_text(encoding="utf-8"))
    window.new_project()
    assert window.geometry_table.rowCount() == 0
    window.load_recipe_dict(restored)
    assert window.geometry_table.rowCount() == 2
    assert window.recipe().model_dump()["regions"][0]["name"] == "left"
    window.close()


def test_refresh_does_not_raise_in_slots(twin_cubes) -> None:
    _application()
    errors: list[BaseException] = []
    hook = sys.excepthook
    sys.excepthook = lambda kind, value, traceback: errors.append(value)
    try:
        window = MeshMainWindow()
        window.load_recipe_dict(twin_cube_recipe(twin_cubes))
    finally:
        sys.excepthook = hook
    assert errors == []
    window.close()


def test_gui_loads_single_region_recipe_without_interfaces() -> None:
    """单区域工程没有 interfaces 字段，加载时不应崩溃，多面体控件要回填。"""
    _application()
    window = MeshMainWindow()
    window.load_recipe_dict(
        {
            "schema_version": "1.0",
            "units": "mm",
            "regions": [
                {
                    "name": "box",
                    "geometry": {"path": "box.step"},
                    "algorithm": "cartesian",
                    "selections": [
                        {
                            "name": "walls",
                            "selector": {"kind": "predicate"},
                            "patch_type": "wall",
                            "bc_type": "wall",
                        }
                    ],
                    "sizing": {"global_size": 5.0, "min_size": 1.0},
                    "polyhedral": {"enabled": True, "strategy": "agglomerate", "max_faces": 16},
                }
            ],
        }
    )

    assert window.data["interfaces"] == []
    assert window.geometry_table.rowCount() == 1
    assert window.polyhedral_mode.currentIndex() == 1
    assert window.polyhedral_max_faces.value() == 16
    window.close()


def test_gui_shows_selection_in_status_bar() -> None:
    """视口选择结果要同步到状态栏与消息面板，支持多选汇总。"""
    _application()
    window = MeshMainWindow()
    window._on_selection(
        {
            "count": 1,
            "items": [
                {
                    "kind": "mesh",
                    "region": "rotor",
                    "face_id": 12,
                    "name": "rotor_walls",
                }
            ],
        }
    )
    assert "rotor_walls" in window.statusBar().currentMessage()
    assert window.status_task.text().startswith("网格")

    window._on_selection(
        {
            "count": 3,
            "items": [
                {"kind": "geometry", "region": "rotor", "face_id": 1, "name": "blade_hub"},
                {"kind": "geometry", "region": "rotor", "face_id": 2, "name": "blade_tip"},
                {"kind": "geometry", "region": "rotor", "face_id": 3, "name": "hub"},
            ],
        }
    )
    assert "已选 3 个面" in window.status_task.text()
    assert "blade_hub" in window.statusBar().currentMessage()

    window._on_selection({"count": 0, "items": []})
    assert "已清除选择" in window.statusBar().currentMessage()

    window._on_preview(5)
    assert "框选预览：5 个面" in window.statusBar().currentMessage()
    window.close()


def test_gui_creates_named_selection_from_picked_faces() -> None:
    """拾取得到的面要能直接写成 cad_face 命名选择，重名时自动加后缀。"""
    _application()
    window = MeshMainWindow()
    window.load_recipe_dict(
        {
            "schema_version": "1.0",
            "units": "mm",
            "regions": [
                {
                    "name": "box",
                    "geometry": {"path": "box.step"},
                    "selections": [],
                }
            ],
        }
    )
    selection = window._append_face_selection("box", [3, 1, 3], "picked", "wall", "wall")
    assert selection["selector"]["face_ids"] == [1, 3]
    assert window.data["regions"][0]["selections"][-1]["name"] == "picked"

    again = window._append_face_selection("box", [2], "picked", "wall", "wall")
    assert again["name"] == "picked_2"

    window._on_hover({"kind": "geometry", "region": "box", "face_id": 1, "name": "wall_1"})
    assert "悬停" in window.statusBar().currentMessage()
    window.close()


def test_gui_generates_twin_cubes_in_qprocess(twin_cubes, tmp_path) -> None:
    _application()
    window = MeshMainWindow()
    window.load_recipe_dict(twin_cube_recipe(twin_cubes))
    case = tmp_path / "gui_case"
    window.output_edit.setText(str(case))
    loop = QEventLoop()
    result = []
    window.job_finished.connect(lambda success: (result.append(success), loop.quit()))
    timeout = QTimer()
    timeout.setSingleShot(True)
    timeout.timeout.connect(loop.quit)
    timeout.start(60_000)

    window.generate()
    loop.exec()

    assert result == [True], window.logs.toPlainText()
    assert window.current_case == case
    assert window.stale is False
    assert (case / "interfaces.json").exists()
    assert (case / "solver" / "case.json").exists()
    assert window.quality_table.rowCount() == 3
    assert window.workflow.currentIndex() == 5

    window.load_recipe_dict(twin_cube_recipe(twin_cubes))
    window.close()


def test_gui_runs_checkmesh_style_checks(twin_cubes, tmp_path) -> None:
    _application()
    window = MeshMainWindow()
    window.load_recipe_dict(twin_cube_recipe(twin_cubes))
    case = tmp_path / "checked_case"
    window.output_edit.setText(str(case))

    generated: list[bool] = []
    loop = QEventLoop()
    window.job_finished.connect(lambda success: (generated.append(success), loop.quit()))
    timer = QTimer()
    timer.setSingleShot(True)
    timer.timeout.connect(loop.quit)
    timer.start(90_000)
    window.generate()
    loop.exec()
    assert generated == [True], window.logs.toPlainText()

    checked: list[bool] = []
    loop = QEventLoop()
    window.job_finished.connect(lambda success: (checked.append(success), loop.quit()))
    timer = QTimer()
    timer.setSingleShot(True)
    timer.timeout.connect(loop.quit)
    timer.start(90_000)
    window.run_checks()
    loop.exec()

    assert checked == [True], window.logs.toPlainText()
    assert (case / "quality_checks.json").exists()
    kinds = {
        window.quality_table.item(row, 1).text()
        for row in range(window.quality_table.rowCount())
    }
    assert any("校验" in kind for kind in kinds)
    window.close()


def test_atomic_job_replaces_only_after_success(twin_cubes, tmp_path) -> None:
    data = twin_cube_recipe(twin_cubes)
    recipe = tmp_path / "recipe.json"
    recipe.write_text(json.dumps(data), encoding="utf-8")
    out = tmp_path / "case"
    out.mkdir()
    (out / "old.txt").write_text("old", encoding="utf-8")

    manifest = _atomic_run(recipe, out)
    assert manifest["status"] == "ok"
    assert not (out / "old.txt").exists()
    assert (out / "manifest.json").exists()
    assert all(not item["path"].startswith(str(out.parent / f".{out.name}.meshflow-")) for item in manifest["artifacts"])

    (out / "keep.txt").write_text("keep", encoding="utf-8")
    bad_recipe = tmp_path / "bad.json"
    bad_data = twin_cube_recipe(twin_cubes)
    bad_data["regions"][0]["geometry"]["path"] = str(tmp_path / "missing.brep")
    bad_recipe.write_text(json.dumps(bad_data), encoding="utf-8")
    with pytest.raises(Exception):
        _atomic_run(bad_recipe, out)
    assert (out / "keep.txt").read_text(encoding="utf-8") == "keep"
    assert (out / "manifest.json").exists()
