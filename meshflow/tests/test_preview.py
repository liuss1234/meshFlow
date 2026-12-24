from __future__ import annotations

import os

import numpy as np
import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtWidgets import QApplication

from meshflow.polymesh import HEX, Cell, PolyMesh
from meshflow.preview import PreviewView, pick_triangle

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


def _application():
    return QApplication.instance() or QApplication([])


def test_pick_triangle_returns_nearest_hit() -> None:
    vertices = np.asarray([[[-1.0, -1.0, 2.0], [1.0, -1.0, 2.0], [0.0, 1.0, 2.0]]])
    index, distance = pick_triangle(vertices, np.asarray([0.0, 0.0, 0.0]), np.asarray([0.0, 0.0, 1.0]))
    assert index == 0
    assert distance == pytest.approx(2.0)

    assert pick_triangle(vertices, np.asarray([0.0, 0.0, 0.0]), np.asarray([0.0, 1.0, 0.0])) is None
    assert pick_triangle(vertices, np.asarray([0.0, 0.0, 3.0]), np.asarray([0.0, 0.0, 1.0])) is None


def test_preview_picks_cad_face_from_geometry() -> None:
    _application()
    import pysmesh

    session = pysmesh.Session()
    session.add_box(10.0, 10.0, 10.0, origin=(0.0, 0.0, 0.0))
    brep = session.export_handoff().brep

    view = PreviewView()
    view.resize(640, 480)
    view.show()
    view.show_geometry({"box": (brep, 0.001)}, {"box": {1: "wall_1", 2: "wall_2"}})
    view.canvas.draw()

    info = view.pick_at(320, 240)
    assert info is not None
    assert info["kind"] == "geometry"
    assert info["region"] == "box"
    assert 1 <= info["face_id"] <= 6
    assert info["triangles"] >= 1
    assert len(view._selection) == 1

    view.clear_highlight()
    assert view._selection == set()
    assert view.pick_at(2, 2) is None
    view.close()


def test_preview_box_select_and_ctrl_multiselect() -> None:
    """框选应选中矩形内所有面，Ctrl 点击在多选集合里切换单个面。"""
    _application()
    import pysmesh

    session = pysmesh.Session()
    session.add_box(10.0, 10.0, 10.0, origin=(0.0, 0.0, 0.0))
    brep = session.export_handoff().brep

    view = PreviewView()
    view.resize(640, 480)
    view.show()
    view.show_geometry({"box": (brep, 0.001)})
    view.canvas.draw()

    events: list[dict] = []
    view.selection_changed.connect(events.append)

    count = view.select_in_rect(0, 0, view.canvas.width(), view.canvas.height())
    assert count == 6, "默认包含全部面（含背面）"
    assert len(view._selection) == count
    assert events[-1]["count"] == count

    visible = view.select_in_rect(0, 0, view.canvas.width(), view.canvas.height(), visible_only=True)
    assert visible == 3, "仅可见面过滤后应只剩 3 个正面"

    before = len(view._selection)
    view.pick_at(320, 240, additive=True)
    assert len(view._selection) == before - 1
    view.pick_at(320, 240, additive=True)
    assert len(view._selection) == before
    view.close()


def test_preview_rect_shows_preview_without_committing() -> None:
    """拖动中的框选预览只上色、不改选择，松手提交后才发出选择信号。"""
    _application()
    import pysmesh

    session = pysmesh.Session()
    session.add_box(10.0, 10.0, 10.0, origin=(0.0, 0.0, 0.0))
    brep = session.export_handoff().brep

    view = PreviewView()
    view.resize(640, 480)
    view.show()
    view.show_geometry({"box": (brep, 0.001)})
    view.canvas.draw()

    counts: list[int] = []
    view.preview_changed.connect(counts.append)
    previewed = view.preview_rect(0, 0, view.canvas.width(), view.canvas.height())
    assert previewed == 6
    assert len(view._preview_ids) == previewed
    visible_preview = view.preview_rect(0, 0, view.canvas.width(), view.canvas.height(), visible_only=True)
    assert visible_preview == 3
    assert view._selection == set()
    assert counts == [previewed, visible_preview]

    committed = view.select_in_rect(0, 0, view.canvas.width(), view.canvas.height())
    assert committed == previewed
    assert view._preview_ids == set()
    view.close()


def test_preview_hover_and_selected_geometry_faces() -> None:
    """悬停只做临时高亮；选中后能拿到 (区域, 面 id) 供命名选择使用。"""
    _application()
    import pysmesh

    session = pysmesh.Session()
    session.add_box(10.0, 10.0, 10.0, origin=(0.0, 0.0, 0.0))
    brep = session.export_handoff().brep

    view = PreviewView()
    view.resize(640, 480)
    view.show()
    view.show_geometry({"box": (brep, 0.001)})
    view.canvas.draw()

    hovered: list[dict] = []
    view.hover_changed.connect(hovered.append)
    info = view.hover_at(320, 240)
    assert info is not None
    assert view._hover_ids
    assert view._selection == set()
    assert hovered and hovered[-1]["face_id"] == info["face_id"]

    view.pick_at(320, 240)
    assert view.selected_geometry_faces() == [("box", info["face_id"])]

    view.hover_at(2, 2)
    assert view._hover_ids == set()
    view.close()


def test_preview_picks_mesh_patch() -> None:
    _application()
    cell = Cell(HEX, list(range(8)))
    lookup = {tuple(sorted(face)): "wall" for face in cell.local_faces()}
    mesh = PolyMesh.from_cells(CUBE, [cell], lookup, {"wall": ("wall", "wall")})

    view = PreviewView()
    view.resize(640, 480)
    view.show()
    view.show_meshes({"box": mesh})
    view.canvas.draw()

    info = view.pick_at(320, 240)
    assert info is not None
    assert info["kind"] == "mesh"
    assert info["name"] == "wall"
    view.close()
