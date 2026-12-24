"""桌面应用使用的几何与 polyMesh 三维预览。

几何来自 OCC 细分（pysmesh.tessellate），用 matplotlib 绘制：不依赖 GPU 或
原生 OpenGL 上下文，远程桌面也能稳定显示。交互沿用 matplotlib 的三维导航：
左键拖动旋转、滚轮缩放、中键平移、双击适应窗口；左下角自绘坐标轴罗盘。
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from matplotlib import rcParams
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from PySide6.QtCore import QPoint, QRect, Qt, QTimer, Signal
from PySide6.QtWidgets import QRubberBand, QVBoxLayout, QWidget
from pysmesh.tessellate import tessellate

from .polymesh import PolyMesh

_BACKGROUND = "#1e242c"
_PANEL = "#151a21"
_COLORS = (
    (0.29, 0.56, 0.80),
    (0.86, 0.57, 0.28),
    (0.37, 0.70, 0.48),
    (0.71, 0.45, 0.77),
    (0.80, 0.38, 0.38),
)
_AXES = (("X", "#e05555", 0), ("Y", "#63c05a", 1), ("Z", "#5f8fe0", 2))
_PRESETS = {"iso": (24.0, -58.0), "front": (0.0, -90.0), "top": (90.0, -90.0), "right": (0.0, 0.0)}
_MAX_FACES = 120000
_HIGHLIGHT = np.asarray([0.10, 0.85, 1.00])
_PREVIEW = np.asarray([1.00, 0.78, 0.24])
_HOVER = np.asarray([0.88, 0.94, 1.00])
_LIGHT = np.asarray([0.36, -0.48, 0.80])
_LIGHT = _LIGHT / np.linalg.norm(_LIGHT)

# 视口提示与罗盘标签含中文，matplotlib 默认 DejaVu Sans 没有对应字形。
rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
rcParams["axes.unicode_minus"] = False


def _shaded_facecolors(points: np.ndarray, faces: np.ndarray, base) -> np.ndarray:
    """按面法向做简单漫反射着色，让几何看起来像实体而不是线框球。"""
    a = points[faces[:, 0]]
    b = points[faces[:, 1]]
    c = points[faces[:, 2]]
    normals = np.cross(b - a, c - a)
    lengths = np.linalg.norm(normals, axis=1, keepdims=True)
    normals = normals / np.maximum(lengths, 1e-12)
    intensity = 0.42 + 0.58 * np.clip(normals @ _LIGHT, 0.0, 1.0)
    return np.clip(np.asarray(base)[None, :] * intensity[:, None], 0.0, 1.0)


def pick_triangle(vertices: np.ndarray, origin: np.ndarray, direction: np.ndarray):
    """Möller–Trumbore 射线求交，返回最近命中的 (三角面下标, 距离)。"""
    hits = triangle_hits(vertices, origin, direction)
    return hits[0] if hits else None


def triangle_hits(vertices: np.ndarray, origin: np.ndarray, direction: np.ndarray):
    """返回射线与全部三角面的交点，按距离排序，供屏幕空间可见性判定使用。"""
    if len(vertices) == 0:
        return []
    v0 = vertices[:, 0]
    edge1 = vertices[:, 1] - v0
    edge2 = vertices[:, 2] - v0
    pvec = np.cross(direction, edge2)
    determinant = np.einsum("ij,ij->i", edge1, pvec)
    valid = np.abs(determinant) > 1e-12
    if not valid.any():
        return []
    inverse = np.zeros_like(determinant)
    inverse[valid] = 1.0 / determinant[valid]
    tvec = origin - v0
    u = np.einsum("ij,ij->i", tvec, pvec) * inverse
    qvec = np.cross(tvec, edge1)
    v = np.einsum("ij,j->i", qvec, direction) * inverse
    distance = np.einsum("ij,ij->i", edge2, qvec) * inverse
    hit = valid & (u >= -1e-9) & (v >= -1e-9) & (u + v <= 1.0 + 1e-9) & (distance > 0.0)
    if not hit.any():
        return []
    indices = np.nonzero(hit)[0]
    order = indices[np.argsort(distance[indices])]
    return [(int(index), float(distance[index])) for index in order]


class PreviewView(QWidget):
    selection_changed = Signal(dict)
    preview_changed = Signal(int)
    hover_changed = Signal(dict)

    def __init__(self, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        self.figure = Figure(facecolor=_BACKGROUND)
        self.canvas = FigureCanvasQTAgg(self.figure)
        self.canvas.setFocusPolicy(Qt.StrongFocus)
        layout.addWidget(self.canvas)
        self._rubber = QRubberBand(QRubberBand.Rectangle, self.canvas)
        self._bounds: np.ndarray | None = None
        self._elev, self._azim = _PRESETS["iso"]
        self._collections: list[Poly3DCollection] = []
        self._pick_groups: list[dict] = []
        self._selection: set[tuple[int, int]] = set()
        self._preview_ids: set[tuple[int, int]] = set()
        self._hover_ids: set[tuple[int, int]] = set()
        self._hover_key: tuple[int, int] | None = None
        self._hover_info: dict | None = None
        self._hover_pos: tuple[float, float] | None = None
        self._hover_timer = QTimer(self)
        self._hover_timer.setSingleShot(True)
        self._hover_timer.setInterval(50)
        self._hover_timer.timeout.connect(self._update_hover)
        self._banding = False
        self._band_origin: tuple[float, float] | None = None
        self._band_rect: QRect | None = None
        self._band_cache: list[tuple[np.ndarray, np.ndarray, np.ndarray, int]] = []
        self._preview_timer = QTimer(self)
        self._preview_timer.setSingleShot(True)
        self._preview_timer.setInterval(70)
        self._preview_timer.timeout.connect(self._update_band_preview)
        self._press: tuple[float, float] | None = None
        self._skip_pick = False
        self._wireframe = False
        # 框选默认保留全部面：薄壁/重合面在画家算法下容易误判，按需在工具栏开启过滤。
        self.visible_filter = False
        self._reset_axes()
        self.canvas.mpl_connect("button_press_event", self._on_button_press)
        self.canvas.mpl_connect("button_release_event", self._on_button_release)
        self.canvas.mpl_connect("motion_notify_event", self._on_motion)
        self.canvas.mpl_connect("key_press_event", self._on_key_press)

    # ------------------------------------------------------------------ 基础
    def _reset_axes(self) -> None:
        self.figure.clear()
        self.axes = self.figure.add_subplot(111, projection="3d", facecolor=_BACKGROUND)
        self.axes.set_axis_off()
        self.figure.subplots_adjust(left=0.0, right=1.0, bottom=0.0, top=1.0)
        self._triad = self.figure.add_axes([0.012, 0.015, 0.12, 0.17], facecolor=_PANEL)
        self._triad.set_axis_off()
        self._triad.set_xlim(-1.25, 1.25)
        self._triad.set_ylim(-1.25, 1.25)
        self.figure.text(
            0.99,
            0.012,
            "左键点选 · Ctrl 多选 · Shift 拖框选 · 滚轮缩放 · 双击适应",
            ha="right",
            va="bottom",
            color="#8ea2b8",
            fontsize=8,
        )
        self._bounds = None
        self._collections = []
        self._pick_groups = []
        self._selection = set()
        self._draw_triad()

    def clear(self) -> None:
        self._reset_axes()
        self.canvas.draw_idle()

    def _add_faces(
        self,
        points: np.ndarray,
        faces,
        color,
        *,
        source: str,
        region: str,
        ids: np.ndarray | None = None,
        names: dict[int, str] | None = None,
    ) -> None:
        if len(faces) == 0:
            return
        faces = np.asarray(faces, dtype=np.int64)
        stride = max(1, len(faces) // _MAX_FACES)
        if stride > 1:
            faces = faces[::stride]
            if ids is not None:
                ids = np.asarray(ids)[::stride]
        vertices = points[faces]
        colors = _shaded_facecolors(points, faces, color)
        collection = Poly3DCollection(
            vertices,
            facecolors=colors,
            edgecolor="#101010" if self._wireframe else "none",
            linewidths=0.3 if self._wireframe else 0.0,
            shade=False,
        )
        self.axes.add_collection3d(collection)
        self._collections.append(collection)
        self._pick_groups.append(
            {
                "collection": collection,
                "vertices": vertices,
                "colors": colors,
                "source": source,
                "region": region,
                "ids": np.asarray(ids, dtype=np.int64) if ids is not None else None,
                "names": names or {},
                "centroids": vertices.mean(axis=1),
            }
        )
        lower = points.min(axis=0)
        upper = points.max(axis=0)
        if self._bounds is None:
            self._bounds = np.stack([lower, upper])
        else:
            self._bounds[0] = np.minimum(self._bounds[0], lower)
            self._bounds[1] = np.maximum(self._bounds[1], upper)

    def _fit_view(self) -> None:
        if self._bounds is not None:
            lower, upper = self._bounds
            center = (lower + upper) / 2.0
            span = np.maximum(upper - lower, 1e-6)
            self.axes.set_xlim(center[0] - span[0] / 2.0, center[0] + span[0] / 2.0)
            self.axes.set_ylim(center[1] - span[1] / 2.0, center[1] + span[1] / 2.0)
            self.axes.set_zlim(center[2] - span[2] / 2.0, center[2] + span[2] / 2.0)
            self.axes.set_box_aspect(tuple(float(value) for value in span))
            self.axes.view_init(elev=self._elev, azim=self._azim)
        self._draw_triad()
        self.canvas.draw_idle()

    # ------------------------------------------------------------------ 罗盘
    def _draw_triad(self) -> None:
        self._triad.clear()
        self._triad.set_axis_off()
        self._triad.set_xlim(-1.25, 1.25)
        self._triad.set_ylim(-1.25, 1.25)
        elevation = np.radians(self.axes.elev)
        azimuth = np.radians(self.axes.azim)
        forward = np.asarray(
            [
                -np.cos(elevation) * np.cos(azimuth),
                -np.cos(elevation) * np.sin(azimuth),
                -np.sin(elevation),
            ]
        )
        world_up = np.asarray([0.0, 0.0, 1.0])
        right = np.cross(forward, world_up)
        if np.linalg.norm(right) < 1e-9:
            right = np.asarray([1.0, 0.0, 0.0])
        right /= np.linalg.norm(right)
        up = np.cross(right, forward)
        for label, color, axis_index in sorted(
            _AXES, key=lambda item: float(np.dot(np.eye(3)[item[2]], forward))
        ):
            axis = np.eye(3)[axis_index]
            x = float(np.dot(axis, right))
            y = float(np.dot(axis, up))
            if abs(x) < 1e-6 and abs(y) < 1e-6:
                self._triad.text(0.0, 0.0, label, color=color, fontsize=8, ha="center", va="center")
                continue
            self._triad.annotate(
                "",
                xy=(x, y),
                xytext=(0.0, 0.0),
                arrowprops={"arrowstyle": "-|>", "color": color, "linewidth": 1.4, "shrinkA": 0, "shrinkB": 0},
            )
            self._triad.text(x * 1.24, y * 1.24, label, color=color, fontsize=8, ha="center", va="center")

    # ------------------------------------------------------------------ 内容
    def show_geometry(
        self,
        geometries: dict[str, tuple[bytes, float]],
        names: dict[str, dict[int, str]] | None = None,
    ) -> None:
        self._reset_axes()
        names = names or {}
        for index, (name, (brep, length_unit)) in enumerate(geometries.items()):
            try:
                render = tessellate(brep)
            except Exception:
                continue
            points = np.asarray(render.nodes, dtype=float) * float(length_unit)
            triangles = np.asarray(render.tris, dtype=np.int64)
            face_ids = np.asarray(render.tri_face_id, dtype=np.int64)
            self._add_faces(
                points,
                triangles,
                _COLORS[index % len(_COLORS)],
                source="geometry",
                region=name,
                ids=face_ids,
                names=names.get(name),
            )
        self._fit_view()

    def show_meshes(self, meshes: dict[str, PolyMesh]) -> None:
        self._reset_axes()
        for index, (name, mesh) in enumerate(meshes.items()):
            patch_of = {}
            for patch in mesh.patches:
                for face_index in range(patch.start, patch.start + patch.n_faces):
                    patch_of[face_index] = patch.name
            boundary = [
                (face_index, face)
                for face_index, face in enumerate(mesh.face_nodes)
                if int(mesh.face_neighbour[face_index]) < 0
            ]
            if not boundary:
                continue
            # polyMesh 的面可能是任意多边形，扇形三角化后才能统一着色。
            triangles = []
            polygon_ids = []
            names: dict[int, str] = {}
            for polygon, (face_index, face) in enumerate(boundary):
                names[polygon] = patch_of.get(face_index, "default")
                for corner in range(1, len(face) - 1):
                    triangles.append([face[0], face[corner], face[corner + 1]])
                    polygon_ids.append(polygon)
            self._add_faces(
                np.asarray(mesh.points, dtype=float),
                triangles,
                _COLORS[index % len(_COLORS)],
                source="mesh",
                region=name,
                ids=np.asarray(polygon_ids, dtype=np.int64),
                names=names,
            )
        self._fit_view()

    def show_case(self, case_dir: str | Path) -> None:
        case = Path(case_dir)
        manifest = json.loads((case / "manifest.json").read_text(encoding="utf-8"))
        if manifest.get("stats", {}).get("assembly"):
            meshes = {"assembly": PolyMesh.read_polymesh(case / manifest["stats"]["assembly"]["polymesh"])}
        elif manifest.get("stats", {}).get("mode") == "multiregion":
            meshes = {
                name: PolyMesh.read_polymesh(case / data["polymesh"])
                for name, data in manifest["stats"]["regions"].items()
            }
        else:
            meshes = {"region": PolyMesh.read_polymesh(case / "constant" / "polyMesh")}
        self.show_meshes(meshes)

    # ------------------------------------------------------------------ 拾取
    def _ray(self, x: float, y: float):
        """把画布像素反投影成世界空间射线，供三角面求交使用。"""
        ratio = float(self.canvas.devicePixelRatioF()) or 1.0
        # mplot3d 的 transData 把“投影后坐标”映射到屏幕，必须先反变换再乘 proj 逆矩阵。
        try:
            x_proj, y_proj = self.axes.transData.inverted().transform((x * ratio, y * ratio))
        except Exception:
            return None
        matrix = getattr(self.axes, "M", None)
        if matrix is None:
            matrix = self.axes.get_proj()
        try:
            inverse = np.linalg.inv(matrix)
        except np.linalg.LinAlgError:
            return None
        near = inverse @ np.asarray([x_proj, y_proj, -1.0, 1.0])
        far = inverse @ np.asarray([x_proj, y_proj, 1.0, 1.0])
        if abs(near[3]) < 1e-12 or abs(far[3]) < 1e-12:
            return None
        origin = near[:3] / near[3]
        target = far[:3] / far[3]
        direction = target - origin
        length = float(np.linalg.norm(direction))
        if length < 1e-12:
            return None
        return origin, direction / length

    def _screen_depth(self, triangle: np.ndarray) -> float:
        """三角面在投影空间的平均深度，与 mplot3d 的 zsort='average' 排序规则一致。"""
        matrix = getattr(self.axes, "M", None)
        if matrix is None:
            matrix = self.axes.get_proj()
        points = np.concatenate([triangle, np.ones((len(triangle), 1))], axis=1)
        projected = points @ matrix.T
        weight = projected[:, 3]
        weight = np.where(np.abs(weight) < 1e-12, 1.0, weight)
        return float(np.mean(projected[:, 2] / weight))

    def _hits(self, ray):
        """收集射线直线上的全部交点，按屏幕空间平均深度排序。"""
        if ray is None:
            return []
        origin, direction = ray
        hits = []
        for group_index, group in enumerate(self._pick_groups):
            for sign in (1.0, -1.0):
                found = triangle_hits(group["vertices"], origin, direction * sign)
                for index, distance in found:
                    hits.append(
                        (self._screen_depth(group["vertices"][index]), distance, group_index, index)
                    )
                if found:
                    break
        hits.sort(key=lambda item: (item[0], item[1]))
        return hits

    def _visible_hit(self, ray):
        """屏幕空间可见性：取画家算法最上层的三角面，而不是几何上最近的。"""
        hits = self._hits(ray)
        return hits[0] if hits else None

    def _face_visible(self, group_index: int, identifier: int) -> bool:
        """判断面是否有可见部分：抽样若干三角面，只要有一个在最上层即算可见。"""
        group = self._pick_groups[group_index]
        if group["ids"] is None:
            return True
        indices = np.nonzero(group["ids"] == identifier)[0]
        if len(indices) == 0:
            return True
        px, py = self._project_centroids(group)
        samples = indices[np.linspace(0, len(indices) - 1, min(4, len(indices))).astype(int)]
        for index in samples:
            ray = self._ray(float(px[index]), float(py[index]))
            hit = self._visible_hit(ray)
            if hit is None:
                continue
            _, _, hit_group, hit_index = hit
            target = self._pick_groups[hit_group]
            if hit_group == group_index:
                if target["ids"] is None or int(target["ids"][hit_index]) == identifier:
                    return True
        return False

    @staticmethod
    def _describe(group: dict, index: int, identifier: int) -> dict:
        point = group["vertices"][index].mean(axis=0)
        return {
            "kind": group["source"],
            "region": group["region"],
            "face_id": identifier,
            "name": group["names"].get(identifier),
            "point": [round(float(value), 6) for value in point],
            "triangles": int(np.count_nonzero(group["ids"] == identifier)) if group["ids"] is not None else 1,
        }

    def pick_at(self, x: float, y: float, additive: bool = False):
        """拾取像素位置下最上层可见的三角面；additive=True 时按 Ctrl 语义切换选中。"""
        hit = self._visible_hit(self._ray(x, y))
        if hit is None:
            if not additive:
                self.clear_selection()
            return None

        _, _, group_index, index = hit
        group = self._pick_groups[group_index]
        identifier = int(group["ids"][index]) if group["ids"] is not None else index
        key = (group_index, identifier)
        if additive:
            if key in self._selection:
                self._selection.discard(key)
            else:
                self._selection.add(key)
        else:
            self._selection = {key}
        self._refresh_highlight()
        self._emit_selection()
        return self._describe(group, index, identifier)

    def hover_at(self, x: float, y: float):
        """悬停高亮：只更新预览色，不改变选择，只命中可见面。"""
        hit = self._visible_hit(self._ray(x, y))
        key = None
        info = None
        if hit is not None:
            _, _, group_index, index = hit
            group = self._pick_groups[group_index]
            identifier = int(group["ids"][index]) if group["ids"] is not None else index
            key = (group_index, identifier)
            info = self._describe(group, index, identifier)
        if key == self._hover_key:
            return self._hover_info
        self._hover_key = key
        self._hover_info = info
        self._hover_ids = {key} if key is not None else set()
        self._refresh_highlight()
        self.hover_changed.emit(info or {})
        return info

    def selected_geometry_faces(self) -> list[tuple[str, int]]:
        """返回当前选择里属于几何的面，格式 (区域名, CAD 面 id)。"""
        faces = []
        for group_index, identifier in sorted(self._selection):
            group = self._pick_groups[group_index]
            if group["source"] == "geometry":
                faces.append((group["region"], identifier))
        return faces

    def has_selection(self) -> bool:
        return bool(self._selection)

    def select_in_rect(
        self,
        x0: float,
        y0: float,
        x1: float,
        y1: float,
        additive: bool = False,
        visible_only: bool = False,
    ) -> int:
        """框选矩形内的面；visible_only=True 时剔除被遮挡的面。"""
        picked = self._faces_in_rect(x0, y0, x1, y1, visible_only)
        self._selection = (self._selection | picked) if additive else picked
        self._preview_ids = set()
        self._refresh_highlight()
        self._emit_selection()
        return len(self._selection)

    def preview_rect(
        self,
        x0: float,
        y0: float,
        x1: float,
        y1: float,
        visible_only: bool = False,
    ) -> int:
        """只更新框选预览高亮，不改变最终选择，返回预览面数。"""
        self._preview_ids = self._faces_in_rect(x0, y0, x1, y1, visible_only)
        self._refresh_highlight()
        self.preview_changed.emit(len(self._preview_ids))
        return len(self._preview_ids)

    def _faces_in_rect(
        self,
        x0: float,
        y0: float,
        x1: float,
        y1: float,
        visible_only: bool = False,
    ) -> set[tuple[int, int]]:
        left, right = sorted((x0, x1))
        top, bottom = sorted((y0, y1))
        picked: set[tuple[int, int]] = set()
        # 框选开始时已缓存投影结果，拖动过程中只做矩形比较，避免重复反投影。
        cached = self._band_cache
        if cached:
            for ids, px, py, group_index in cached:
                inside = (px >= left) & (px <= right) & (py >= top) & (py <= bottom)
                if inside.any():
                    for identifier in np.unique(ids[inside]):
                        picked.add((group_index, int(identifier)))
        else:
            for group_index, group in enumerate(self._pick_groups):
                if group["ids"] is None:
                    continue
                px, py = self._project_centroids(group)
                inside = (px >= left) & (px <= right) & (py >= top) & (py <= bottom)
                if not inside.any():
                    continue
                for identifier in np.unique(group["ids"][inside]):
                    picked.add((group_index, int(identifier)))
        if visible_only and picked:
            # 每个候选面做一次遮挡测试；候选过多时放弃过滤，避免拖动明显卡顿。
            if len(picked) <= 300:
                picked = {key for key in picked if self._face_visible(*key)}
        return picked

    def _build_band_cache(self) -> None:
        self._band_cache = []
        for group_index, group in enumerate(self._pick_groups):
            if group["ids"] is None:
                continue
            px, py = self._project_centroids(group)
            self._band_cache.append((group["ids"], px, py, group_index))

    def _update_band_preview(self) -> None:
        if not self._banding or self._band_rect is None:
            return
        rect = self._band_rect
        self.preview_rect(rect.left(), rect.top(), rect.right(), rect.bottom())

    def _project_centroids(self, group: dict) -> tuple[np.ndarray, np.ndarray]:
        """把三角面质心投影到画布逻辑像素，供框选命中判定使用。"""
        centroids = group["centroids"]
        matrix = getattr(self.axes, "M", None)
        if matrix is None:
            matrix = self.axes.get_proj()
        homogeneous = np.concatenate([centroids, np.ones((len(centroids), 1))], axis=1)
        projected = homogeneous @ matrix.T
        weight = projected[:, 3]
        weight = np.where(np.abs(weight) < 1e-12, 1.0, weight)
        ndc = projected[:, :2] / weight[:, None]
        screen = self.axes.transData.transform(ndc)
        ratio = float(self.canvas.devicePixelRatioF()) or 1.0
        return screen[:, 0] / ratio, screen[:, 1] / ratio

    def _refresh_highlight(self) -> None:
        for group_index, group in enumerate(self._pick_groups):
            colors = group["colors"]
            ids = group["ids"]
            if (self._selection or self._preview_ids or self._hover_ids) and ids is not None:
                applied = [identifier for gi, identifier in self._selection if gi == group_index]
                preview = [identifier for gi, identifier in self._preview_ids if gi == group_index]
                hover = [identifier for gi, identifier in self._hover_ids if gi == group_index]
                if applied or preview or hover:
                    colors = colors.copy()
                    if applied:
                        colors[np.isin(ids, applied)] = _HIGHLIGHT
                    if preview:
                        colors[np.isin(ids, preview)] = _PREVIEW
                    if hover:
                        colors[np.isin(ids, hover)] = _HOVER
            group["collection"].set_facecolors(colors)
        self.canvas.draw_idle()

    def _emit_selection(self) -> None:
        items = []
        for group_index, identifier in sorted(self._selection):
            group = self._pick_groups[group_index]
            items.append(
                {
                    "kind": group["source"],
                    "region": group["region"],
                    "face_id": identifier,
                    "name": group["names"].get(identifier),
                }
            )
        self.selection_changed.emit({"count": len(items), "items": items})

    def clear_selection(self) -> None:
        if not self._selection:
            return
        self._selection = set()
        self._refresh_highlight()
        self._emit_selection()

    def clear_highlight(self) -> None:
        """兼容旧接口：清除高亮等同于清空选择。"""
        self.clear_selection()

    # ------------------------------------------------------------------ 视角
    def set_view(self, name: str) -> None:
        """切换标准视角：iso / front / top / right。"""
        if name not in _PRESETS:
            return
        self._elev, self._azim = _PRESETS[name]
        self._fit_view()

    def reset_camera(self) -> None:
        self._fit_view()

    def set_wireframe(self, enabled: bool) -> None:
        self._wireframe = bool(enabled)
        for collection in self._collections:
            collection.set_edgecolor("#101010" if enabled else "none")
            collection.set_linewidth(0.3 if enabled else 0.0)
        self.canvas.draw_idle()

    # ------------------------------------------------------------------ 交互
    @staticmethod
    def _modifiers(event):
        gui = getattr(event, "guiEvent", None)
        if gui is not None and hasattr(gui, "modifiers"):
            return gui.modifiers()
        return Qt.NoModifier

    def _on_button_press(self, event) -> None:
        if event.x is None:
            self._press = None
            return
        self._press = (event.x, event.y)
        modifiers = self._modifiers(event)
        if event.button == 1 and modifiers & Qt.ShiftModifier:
            # Shift+左键进入框选：临时摘掉 matplotlib 的旋转回调，拖动只更新橡皮筋。
            self._banding = True
            self._band_origin = (event.x, event.y)
            self._band_rect = None
            self._preview_ids = set()
            self._hover_ids = set()
            self._hover_key = None
            self._build_band_cache()
            self.axes.disable_mouse_rotation()
            self._rubber.setGeometry(
                QRect(QPoint(int(event.x), int(event.y)), QPoint(int(event.x), int(event.y)))
            )
            self._rubber.show()
            return
        if event.dblclick:
            self._skip_pick = True
            self.reset_camera()

    def _on_motion(self, event) -> None:
        if event.x is None:
            return
        if self._banding:
            if self._band_origin is None:
                return
            rect = QRect(
                QPoint(int(self._band_origin[0]), int(self._band_origin[1])),
                QPoint(int(event.x), int(event.y)),
            ).normalized()
            self._rubber.setGeometry(rect)
            self._band_rect = rect
            # 拖动时按 70ms 节流刷新预览，避免每个鼠标事件都整场景重绘。
            if not self._preview_timer.isActive():
                self._preview_timer.start()
            return
        if event.button is not None:
            return
        self._hover_pos = (event.x, event.y)
        if not self._hover_timer.isActive():
            self._hover_timer.start()

    def _update_hover(self) -> None:
        if self._banding or self._hover_pos is None:
            return
        self.hover_at(*self._hover_pos)

    def _on_key_press(self, event) -> None:
        if event.key != "escape":
            return
        self._preview_ids = set()
        self._hover_ids = set()
        self._hover_key = None
        self._hover_info = None
        self.clear_selection()
        self._refresh_highlight()

    def _on_button_release(self, event) -> None:
        if self._banding:
            self._banding = False
            self._preview_timer.stop()
            rect = self._rubber.geometry()
            self._rubber.hide()
            self._band_origin = None
            self._press = None
            self._preview_ids = set()
            try:
                self.axes.mouse_init()
            except Exception:
                pass
            if rect.width() >= 3 and rect.height() >= 3:
                additive = bool(self._modifiers(event) & Qt.ControlModifier)
                self.select_in_rect(
                    rect.left(),
                    rect.top(),
                    rect.right(),
                    rect.bottom(),
                    additive,
                    visible_only=self.visible_filter,
                )
            self._band_cache = []
            self._band_rect = None
            self._refresh_highlight()
            return

        # matplotlib 在拖动中已完成旋转/缩放，松手时区分“点击拾取”和“拖动结束”。
        skip = self._skip_pick
        self._skip_pick = False
        press = self._press
        self._press = None
        self._draw_triad()
        if skip or press is None or event.button != 1 or event.x is None:
            self.canvas.draw_idle()
            return
        if abs(event.x - press[0]) <= 3 and abs(event.y - press[1]) <= 3:
            additive = bool(self._modifiers(event) & Qt.ControlModifier)
            self.pick_at(event.x, event.y, additive)
        self.canvas.draw_idle()
