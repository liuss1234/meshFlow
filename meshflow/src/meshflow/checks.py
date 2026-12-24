"""工业界网格校验：判据、公式与阈值均可追溯到公开来源。

本模块不参与网格生成，只做"能否交给求解器"的验证，因此每条判据都写明
出处与公式，避免自造标准：

1. 非正交角
   OpenFOAM 的定义：相邻单元中心连线与其公共面法向的夹角
   （doc.openfoam.com/2606/.../snappyhexmesh/meshquality/）。
   项目验收为 >90° 失败，生成目标仍为 70°。65° 告警线参考 snappy
   meshQualityControls 的 maxNonOrtho 默认值（生成期控制值）。
2. 偏斜度 skewness
   OpenFOAM 用户手册的定义：单元中心连线与面相交点、面心之间距离，
   相对单元中心距归一化；阈值 4 来自 primitiveMesh::skewThreshold_，
   与 snappy 的 maxInternalSkewness 默认值一致。
3. 长宽比
   阈值 1000 来自 primitiveMesh::aspectThreshold_；定义取单元内
   最长边与最短边之比（项目定义，用于快速定位细长单元）。
4. 面积加权插值权重
   snappy 的 minFaceWeight 默认 0.05；本模块权重取面法向投影比
   w = n·(Cf-C0) / n·(C1-C0)，校验 min(w, 1-w)。
5. 体积、体积比、扭转、凹性、开口度
   取自 snappy meshQualityControls 默认值：minVol 1e-13、
   minVolRatio 0.01、minTwist 0.02、maxConcave 80°；
   开口度阈值 1e-6 来自 primitiveMesh::closedThreshold_。
6. 缩放雅可比 scaled Jacobian
   Verdict 库定义：最小雅可比除以三条边向量长度之积（Cubit 指标文档
   "Scaled Jacobian"）。六面体可接受区间 [0.5, 1] 见 Hex-Mesh 综述
   （ACM TOG 2022, doi:10.1145/3554920）。本项目只对四面体/六面体/
   三棱柱计算，且作为告警而非硬失败，因为求解器容忍度不同。
7. 多面体合法性
   单个多面体内每条边必须恰属于两个面（Polyhedral Mesh Generation,
   aminer PDF）；整张网格的边界边可以被多个共面拆分面共享，因此
   本模块按单元校验闭合性，并报告退化面、重复点、连通分量与朝向。
8. 单元质量的理论背景见 Shewchuk, "What Is a Good Linear Element?"
   (IMR 2002)：插值误差与刚度矩阵条件数由单元形状决定。

SI 单位：polyMesh 内的坐标已按米写入，体积阈值与 snappy 默认值可直接比较。
"""

from __future__ import annotations

import json
import math
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

from .polymesh import HEX, PRISM, PYRAMID, TET, Cell, PolyMesh, orient_face

SOURCES = [
    {
        "title": "OpenFOAM snappyHexMesh mesh quality controls",
        "url": "https://doc.openfoam.com/2606/tools/pre-processing/mesh/generation/snappyhexmesh/meshquality/",
        "used_for": "maxNonOrtho 65, maxInternalSkewness 4, maxConcave 80, minVol 1e-13, minTwist 0.02, minFaceWeight 0.05, minVolRatio 0.01",
    },
    {
        "title": "OpenFOAM primitiveMesh class reference",
        "url": "https://cpp.openfoam.org/v5/classFoam_1_1primitiveMesh.html",
        "used_for": "nonOrthThreshold_ 70 (generation target, not acceptance), skewThreshold_ 4, aspectThreshold_ 1000, closedThreshold_ 1e-6",
    },
    {
        "title": "The Verdict Geometric Quality Library",
        "url": "https://core.ac.uk/download/71305655.pdf",
        "used_for": "scaled Jacobian 与条件数定义、Verdict 函数命名",
    },
    {
        "title": "Hex-Mesh Generation and Processing: A Survey (ACM TOG 2022)",
        "url": "https://dl.acm.org/doi/10.1145/3554920",
        "used_for": "scaled Jacobian 可接受区间 [0.5, 1]",
    },
    {
        "title": "Polyhedral Mesh Generation",
        "url": "https://static.aminer.org/pdf/PDF/000/397/828/polyhedral_mesh_generation.pdf",
        "used_for": "多面体合法性：每条边恰两面、节点至少三价",
    },
    {
        "title": "Shewchuk, What Is a Good Linear Element? (IMR 2002)",
        "url": "https://people.eecs.berkeley.edu/~jrs/jrspapers.html",
        "used_for": "单元形状与插值误差、刚度矩阵条件数的关系",
    },
    {
        "title": "OpenFOAM v8 User Guide: snappyHexMesh mesh layers",
        "url": "https://doc.cfd.direct/openfoam/user-guide-v8/snappyhexmesh",
        "used_for": "边界层插入的投影-松弛-校验流程",
    },
    {
        "title": "cfMesh User Guide v1.1",
        "url": "https://cfmesh.com/wp-content/uploads/2015/09/User_Guide-cfMesh_v1.1.pdf",
        "used_for": "笛卡尔主体 + 过渡区多面体的混合网格思路",
    },
    {
        "title": "Beaudoin & Jasak, Generalized Grid Interface (2008)",
        "url": "https://www.tfd.chalmers.se/~hani/pdf_files/Olivier_PETIT_IAHR2009.pdf",
        "used_for": "非共形交界面耦合的工程背景（插值权重归求解器）",
    },
    {
        "title": "Farrell & Maddison, Conservative interpolation by local Galerkin projection (CMAME 2011)",
        "url": "https://www.oriel.ox.ac.uk/people/professor-patrick-farrell/",
        "used_for": "交界面量传递的守恒插值背景（求解器侧）",
    },
]

_SCALED_JACOBIAN_TYPES = {TET, HEX, PRISM, PYRAMID}


@dataclass
class Criteria:
    """阈值默认值全部取自公开来源，可用 JSON 覆盖。"""

    non_orthogonal_warn: float = 65.0
    non_orthogonal_fail: float = 90.0
    skewness_fail: float = 4.0
    aspect_ratio_fail: float = 1000.0
    min_volume: float = 1e-13
    min_face_weight: float = 0.05
    min_volume_ratio: float = 0.01
    min_twist: float = 0.02
    max_concavity: float = 80.0
    boundary_openness: float = 1e-6
    cell_openness: float = 1e-6
    duplicate_tolerance: float = 1e-9
    scaled_jacobian_warn: float = 0.5
    worst_count: int = 5

    @classmethod
    def from_json(cls, path: str | Path) -> "Criteria":
        data = json.loads(Path(path).read_text(encoding="utf-8"))
        known = {field for field in cls.__dataclass_fields__}
        unknown = sorted(set(data) - known)
        if unknown:
            raise ValueError(f"unknown criteria keys: {unknown}")
        return cls(**data)

    def as_dict(self) -> dict:
        return asdict(self)


def _triple(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> float:
    """标量三重积 a·(b×c)，展开成标量运算以避免 numpy 的轴处理开销。"""
    return float(
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )


def _face_geometry_local(points: np.ndarray, face: list[int]) -> tuple[np.ndarray, np.ndarray, float]:
    """只取该面的节点做 Newell 计算，避免把整张点数组复制进原生层。"""
    pts = points[np.asarray(face, dtype=np.int64)]
    centroid = pts.mean(axis=0)
    nxt = np.roll(pts, -1, axis=0)
    normal = np.asarray(
        [
            float(np.sum(pts[:, 1] * nxt[:, 2] - pts[:, 2] * nxt[:, 1])),
            float(np.sum(pts[:, 2] * nxt[:, 0] - pts[:, 0] * nxt[:, 2])),
            float(np.sum(pts[:, 0] * nxt[:, 1] - pts[:, 1] * nxt[:, 0])),
        ]
    )
    norm = float(np.linalg.norm(normal))
    area = 0.5 * norm
    if norm > 0.0:
        normal = normal / norm
    return centroid, normal, area


def _stored_cell_faces(mesh: PolyMesh, cell_index: int, cell: Cell) -> list[list[int]]:
    """按 polyMesh 存储的绕向取该单元的面，neighbour 侧需要反向。

    这样带符号体积才反映真实的面朝向：朝向错误（反向绕向）会得到负体积，
    而不是被几何重定向掩盖。
    """
    indices = (
        mesh.cell_face_indices[cell_index]
        if cell_index < len(mesh.cell_face_indices)
        else []
    )
    faces: list[list[int]] = []
    if indices:
        for face_index in indices:
            face = list(mesh.face_nodes[face_index])
            faces.append(face if int(mesh.face_owner[face_index]) == cell_index else list(reversed(face)))
        return faces
    lookup = {tuple(sorted(face)): face for face in mesh.face_nodes}
    for face in cell.local_faces():
        stored = lookup.get(tuple(sorted(face)))
        if stored is None:
            faces.append(list(face))
            continue
        owner = int(mesh.face_owner[mesh.face_nodes.index(stored)])
        faces.append(list(stored) if owner == cell_index else list(reversed(stored)))
    return faces


def _signed_cell_volume(points: np.ndarray, faces: list[list[int]]) -> float:
    volume = 0.0
    for face in faces:
        pts = points[np.asarray(face, dtype=np.int64)]
        p0 = pts[0]
        for index in range(1, len(pts) - 1):
            volume += _triple(p0, pts[index], pts[index + 1]) / 6.0
    return volume


def _scaled_jacobian(points: np.ndarray, cell: Cell) -> float | None:
    """Verdict 的 scaled Jacobian：各角点 |det|/(|e1||e2||e3|) 的最小值。

    入射边从单元面反推，因此对从 polyMesh 读回（节点顺序已排序）的单元同样成立。
    """
    if cell.type not in _SCALED_JACOBIAN_TYPES:
        return None
    incident: dict[int, set[int]] = {}
    for face in cell.local_faces():
        count = len(face)
        for index in range(count):
            a = int(face[index])
            b = int(face[(index + 1) % count])
            incident.setdefault(a, set()).add(b)
            incident.setdefault(b, set()).add(a)
    best = None
    for corner, neighbours in incident.items():
        if len(neighbours) != 3:
            continue
        origin = points[corner]
        vectors = [points[other] - origin for other in sorted(neighbours)]
        lengths = [float(np.linalg.norm(vector)) for vector in vectors]
        if min(lengths) <= 0.0:
            return 0.0
        determinant = abs(_triple(vectors[0], vectors[1], vectors[2]))
        value = determinant / (lengths[0] * lengths[1] * lengths[2])
        best = value if best is None else min(best, value)
    return best


def _dihedral_range(points: np.ndarray, faces: list[list[int]], normals: list[np.ndarray]) -> tuple[float, float]:
    edge_faces: dict[tuple[int, int], list[int]] = {}
    for face_index, face in enumerate(faces):
        count = len(face)
        for index in range(count):
            key = tuple(sorted((face[index], face[(index + 1) % count])))
            edge_faces.setdefault(key, []).append(face_index)
    angles = []
    for incident in edge_faces.values():
        if len(incident) != 2:
            continue
        a, b = incident
        cosine = float(np.clip(np.dot(normals[a], normals[b]), -1.0, 1.0))
        # 外法向夹角 θ 对应内二面角 180°-θ。
        angles.append(180.0 - math.degrees(math.acos(cosine)))
    if not angles:
        return 0.0, 180.0
    return float(min(angles)), float(max(angles))


def _cell_edges(points: np.ndarray, cell: Cell) -> list[float]:
    lengths: list[float] = []
    seen = set()
    for face in cell.local_faces():
        count = len(face)
        for index in range(count):
            key = tuple(sorted((face[index], face[(index + 1) % count])))
            if key in seen:
                continue
            seen.add(key)
            lengths.append(float(np.linalg.norm(points[key[0]] - points[key[1]])))
    return lengths


def _face_twist(points: np.ndarray, face: list[int], normal: np.ndarray, centroid: np.ndarray) -> float:
    worst = 1.0
    count = len(face)
    for index in range(count):
        p = points[face[index]]
        q = points[face[(index + 1) % count]]
        cross = np.asarray(
            [
                (p[1] - centroid[1]) * (q[2] - centroid[2]) - (p[2] - centroid[2]) * (q[1] - centroid[1]),
                (p[2] - centroid[2]) * (q[0] - centroid[0]) - (p[0] - centroid[0]) * (q[2] - centroid[2]),
                (p[0] - centroid[0]) * (q[1] - centroid[1]) - (p[1] - centroid[1]) * (q[0] - centroid[0]),
            ]
        )
        area = float(np.linalg.norm(cross)) * 0.5
        if area <= 0.0:
            continue
        triangle_normal = cross / (2.0 * area)
        worst = min(worst, float(np.dot(triangle_normal, normal)))
    return worst


@dataclass
class CheckReport:
    status: str
    pass_check: bool
    criteria: dict
    topology: dict
    metrics: dict
    cell_quality: dict
    violations: list[dict] = field(default_factory=list)
    worst: dict = field(default_factory=dict)
    sources: list[dict] = field(default_factory=lambda: list(SOURCES))

    def as_dict(self) -> dict:
        return {
            "status": self.status,
            "pass": self.pass_check,
            "criteria": self.criteria,
            "topology": self.topology,
            "metrics": self.metrics,
            "cell_quality": self.cell_quality,
            "violations": self.violations,
            "worst": self.worst,
            "sources": self.sources,
        }


def check_mesh(mesh: PolyMesh, criteria: Criteria | None = None) -> CheckReport:
    criteria = criteria or Criteria()
    points = np.asarray(mesh.points, dtype=float)
    n_faces = mesh.n_faces
    n_cells = mesh.n_cells
    diagonal = float(np.linalg.norm(points.max(axis=0) - points.min(axis=0))) if len(points) else 0.0
    diagonal = diagonal or 1.0

    centroids = np.zeros((n_faces, 3))
    normals = np.zeros((n_faces, 3))
    areas = np.zeros(n_faces)
    for index, face in enumerate(mesh.face_nodes):
        centroids[index], normals[index], areas[index] = _face_geometry_local(points, face)

    cell_centroids = np.zeros((n_cells, 3))
    volumes = np.zeros(n_cells)
    oriented_faces: list[list[list[int]]] = []
    for index, cell in enumerate(mesh.cells):
        centroid = points[np.asarray(sorted(set(cell.nodes)), dtype=np.int64)].mean(axis=0)
        cell_centroids[index] = centroid
        stored = _stored_cell_faces(mesh, index, cell)
        volumes[index] = _signed_cell_volume(points, stored)
        oriented_faces.append([orient_face(points, face, centroid) for face in stored])

    violations: list[dict] = []
    worst: dict[str, list] = {}

    def record(name: str, value: float, where: int) -> None:
        bucket = worst.setdefault(name, [])
        bucket.append((float(value), int(where)))

    # ---------------------------------------------------------- 拓扑完整性
    edge_faces: dict[tuple[int, int], int] = {}
    degenerate = []
    for face_index, face in enumerate(mesh.face_nodes):
        if len(face) < 3 or len(set(face)) != len(face):
            degenerate.append(face_index)
        elif areas[face_index] <= (diagonal**2) * 1e-14:
            degenerate.append(face_index)
        count = len(face)
        for index in range(count):
            key = tuple(sorted((face[index], face[(index + 1) % count])))
            edge_faces[key] = edge_faces.get(key, 0) + 1
    # 多面体网格允许边界上的边被多个面共享（共面拆分），所以“每条边恰两个面”
    # 只在单元素内部成立，放到 cell 循环里校验。
    max_edge_faces = max(edge_faces.values()) if edge_faces else 0
    boundary_edges = sum(1 for count in edge_faces.values() if count == 1)
    orientation_errors = []
    undefined_projection = []
    for face_index in range(n_faces):
        neighbour = int(mesh.face_neighbour[face_index])
        if neighbour < 0:
            continue
        owner = int(mesh.face_owner[face_index])
        direction = cell_centroids[neighbour] - cell_centroids[owner]
        projection = float(np.dot(normals[face_index], direction))
        if projection < 0.0:
            orientation_errors.append(face_index)
        elif projection == 0.0:
            undefined_projection.append(face_index)

    tolerance = diagonal * criteria.duplicate_tolerance
    quantized = np.rint(points / tolerance).astype(np.int64) if tolerance > 0.0 else None
    duplicate_points = 0
    if quantized is not None and len(quantized):
        unique = np.unique(quantized, axis=0)
        duplicate_points = int(len(points) - len(unique))

    parent = list(range(n_cells))

    def find(a: int) -> int:
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for face_index in range(n_faces):
        neighbour = int(mesh.face_neighbour[face_index])
        if neighbour < 0:
            continue
        owner = int(mesh.face_owner[face_index])
        ra, rb = find(owner), find(neighbour)
        if ra != rb:
            parent[ra] = rb
    components = len({find(index) for index in range(n_cells)}) if n_cells else 0

    topology = {
        "points": int(len(points)),
        "faces": int(n_faces),
        "internal_faces": int(mesh.n_internal_faces),
        "boundary_faces": int(n_faces - mesh.n_internal_faces),
        "cells": int(n_cells),
        "cell_types": _count_types(mesh),
        "duplicate_points": duplicate_points,
        "degenerate_faces": len(degenerate),
        "non_closed_cells": 0,
        "max_edge_faces": max_edge_faces,
        "boundary_edges": boundary_edges,
        "disconnected_regions": components,
        "orientation_errors": len(orientation_errors),
    }
    if degenerate:
        violations.append(
            {
                "check": "degenerate_faces",
                "severity": "error",
                "limit": 0,
                "value": len(degenerate),
                "unit": "count",
                "sample": degenerate[: criteria.worst_count],
            }
        )
    if undefined_projection:
        violations.append({"check": "undefined_face_projection", "severity": "error", "limit": 0,
                           "value": len(undefined_projection), "unit": "count",
                           "sample": undefined_projection[:criteria.worst_count]})
    if orientation_errors:
        violations.append(
            {
                "check": "face_orientation",
                "severity": "error",
                "limit": 0,
                "value": len(orientation_errors),
                "unit": "count",
                "sample": orientation_errors[: criteria.worst_count],
            }
        )
    if duplicate_points:
        violations.append(
            {
                "check": "duplicate_points",
                "severity": "warning",
                "limit": 0,
                "value": duplicate_points,
                "unit": "count",
                "sample": [],
            }
        )
    if components > 1:
        violations.append(
            {
                "check": "disconnected_cells",
                "severity": "warning",
                "limit": 1,
                "value": components,
                "unit": "components",
                "sample": [],
            }
        )

    # ---------------------------------------------------------- 几何指标
    non_ortho_max = 0.0
    non_ortho_total = 0.0
    non_ortho_violations = 0
    skew_max = 0.0
    weight_min = 1.0
    volume_ratio_min = math.inf
    for face_index in range(n_faces):
        owner = int(mesh.face_owner[face_index])
        neighbour = int(mesh.face_neighbour[face_index])
        if neighbour < 0 or areas[face_index] <= 0.0:
            continue
        direction = cell_centroids[neighbour] - cell_centroids[owner]
        distance = float(np.linalg.norm(direction))
        if distance <= 0.0:
            continue
        normal = normals[face_index]
        if float(np.dot(normal, direction)) < 0.0:
            normal = -normal
        cosine = float(np.clip(np.dot(normal, direction) / distance, -1.0, 1.0))
        angle = math.degrees(math.acos(cosine))
        non_ortho_max = max(non_ortho_max, angle)
        non_ortho_total += angle
        if angle > criteria.non_orthogonal_fail:
            non_ortho_violations += 1
        record("non_orthogonality", angle, face_index)

        plane_cosine = float(np.dot(normal, direction))
        if abs(plane_cosine) > 0.0:
            parameter = float(np.dot(normal, cell_centroids[owner] - centroids[face_index])) / plane_cosine
            intersection = cell_centroids[owner] + parameter * direction
            skew = float(np.linalg.norm(centroids[face_index] - intersection)) / distance
            skew_max = max(skew_max, skew)
            record("skewness", skew, face_index)

            # 面权重取法向投影的归一化位置，校验 min(w, 1-w)（snappy minFaceWeight）。
            weight = float(np.dot(normal, centroids[face_index] - cell_centroids[owner])) / plane_cosine
            weight = float(np.clip(weight, 0.0, 1.0))
            weight = min(weight, 1.0 - weight)
            weight_min = min(weight_min, weight)
            record("face_weight", weight, face_index)

        vo = abs(volumes[owner])
        vn = abs(volumes[neighbour])
        if max(vo, vn) > 0.0:
            ratio = min(vo, vn) / max(vo, vn)
            volume_ratio_min = min(volume_ratio_min, ratio)
            record("volume_ratio", ratio, face_index)

    non_ortho_avg = non_ortho_total / max(1, int(mesh.n_internal_faces))

    twist_min = 1.0
    for face_index, face in enumerate(mesh.face_nodes):
        if areas[face_index] <= 0.0 or len(face) < 4:
            continue
        twist = _face_twist(points, face, normals[face_index], centroids[face_index])
        twist_min = min(twist_min, twist)
        record("face_twist", twist, face_index)

    boundary_vector = np.zeros(3)
    boundary_area = 0.0
    for face_index in range(n_faces):
        if int(mesh.face_neighbour[face_index]) >= 0:
            continue
        owner = int(mesh.face_owner[face_index])
        if owner >= n_cells:
            continue
        outward = normals[face_index]
        cosine = float(np.dot(outward, centroids[face_index] - cell_centroids[owner]))
        if cosine < 0.0:
            outward = -outward
        boundary_vector += outward * areas[face_index]
        boundary_area += areas[face_index]
    boundary_openness = float(np.linalg.norm(boundary_vector) / boundary_area) if boundary_area > 0.0 else 0.0

    cell_openness = 0.0
    concavity_max = 0.0
    aspect_max = 0.0
    aspect_cell = -1
    sj_min = math.inf
    sj_cell = -1
    hex_sj_min = math.inf
    hex_sj_cell = -1
    non_closed_cells: list[int] = []
    sj_by_type: dict[str, list[float]] = {}
    dihedral_by_type: dict[str, list[tuple[float, float]]] = {}
    min_volume_cell = -1
    face_key_index = {tuple(sorted(face)): index for index, face in enumerate(mesh.face_nodes)}
    for cell_index, cell in enumerate(mesh.cells):
        faces = oriented_faces[cell_index]
        face_normals: list[np.ndarray] = []
        closure = np.zeros(3)
        face_area_sum = 0.0
        for face in faces:
            index = face_key_index.get(tuple(sorted(face)))
            if index is None:
                centroid, normal, area = _face_geometry_local(points, face)
            else:
                centroid = centroids[index]
                area = areas[index]
                normal = normals[index]
                stored = mesh.face_nodes[index]
                if len(face) > 1 and (face[0] != stored[0] or face[1] != stored[1]):
                    normal = -normal
            face_normals.append(normal)
            closure += normal * area
            face_area_sum += area
            if area <= 0.0:
                continue
            direction = centroid - cell_centroids[cell_index]
            length = float(np.linalg.norm(direction))
            if length <= 0.0:
                continue
            cosine = float(np.clip(np.dot(normal, direction) / length, -1.0, 1.0))
            angle = math.degrees(math.acos(cosine))
            concavity_max = max(concavity_max, angle - 90.0)
        if face_area_sum > 0.0:
            cell_openness = max(cell_openness, float(np.linalg.norm(closure) / face_area_sum))

        edges = _cell_edges(points, cell)
        if edges and min(edges) > 0.0:
            aspect = max(edges) / min(edges)
            if aspect > aspect_max:
                aspect_max = aspect
                aspect_cell = cell_index
            record("aspect_ratio", aspect, cell_index)

        sj = _scaled_jacobian(points, cell)
        if sj is not None:
            sj_by_type.setdefault(cell.type, []).append(sj)
            if sj < sj_min:
                sj_min = sj
                sj_cell = cell_index
            if cell.type == HEX and sj < hex_sj_min:
                hex_sj_min = sj
                hex_sj_cell = cell_index
            record("scaled_jacobian", sj, cell_index)

        edge_incidence: dict[tuple[int, int], int] = {}
        for face in faces:
            count = len(face)
            for position in range(count):
                key = tuple(sorted((face[position], face[(position + 1) % count])))
                edge_incidence[key] = edge_incidence.get(key, 0) + 1
        if any(value != 2 for value in edge_incidence.values()):
            non_closed_cells.append(cell_index)

        low, high = _dihedral_range(points, faces, face_normals)
        dihedral_by_type.setdefault(cell.type, []).append((low, high))

        if min_volume_cell < 0 or volumes[cell_index] < volumes[min_volume_cell]:
            min_volume_cell = cell_index
        record("cell_volume", volumes[cell_index], cell_index)

    topology["non_closed_cells"] = len(non_closed_cells)
    if non_closed_cells:
        violations.append(
            {
                "check": "cell_edge_incidence",
                "severity": "error",
                "limit": 2,
                "value": len(non_closed_cells),
                "unit": "cells",
                "sample": non_closed_cells[: criteria.worst_count],
            }
        )

    negative = [index for index, volume in enumerate(volumes) if volume <= 0.0]
    if negative:
        violations.append(
            {
                "check": "non_positive_volume",
                "severity": "error",
                "limit": 0.0,
                "value": float(volumes[negative].min()),
                "unit": "m^3",
                "sample": negative[: criteria.worst_count],
            }
        )
    if volumes.size and float(volumes.min()) < criteria.min_volume and not negative:
        violations.append(
            {
                "check": "min_volume",
                "severity": "warning",
                "limit": criteria.min_volume,
                "value": float(volumes.min()),
                "unit": "m^3",
                "sample": [min_volume_cell],
            }
        )
    if non_ortho_max > criteria.non_orthogonal_fail:
        violations.append(
            {
                "check": "non_orthogonality",
                "severity": "error",
                "limit": criteria.non_orthogonal_fail,
                "value": non_ortho_max,
                "unit": "deg",
                "count": non_ortho_violations,
                "sample": _worst_ids(worst.get("non_orthogonality", []), criteria.worst_count),
            }
        )
    elif non_ortho_max > criteria.non_orthogonal_warn:
        violations.append(
            {
                "check": "non_orthogonality",
                "severity": "warning",
                "limit": criteria.non_orthogonal_warn,
                "value": non_ortho_max,
                "unit": "deg",
                "count": non_ortho_violations,
                "sample": _worst_ids(worst.get("non_orthogonality", []), criteria.worst_count),
            }
        )
    if skew_max > criteria.skewness_fail:
        violations.append(
            {
                "check": "skewness",
                "severity": "error",
                "limit": criteria.skewness_fail,
                "value": skew_max,
                "unit": "-",
                "sample": _worst_ids(worst.get("skewness", []), criteria.worst_count, reverse=True),
            }
        )
    if aspect_max > criteria.aspect_ratio_fail:
        violations.append(
            {
                "check": "aspect_ratio",
                "severity": "error",
                "limit": criteria.aspect_ratio_fail,
                "value": aspect_max,
                "unit": "-",
                "sample": _worst_ids(worst.get("aspect_ratio", []), criteria.worst_count, reverse=True),
            }
        )
    if weight_min < criteria.min_face_weight:
        violations.append(
            {
                "check": "face_weight",
                "severity": "error",
                "limit": criteria.min_face_weight,
                "value": weight_min,
                "unit": "-",
                "sample": _worst_ids(worst.get("face_weight", []), criteria.worst_count),
            }
        )
    if volume_ratio_min < criteria.min_volume_ratio and math.isfinite(volume_ratio_min):
        violations.append(
            {
                "check": "volume_ratio",
                "severity": "warning",
                "limit": criteria.min_volume_ratio,
                "value": volume_ratio_min,
                "unit": "-",
                "sample": _worst_ids(worst.get("volume_ratio", []), criteria.worst_count),
            }
        )
    if twist_min < criteria.min_twist:
        violations.append(
            {
                "check": "face_twist",
                "severity": "warning",
                "limit": criteria.min_twist,
                "value": twist_min,
                "unit": "-",
                "sample": _worst_ids(worst.get("face_twist", []), criteria.worst_count),
            }
        )
    if concavity_max > criteria.max_concavity:
        violations.append(
            {
                "check": "cell_concavity",
                "severity": "error",
                "limit": criteria.max_concavity,
                "value": concavity_max,
                "unit": "deg",
                "sample": [],
            }
        )
    if boundary_openness > criteria.boundary_openness:
        violations.append(
            {
                "check": "boundary_openness",
                "severity": "error",
                "limit": criteria.boundary_openness,
                "value": boundary_openness,
                "unit": "-",
                "sample": [],
            }
        )
    if cell_openness > criteria.cell_openness:
        violations.append(
            {
                "check": "cell_openness",
                "severity": "error",
                "limit": criteria.cell_openness,
                "value": cell_openness,
                "unit": "-",
                "sample": [],
            }
        )
    if hex_sj_min < criteria.scaled_jacobian_warn and hex_sj_cell >= 0:
        violations.append(
            {
                "check": "hex_scaled_jacobian",
                "severity": "warning",
                "limit": criteria.scaled_jacobian_warn,
                "value": hex_sj_min,
                "unit": "-",
                "sample": [hex_sj_cell],
            }
        )

    errors = sum(1 for item in violations if item["severity"] == "error")
    warnings = sum(1 for item in violations if item["severity"] == "warning")
    status = "failed" if errors else ("warning" if warnings else "ok")

    def summarize(values: list[float]) -> dict:
        if not values:
            return {"count": 0}
        array = np.asarray(values, dtype=float)
        return {
            "count": int(len(array)),
            "min": float(array.min()),
            "mean": float(array.mean()),
            "max": float(array.max()),
        }

    cell_quality = {}
    for cell_type, values in sj_by_type.items():
        entry = summarize(values)
        dihedrals = dihedral_by_type.get(cell_type, [])
        if dihedrals:
            entry["dihedral_min"] = float(min(item[0] for item in dihedrals))
            entry["dihedral_max"] = float(max(item[1] for item in dihedrals))
        cell_quality[cell_type] = entry
    for cell_type, dihedrals in dihedral_by_type.items():
        if cell_type in cell_quality or not dihedrals:
            continue
        cell_quality[cell_type] = {
            "count": len(dihedrals),
            "dihedral_min": float(min(item[0] for item in dihedrals)),
            "dihedral_max": float(max(item[1] for item in dihedrals)),
        }

    worst_summary = {
        name: [[int(index), float(value)] for value, index in _sorted(values, reverse=(name in {"skewness", "aspect_ratio"}))[: criteria.worst_count]]
        for name, values in worst.items()
    }

    metrics = {
        "max_non_orthogonality": non_ortho_max,
        "avg_non_orthogonality": non_ortho_avg,
        "non_orthogonality_faces_over_limit": non_ortho_violations,
        "max_skewness": skew_max,
        "min_face_weight": weight_min,
        "min_volume_ratio": None if not math.isfinite(volume_ratio_min) else volume_ratio_min,
        "min_face_twist": twist_min,
        "max_cell_concavity": max(0.0, concavity_max),
        "boundary_openness": boundary_openness,
        "max_cell_openness": cell_openness,
        "max_aspect_ratio": aspect_max,
        "min_cell_volume": float(volumes.min()) if volumes.size else 0.0,
        "total_volume": float(np.abs(volumes).sum()),
        "negative_volumes": len(negative),
        "min_scaled_jacobian": None if sj_cell < 0 else sj_min,
        "min_hex_scaled_jacobian": None if hex_sj_cell < 0 else hex_sj_min,
    }

    return CheckReport(
        status=status,
        pass_check=errors == 0,
        criteria=criteria.as_dict(),
        topology=topology,
        metrics=metrics,
        cell_quality=cell_quality,
        violations=violations,
        worst=worst_summary,
    )


def _count_types(mesh: PolyMesh) -> dict[str, int]:
    counts: dict[str, int] = {}
    for cell in mesh.cells:
        counts[cell.type] = counts.get(cell.type, 0) + 1
    return counts


def _sorted(values: list, reverse: bool = False) -> list:
    return sorted(values, key=lambda item: item[0], reverse=reverse)


def _worst_ids(values: list, count: int, reverse: bool = False) -> list[int]:
    return [int(index) for _, index in _sorted(values, reverse=reverse)[:count]]


def check_case(case_dir: str | Path, criteria: Criteria | None = None) -> dict:
    """对已保存案例逐区域（含共形装配）执行校验，并合并交界面诊断。

    交界面覆盖度无法只靠单区域 polyMesh 得出，因此复用生成阶段写入
    interfaces.json 的几何诊断，保证 check 与 quality.json 的结论一致。
    """
    case = Path(case_dir)
    manifest = json.loads((case / "manifest.json").read_text(encoding="utf-8"))
    stats = manifest.get("stats", {})
    reports: dict[str, dict] = {}
    if stats.get("mode") == "multiregion":
        for name, data in stats.get("regions", {}).items():
            reports[name] = check_mesh(PolyMesh.read_polymesh(case / data["polymesh"]), criteria).as_dict()
        assembly = stats.get("assembly")
        if assembly:
            reports["assembly"] = check_mesh(
                PolyMesh.read_polymesh(case / assembly["polymesh"]), criteria
            ).as_dict()
    else:
        reports["region"] = check_mesh(
            PolyMesh.read_polymesh(case / "constant" / "polyMesh"), criteria
        ).as_dict()

    interfaces: dict[str, dict] = {}
    interfaces_path = case / "interfaces.json"
    if interfaces_path.exists():
        document = json.loads(interfaces_path.read_text(encoding="utf-8"))
        for entry in document.get("interfaces", []):
            diagnostics = entry.get("diagnostics", {})
            interfaces[entry["name"]] = {
                "coverage": diagnostics.get("coverage", 0.0),
                "max_gap": max(
                    diagnostics.get("max_gap_a", 0.0), diagnostics.get("max_gap_b", 0.0)
                ),
                "size_ratio": diagnostics.get("size_ratio", 0.0),
                "motion": entry.get("motion"),
                "resolved_conformity": entry.get("resolved_conformity"),
            }
    return {
        "schema_version": "1.0",
        "pass": all(report["pass"] for report in reports.values())
        and all(item["coverage"] > 0.0 for item in interfaces.values()),
        "regions": reports,
        "interfaces": interfaces,
    }


def format_report(report: CheckReport) -> str:
    data = report.as_dict()
    lines = [
        f"status: {data['status']}",
        f"points={data['topology']['points']} faces={data['topology']['faces']} "
        f"cells={data['topology']['cells']} regions={data['topology']['disconnected_regions']}",
        f"non-orthogonality max={data['metrics']['max_non_orthogonality']:.3f} deg "
        f"avg={data['metrics']['avg_non_orthogonality']:.3f} deg",
        f"skewness max={data['metrics']['max_skewness']:.3f} "
        f"face-weight min={data['metrics']['min_face_weight']:.4f}",
        f"aspect-ratio max={data['metrics']['max_aspect_ratio']:.1f} "
        f"min-volume={data['metrics']['min_cell_volume']:.4g} m^3",
        f"concavity max={data['metrics']['max_cell_concavity']:.3f} deg "
        f"openness boundary={data['metrics']['boundary_openness']:.3g} "
        f"cell={data['metrics']['max_cell_openness']:.3g}",
    ]
    for item in data["violations"]:
        lines.append(
            f"[{item['severity']}] {item['check']}: {item['value']:.6g} "
            f"(limit {item['limit']}, {item.get('unit', '')}) sample={item.get('sample')}"
        )
    return "\n".join(lines)
