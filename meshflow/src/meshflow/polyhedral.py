"""多面体单元生成：单元合并（agglomerate）与节点对偶（native）两种策略。

agglomerate：两个共享同一个内部面的单元，只有在合并后仍是凸多面体、且
面数不超过 max_faces 时才合并，墙面、棱柱层和边界面保持原样。

native：把纯四面体核心转换成节点中心的对偶网格，即每个原始节点变成一个
多面体单元、每个四面体中心成为对偶节点，等价于 Fluent Meshing 的
"Convert to Polyhedral"（OpenFOAM 中对应 polyDualMesh）。对偶单元的面由
环绕原始棱的四面体中心构成，边界面按中位（median）细分保留原始 patch。
"""

from __future__ import annotations

import math

import numpy as np

from .polymesh import (
    POLY,
    TET,
    Cell,
    PolyMesh,
    _cell_centroid,
    _cell_volume,
    face_geometry,
    orient_face,
)

# 合并后单元面法向与中心连线夹角不得低于该值，否则交界面非正交度会超过
# primitiveMesh::nonOrthThreshold_（70°），求解器稳定性变差。
MAX_NON_ORTHOGONALITY = 70.0


class PolyhedralError(ValueError):
    """多面体转换无法完成时抛出，消息里包含可操作的修复建议。"""


def _cosine(normal: np.ndarray, vector: np.ndarray) -> float:
    length = float(np.linalg.norm(vector))
    if length <= 0.0:
        return 1.0
    return abs(float(np.dot(normal, vector))) / length


def _is_convex(points: np.ndarray, cell: Cell) -> bool:
    centroid = _cell_centroid(points, cell)
    faces = [orient_face(points, face, centroid) for face in cell.local_faces()]
    for face in faces:
        fcentroid, normal, area = face_geometry(points, face)
        if area <= 0.0:
            return False
        face_set = set(face)
        for node in set(cell.nodes) - face_set:
            if float(np.dot(normal, points[node] - fcentroid)) > 1e-10:
                return False
    return True


def _preserves_orthogonality(
    points: np.ndarray,
    poly: Cell,
    face_map: dict[tuple[int, ...], list[int]],
    centroids: np.ndarray,
    merged: tuple[int, int],
) -> bool:
    """合并后每个面的法向与中心连线夹角都要在阈值内，否则拒绝这次合并。"""
    centroid = _cell_centroid(points, poly)
    limit = math.cos(math.radians(MAX_NON_ORTHOGONALITY))
    for face in poly.local_faces():
        fcentroid, normal, area = face_geometry(points, face)
        if area <= 0.0:
            return False
        others = [cell for cell in face_map.get(tuple(sorted(face)), ()) if cell not in merged]
        anchor = centroids[others[0]] if others else fcentroid
        if _cosine(normal, anchor - centroid) < limit:
            return False
    return True


def _non_orthogonal_cells(mesh: PolyMesh, limit: float) -> set[int]:
    """返回内部面非正交度超过阈值的单元集合。"""
    centroids = mesh.cell_centroids()
    cos_limit = math.cos(math.radians(limit))
    bad: set[int] = set()
    for face_index, face in enumerate(mesh.face_nodes):
        neighbour = int(mesh.face_neighbour[face_index])
        if neighbour < 0:
            continue
        owner = int(mesh.face_owner[face_index])
        _, normal, area = face_geometry(mesh.points, face)
        if area <= 0.0:
            continue
        if _cosine(normal, centroids[neighbour] - centroids[owner]) < cos_limit:
            bad.add(owner)
            bad.add(neighbour)
    return bad


def agglomerate_cells(mesh: PolyMesh, max_faces: int = 16) -> tuple[PolyMesh, dict]:
    """把任意相邻单元两两合并成多面体，返回新网格与统计。"""
    cells = mesh.cells
    if not cells:
        return mesh, {"merged_pairs": 0, "polyhedra": 0, "reason": "no cells"}

    face_map: dict[tuple[int, ...], list[int]] = {}
    for cell_index, cell in enumerate(cells):
        for face in cell.local_faces():
            face_map.setdefault(tuple(sorted(face)), []).append(cell_index)
    centroids = np.asarray([_cell_centroid(mesh.points, cell) for cell in cells], dtype=float)

    used: set[int] = set()
    merged_cells: list[Cell] = []
    sources: list[tuple[int, int]] = []
    rejected = 0
    for key in sorted(face_map):
        incident = face_map[key]
        if len(incident) != 2:
            continue
        a, b = incident
        if a in used or b in used:
            continue
        ca, cb = cells[a], cells[b]

        faces = [face for face in ca.local_faces() if tuple(sorted(face)) != key]
        faces += [face for face in cb.local_faces() if tuple(sorted(face)) != key]
        if len(faces) > max_faces:
            continue

        poly = Cell(POLY, sorted(set(ca.nodes) | set(cb.nodes)), faces)
        if _cell_volume(mesh.points, poly) <= 0.0:
            continue
        if not _is_convex(mesh.points, poly):
            continue
        if not _preserves_orthogonality(mesh.points, poly, face_map, centroids, (a, b)):
            rejected += 1
            continue

        used.add(a)
        used.add(b)
        merged_cells.append(poly)
        sources.append((a, b))

    if not merged_cells:
        return mesh, {
            "merged_pairs": 0,
            "polyhedra": 0,
            "cells_before": len(cells),
            "max_faces": max_faces,
            "rejected_non_orthogonal": rejected,
        }

    def build(polys: list[Cell], occupied: set[int]) -> PolyMesh:
        new_cells = list(polys)
        new_cells += [cell for index, cell in enumerate(cells) if index not in occupied]
        return PolyMesh.from_cells(
            points=mesh.points,
            cells=new_cells,
            boundary_lookup=mesh.boundary_lookup,
            patch_types=mesh.patch_types,
        )

    # 局部预判无法覆盖相邻单元被合并后中心移动的影响，这里对结果做全局复核：
    # 仍超出阈值的多面体拆回原始单元，保证交付网格的非正交度不因转多面体而恶化。
    new_mesh = build(merged_cells, used)
    reverted = 0
    for _ in range(5):
        offenders = _non_orthogonal_cells(new_mesh, MAX_NON_ORTHOGONALITY)
        revert = {index for index in offenders if index < len(merged_cells)}
        if not revert:
            break
        kept_cells: list[Cell] = []
        kept_sources: list[tuple[int, int]] = []
        for index, (poly, source) in enumerate(zip(merged_cells, sources)):
            if index in revert:
                used.discard(source[0])
                used.discard(source[1])
                reverted += 1
            else:
                kept_cells.append(poly)
                kept_sources.append(source)
        merged_cells, sources = kept_cells, kept_sources
        if not merged_cells:
            return mesh, {
                "merged_pairs": 0,
                "polyhedra": 0,
                "cells_before": len(cells),
                "max_faces": max_faces,
                "rejected_non_orthogonal": rejected,
                "reverted_non_orthogonal": reverted,
            }
        new_mesh = build(merged_cells, used)

    stats = {
        "merged_pairs": len(merged_cells),
        "polyhedra": sum(1 for cell in new_mesh.cells if cell.type == POLY),
        "cells_before": len(cells),
        "cells_after": len(new_mesh.cells),
        "max_faces": max_faces,
        "rejected_non_orthogonal": rejected,
        "reverted_non_orthogonal": reverted,
    }
    return new_mesh, stats


def _interior_facet(
    edge: tuple[int, int],
    start_face: tuple[int, ...],
    edge_faces: set[tuple[int, ...]],
    face_cells: dict[tuple[int, ...], list[int]],
    cell_point: list[int],
    face_point: dict[tuple[int, ...], int],
) -> list[int]:
    """环绕内部棱的四面体中心构成对偶面，返回节点索引环。"""
    tets = [face_cells[start_face][0]]
    between: list[tuple[int, ...]] = []
    entered = start_face
    limit = len(edge_faces) + 2
    for _ in range(limit):
        current = tets[-1]
        candidates = [key for key in edge_faces if key != entered and current in face_cells[key]]
        if len(candidates) != 1:
            raise PolyhedralError(f"edge {edge} is not manifold: {len(candidates)} incident faces inside one tetrahedron")
        key = candidates[0]
        neighbours = [other for other in face_cells[key] if other != current]
        if not neighbours:
            raise PolyhedralError(f"edge {edge} touches the boundary but was treated as interior")
        between.append(key)
        entered = key
        if neighbours[0] == tets[0]:
            break
        tets.append(neighbours[0])
    else:
        raise PolyhedralError(f"edge {edge} does not close around the dual facet")

    polygon: list[int] = []
    for index, tet in enumerate(tets):
        polygon.append(cell_point[tet])
        polygon.append(face_point[between[index]])
    return polygon


def _boundary_facet(
    edge: tuple[int, int],
    start_face: tuple[int, ...],
    edge_faces: set[tuple[int, ...]],
    face_cells: dict[tuple[int, ...], list[int]],
    cell_point: list[int],
    face_point: dict[tuple[int, ...], int],
    midpoint: int,
) -> list[int]:
    """边界棱上的对偶面是开放扇形，用棱中点和两个边界面中心封口。"""
    polygon = [face_point[start_face]]
    tet = face_cells[start_face][0]
    entered = start_face
    limit = len(edge_faces) + 2
    for _ in range(limit):
        polygon.append(cell_point[tet])
        candidates = [key for key in edge_faces if key != entered and tet in face_cells[key]]
        if len(candidates) != 1:
            raise PolyhedralError(f"edge {edge} is not manifold around the boundary dual facet")
        key = candidates[0]
        polygon.append(face_point[key])
        neighbours = [other for other in face_cells[key] if other != tet]
        if not neighbours:
            polygon.append(midpoint)
            return polygon
        tet = neighbours[0]
        entered = key
    raise PolyhedralError(f"edge {edge} does not reach the second boundary face")


def dual_to_polyhedra(mesh: PolyMesh) -> tuple[PolyMesh, dict]:
    """把纯四面体网格转换成节点中心的对偶多面体网格。

    每个原始节点生成一个多面体单元，每个四面体中心成为对偶节点；对偶面由环绕
    原始棱的四面体中心与面心组成，边界面沿中位细分保留原 patch 名称。

    只接受纯四面体核心：棱柱/六面体的中位对偶面在薄层区域容易扭曲，会产生
    负体积或非闭合单元，因此这里直接拒绝，由调用方改用 agglomerate 策略。
    """
    cells = mesh.cells
    if not cells:
        raise PolyhedralError("native polyhedral conversion needs at least one volume cell")
    other = sorted({cell.type for cell in cells if cell.type != TET})
    if other:
        raise PolyhedralError(
            "native polyhedral conversion requires an all-tetrahedra core, got "
            + ", ".join(other)
            + "; disable boundary layers or use the agglomerate strategy"
        )

    points = np.asarray(mesh.points, dtype=float)
    face_key = [tuple(sorted(face)) for face in mesh.face_nodes]

    patches: dict[tuple[int, ...], str] = {}
    for patch in mesh.patches:
        for index in range(patch.start, patch.start + patch.n_faces):
            patches[face_key[index]] = patch.name

    face_cells: dict[tuple[int, ...], list[int]] = {}
    for index, key in enumerate(face_key):
        incident = [int(mesh.face_owner[index])]
        neighbour = int(mesh.face_neighbour[index])
        if neighbour >= 0:
            incident.append(neighbour)
        face_cells[key] = incident

    new_points: list[np.ndarray] = [np.asarray(point, dtype=float) for point in points]

    def add_point(value) -> int:
        new_points.append(np.asarray(value, dtype=float))
        return len(new_points) - 1

    cell_point = [add_point(points[cell.nodes].mean(axis=0)) for cell in cells]
    face_point = {key: add_point(points[np.asarray(list(key))].mean(axis=0)) for key in face_key}

    edge_faces: dict[tuple[int, int], set[tuple[int, ...]]] = {}
    for cell in cells:
        for face in cell.local_faces():
            key = tuple(sorted(face))
            # 边界面的多边形可能是四边形，必须遍历全部节点，否则会漏掉闭合棱。
            for position in range(len(face)):
                a = face[position]
                b = face[(position + 1) % len(face)]
                edge_faces.setdefault((min(a, b), max(a, b)), set()).add(key)

    edge_midpoint: dict[tuple[int, int], int] = {}

    def midpoint_of(edge: tuple[int, int]) -> int:
        index = edge_midpoint.get(edge)
        if index is None:
            index = add_point(points[list(edge)].mean(axis=0))
            edge_midpoint[edge] = index
        return index

    facets: dict[tuple[int, int], list[int]] = {}
    for edge, faces in edge_faces.items():
        boundary_faces = [key for key in faces if key in patches]
        if len(boundary_faces) > 2:
            raise PolyhedralError(f"edge {edge} has {len(boundary_faces)} boundary faces; the surface is not manifold")
        if len(boundary_faces) == 1:
            raise PolyhedralError(f"edge {edge} has a single boundary face; dual conversion needs a closed surface")
        if len(boundary_faces) == 2:
            facets[edge] = _boundary_facet(
                edge,
                boundary_faces[0],
                faces,
                face_cells,
                cell_point,
                face_point,
                midpoint_of(edge),
            )
        else:
            facets[edge] = _interior_facet(edge, next(iter(faces)), faces, face_cells, cell_point, face_point)

    boundary_quads: list[tuple[int, list[int]]] = []
    boundary_lookup: dict[tuple[int, ...], str] = {}
    for key, patch_name in patches.items():
        nodes = list(key)
        count = len(nodes)
        centroid_index = face_point[key]
        for position in range(count):
            node = nodes[position]
            forward = nodes[(position + 1) % count]
            backward = nodes[(position - 1) % count]
            quad = [
                node,
                midpoint_of((min(node, forward), max(node, forward))),
                centroid_index,
                midpoint_of((min(node, backward), max(node, backward))),
            ]
            boundary_quads.append((node, quad))
            boundary_lookup[tuple(sorted(quad))] = patch_name

    cell_faces: dict[int, list[list[int]]] = {}
    for (a, b), polygon in facets.items():
        cell_faces.setdefault(a, []).append(polygon)
        cell_faces.setdefault(b, []).append(polygon)
    for node, quad in boundary_quads:
        cell_faces.setdefault(node, []).append(quad)

    dual_cells: list[Cell] = []
    for node in sorted(cell_faces):
        faces = cell_faces[node]
        dual_cells.append(Cell(POLY, sorted({index for face in faces for index in face}), faces))

    new_mesh = PolyMesh.from_cells(
        points=np.asarray(new_points, dtype=float),
        cells=dual_cells,
        boundary_lookup=boundary_lookup,
        patch_types=mesh.patch_types,
    )
    stats = {
        "strategy": "native",
        "polyhedra": len(dual_cells),
        "cells_before": len(cells),
        "points_before": len(mesh.points),
        "faces_before": mesh.n_faces,
        "dual_points": len(new_points),
    }
    return new_mesh, stats
