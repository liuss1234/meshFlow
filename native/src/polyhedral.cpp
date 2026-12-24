#include "meshflow/polyhedral.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

#include "meshflow/checks.hpp"

namespace meshflow {
namespace {

Vec3 center_of(const PolyMesh& mesh, const Cell& cell) {
  Vec3 center;
  for (int node : cell.nodes) center += mesh.points.at(node);
  return center / static_cast<double>(cell.nodes.size());
}

enum class Verdict { accept, invalid, non_orthogonal };

Verdict candidate(const PolyMesh& mesh, int shared, const std::vector<Vec3>& centers,
                  double cosine_limit, Cell& poly) {
  const auto& common = mesh.faces[shared];
  for (int id : {common.owner, common.neighbour}) {
    const auto& nodes = mesh.cells[id].nodes;
    poly.nodes.insert(poly.nodes.end(), nodes.begin(), nodes.end());
  }
  std::sort(poly.nodes.begin(), poly.nodes.end());
  poly.nodes.erase(std::unique(poly.nodes.begin(), poly.nodes.end()), poly.nodes.end());
  const Vec3 center = center_of(mesh, poly);
  double radius = 0;
  for (int node : poly.nodes) radius = std::max(radius, norm(mesh.points[node] - center));
  const double tolerance = 1e-10 * radius;
  for (int id : {common.owner, common.neighbour}) {
    for (int index : mesh.cell_faces[id]) {
      if (index == shared) continue;
      const Face& face = mesh.faces[index];
      const int other = face.owner == id ? face.neighbour : face.owner;
      if (other == common.owner || other == common.neighbour) return Verdict::invalid;
      auto& nodes = poly.faces.emplace_back(face.nodes);
      if (face.owner != id) std::reverse(nodes.begin(), nodes.end());
      const auto plane = face_geometry(mesh.points, nodes);
      if (!(plane.area > 0) || dot(plane.normal, plane.centroid - center) <= tolerance)
        return Verdict::invalid;
      for (int node : poly.nodes) {
        if (dot(plane.normal, mesh.points[node] - plane.centroid) > tolerance)
          return Verdict::invalid;
      }
      const Vec3 delta = (other < 0 ? plane.centroid : centers.at(other)) - center;
      if (other>=0) {
        const double distance=dot(plane.normal,delta);
        const double proj=dot(plane.normal,plane.centroid-center);
        if (std::min(proj,distance-proj)<Criteria{}.min_face_weight*distance) return Verdict::invalid;
      }
      if (dot(plane.normal, delta) < cosine_limit * norm(delta))
        return Verdict::non_orthogonal;
    }
  }
  return cell_volume(mesh.points, poly) > 0 ? Verdict::accept : Verdict::invalid;
}

}  // namespace

AgglomerationStats agglomerate_cells(PolyMesh& mesh, int max_faces, bool avoid_warnings,
                                     const std::set<int>& protected_cells) {
  if (!mesh.layer_depths.empty()) throw std::invalid_argument("按局部计划加层后不可再次聚合，请在核心网格阶段聚合");
  if (max_faces < 4) throw std::invalid_argument("polyhedral.max_faces must be >= 4");
  if (mesh.cells.size() != mesh.cell_faces.size())
    throw std::invalid_argument("agglomeration requires cell-face connectivity");
  AgglomerationStats stats{mesh.cells.size(), 0, 0, max_faces};
  const double limit = std::cos((avoid_warnings?Criteria{}.non_orthogonal_warn:kGenerationAngleTarget) * std::numbers::pi / 180.0);
  std::vector<Vec3> centers;
  std::vector<bool> used(mesh.cells.size());
  for (const auto& cell : mesh.cells) centers.push_back(center_of(mesh, cell));
  std::vector<Cell> cells;
  // from_cells 已按节点键排序。每次合并同时更新两侧质心，后续合并按最终相邻
  // 质心复核同一内部面；每个原始单元至多合并一次，无需迭代拆回整张网格。
  for (std::size_t i = 0; i < mesh.faces.size(); ++i) {
    const Face& face = mesh.faces[i];
    const int a = face.owner, b = face.neighbour;
    if (b < 0 || used.at(a) || used.at(b)) continue;
    if (protected_cells.contains(a) || protected_cells.contains(b)) continue;
    if (mesh.cells[a].type == "prism" || mesh.cells[b].type == "prism") continue;
    if (mesh.cell_faces[a].size() + mesh.cell_faces[b].size() >
        static_cast<std::size_t>(max_faces) + 2) continue;
    Cell poly;
    const auto result = candidate(mesh, static_cast<int>(i), centers, limit, poly);
    if (result == Verdict::non_orthogonal) ++stats.rejected_non_orthogonal;
    if (result != Verdict::accept) continue;
    centers[a] = centers[b] = center_of(mesh, poly);
    used[a] = used[b] = true;
    cells.push_back(std::move(poly));
  }
  stats.merged_pairs = cells.size();
  if (stats.merged_pairs) {
    cells.reserve(mesh.cells.size() - stats.merged_pairs);
    for (std::size_t i = 0; i < mesh.cells.size(); ++i)
      if (!used[i]) cells.push_back(mesh.cells[i]);
    mesh = from_cells(mesh.points, cells, mesh.boundary_lookup, mesh.patch_types);
  }
  return stats;
}

}  // namespace meshflow
