#pragma once
#include "meshflow/mesh.hpp"
#include <algorithm>
#include <set>
#include <stdexcept>

namespace meshflow {
// polyMesh 读回的节点顺序只是首次出现顺序。由朝外底面及侧棱重建标准连接表。
inline std::vector<int> ordered_nodes(const Cell& cell) {
  if (cell.faces.empty()) return cell.nodes;
  const bool apex = cell.type == "tet" || cell.type == "pyramid";
  const std::size_t n = cell.type == "tet" || cell.type == "prism" ? 3 : 4;
  const auto base = std::find_if(cell.faces.begin(), cell.faces.end(),
                                 [n](const auto& f) { return f.size() == n; });
  if (base == cell.faces.end() || cell.nodes.size() != (apex ? n + 1 : 2 * n))
    throw std::runtime_error("invalid " + cell.type + " connectivity");
  // Explicit local faces already use the cell's own outward winding.
  std::vector<int> nodes(base->rbegin(),base->rend());
  auto on_base = [&](int node) { return std::find(base->begin(), base->end(), node) != base->end(); };
  std::set<int> seen(nodes.begin(), nodes.end());
  for (std::size_t i = 0; i < (apex ? 1 : n); ++i) {
    int opposite = -1;
    for (const auto& face : cell.faces) {
      for (std::size_t j = 0; j < face.size(); ++j) {
        if (face[j] != nodes[i]) continue;
        for (int other : {face[(j + 1) % face.size()], face[(j + face.size() - 1) % face.size()]}) {
          if (!on_base(other)) opposite = other;
        }
      }
    }
    if (opposite < 0 || !seen.insert(opposite).second) throw std::runtime_error("invalid side edge");
    nodes.push_back(opposite);
  }
  return nodes;
}

} // namespace meshflow
