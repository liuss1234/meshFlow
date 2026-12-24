// 表面三角网格连通性与质量诊断（参考 Fluent Meshing Diagnostics 口径）。
#pragma once

#include <array>
#include <vector>

#include "meshflow/geometry.hpp"

namespace meshflow {

struct SurfaceDiagnostics {
  long long vertices = 0;
  long long triangles = 0;
  long long free_edges = 0;             // 仅被 1 个三角形共享的开放边
  long long multi_edges = 0;            // 被 3 个及以上三角形共享的多重边
  long long degenerate_triangles = 0;   // 零面积/重复节点/非法索引三角形
  long long duplicate_triangles = 0;    // 顶点集合重复的三角形
  bool watertight = false;              // 封闭流形且无退化/重复三角形
  // 供 GUI 高亮与定位使用
  std::vector<std::array<int, 2>> free_edge_nodes;
  std::vector<std::array<int, 2>> multi_edge_nodes;
  std::vector<int> degenerate_faces;
  std::vector<int> duplicate_faces;
};

SurfaceDiagnostics diagnose_surface(const TessellatedGeometry& surface);

}  // namespace meshflow
