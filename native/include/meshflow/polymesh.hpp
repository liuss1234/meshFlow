// polyMesh 读写：字段顺序与 OpenFOAM 一致，保证与 Python 版产物可互相校验。
#pragma once

#include <filesystem>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "meshflow/mesh.hpp"

namespace meshflow {

// Derived from actual face loops on build_cells, not stored cell labels.
struct PolygonStack {
  std::vector<int> cells, bases, caps; // one base per level; one polygonal cap or a disk of triangular contacts
};

struct PolyMesh {
  std::vector<Vec3> points;
  std::vector<Face> faces;
  std::vector<Cell> cells;
  std::vector<Patch> patches;
  std::vector<std::vector<int>> cell_faces;
  // 边界面的排序节点键 -> patch 名；patch 名 -> (patch_type, bc_type)。
  // 生成侧用于重命名交界面 patch，读回时由 patches 重建。
  std::map<std::vector<int>, std::string> boundary_lookup;
  std::map<std::string, std::pair<std::string, std::string>> patch_types;
  // Optional, tied to the final face/cell numbering (meshflowLayers sidecar).
  int requested_layers=0;
  std::map<int,int> layer_depths; // boundary face -> planned layers
  std::set<int> transition_cells;
  std::map<int,PolygonStack> polygon_stacks;
  std::set<int> polygon_layer_cells;
  bool is_layer(int id) const { return cells.at(id).type=="prism" || polygon_layer_cells.contains(id); }
};


// Zero-based boundary face, opposing cell's cube-root volume [m], actual
// overlap area [m^2]. One boundary face can have multiple contacts.
struct SizeContact { int face; double length, area; };
std::size_t match_boundary_sizes(PolyMesh&,int max_faces,const std::vector<SizeContact>&);

// Canonical upper-triangular ordering before assigning exported face IDs.
void order_internal_faces(PolyMesh& mesh);

// 写入 constant/polyMesh 下的 points/faces/owner/neighbour/boundary。
void write_polymesh(const PolyMesh& mesh, const std::filesystem::path& directory);

// 读取 polyMesh 目录，缺少可选文件时保持为空。
PolyMesh read_polymesh(const std::filesystem::path& directory);

// 按 owner/neighbour 反推单元列表（polyMesh 文件本身不保存单元表）。
void build_cells(PolyMesh& mesh);
// Re-trace and validate v3 columns after changing face IDs without re-inferring cell types.
void rebuild_layer_columns(PolyMesh& mesh);

// 由单元表构建完整网格：内部面在前、边界按 patch 名聚合成连续段。
// boundary_lookup 的键是排序后的节点索引，patch_types 映射 name -> (type, bc)。
PolyMesh from_cells(
    const std::vector<Vec3>& points, const std::vector<Cell>& cells,
    const std::map<std::vector<int>, std::string>& boundary_lookup = {},
    const std::map<std::string, std::pair<std::string, std::string>>& patch_types = {});

}  // namespace meshflow
