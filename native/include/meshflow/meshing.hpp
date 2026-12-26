// 体网格生成：OCCT 形状经 gmsh 生成四面体/棱柱，并回写为 polyMesh 结构。
#pragma once

#include <stdexcept>
#include <map>
#include <set>
#include <string>
#include <vector>

#include "meshflow/geometry.hpp"
#include "meshflow/polymesh.hpp"
#include "meshflow/polyhedral.hpp"
#include "meshflow/recipe.hpp"

namespace meshflow {

struct LayerCollision : std::invalid_argument {
  std::vector<std::string> walls;
  LayerCollision(const std::string& message,std::vector<std::string> names)
    : std::invalid_argument(message),walls(std::move(names)) {}
};

struct PrismStats {
  double requested_thickness_m=0, actual_growth=1, requested_growth=1;
  double gap_m=0, remaining_gap_m=0;
  int fronts=0;
  bool compressed=false, curved=false;
  std::vector<std::string> limiting_walls;
  std::vector<std::string> walls;
  std::vector<double> heights_m;  // 自由曲面为请求值；其余为实际层厚（变厚度扫掠取最窄处）
  double thickness_m = 0;
  // For a variable profile, heights_m describes the tightest clearance.
  bool local_profile=false;
  double max_thickness_m=0, max_growth=0, max_thickness_slope=0;
  std::map<std::string,std::size_t> adjusted_columns;
  std::size_t columns = 0, bare_facets = 0, transition_polyhedra = 0;
  bool freeform=false;
  std::size_t polygon_columns=0, polygon_cells=0, collar_exchanges=0;
  std::size_t wedge_count=0, transition_tets=0, transition_pyramids=0, reduced_columns=0;
  std::map<int,int> depth_histogram;
  double minimum_total_m=0, minimum_growth=0, gap_factor=0;
  int min_layers=1;
  std::size_t count() const { return freeform?wedge_count:columns*heights_m.size(); }
};

// CAD or tessellated front gap check used before committing the layer task. Generation also
// validates actual facets, corner motion, signed wedges and shared faces.
PrismStats preview_layers(const GeometryModel&,const std::set<std::string>&,const BoundaryLayer&,
                          const TessellatedGeometry* surface=nullptr);

// 按 CAD 单位指定层高，在以米为单位的核心网格上构造共形三棱柱。
PrismStats insert_prisms(PolyMesh& core, const std::set<std::string>& walls,
                         const BoundaryLayer& layer, double unit_m);

struct GradingStats {
  FvGuardStats fv_guard;
  double slope=0;
  std::size_t refitted_caps=0, cap_inserts=0;
  std::size_t crest_splits=0, repartitions=0, adaptive_caps=0;
  std::size_t joined_columns=0, core_cancellations=0, angular_moves=0;
  std::size_t trial_sites=0, dual_moves=0, from_scaffold=0, vetoed=0;
};

struct MeshResult {
  PolyMesh mesh;  // 节点坐标已换算为米
  std::map<std::string, long long> groups;
  std::vector<std::string> warnings;
  std::string algorithm = "netgen";
  std::string backend_json;  // production trace for the current region
  double global_size = 0.0;
  double min_size = 0.0;
  bool boundary_layer = false;
  // 空：常规棱柱层或纯多面体；dualized-polyhedra：gmsh 实验模式输出纯多面体。
  std::string layer_mode;
  std::optional<PrismStats> prisms;
  std::string sweep_strategy; // empty for tetrahedral and dual cores
  std::optional<GradingStats> grading;
  std::size_t dual_input_cells = 0;
  std::size_t dual_seeds = 0, rejected_seeds = 0;
  std::size_t moved_interior_points=0, quality_merges=0;
  std::optional<AgglomerationStats> agglomeration;
};

// 把命名选择解析为 CAD 面 id，规则与 Python resolve_selection 一致。
std::vector<int> resolve_selection(const GeometryModel& model, const Selection& selection);
std::map<std::string, std::vector<int>> resolve_selections(const GeometryModel& model,
                                                           const Recipe& recipe);

// 与体网格共用 gmsh 导入、局部尺寸和 CAD 映射，坐标仍是 CAD 单位。
TessellatedGeometry generate_surface_mesh(const GeometryModel& model, const Recipe& recipe);

// 单区域体网格生成。resolved 为选择名 -> CAD 面 id。
MeshResult generate_mesh(const GeometryModel& model, const Recipe& recipe,
                         const std::map<std::string, std::vector<int>>& resolved);

}  // namespace meshflow
