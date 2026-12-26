// 网格质量校验：判据与阈值取自公开来源，与 Python checks.py 保持一致。
//
// 1. 非正交角：OpenFOAM 定义（相邻单元中心连线与公共面法向夹角），
//    超过 65° 告警；按项目验收标准，严格大于 90° 才因非正交角失败。
// 2. 偏斜度：面积形心偏移 / 该方向的面支撑半径（含内面与边界），阈值 4。
// 3. 长宽比：单元最长边 / 最短边，阈值 1000（aspectThreshold_）。
// 4. 面权重：法向投影比 min(w, 1-w)，下限 0.05（snappy minFaceWeight）。
// 5. 体积/体积比/扭转/凹性/开口度：minVol 1e-13、minVolRatio 0.01、
//    minTwist 0.02、maxConcave 80°、closedThreshold_ 1e-6。
// 6. 带符号局部缩放雅可比：三边单位向量的三重积，非正失败；六面体告警阈值 0.5。
#pragma once

#include <array>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "meshflow/polymesh.hpp"

namespace meshflow {

// Generation should still aim lower than the acceptance ceiling.
inline constexpr double kGenerationAngleTarget = 70.0;

struct Criteria {
  double non_orthogonal_warn = 65.0;
  double non_orthogonal_fail = 90.0;
  double skewness_fail = 4.0;
  double aspect_ratio_fail = 1000.0;
  double min_volume = 1e-13;
  double min_face_weight = 0.05;
  double min_volume_ratio = 0.01;
  double min_twist = 0.02;
  double max_concavity = 80.0;
  double boundary_openness = 1e-6;
  double cell_openness = 1e-6;
  double duplicate_tolerance = 1e-9;
  double scaled_jacobian_warn = 0.5;
  int worst_count = 5;
};

// 从 JSON 读取阈值；未知键与 Python 端一样报错。
Criteria load_criteria(const std::string& json_text);
// gmsh BoundaryLayer → DualMesh 实验路径的近壁薄多面体判据：
// 保持体积/拓扑/90° 非正交硬失败，关闭对凹多边形面不适用的面扭转告警，
// 非正交告警线取生成目标 70°，长宽比上限放宽到 1e5。
Criteria dualized_layer_criteria();

struct Violation {
  std::string check;
  std::string severity;  // error | warning
  double limit = 0.0;
  double value = 0.0;
  std::string unit;
  int count = -1;  // <0 表示不输出 count 字段
  std::vector<int> sample;
};

// Conventional wedge: 0,1,2 point towards cap 3,4,5 in right-hand order.
double prism_scaled_jacobian(const std::array<Vec3,6>& nodes);

struct WallLayers {
  bool target_known=false;
  int layers=0, columns=0, complete_columns=0;
  bool variable=false;
  int planned_columns=0, reduced_columns=0;
  double planned_area_m2=0, terminated_area_m2=0;
  int terminated_facets=0;
  std::vector<int> terminated_faces;
  std::map<int,int> depth_histogram;
  std::vector<int> reduced_faces;
  double area_m2=0, complete_area_m2=0;
  std::array<double,3> first_height_m{}, center_distance_m{}; // P05/50/95
  // Normal distance of the core volume centre to the shared cap, divided
  // by that of the last prism. Summarize only interfaces reached by a stack.
  std::array<double,3> transition_ratio{};
  int transition_samples=0, worst_transition_face=-1;
  double max_transition_ratio=0;
  std::vector<int> missing_faces;
};

struct MetricSummary {
  long long cell_count=0, sj_sample_count=0;
  long long count = 0;
  double min = 0.0;
  double mean = 0.0;
  double max = 0.0;
  bool has_dihedral = false;
  double dihedral_min = 0.0;
  double dihedral_max = 0.0;
};

struct TopologySummary {
  long long points = 0;
  long long faces = 0;
  long long internal_faces = 0;
  long long boundary_faces = 0;
  long long cells = 0;
  std::map<std::string, long long> cell_types;
  long long duplicate_points = 0;
  long long degenerate_faces = 0;
  long long non_closed_cells = 0;
  long long max_edge_faces = 0;
  long long boundary_edges = 0;
  long long disconnected_regions = 0;
  long long orientation_errors = 0;
  long long winding_conflict_cells = 0;
};

struct Metrics {
  double max_non_orthogonality = 0.0;
  double avg_non_orthogonality = 0.0;
  long long non_orthogonality_faces_over_limit = 0;
  // Fluent 风格正交质量 Orthogonal Quality（0..1 最佳，负值表示凹单元/面不可见）。
  double min_orthogonal_quality = 1.0;
  double avg_orthogonal_quality = 1.0;
  // STAR-CCM+ 风格面翘曲角 2 atan(d / sqrt(Area))：所有多边形面的平面度统计。
  double avg_face_warp_deg = 0.0, p95_face_warp_deg = 0.0, max_face_warp_deg = 0.0;
  long long warp_faces_over_20_deg = 0, warp_faces_over_50_deg = 0;
  long long low_weight_faces=0, skew_faces_over_limit=0;
  double max_skewness = 0.0, avg_skewness = 0.0;
  double min_face_weight = 1.0;
  double min_volume_ratio = 1.0;
  bool has_volume_ratio = false;
  double min_face_twist = 1.0;
  double max_cell_concavity = 0.0;
  double boundary_openness = 0.0;
  double max_cell_openness = 0.0;
  double max_aspect_ratio = 0.0;
  double min_cell_volume = 0.0, max_cell_volume = 0.0;
  double total_volume = 0.0;
  long long negative_volumes = 0;
  double min_scaled_jacobian = 0.0;
  bool has_scaled_jacobian = false;
  double min_hex_scaled_jacobian = 0.0;
  bool has_hex_scaled_jacobian = false;
};

struct CheckReport {
  std::string status = "ok";  // ok | warning | failed
  bool pass = true;
  // 空：常规检查；dualized-polyhedra：gmsh BoundaryLayer → DualMesh 实验路径。
  std::string layer_mode;
  std::string fv_diagnostics; // populated only by the final FV gate
  Criteria criteria;
  TopologySummary topology;
  Metrics metrics;
  std::map<std::string, MetricSummary> cell_quality;
  std::map<std::string, WallLayers> wall_layers;
  std::vector<Violation> violations;
  // 指标名 -> [(值, 面/单元索引)]，按严重程度排序后截断到 worst_count。
  std::map<std::string, std::vector<std::pair<double, int>>> worst;

  std::string to_json() const;
  std::string format_text() const;
};

// Evaluate the same final cell-centre support and interior stencil gate
// for generation, explicit CLI checks and the interactive zone inspector.
CheckReport product_report(const PolyMesh& mesh, CheckReport native);

CheckReport check_mesh(const PolyMesh& mesh, const Criteria& criteria = Criteria{},
                       int target_layers=0,const std::vector<std::string>& walls={});

}  // namespace meshflow
