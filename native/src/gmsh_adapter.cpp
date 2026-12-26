#include "gmsh_adapter.hpp"
#include "round.hpp"
#include "spatial_grid.hpp"
#include "meshflow/parallel.hpp"
#include "meshflow/providers.hpp"
#include <fstream>
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <limits>
#include <numbers>
#include <optional>
#include <set>
#include <stdexcept>
#include <unordered_map>

#include <gmsh.h>

namespace meshflow {
namespace {

double model_diagonal(const GeometryModel& model) {
  const std::array<double, 6> box = model.bbox();
  const double dx = box[3] - box[0];
  const double dy = box[4] - box[1];
  const double dz = box[5] - box[2];
  return std::sqrt(dx * dx + dy * dy + dz * dz);
}

class GmshSession {
 public:
  GmshSession() {
    gmsh::initialize();
    gmsh::option::setNumber("General.Terminal", 0);
    gmsh::option::setNumber("General.Verbosity", 1);
    // 应用工具栏“并行核心数”设置到 Gmsh 的面/体并行网格算法。
    const int threads = parallel_threads();
    gmsh::option::setNumber("General.NumThreads", threads);
    gmsh::option::setNumber("Mesh.MaxNumThreads1D", threads);
    gmsh::option::setNumber("Mesh.MaxNumThreads2D", threads);
    gmsh::option::setNumber("Mesh.MaxNumThreads3D", threads);
  }
  ~GmshSession() {
    try {
      gmsh::finalize();
    } catch (...) {
    }
  }
  GmshSession(const GmshSession&) = delete;
  GmshSession& operator=(const GmshSession&) = delete;
};

std::filesystem::path temporary_brep_path() {
  static std::atomic<unsigned long long> counter{0};
  const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
  const unsigned long long index = counter.fetch_add(1);
  return std::filesystem::temp_directory_path() /
         ("meshflow_mesh_" + std::to_string(stamp) + "_" + std::to_string(index) + ".brep");
}

struct TemporaryFile {
  std::filesystem::path path;
  ~TemporaryFile() {
    std::error_code error;
    std::filesystem::remove(path, error);
  }
};

// gmsh 的面实体与 OCCT 面按质心+面积匹配，得到 gmsh 面标签 -> CAD 面 id。
std::map<int, int> match_surfaces(const GeometryModel& model) {
  std::vector<std::pair<int, int>> entities;
  gmsh::model::getEntities(entities, 2);
  std::map<int, int> mapping;
  const double diagonal = std::max(model_diagonal(model), 1e-12);
  // 面质心网格索引：大型模型的每个 gmsh 面实体只查附近网格桶，
  // 终止条件由“桶外质心距离下界 >= 当前最优得分”严格保证，找不到时回退全扫。
  const double cell_size = std::max(diagonal / 64.0, 1e-12);
  auto finite = [](const Vec3& point) {
    return std::isfinite(point.x) && std::isfinite(point.y) && std::isfinite(point.z);
  };
  auto face_key = [cell_size](const Vec3& point) {
    return detail::GridKey{std::llround(point.x / cell_size),
                           std::llround(point.y / cell_size),
                           std::llround(point.z / cell_size)};
  };
  std::unordered_map<detail::GridKey, std::vector<int>, detail::GridKeyHash> grid;
  grid.reserve(model.faces.size() * 2 + 1);
  for (std::size_t index = 0; index < model.faces.size(); ++index) {
    const Vec3& centroid = model.faces[index].centroid;
    if (finite(centroid)) grid[face_key(centroid)].push_back(static_cast<int>(index));
  }
  for (const auto& [dim, tag] : entities) {
    double mass = 0.0;
    double cx = 0.0;
    double cy = 0.0;
    double cz = 0.0;
    try {
      gmsh::model::occ::getMass(dim, tag, mass);
      gmsh::model::occ::getCenterOfMass(dim, tag, cx, cy, cz);
    } catch (const std::exception&) {
      continue;
    }
    const Vec3 target{cx, cy, cz};
    double best_score = std::numeric_limits<double>::max();
    int best_id = -1;
    auto consider = [&](int index) {
      const FaceRecord& face = model.faces[static_cast<std::size_t>(index)];
      // Coaxial cylinders have identical centroids; include area in the score.
      const double score =
          norm(Vec3{face.centroid.x - target.x, face.centroid.y - target.y,
                    face.centroid.z - target.z}) +
          diagonal * std::abs(face.area - mass) / std::max({face.area, mass, 1e-30});
      if (best_id < 0 || score < best_score || (score == best_score && face.id < best_id)) {
        best_score = score;
        best_id = face.id;
      }
    };
    if (finite(target) && !model.faces.empty()) {
      const detail::GridKey center = face_key(target);
      bool complete = false;
      constexpr int kMaxRing = 4;
      for (int ring = 0; ring <= kMaxRing && !complete; ++ring) {
        if (ring == 0) {
          const auto bucket = grid.find(center);
          if (bucket != grid.end()) {
            for (int index : bucket->second) consider(index);
          }
          continue;
        }
        for (int dx = -ring; dx <= ring; ++dx) {
          for (int dy = -ring; dy <= ring; ++dy) {
            for (int dz = -ring; dz <= ring; ++dz) {
              if (std::max({std::abs(dx), std::abs(dy), std::abs(dz)}) != ring) continue;
              const auto bucket =
                  grid.find(detail::GridKey{center.x + dx, center.y + dy, center.z + dz});
              if (bucket == grid.end()) continue;
              for (int index : bucket->second) consider(index);
            }
          }
        }
        // 搜索完半径 ring 的壳层后，未搜索面与 target 的质心距离至少为 ring*cell_size；
        // 用严格小于保证与当前最优得分相等的更小 face id 仍会被检查到。
        if (best_id >= 0 && best_score < ring * cell_size) complete = true;
      }
      if (!complete) {
        for (std::size_t index = 0; index < model.faces.size(); ++index) {
          consider(static_cast<int>(index));
        }
      }
    }
    if (best_id >= 0) {
      // 质心在退化面上可能不唯一，用面积做二次校验；失败则退回最近质心。
      const FaceRecord* face = model.face_by_id(best_id);
      const bool area_matches =
          face != nullptr &&
          std::abs(face->area - mass) <= 1e-6 * std::max(std::abs(face->area), 1.0);
      if (best_score <= 1e-3 * diagonal || area_matches) {
        mapping[tag] = best_id;
      }
    }
  }
  return mapping;
}

std::string patch_name_for_surface(const GeometryModel& model, const std::map<int, int>& mapping,
                                   int surface_tag) {
  const auto iterator = mapping.find(surface_tag);
  if (iterator != mapping.end()) {
    const FaceRecord* face = model.face_by_id(iterator->second);
    if (face != nullptr) {
      return face->name;
    }
  }
  return "face_" + std::to_string(surface_tag);
}

std::string cell_type_for(int gmsh_type) {
  switch (gmsh_type) {
    case 4:
      return "tet";
    case 5:
      return "hex";
    case 6:
      return "prism";
    case 7:
      return "pyramid";
    default:
      return {};
  }
}

std::size_t element_count(int element_type) {
  std::vector<std::size_t> element_tags;
  std::vector<std::size_t> element_nodes;
  try {
    gmsh::model::mesh::getElementsByType(element_type, element_tags, element_nodes);
  } catch (const std::exception&) {
    return 0;
  }
  return element_tags.size();
}
// Dual cells are rooted at surface sites. Put a row directly on the physical
// opening/plate split so the cut passes near cell centres, not their corners.
void embed_ports(const backend::SizeField& plan,const std::map<int,int>& mapping) {
  if(plan.sites.empty())return;
  const int id=plan.port_id;
  int tag=-1;for(auto [entity,k]:mapping)if(k==id){if(tag!=-1)throw std::invalid_argument("ambiguous port");tag=entity;}
  if(tag<0)throw std::invalid_argument("unknown port face");
  std::vector<int> nodes;
  for(auto& s:plan.sites){
    double q[4]={s.position.x,s.position.y,s.position.z,s.h};
    std::vector<double> closest,uv;
    gmsh::model::getClosestPoint(2,tag,{q[0],q[1],q[2]},closest,uv);
    if(closest.size()!=3 || std::hypot(closest[0]-q[0],closest[1]-q[1],closest[2]-q[2])>1.e-7*q[3] ||
       !gmsh::model::isInside(2,tag,{q[0],q[1],q[2]}))throw std::invalid_argument("port site outside trimmed CAD face");
    nodes.push_back(gmsh::model::occ::addPoint(q[0],q[1],q[2],q[3]));
  }
  gmsh::model::occ::synchronize();
  gmsh::model::mesh::embed(0,nodes,2,tag);
}

// 由圆锥侧面积反推大端半径：A = pi*(R+r)*sqrt(L^2+(R-r)^2)。
// 用于自动估计微小尖端被截除到目标网格尺寸时的轴向截断位置。
double cone_radius_from_area(double area, double axial_length, double r_tip) {
  constexpr double kPi = 3.14159265358979323846;
  if (!(area > 0.0) || !(axial_length > 0.0)) return 0.0;
  auto lateral_area = [&](double radius) {
    return kPi * (radius + r_tip) * std::hypot(axial_length, radius - r_tip);
  };
  double low = std::max(0.0, r_tip);
  double high = std::max(2.0 * std::sqrt(area / kPi) + r_tip, r_tip * 2.0 + 1e-12);
  if (lateral_area(high) < area) return 0.0;
  for (int iteration = 0; iteration < 80; ++iteration) {
    const double middle = 0.5 * (low + high);
    if (lateral_area(middle) < area)
      low = middle;
    else
      high = middle;
  }
  return 0.5 * (low + high);
}

struct MicroTipTrim {
  std::map<int, int> mapping;  // 截断后所有 gmsh 面 -> CAD 面 id
  double cut_offset = 0.0;
  double target_radius = 0.0;
  double volume_loss_fraction = 0.0;
};

// 自动去除不可分辨的微小轴对称尖端：
// 当唯一极小曲面只与一个圆锥侧面相邻时，沿锥轴把尖端截断到目标截面半径
// （约 0.35 倍全局网格尺寸），并生成平面端盖。这样既保持主要外形与体积，
// 又避免 gmsh 在微小球冠/锥尖处生成折叠三角形与极小对偶单元。
std::optional<MicroTipTrim> trim_micro_cone_tip(
    const GeometryModel& model, const std::map<int, int>& cad_mapping,
    const std::vector<int>& tiny_surfaces, double diagonal, double target_size) {
  if (tiny_surfaces.size() != 1) return std::nullopt;
  const int tiny = tiny_surfaces.front();
  const auto tiny_mapping = cad_mapping.find(tiny);
  if (tiny_mapping == cad_mapping.end()) return std::nullopt;
  const int cad_face_id = tiny_mapping->second;
  if (model.face_by_id(cad_face_id) == nullptr) return std::nullopt;

  // 微小面必须只有一个相邻曲面，避免误伤多面交界处的圆角/倒角。
  gmsh::vectorpair boundary;
  try {
    gmsh::model::getBoundary({{2, tiny}}, boundary, false);
  } catch (const std::exception&) {
    return std::nullopt;
  }
  std::set<int> adjacent;
  for (const auto& [dim, tag] : boundary) {
    if (dim != 1) continue;
    std::vector<int> upward, downward;
    try {
      gmsh::model::getAdjacencies(1, tag, upward, downward);
    } catch (const std::exception&) {
      continue;
    }
    for (int surface : upward)
      if (surface != tiny) adjacent.insert(surface);
  }
  if (adjacent.size() != 1) return std::nullopt;
  const int adjacent_tag = *adjacent.begin();
  const auto adjacent_mapping = cad_mapping.find(adjacent_tag);
  if (adjacent_mapping == cad_mapping.end()) return std::nullopt;
  const FaceRecord* adjacent_face = model.face_by_id(adjacent_mapping->second);
  if (adjacent_face == nullptr || adjacent_face->surface_type != "cone") return std::nullopt;

  double tiny_area = 0.0, tiny_cx = 0.0, tiny_cy = 0.0, tiny_cz = 0.0;
  double adjacent_area = 0.0, adjacent_cx = 0.0, adjacent_cy = 0.0, adjacent_cz = 0.0;
  double tx0 = 0, ty0 = 0, tz0 = 0, tx1 = 0, ty1 = 0, tz1 = 0;
  double ax0 = 0, ay0 = 0, az0 = 0, ax1 = 0, ay1 = 0, az1 = 0;
  try {
    gmsh::model::occ::getMass(2, tiny, tiny_area);
    gmsh::model::occ::getCenterOfMass(2, tiny, tiny_cx, tiny_cy, tiny_cz);
    gmsh::model::occ::getMass(2, adjacent_tag, adjacent_area);
    gmsh::model::occ::getCenterOfMass(2, adjacent_tag, adjacent_cx, adjacent_cy, adjacent_cz);
    gmsh::model::getBoundingBox(2, tiny, tx0, ty0, tz0, tx1, ty1, tz1);
    gmsh::model::getBoundingBox(2, adjacent_tag, ax0, ay0, az0, ax1, ay1, az1);
  } catch (const std::exception&) {
    return std::nullopt;
  }
  if (!(tiny_area > 0.0 && adjacent_area > 0.0)) return std::nullopt;
  const Vec3 tiny_center{tiny_cx, tiny_cy, tiny_cz};
  const Vec3 adjacent_center{adjacent_cx, adjacent_cy, adjacent_cz};
  // 圆锥侧面质心在对称轴上；质心连线即为锥轴方向。
  Vec3 axis = adjacent_center - tiny_center;
  const double axis_length = norm(axis);
  if (!(axis_length > 1e-9 * diagonal)) return std::nullopt;
  axis = axis / axis_length;

  double t_end = -std::numeric_limits<double>::max();
  double t_tiny_max = -std::numeric_limits<double>::max();
  for (int ix = 0; ix < 2; ++ix)
    for (int iy = 0; iy < 2; ++iy)
      for (int iz = 0; iz < 2; ++iz) {
        const Vec3 corner_a{ix ? ax1 : ax0, iy ? ay1 : ay0, iz ? az1 : az0};
        t_end = std::max(t_end, dot(corner_a, axis));
        const Vec3 corner_t{ix ? tx1 : tx0, iy ? ty1 : ty0, iz ? tz1 : tz0};
        t_tiny_max = std::max(t_tiny_max, dot(corner_t, axis));
      }
  const double t_zero = dot(tiny_center, axis);
  const double axial_length = t_end - t_zero;
  if (!(axial_length > 0.0)) return std::nullopt;
  const double r_tip = std::sqrt(tiny_area / std::numbers::pi);
  const double r_far = cone_radius_from_area(adjacent_area, axial_length, r_tip);
  if (!(r_far > 1.5 * r_tip)) return std::nullopt;
  const double slope = (r_far - r_tip) / axial_length;
  if (!(slope > 0.0)) return std::nullopt;
  gmsh::vectorpair volumes;
  gmsh::model::getEntities(volumes, 3);
  if (volumes.size() != 1) return std::nullopt;
  const int volume_tag = volumes.front().second;
  double original_volume = 0.0;
  try {
    gmsh::model::occ::getMass(3, volume_tag, original_volume);
  } catch (const std::exception&) {
    return std::nullopt;
  }
  if (!(original_volume > 0.0)) return std::nullopt;
  auto evaluate_trim = [&](double radius) {
    const double offset = (radius - r_tip) / slope;
    const double fraction =
        offset > 0.0
            ? std::numbers::pi / 3.0 * offset *
                  (r_tip * r_tip + r_tip * radius + radius * radius) / original_volume
            : 0.0;
    return std::pair<double, double>{offset, fraction};
  };
  // 目标端盖半径取 0.35 倍全局网格尺寸：OpenFOAM 体积比阈值 0.01 要求
  // 最小立方根尺度不低于约 0.215h；若粗网格下截除体积超过 5% 或轴向
  // 超过 60%，自动回退到满足约束的最大目标半径，避免过度改变几何。
  double target_radius = 0.35 * target_size;
  if (!(target_radius > r_tip)) return std::nullopt;
  auto trim_metrics = evaluate_trim(target_radius);
  double cut_offset = trim_metrics.first;
  double removed_fraction = trim_metrics.second;
  if (!(cut_offset > 0.0 && cut_offset < 0.6 * axial_length) ||
      !(removed_fraction > 0.0 && removed_fraction <= 0.05)) {
    double low = r_tip;
    double high = target_radius;
    for (int iteration = 0; iteration < 48; ++iteration) {
      const double middle = 0.5 * (low + high);
      const auto metrics = evaluate_trim(middle);
      if (metrics.first > 0.0 && metrics.first < 0.6 * axial_length &&
          metrics.second > 0.0 && metrics.second <= 0.05)
        low = middle;
      else
        high = middle;
    }
    target_radius = low;
    trim_metrics = evaluate_trim(target_radius);
    cut_offset = trim_metrics.first;
    removed_fraction = trim_metrics.second;
  }
  if (!(target_radius > 1.2 * r_tip)) return std::nullopt;
  if (!(cut_offset > 0.0 && cut_offset < 0.6 * axial_length)) return std::nullopt;
  if (!(removed_fraction > 0.0 && removed_fraction <= 0.05)) return std::nullopt;
  if (t_zero + cut_offset <= t_tiny_max + 1e-12 * diagonal) return std::nullopt;

  struct OldFace {
    int tag = 0;
    int cad_id = 0;
    double area = 0.0;
    Vec3 center;
  };
  std::vector<OldFace> old_faces;
  {
    gmsh::vectorpair faces;
    gmsh::model::getEntities(faces, 2);
    for (const auto& [dim, tag] : faces) {
      const auto mapped = cad_mapping.find(tag);
      if (mapped == cad_mapping.end()) return std::nullopt;
      OldFace old;
      old.tag = tag;
      old.cad_id = mapped->second;
      try {
        gmsh::model::occ::getMass(2, tag, old.area);
        double cx = 0.0, cy = 0.0, cz = 0.0;
        gmsh::model::occ::getCenterOfMass(2, tag, cx, cy, cz);
        old.center = {cx, cy, cz};
      } catch (const std::exception&) {
        return std::nullopt;
      }
      old_faces.push_back(old);
    }
  }
  // 构造覆盖尖端一侧的大盒子，旋转到与锥轴对齐后与实体求差。
  const double length = 3.0 * diagonal;
  const double width = 2.0 * diagonal;
  const int tool = gmsh::model::occ::addBox(-length, -width, -width, length, 2.0 * width, 2.0 * width);
  const Vec3 x_axis{1.0, 0.0, 0.0};
  const Vec3 rotation_axis = cross(x_axis, axis);
  const double cosine = std::clamp(dot(x_axis, axis), -1.0, 1.0);
  const double sine = norm(rotation_axis);
  if (sine > 1e-9) {
    gmsh::model::occ::rotate({{3, tool}}, 0.0, 0.0, 0.0, rotation_axis.x / sine,
                             rotation_axis.y / sine, rotation_axis.z / sine,
                             std::atan2(sine, cosine));
  } else if (cosine < 0.0) {
    gmsh::model::occ::rotate({{3, tool}}, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0,
                             std::numbers::pi);
  }
  gmsh::model::occ::translate({{3, tool}}, tiny_center.x + axis.x * cut_offset,
                              tiny_center.y + axis.y * cut_offset,
                              tiny_center.z + axis.z * cut_offset);

  gmsh::vectorpair object{{3, volume_tag}};
  gmsh::vectorpair tool_entity{{3, tool}};
  gmsh::vectorpair cut_result;
  std::vector<gmsh::vectorpair> cut_map;
  try {
    gmsh::model::occ::cut(object, tool_entity, cut_result, cut_map, -1, true, true);
  } catch (const std::exception&) {
    return std::nullopt;
  }
  gmsh::model::occ::synchronize();
  gmsh::vectorpair new_volumes;
  gmsh::model::getEntities(new_volumes, 3);
  if (new_volumes.size() != 1) return std::nullopt;
  double new_volume = 0.0;
  try {
    gmsh::model::occ::getMass(3, new_volumes.front().second, new_volume);
  } catch (const std::exception&) {
    return std::nullopt;
  }
  if (!(new_volume > 0.0)) return std::nullopt;
  // 重建截断后的 gmsh 面 -> CAD 面映射：布尔运算可能重排面 tag，
  // 未改变的曲面按面积/质心精确匹配；剩余两个新面分别是端盖（靠近
  // 截平面）与被截短的圆锥侧面，用共享边与之关联。
  struct NewFace {
    int tag = 0;
    double area = 0.0;
    Vec3 center;
  };
  std::vector<NewFace> new_faces;
  {
    gmsh::vectorpair faces;
    gmsh::model::getEntities(faces, 2);
    for (const auto& [dim, tag] : faces) {
      NewFace face;
      face.tag = tag;
      try {
        gmsh::model::occ::getMass(2, tag, face.area);
        double cx = 0.0, cy = 0.0, cz = 0.0;
        gmsh::model::occ::getCenterOfMass(2, tag, cx, cy, cz);
        face.center = {cx, cy, cz};
      } catch (const std::exception&) {
        return std::nullopt;
      }
      new_faces.push_back(face);
    }
  }
  std::map<int, int> rebuilt;
  std::vector<bool> new_used(new_faces.size(), false);
  for (const OldFace& old : old_faces) {
    if (old.cad_id == cad_face_id || old.cad_id == adjacent_mapping->second) continue;
    int best = -1;
    double best_error = std::numeric_limits<double>::max();
    for (std::size_t i = 0; i < new_faces.size(); ++i) {
      if (new_used[i]) continue;
      const double area_error =
          std::abs(new_faces[i].area - old.area) / std::max(old.area, 1e-30);
      const double center_error = norm(new_faces[i].center - old.center);
      if (area_error > 1e-5 || center_error > 1e-4 * diagonal) continue;
      const double error = area_error + center_error / diagonal;
      if (error < best_error) {
        best_error = error;
        best = static_cast<int>(i);
      }
    }
    if (best < 0) return std::nullopt;
    new_used[best] = true;
    rebuilt[new_faces[best].tag] = old.cad_id;
  }
  std::vector<int> leftover;
  for (std::size_t i = 0; i < new_faces.size(); ++i)
    if (!new_used[i]) leftover.push_back(static_cast<int>(i));
  if (leftover.size() != 2) return std::nullopt;
  const double plane_position = t_zero + cut_offset;
  auto plane_distance = [&](int index) {
    return std::abs(dot(new_faces[index].center, axis) - plane_position);
  };
  int cap_index = leftover[0];
  int cone_index = leftover[1];
  if (plane_distance(cone_index) < plane_distance(cap_index)) std::swap(cap_index, cone_index);
  const int cap_tag = new_faces[cap_index].tag;
  const int cone_tag = new_faces[cone_index].tag;
  // 校验端盖与截短锥面确实共享一条边，避免映射错位。
  bool shared = false;
  try {
    gmsh::vectorpair cap_edges;
    gmsh::model::getBoundary({{2, cap_tag}}, cap_edges, false);
    for (const auto& [dim, edge] : cap_edges) {
      if (dim != 1) continue;
      std::vector<int> upward, downward;
      gmsh::model::getAdjacencies(1, edge, upward, downward);
      if (std::find(upward.begin(), upward.end(), cone_tag) != upward.end()) shared = true;
    }
  } catch (const std::exception&) {
    return std::nullopt;
  }
  if (!shared) return std::nullopt;
  rebuilt[cap_tag] = cad_face_id;
  rebuilt[cone_tag] = adjacent_mapping->second;
  if (rebuilt.size() != new_faces.size()) return std::nullopt;
  MicroTipTrim trim;
  trim.mapping = std::move(rebuilt);
  trim.cut_offset = cut_offset;
  trim.target_radius = target_radius;
  trim.volume_loss_fraction = (original_volume - new_volume) / original_volume;
  return trim;
}

std::map<int, int> prepare_gmsh(const GeometryModel& model, const Recipe& recipe,
                               const backend::SizeField& plan, MeshResult& result) {
  const double size=result.global_size,min_size=result.min_size;
  TemporaryFile temporary{temporary_brep_path()};
  if (!model.write_brep(temporary.path)) {
    throw std::runtime_error("cannot write temporary BREP for gmsh");
  }

  std::map<int, int> surface_overrides;
  try {
    std::vector<std::pair<int, int>> imported;
    gmsh::model::occ::importShapes(temporary.path.string(), imported, true);
    gmsh::model::occ::synchronize();
    // Extracted volumes are already validated in OCCT. A second global heal or
    // defeature here may sew across a periodic seam, discard a sized face or
    // change the opposite side of an interface behind the recipe's back.
    const bool preserve_topology = model.selected_solid > 0 || !model.bounded_faces.empty();
    if (preserve_topology) {
      backend::record(result, {{"cad_preprocess", "preserve-selected-solid"},
                               {"cad_solid_id",model.selected_solid},
                               {"cad_bounded_faces",model.bounded_faces}});
    } else {
    auto count_entities = [](int dim) {
      gmsh::vectorpair entities;
      gmsh::model::getEntities(entities, dim);
      return entities.size();
    };
    const auto before_edges = count_entities(1);
    const auto before_faces = count_entities(2);
    const double diagonal = std::max(model_diagonal(model), 1e-12);
    // 自动几何预处理：检测特征尺寸小于 0.05% 模型对角线的极小曲面。
    // 这类微小特征在常规 CFD 网格尺寸下会被 gmsh 压成折叠三角形；
    // 后续按需执行微小尖端截除 / defeature / 降低微小圆最少采样点数。
    std::vector<int> tiny_surfaces;
    std::vector<int> trim_candidates;
    {
      gmsh::vectorpair surfaces;
      gmsh::model::getEntities(surfaces, 2);
      for (const auto& [dim, tag] : surfaces) {
        double mass = 0.0;
        try {
          gmsh::model::occ::getMass(dim, tag, mass);
        } catch (const std::exception&) {
          continue;
        }
        if (!(mass > 0.0)) continue;
        const double extent = std::sqrt(mass);
        if (extent < 5e-4 * diagonal) tiny_surfaces.push_back(tag);
        // 微小尖端截除同时参考目标网格尺寸：远小于一个单元的鼻锥球冠
        // （如 hifire_i 的 2.5 mm 球冠 / 137 mm 全局尺寸）也属于不可分辨特征。
        if (extent < std::max(5e-4 * diagonal, 0.06 * size)) trim_candidates.push_back(tag);
      }
    }
    const bool has_tiny_feature = !tiny_surfaces.empty();
    bool trimmed = false;
    bool protected_feature = false;
    if (!trim_candidates.empty()) {
      const auto initial_mapping = match_surfaces(model);
      // An explicitly sized CAD face is not disposable. OCC removes groups
      // atomically and may also rebuild an adjacent member of the same group.
      std::set<int> sized;
      for (const auto& group : plan.groups) sized.insert(group.faces.begin(), group.faces.end());
      auto constrained = [&](int tag) {
        auto it = initial_mapping.find(tag);
        return it != initial_mapping.end() && sized.contains(it->second);
      };
      protected_feature = std::any_of(tiny_surfaces.begin(), tiny_surfaces.end(), constrained);
      if (protected_feature) backend::record(result, {{"surface_defeature_skipped", "explicit-local-size"}});
      if (!std::any_of(trim_candidates.begin(), trim_candidates.end(), constrained)) {
        if (auto trim = trim_micro_cone_tip(model, initial_mapping, trim_candidates,
                                            diagonal, size)) {
          surface_overrides = std::move(trim->mapping);
          trimmed = true;
          result.warnings.push_back(
              "预处理：已自动去除 1 个不可分辨的微小尖端特征（目标截面半径=" +
              std::to_string(trim->target_radius) + "，体积损失=" +
              std::to_string(trim->volume_loss_fraction * 100.0) + "%）");
          backend::record(result,
                          {{"micro_tip_trim", "1"},
                           {"micro_tip_cut_offset", std::to_string(trim->cut_offset)},
                           {"micro_tip_target_radius", std::to_string(trim->target_radius)},
                           {"micro_tip_volume_loss", std::to_string(trim->volume_loss_fraction)}});
        }
      }
    }
    if (has_tiny_feature && !trimmed && !protected_feature) {
      try {
        gmsh::vectorpair volumes;
        gmsh::model::getEntities(volumes, 3);
        // 多实体/多区模型不做 OCC defeature：它会跨共享面重建拓扑，
        // 导致部分 gmsh 曲面无法再映射回原 CAD 面（如 CCF2）。
        if (volumes.size() == 1) {
          std::vector<int> volume_tags;
          for (const auto& [dim, tag] : volumes) volume_tags.push_back(tag);
          gmsh::vectorpair defeated;
          gmsh::model::occ::defeature(volume_tags, tiny_surfaces, defeated, true);
          gmsh::model::occ::synchronize();
          // gmsh 的 defeature 对某些周期/退化小面可能是无操作，只有实体
          // 数量真实减少时才记录为已去特征，避免误报“已修复”。
          const auto defeature_edges = count_entities(1);
          const auto defeature_faces = count_entities(2);
          if (defeature_edges < before_edges || defeature_faces < before_faces) {
            result.warnings.push_back("预处理：已自动去特征 " +
                                      std::to_string(tiny_surfaces.size()) + " 个极小曲面");
            backend::record(result, {{"surface_defeature_count", std::to_string(tiny_surfaces.size())}});
          }
        } else {
          // 多实体/多区模型：只对极小曲面做局部愈合，避免全局 defeature 破坏共享面。
          std::size_t healed_tiny = 0;
          double used_tolerance = 0.0;
          for (int tag : tiny_surfaces) {
            double mass = 0.0;
            try {
              gmsh::model::occ::getMass(2, tag, mass);
            } catch (const std::exception&) {
              continue;
            }
            if (!(mass > 0.0)) continue;
            const double radius = std::sqrt(mass / std::numbers::pi);
            const double tolerance = std::max(5e-5 * diagonal, 2.5 * radius);
            const auto faces_before = count_entities(2);
            try {
              gmsh::vectorpair healed;
              gmsh::model::occ::healShapes(healed, {{2, tag}}, tolerance,
                                           true, true, true, true, true, true);
              gmsh::model::occ::synchronize();
            } catch (const std::exception& error) {
              backend::record(result, {{"surface_heal_face_error", error.what()}});
              continue;
            }
            if (count_entities(2) < faces_before) {
              ++healed_tiny;
              used_tolerance = tolerance;
            }
          }
          if (healed_tiny > 0) {
            result.warnings.push_back(
                "预处理：已自动愈合 " + std::to_string(healed_tiny) +
                " 个极小曲面（局部tol=" + std::to_string(used_tolerance) + "）");
            backend::record(result, {{"surface_heal_local_count", std::to_string(healed_tiny)},
                                     {"surface_heal_local_tol", std::to_string(used_tolerance)},
                                     {"surface_defeature_skipped_volumes",
                                      std::to_string(volumes.size())}});
          } else {
            backend::record(result, {{"surface_defeature_skipped_volumes",
                                      std::to_string(volumes.size())}});
          }
        }
      } catch (const std::exception& error) {
        backend::record(result, {{"surface_defeature_error", error.what()}});
      }
    }
    const auto heal_before_edges = count_entities(1);
    const auto heal_before_faces = count_entities(2);
    const auto heal_before_volumes = count_entities(3);
    // 愈合容差固定为 5e-5 对角线：只合并近似重合的顶点/微小退化边。
    // 过大的容差（如 2.5e-4）会把微小圆鼻/球冠并入相邻锥面并产生自相交，
    // 例如 cone_cylinder_flare 的 0.1 µm 球冠。
    const double heal_tol = std::max(1e-9, 5e-5 * diagonal);
    std::vector<std::pair<int, int>> healed;
    try {
      gmsh::model::occ::healShapes(healed, {}, heal_tol, true, true, true, true, true, true);
    } catch (const std::exception& error) {
      backend::record(result, {{"surface_heal_error", error.what()}});
    }
    gmsh::model::occ::synchronize();
    const auto after_edges = count_entities(1);
    const auto after_faces = count_entities(2);
    const auto after_volumes = count_entities(3);
    if (after_edges < heal_before_edges || after_faces < heal_before_faces ||
        after_volumes < heal_before_volumes) {
      result.warnings.push_back(
          "预处理：已自动愈合微小/退化几何特征（tol=" + std::to_string(heal_tol) + "）");
      backend::record(result,
                      {{"surface_heal_tol", std::to_string(heal_tol)},
                       {"surface_heal_edges_before", std::to_string(heal_before_edges)},
                       {"surface_heal_edges_after", std::to_string(after_edges)},
                       {"surface_heal_faces_before", std::to_string(heal_before_faces)},
                       {"surface_heal_faces_after", std::to_string(after_faces)}});
    }
    // 检查预处理后是否仍残留极小曲面；若有，降低圆曲线最少采样点数，
    // 避免默认 7 点把微小圆/球冠强行切成折叠碎片。
    std::size_t residual_tiny = 0;
    {
      gmsh::vectorpair surfaces;
      gmsh::model::getEntities(surfaces, 2);
      for (const auto& [dim, tag] : surfaces) {
        double mass = 0.0;
        try {
          gmsh::model::occ::getMass(dim, tag, mass);
        } catch (const std::exception&) {
          continue;
        }
        if (mass > 0.0 && std::sqrt(mass) < 5e-4 * diagonal) ++residual_tiny;
      }
    }
    if (residual_tiny > 0) {
      gmsh::option::setNumber("Mesh.MinimumCirclePoints", 3);
      backend::record(result, {{"minimum_circle_points", "3"},
                               {"residual_tiny_surfaces", std::to_string(residual_tiny)}});
    }
  }
  } catch (const std::exception& error) {
    throw std::runtime_error(std::string("gmsh import failed: ") + error.what());
  }

  gmsh::option::setNumber("Mesh.MeshSizeMax", size);
  gmsh::option::setNumber("Mesh.MeshSizeMin", min_size);
  // gmsh 5 会给几何点自动分配默认尺寸；若保留 MeshSizeFromPoints=1，
  // 点尺寸会与 Mesh.MeshSizeMax 取最小值，导致全局尺寸上限被静默压低。
  gmsh::option::setNumber("Mesh.MeshSizeFromPoints", 0);
  gmsh::option::setNumber("Mesh.Algorithm", 6);
  // Legacy Frontal is the Gmsh implementation, never standalone Netgen.
  gmsh::option::setNumber("Mesh.Algorithm3D", 4);
  try {
    gmsh::option::setNumber("Mesh.OptimizeNetgen", 1);
  } catch (const std::exception& e) {
    backend::record(result,{{"gmsh_optimize_option_error",e.what()}});
  }
  const auto& sizing = recipe.sizing;
  const bool graded=plan.graded;
  if (!sizing.disks.empty() && !sizing.growth)
    throw std::invalid_argument("sizing.disks requires sizing.growth");
  if (graded) {
    if (!std::isfinite(*sizing.growth) || *sizing.growth < 1)
      throw std::invalid_argument("sizing.growth must be finite and >= 1");
    if (recipe.boundary_layer)
      throw std::invalid_argument("体尺寸渐变暂不支持专用铺层路径，请分区设置；层厚倍率请用 boundary_layer.growth_ratio");
    // General 3D size fields require Delaunay/HXT, not Netgen Frontal.
    // The background field, not interpolation from a distant rim, controls h.
    gmsh::option::setNumber("Mesh.Algorithm3D", 1);
    gmsh::option::setNumber("Mesh.MeshSizeExtendFromBoundary", 0);
    gmsh::option::setNumber("Mesh.MeshSizeFromPoints", 0);
    gmsh::option::setNumber("Mesh.MeshSizeFromCurvature", 0);
  }
  if(!plan.disks.empty()){
    gmsh::model::mesh::setSizeCallback([plan](int,int,double x,double y,double z,double h){
      return plan.disk_limit({x,y,z},h);
    });
  }
  auto mapping = match_surfaces(model);
  if (!surface_overrides.empty()) {
    gmsh::vectorpair surfaces;
    gmsh::model::getEntities(surfaces, 2);
    std::set<int> available;
    for (const auto& [dim, tag] : surfaces) available.insert(tag);
    for (const auto& [tag, id] : surface_overrides) {
      if (available.contains(tag)) mapping[tag] = id;
    }
  }
  std::vector<double> fields;
  // Gmsh t10: linear Threshold over Distance, followed by a Min envelope.
  // Also grade CAD edges whose length forces a seed below the requested
  // resolution. Ignore degenerate seams; group short curves by scale so
  // field evaluation does not grow linearly with the number of edges.
  auto ramp = [&](const char* entities, const std::vector<double>& tags, double seed, int sampling) {
    if (!graded || seed >= size || tags.empty()) return;
    namespace field = gmsh::model::mesh::field;
    if (plan.grading == 0.) {
      const int uniform = field::add("Constant");
      field::setNumber(uniform, "VIn", seed);
      field::setNumber(uniform, "VOut", seed);
      fields.push_back(uniform);
      return;
    }
    const int dist = field::add("Distance");
    field::setNumbers(dist, entities, tags);
    field::setNumber(dist, "Sampling", sampling);
    const int limit = field::add("Threshold");
    field::setNumber(limit, "InField", dist);
    field::setNumber(limit, "SizeMin", seed);
    field::setNumber(limit, "SizeMax", size);
    field::setNumber(limit, "DistMin", 0);
    field::setNumber(limit, "DistMax", (size-seed)/plan.grading);
    fields.push_back(limit);
  };
  if (graded) {
    gmsh::vectorpair curves;
    gmsh::model::getEntities(curves,1);
    std::map<double,std::vector<double>> groups;
    for (auto [dim,tag] : curves) {
      double length = 0;
      gmsh::model::occ::getMass(dim,tag,length);
      if (!(length > 1e-10*size && length < size)) continue;
      const double level = std::floor(std::log(std::max(min_size,length)/min_size)/std::log(1.25));
      groups[min_size*std::pow(1.25,level)].push_back(tag);
    }
    for (const auto& [h,tags] : groups) ramp("CurvesList",tags,h,12);
  }
  for(const auto& local:plan.groups){
    std::vector<double> tags;
    for (int face : local.faces) {
      const auto before = tags.size();
      for (const auto& [tag, id] : mapping) if (id == face) tags.push_back(tag);
      if (before == tags.size()) throw std::runtime_error("局部尺寸无法匹配 CAD 面 " + std::to_string(face));
    }
    const int field = gmsh::model::mesh::field::add("Constant");
    gmsh::model::mesh::field::setNumbers(field, "SurfacesList", tags);
    gmsh::model::mesh::field::setNumber(field, "VIn", local.size);
    gmsh::model::mesh::field::setNumber(field, "IncludeBoundary", 1);
    fields.push_back(field);
    ramp("SurfacesList", tags, std::max(min_size, local.size), 64);
  }
  if (!fields.empty()) {
    const int field = gmsh::model::mesh::field::add("Min");
    gmsh::model::mesh::field::setNumbers(field, "FieldsList", fields);
    gmsh::model::mesh::field::setAsBackgroundMesh(field);
  }
  embed_ports(plan,mapping);
  return mapping;
}

using NodeIndex = std::unordered_map<std::size_t, int>;

NodeIndex read_nodes(std::vector<Vec3>& points) {
  std::vector<std::size_t> node_tags;
  std::vector<double> coordinates;
  std::vector<double> parametric;
  gmsh::model::mesh::getNodes(node_tags, coordinates, parametric, -1, -1, false, false);

  points.resize(node_tags.size());
  NodeIndex node_index;
  node_index.reserve(node_tags.size() * 2);
  for (std::size_t index = 0; index < node_tags.size(); ++index) {
    node_index.emplace(node_tags[index], static_cast<int>(index));
    points[index] = {coordinates[index * 3], coordinates[index * 3 + 1],
                     coordinates[index * 3 + 2]};
  }

  return node_index;
}

template <typename VisitTri, typename VisitQuad>
void visit_surface_faces(const NodeIndex& node_index, VisitTri visit_tri, VisitQuad visit_quad) {
  gmsh::vectorpair surfaces;
  gmsh::model::getEntities(surfaces, 2);
  for (const auto& [dim, tag] : surfaces) {
    std::vector<std::size_t> elements, nodes;
    elements.clear();
    nodes.clear();
    try {
      gmsh::model::mesh::getElementsByType(2, elements, nodes, tag);
    } catch (const std::exception&) {
      elements.clear();
      nodes.clear();
    }
    if (nodes.size() != 3 * elements.size()) throw std::runtime_error("invalid surface triangles");
    for (std::size_t i = 0; i < nodes.size(); i += 3) {
      visit_tri(tag, node_index.at(nodes[i]), node_index.at(nodes[i + 1]),
                node_index.at(nodes[i + 2]));
    }
    elements.clear();
    nodes.clear();
    try {
      gmsh::model::mesh::getElementsByType(3, elements, nodes, tag);
    } catch (const std::exception&) {
      elements.clear();
      nodes.clear();
    }
    if (nodes.size() != 4 * elements.size())
      throw std::runtime_error("invalid surface quads on tag " + std::to_string(tag) + ": elements=" +
                               std::to_string(elements.size()) + " nodes=" + std::to_string(nodes.size()));
    for (std::size_t i = 0; i < nodes.size(); i += 4) {
      visit_quad(tag, node_index.at(nodes[i]), node_index.at(nodes[i + 1]),
                 node_index.at(nodes[i + 2]), node_index.at(nodes[i + 3]));
    }
  }
}
TessellatedGeometry surface_from_gmsh(const std::map<int,int>& mapping) {
  try {
    gmsh::model::mesh::generate(2);
  } catch (const std::exception& error) {
    std::string why = error.what();
    try {
      gmsh::vectorpair entities;
      gmsh::model::mesh::getLastEntityError(entities);
      for (const auto& [dim,tag] : entities) {
        why += " dim=" + std::to_string(dim) + " tag=" + std::to_string(tag);
        if (dim == 2 && mapping.contains(tag)) why += " CAD=" + std::to_string(mapping.at(tag));
      }
      std::vector<std::size_t> nodes;
      gmsh::model::mesh::getLastNodeError(nodes);
      for (auto id : nodes) why += " node=" + std::to_string(id);
    } catch (const std::exception&) { why += " (Gmsh diagnostics unavailable)"; }
    throw std::runtime_error(why);
  }
  TessellatedGeometry surface;
  const auto nodes = read_nodes(surface.vertices);
  auto add_triangle = [&](int tag, int a, int b, int c) {
    if (!mapping.contains(tag)) throw std::runtime_error("面网格与 CAD 未能一一对应，Gmsh tag=" + std::to_string(tag));
    const auto u=surface.vertices[b]-surface.vertices[a],v=surface.vertices[c]-surface.vertices[a];
    if (!(norm(cross(u,v))>1e-12*std::max(dot(u,u),dot(v,v))))
      throw std::runtime_error("CAD 面 "+std::to_string(mapping.at(tag))+" 的三角形退化，请局部细化或修复几何");
    surface.triangles.push_back({{a, b, c}, mapping.at(tag)});
  };
  visit_surface_faces(nodes,
    [&](int tag, int a, int b, int c) { add_triangle(tag, a, b, c); },
    [&](int tag, int a, int b, int c, int d) {
      add_triangle(tag, a, b, c);
      add_triangle(tag, a, c, d);
    });
  if (surface.triangles.empty()) throw std::runtime_error("gmsh 未生成表面单元");
  return surface;
}

// gmsh 六面体主导混合网格在四边形-双三角形非共形界面处输出零体积 Trihedron；
// 将界面四边形一侧拆成与另一侧匹配的两个三角形，得到共形的 PolyMesh 拓扑。
std::size_t split_hybrid_interfaces(const std::vector<Vec3>& points, std::vector<Cell>& cells,
                                    const std::vector<std::array<int, 4>>& trihedra,
                                    MeshResult& result) {
  if (trihedra.empty()) return 0;
  struct Owner { std::size_t cell; };
  std::map<std::vector<int>, std::vector<Owner>> owners;
  for (std::size_t index = 0; index < cells.size(); ++index) {
    auto loops = cell_local_faces(cells[index]);
    for (const auto& loop : loops) {
      std::vector<int> key = loop;
      std::sort(key.begin(), key.end());
      owners[key].push_back({index});
    }
  }
  std::map<std::size_t, std::vector<std::vector<int>>> modified;
  std::size_t split_faces = 0;
  for (const auto& trihedron : trihedra) {
    std::vector<int> quad{trihedron[0], trihedron[1], trihedron[2], trihedron[3]};
    std::vector<int> key = quad;
    std::sort(key.begin(), key.end());
    const auto found = owners.find(key);
    if (found == owners.end() || found->second.size() != 1)
      throw std::runtime_error("gmsh hybrid Trihedron interface does not match a unique quad face");
    const std::size_t cell_index = found->second.front().cell;
    if (!modified.contains(cell_index)) modified[cell_index] = cell_local_faces(cells[cell_index]);
    auto& loops = modified[cell_index];
    std::size_t local_face = loops.size();
    for (std::size_t i = 0; i < loops.size(); ++i) {
      std::vector<int> candidate = loops[i];
      std::sort(candidate.begin(), candidate.end());
      if (candidate == key) { local_face = i; break; }
    }
    if (local_face == loops.size() || loops[local_face].size() != 4)
      throw std::runtime_error("gmsh hybrid Trihedron quad face was not found in owner cell");
    const std::vector<int>& loop = loops[local_face];
    const int diagonal_a = trihedron[1];
    const int diagonal_b = trihedron[3];
    const auto position_a = std::find(loop.begin(), loop.end(), diagonal_a) - loop.begin();
    const auto position_b = std::find(loop.begin(), loop.end(), diagonal_b) - loop.begin();
    if (position_a == 4 || position_b == 4 ||
        (position_a + 2) % 4 != static_cast<int>(position_b))
      throw std::runtime_error("gmsh hybrid Trihedron has an invalid quad diagonal");
    const int start = static_cast<int>(position_a);
    std::vector<int> first{loop[start], loop[(start + 1) % 4], loop[(start + 2) % 4]};
    std::vector<int> second{loop[start], loop[(start + 2) % 4], loop[(start + 3) % 4]};
    for (const auto& triangle : {first, second}) {
      std::vector<int> triangle_key = triangle;
      std::sort(triangle_key.begin(), triangle_key.end());
      const auto other = owners.find(triangle_key);
      if (other == owners.end())
        throw std::runtime_error("gmsh hybrid Trihedron split triangles do not match neighbouring cells");
    }
    loops[local_face] = std::move(first);
    loops.push_back(std::move(second));
    ++split_faces;
  }
  for (auto& [cell_index, loops] : modified) {
    Cell& cell = cells[cell_index];
    cell.type = "polyhedron";
    cell.nodes.clear();
    for (const auto& loop : loops)
      cell.nodes.insert(cell.nodes.end(), loop.begin(), loop.end());
    std::sort(cell.nodes.begin(), cell.nodes.end());
    cell.nodes.erase(std::unique(cell.nodes.begin(), cell.nodes.end()), cell.nodes.end());
    cell.faces = std::move(loops);
  }
  for (const auto& cell : cells) {
    if (cell.nodes.empty()) throw std::runtime_error("gmsh hybrid produced an empty cell");
    for (int node : cell.nodes)
      if (node < 0 || static_cast<std::size_t>(node) >= points.size())
        throw std::runtime_error("gmsh hybrid cell references an unknown point");
  }
  backend::record(result, {{"trihedra", trihedra.size()}, {"split_quad_faces", split_faces}});
  return split_faces;
}

// gmsh 5 内置 DualMesh(Voronoi) 插件直接输出多面体与表面多边形；
// 这里把 MSH 多面体面环转换为 meshflow 的 PolyMesh，并按表面实体映射回 CAD patch。
PolyMesh gmsh_dual_mesh(const GeometryModel& model, const std::map<int, int>& surface_mapping,
                        const backend::Types& patch_types, MeshResult& result) {
  std::vector<Vec3> all_points;
  const NodeIndex node_index = read_nodes(all_points);

  std::vector<std::size_t> element_tags;
  std::vector<int> num_faces;
  std::vector<int> face_sizes;
  std::vector<std::size_t> poly_nodes;
  gmsh::model::mesh::getPolyhedra(element_tags, num_faces, face_sizes, poly_nodes, -1);
  if (element_tags.empty()) throw std::runtime_error("gmsh DualMesh did not produce polyhedra");
  std::size_t expected_faces = 0;
  for (int count : num_faces) {
    if (count < 4) throw std::runtime_error("gmsh DualMesh returned a polyhedron with fewer than 4 faces");
    expected_faces += static_cast<std::size_t>(count);
  }
  std::size_t expected_nodes = 0;
  for (int size : face_sizes) {
    if (size < 3) throw std::runtime_error("gmsh DualMesh returned a degenerate polygon face");
    expected_nodes += static_cast<std::size_t>(size);
  }
  if (face_sizes.size() != expected_faces || poly_nodes.size() != expected_nodes)
    throw std::runtime_error("gmsh DualMesh returned an inconsistent polyhedron face table");

  std::vector<Vec3> points;
  std::vector<int> remap(all_points.size(), -1);
  auto compact = [&](std::size_t tag) -> int {
    const auto iterator = node_index.find(tag);
    if (iterator == node_index.end())
      throw std::runtime_error("gmsh DualMesh face references an unknown node");
    const auto old = static_cast<std::size_t>(iterator->second);
    if (remap[old] < 0) {
      remap[old] = static_cast<int>(points.size());
      points.push_back(all_points[old]);
    }
    return remap[old];
  };

  std::vector<Cell> cells;
  cells.reserve(element_tags.size());
  std::map<std::vector<int>, int> face_use;
  std::map<std::vector<int>, std::vector<int>> face_loop;
  std::size_t face_position = 0;
  std::size_t node_position = 0;
  for (std::size_t cell_index = 0; cell_index < element_tags.size(); ++cell_index) {
    Cell cell;
    cell.type = "polyhedron";
    std::vector<int> vertices;
    for (int face = 0; face < num_faces[cell_index]; ++face) {
      const int size = face_sizes[face_position++];
      std::vector<int> loop;
      loop.reserve(static_cast<std::size_t>(size));
      for (int k = 0; k < size; ++k) {
        loop.push_back(compact(poly_nodes[node_position++]));
      }
      std::vector<int> key = loop;
      std::sort(key.begin(), key.end());
      ++face_use[key];
      if (!face_loop.contains(key)) face_loop.emplace(key, loop);
      vertices.insert(vertices.end(), loop.begin(), loop.end());
      cell.faces.push_back(std::move(loop));
    }
    std::sort(vertices.begin(), vertices.end());
    vertices.erase(std::unique(vertices.begin(), vertices.end()), vertices.end());
    cell.nodes = std::move(vertices);
    cells.push_back(std::move(cell));
  }

  std::map<std::vector<int>, std::string> boundary_lookup;
  std::vector<std::pair<int, int>> surfaces;
  gmsh::model::getEntities(surfaces, 2);
  for (const auto& [dim, tag] : surfaces) {
    std::vector<std::size_t> polygon_tags;
    std::vector<std::size_t> polygon_nodes;
    std::vector<int> polygon_sizes;
    gmsh::model::mesh::getPolygons(polygon_tags, polygon_nodes, polygon_sizes, tag);
    const std::string name = patch_name_for_surface(model, surface_mapping, tag);
    std::size_t position = 0;
    for (int size : polygon_sizes) {
      if (size < 3 || position + static_cast<std::size_t>(size) > polygon_nodes.size())
        throw std::runtime_error("gmsh DualMesh returned an invalid surface polygon");
      std::vector<int> key;
      key.reserve(static_cast<std::size_t>(size));
      for (int k = 0; k < size; ++k) {
        key.push_back(compact(polygon_nodes[position++]));
      }
      std::sort(key.begin(), key.end());
      boundary_lookup[key] = name;
    }
  }

  const std::array<double, 6> bounds = model.bbox();
  const double diagonal = std::max(
      norm(Vec3{bounds[3] - bounds[0], bounds[4] - bounds[1], bounds[5] - bounds[2]}), 1.0);
  const double tolerance = diagonal * 1e-5;
  auto classify_by_geometry = [&](const std::vector<int>& loop) -> std::string {
    const FaceGeometry geometry = face_geometry(points, loop);
    double best_score = std::numeric_limits<double>::infinity();
    std::string best_name;
    for (const FaceRecord& face : model.faces) {
      const bool inside = geometry.centroid.x >= face.bbox[0] - tolerance &&
                          geometry.centroid.x <= face.bbox[3] + tolerance &&
                          geometry.centroid.y >= face.bbox[1] - tolerance &&
                          geometry.centroid.y <= face.bbox[4] + tolerance &&
                          geometry.centroid.z >= face.bbox[2] - tolerance &&
                          geometry.centroid.z <= face.bbox[5] + tolerance;
      if (!inside) continue;
      const double direction_length = norm(face.direction);
      if (face.surface_type == "plane" && direction_length > 0.0) {
        const Vec3 normal = face.direction / direction_length;
        const double plane_distance = std::abs(dot(normal, geometry.centroid - face.centroid));
        if (plane_distance > tolerance) continue;
        const double alignment = std::abs(dot(geometry.normal, normal));
        if (alignment < 0.9) continue;
        const double score = plane_distance + (1.0 - alignment) * tolerance;
        if (score < best_score) {
          best_score = score;
          best_name = face.name;
        }
      } else {
        const double alignment = direction_length > 0.0
                                     ? std::abs(dot(geometry.normal, face.direction / direction_length))
                                     : 0.0;
        const double score = norm(geometry.centroid - face.centroid) + (1.0 - alignment) * tolerance;
        if (score < best_score) {
          best_score = score;
          best_name = face.name;
        }
      }
    }
    if (!best_name.empty()) return best_name;
    // 边界棱上的对偶面（如盒体棱边）跨两个 CAD 面，质心不一定落在单个面上；
    // 退化为按到各 CAD 曲面的几何距离选择最近面并保留告警计数。
    if (model.faces.empty())
      throw std::runtime_error("gmsh DualMesh boundary face cannot be matched: geometry has no faces");
    double best_distance = std::numeric_limits<double>::infinity();
    for (const FaceRecord& face : model.faces) {
      const double direction_length = norm(face.direction);
      double distance = norm(geometry.centroid - face.centroid);
      if (direction_length > 0.0) {
        const Vec3 normal = face.direction / direction_length;
        if (face.surface_type == "plane") {
          distance = std::abs(dot(normal, geometry.centroid - face.centroid));
        } else if (face.surface_type == "cylinder") {
          const Vec3 delta = geometry.centroid - face.axis_origin;
          const Vec3 radial = delta - normal * dot(delta, normal);
          distance = std::abs(norm(radial) - face.radius);
        }
      }
      if (distance < best_distance) {
        best_distance = distance;
        best_name = face.name;
      }
    }
    if (best_name.empty())
      throw std::runtime_error("gmsh DualMesh boundary face cannot be matched to a CAD surface");
    return best_name;
  };

  std::size_t boundary_faces = 0;
  std::size_t fallback_patches = 0;
  for (const auto& [key, count] : face_use) {
    if (count == 1) {
      ++boundary_faces;
      if (!boundary_lookup.contains(key)) {
        boundary_lookup[key] = classify_by_geometry(face_loop.at(key));
        ++fallback_patches;
      }
    } else if (count != 2) {
      throw std::runtime_error("gmsh DualMesh produced a non-manifold internal face");
    }
  }
  if (boundary_faces == 0)
    throw std::runtime_error("gmsh DualMesh produced no boundary faces");
  if (fallback_patches > 0) {
    backend::record(result, {{"boundary_polygon_fallbacks", fallback_patches}});
    result.warnings.push_back("gmsh DualMesh 表面多边形与多面体边界面不一致，已按 CAD 几何补齐 " +
                              std::to_string(fallback_patches) + " 个边界 patch 面");
  }
  PolyMesh mesh = from_cells(points, cells, boundary_lookup, patch_types);
  for (const Patch& patch : mesh.patches) {
    if (patch.name == "default")
      throw std::runtime_error("gmsh DualMesh produced an unlabelled boundary patch");
  }
  return mesh;
}

struct GmshAdapter final : backend::CadMesher {
  GmshSession session;
  const GeometryModel& model;
  std::map<int,int> surface_mapping;
  bool background;
  bool dual_plugin;
  bool gmsh_hybrid = false;
  bool gmsh_hex = false;
  bool voronoi = false;
  bool dual_layers = false;
  std::vector<int> bl_wall_tags;
  int bl_volume_tag = -1;
  int bl_layers = 0;
  double bl_size = 0.0, bl_ratio = 1.0, bl_thickness = 0.0;
  GmshAdapter(const GeometryModel& m, const Recipe& recipe,const backend::SizeField& sel,
              const backend::Resolved& resolved,MeshResult& result)
    : model(m),surface_mapping(prepare_gmsh(m,recipe,sel,result)),background(recipe.sizing.growth.has_value()),
      dual_plugin(recipe.backend.volume=="gmsh-dual"),
      gmsh_hybrid(recipe.backend.volume=="gmsh-hybrid"),
      gmsh_hex(recipe.backend.volume=="gmsh-hex"),
      dual_layers(providers::gmsh_dual_boundary_layer(recipe.backend)) {
    const auto& engine=recipe.backend;
    if(dual_plugin){
      // gmsh 5 默认 pdel3d；DualMesh 需要未优化的母网，OptimizeNetgen 也必须关闭，
      // 否则会在生成期改写母网并让插件产生重复顶点/退化多面体。
      gmsh::option::setNumber("Mesh.Algorithm3D", background ? 1 : 11);
      gmsh::option::setNumber("Mesh.Optimize", 0);
      gmsh::option::setNumber("Mesh.OptimizeNetgen", 0);
      const auto parameter = engine.parameters.find("voronoi");
      if (parameter != engine.parameters.end()) {
        if (parameter->second != 0.0 && parameter->second != 1.0)
          throw std::invalid_argument("backend.parameters.voronoi must be 0 or 1");
        voronoi = parameter->second != 0.0;
      }
      if (dual_layers) {
        if (!recipe.boundary_layer)
          throw std::invalid_argument("backend.parameters.boundary_layer=1 requires a boundary_layer recipe section");
        const BoundaryLayer& layer = *recipe.boundary_layer;
        const auto selection = resolved.find(layer.selection);
        if (selection == resolved.end() || selection->second.empty())
          throw std::invalid_argument("边界层选择为空：" + layer.selection);
        const std::set<int> selected(selection->second.begin(), selection->second.end());
        for (int face_id : selected) {
          bool matched = false;
          for (const auto& [tag, id] : surface_mapping) {
            if (id == face_id) {
              bl_wall_tags.push_back(tag);
              matched = true;
            }
          }
          if (!matched)
            throw std::runtime_error("gmsh BoundaryLayer cannot match wall CAD face " +
                                     std::to_string(face_id));
        }
        std::sort(bl_wall_tags.begin(), bl_wall_tags.end());
        bl_wall_tags.erase(std::unique(bl_wall_tags.begin(), bl_wall_tags.end()), bl_wall_tags.end());
        std::vector<std::pair<int, int>> volumes;
        gmsh::model::getEntities(volumes, 3);
        if (volumes.size() != 1)
          throw std::runtime_error("gmsh BoundaryLayer requires exactly one volume");
        bl_volume_tag = volumes.front().second;
        const PrismStats spacing = layer_spacing(layer, model.length_unit);
        bl_ratio = layer.growth_ratio;
        bl_layers = layer.layers;
        bl_size = spacing.heights_m.front() / model.length_unit;
        // 按插件 layerLaw 的累加顺序求总厚度，避免舍入多算一层。
        double width = bl_size;
        bl_thickness = 0.0;
        for (int i = 0; i < bl_layers; ++i) {
          bl_thickness += width;
          width *= bl_ratio;
        }
        if (!(bl_size > 0.0 && bl_thickness > 0.0 && std::isfinite(bl_thickness)))
          throw std::invalid_argument("棱柱层高度必须为有限正数");
      }
    } else if (gmsh_hybrid) {
      gmsh::option::setNumber("Mesh.Algorithm", 9);
      gmsh::option::setNumber("Mesh.Algorithm3D", 9);
      gmsh::option::setNumber("Mesh.RecombineAll", 1);
      gmsh::option::setNumber("Mesh.Recombine3DAll", 1);
      gmsh::option::setNumber("Mesh.Recombine3DPrisms", 1);
      gmsh::option::setNumber("Mesh.Recombine3DPyramids", 1);
      gmsh::option::setNumber("Mesh.Smoothing", 3);
      gmsh::option::setNumber("Mesh.MeshSizeExtendFromBoundary", 0);
      gmsh::option::setNumber("Mesh.OptimizeNetgen", 0);
    } else if (gmsh_hex) {
      gmsh::option::setNumber("Mesh.SubdivisionAlgorithm", 2);
      gmsh::option::setNumber("Mesh.OptimizeNetgen", 0);
    } else {
      if(engine.volume=="gmsh-delaunay")gmsh::option::setNumber("Mesh.Algorithm3D",1);
      if(engine.volume=="gmsh-frontal")gmsh::option::setNumber("Mesh.Algorithm3D",4);
    }
    std::string version;gmsh::option::getString("General.Version",version);
    backend::record(result,{{"gmsh_version",version},{"threads",parallel_threads()},{"surface",
        gmsh_hybrid ? "gmsh-pack-recombine" : "gmsh-frontal-delaunay"}});
  }
  TessellatedGeometry surface() override {return surface_from_gmsh(surface_mapping);}
  PolyMesh volume(const backend::Types& patch_types,MeshResult& result) override {
    if (dual_plugin) {
      double algorithm = 0;
      gmsh::option::getNumber("Mesh.Algorithm3D", algorithm);
      backend::record(result, {{"volume", "gmsh-dual"}, {"algorithm3d", algorithm},
                               {"volume_background_field", background}});
      try {
        gmsh::model::mesh::generate(3);
      } catch (const std::exception& error) {
        throw std::runtime_error(std::string("gmsh meshing failed: ") + error.what());
      }
      double tetrahedra = 0;
      gmsh::option::getNumber("Mesh.NbTetrahedra", tetrahedra);
      double parent_tets = tetrahedra;
      double parent_prisms = 0.0, parent_hexes = 0.0, parent_pyramids = 0.0;
      std::size_t bl_warnings = 0;
      if (dual_layers) {
        try {
          gmsh::plugin::setNumbers("BoundaryLayer", "Volumes",
                                   {static_cast<double>(bl_volume_tag)});
          std::vector<double> surfaces;
          surfaces.reserve(bl_wall_tags.size());
          for (int tag : bl_wall_tags) surfaces.push_back(static_cast<double>(tag));
          gmsh::plugin::setNumbers("BoundaryLayer", "Surfaces", surfaces);
          gmsh::plugin::setNumber("BoundaryLayer", "Size", bl_size);
          gmsh::plugin::setNumber("BoundaryLayer", "Ratio", bl_ratio);
          gmsh::plugin::setNumber("BoundaryLayer", "Thickness", bl_thickness);
          gmsh::plugin::setNumber("BoundaryLayer", "SmoothingLayers", 3);
          gmsh::plugin::setNumber("BoundaryLayer", "HighOrder", 1);
        } catch (const std::exception& error) {
          throw std::runtime_error(std::string("gmsh BoundaryLayer plugin setup failed: ") +
                                   error.what());
        }
        std::vector<std::string> log;
        gmsh::logger::start();
        try {
          gmsh::plugin::run("BoundaryLayer");
        } catch (const std::exception& error) {
          gmsh::logger::stop();
          throw std::runtime_error(std::string("gmsh BoundaryLayer plugin failed: ") +
                                   error.what());
        }
        gmsh::logger::get(log);
        gmsh::logger::stop();
        std::string errors;
        for (const std::string& message : log) {
          if (message.rfind("Error", 0) == 0) {
            if (!errors.empty()) errors += "; ";
            errors += message;
          } else if (message.rfind("Warning", 0) == 0) {
            ++bl_warnings;
            result.warnings.push_back("gmsh BoundaryLayer: " + message);
          }
        }
        if (!errors.empty())
          throw std::runtime_error("gmsh BoundaryLayer plugin failed: " + errors);
        parent_tets = static_cast<double>(element_count(4));
        parent_prisms = static_cast<double>(element_count(6));
        parent_hexes = static_cast<double>(element_count(5));
        parent_pyramids = static_cast<double>(element_count(7));
        if (parent_prisms + parent_hexes <= 0.0)
          throw std::runtime_error("gmsh BoundaryLayer plugin produced no prism layers");
      }
      try {
        gmsh::plugin::setNumber("DualMesh", "Voronoi", voronoi ? 1 : 0);
        gmsh::plugin::run("DualMesh");
      } catch (const std::exception& error) {
        throw std::runtime_error(std::string("gmsh DualMesh plugin failed: ") + error.what());
      }
      double polyhedra = 0, polygons = 0, nodes = 0;
      gmsh::option::getNumber("Mesh.NbPolyhedra", polyhedra);
      gmsh::option::getNumber("Mesh.NbPolygons", polygons);
      gmsh::option::getNumber("Mesh.NbNodes", nodes);
      if (!(polyhedra > 0))
        throw std::runtime_error("gmsh DualMesh plugin produced no polyhedra");
      const double parent_cells = parent_tets + parent_prisms + parent_hexes + parent_pyramids;
      result.dual_input_cells = static_cast<std::size_t>(parent_cells);
      backend::record(result, {{"parent_tets", parent_tets}, {"polyhedra", polyhedra},
                               {"polygons", polygons}, {"dual_nodes", nodes},
                               {"plugin", "DualMesh"}, {"voronoi", voronoi},
                               {"optimizer", "none"}});
      if (dual_layers) {
        backend::json surfaces = backend::json::array();
        for (int tag : bl_wall_tags) surfaces.push_back(tag);
        backend::record(result, {
            {"layer_mode", "dualized-polyhedra"},
            {"boundary_layer_plugin", "BoundaryLayer"},
            {"boundary_layer_sequence", "BoundaryLayer->DualMesh"},
            {"boundary_layer_warning_count", bl_warnings},
            {"parent_prisms", parent_prisms},
            {"parent_hexes", parent_hexes},
            {"parent_pyramids", parent_pyramids},
            {"parent_cells", parent_cells},
            {"bl_volume", bl_volume_tag},
            {"bl_surfaces", surfaces},
            {"bl_layers", bl_layers},
            {"bl_size", bl_size},
            {"bl_ratio", bl_ratio},
            {"bl_thickness", bl_thickness},
            {"bl_smoothing_layers", 3}});
      }
      return gmsh_dual_mesh(model, surface_mapping, patch_types, result);
    }
  double alg=0;gmsh::option::getNumber("Mesh.Algorithm3D",alg);
  const char* volume_name = gmsh_hybrid ? "gmsh-hybrid" :
                            gmsh_hex ? "gmsh-hex" : (alg==4?"gmsh-frontal":"gmsh-delaunay");
  backend::record(result,{{"volume",volume_name},{"algorithm3d",alg},
                          {"volume_background_field",alg==1 && background}});
  try {
    gmsh::model::mesh::generate(3);
  } catch (const std::exception& error) {
    throw std::runtime_error(std::string("gmsh meshing failed: ") + error.what());
  }

  if (!gmsh_hybrid && !gmsh_hex) {
    // Netgen 优化器能显著降低四面体的最大非正交角；未编译时退回默认优化器。
    try {
      gmsh::model::mesh::optimize("Netgen");
      backend::record(result,{{"optimizer","gmsh-Netgen"}});
    } catch (const std::exception& e) {
      backend::record(result,{{"optimizer_fallback_reason",e.what()}});
      try {
        gmsh::model::mesh::optimize("");backend::record(result,{{"optimizer","gmsh-default"}});
      } catch (const std::exception& error) {
        backend::record(result,{{"optimizer","none"},{"optimizer_error",error.what()}});
      }
    }
  } else {
    backend::record(result,{{"optimizer","none"}});
  }

  std::vector<Vec3> points;
  const auto node_index = read_nodes(points);

  std::vector<Cell> cells;
  for (int element_type : {4, 5, 6, 7}) {
    std::vector<std::size_t> element_tags;
    std::vector<std::size_t> element_nodes;
    try {
      gmsh::model::mesh::getElementsByType(element_type, element_tags, element_nodes);
    } catch (const std::exception&) {
      continue;
    }
    if (element_tags.empty()) {
      continue;
    }
    std::string element_name;
    int element_dim = 0;
    int element_order = 0;
    int nodes_per_element = 0;
    int primary_nodes = 0;
    std::vector<double> local_coordinates;
    gmsh::model::mesh::getElementProperties(element_type, element_name, element_dim,
                                            element_order, nodes_per_element, local_coordinates,
                                            primary_nodes);
    const std::string type = cell_type_for(element_type);
    if (type.empty() || nodes_per_element <= 0) {
      continue;
    }
    const std::size_t per_element = static_cast<std::size_t>(nodes_per_element);
    for (std::size_t element = 0; element < element_tags.size(); ++element) {
      Cell cell;
      cell.type = type;
      cell.nodes.reserve(per_element);
      for (std::size_t local = 0; local < per_element; ++local) {
        const std::size_t tag = element_nodes[element * per_element + local];
        const auto iterator = node_index.find(tag);
        if (iterator != node_index.end()) {
          cell.nodes.push_back(iterator->second);
        }
      }
      cells.push_back(std::move(cell));
    }
  }

  if (cells.empty()) {
    throw std::runtime_error("gmsh produced no volume cells");
  }

  if (gmsh_hybrid) {
    std::vector<std::size_t> trihedron_tags;
    std::vector<std::size_t> trihedron_nodes;
    try {
      gmsh::model::mesh::getElementsByType(140, trihedron_tags, trihedron_nodes);
    } catch (const std::exception&) {
      trihedron_tags.clear();
      trihedron_nodes.clear();
    }
    if (trihedron_nodes.size() != 4 * trihedron_tags.size())
      throw std::runtime_error("gmsh hybrid returned an invalid Trihedron element");
    std::vector<std::array<int, 4>> trihedra;
    trihedra.reserve(trihedron_tags.size());
    for (std::size_t index = 0; index < trihedron_tags.size(); ++index) {
      std::array<int, 4> vertices{};
      for (int k = 0; k < 4; ++k) {
        const auto iterator = node_index.find(trihedron_nodes[index * 4 + k]);
        if (iterator == node_index.end())
          throw std::runtime_error("gmsh hybrid Trihedron references an unknown node");
        vertices[k] = iterator->second;
      }
      trihedra.push_back(vertices);
    }
    split_hybrid_interfaces(points, cells, trihedra, result);
  }

  // 边界三角形/四边形 -> patch：按 gmsh 面实体标签映射回 CAD 面名字。
  std::map<std::vector<int>, std::string> boundary_lookup;
  visit_surface_faces(node_index,
    [&](int tag, int a, int b, int c) {
      std::vector<int> key{a, b, c};
      std::sort(key.begin(), key.end());
      boundary_lookup[key] = patch_name_for_surface(model, surface_mapping, tag);
    },
    [&](int tag, int a, int b, int c, int d) {
      std::vector<int> key{a, b, c, d};
      std::sort(key.begin(), key.end());
      boundary_lookup[key] = patch_name_for_surface(model, surface_mapping, tag);
    });

  backend::record_surface(points,boundary_lookup,result);
  return from_cells(points, cells, boundary_lookup, patch_types);
  }
};
}  // namespace
std::unique_ptr<backend::CadMesher> backend::gmsh_provider(const GeometryModel& m,const Recipe& r,const SizeField& field,const Resolved& resolved,MeshResult& result) {
  return std::make_unique<GmshAdapter>(m,r,field,resolved,result);
}
}  // namespace meshflow
