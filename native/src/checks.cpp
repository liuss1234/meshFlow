#include "meshflow/checks.hpp"
#include "meshflow/parallel.hpp"
#include <future>
#include "boundary_ring.hpp"
#include "fv_stencil.hpp"
#include "spatial_grid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <unordered_map>

#include <nlohmann/json.hpp>

#include "meshflow/mesh.hpp"
#include "volume_moments.hpp"

namespace meshflow {
namespace {

using json = nlohmann::json;

// Only independent, preallocated geometry slots are written concurrently.
// Keep topology, thresholds and all reductions in their original index order.
template<class F>
void geometry_slots(std::size_t count, F evaluate) {
  const std::size_t workers = std::min<std::size_t>(parallel_threads(), count / 4096);
  auto range = [&](std::size_t begin, std::size_t end) {
    for (std::size_t i = begin; i < end; ++i) evaluate(i);
  };
  if (workers < 2) return range(0, count);
  std::vector<std::future<void>> jobs;
  jobs.reserve(workers - 1);
  for (std::size_t w = 1; w < workers; ++w)
    jobs.push_back(std::async(std::launch::async, range, count * w / workers, count * (w + 1) / workers));
  range(0, count / workers);
  for (auto& job : jobs) job.get();  // propagate validation errors to the caller
}

constexpr double kRadToDeg = 180.0 / 3.14159265358979323846;

double triple(const Vec3& a, const Vec3& b, const Vec3& c) { return dot(a, cross(b, c)); }

std::vector<int> reversed(const std::vector<int>& nodes) {
  return {nodes.rbegin(), nodes.rend()};
}

std::vector<std::vector<int>> global_local_faces(const Cell& cell) {
  return cell_local_faces(cell);
}

// polyMesh 存储的面绕向对 owner 朝外、对 neighbour 朝内，这里统一成该单元朝外。
std::vector<std::vector<int>> stored_cell_faces(const PolyMesh& mesh, std::size_t cell_index,
                                                const Cell& cell) {
  if (cell_index < mesh.cell_faces.size() && !mesh.cell_faces[cell_index].empty()) {
    std::vector<std::vector<int>> faces;
    faces.reserve(mesh.cell_faces[cell_index].size());
    for (int face_index : mesh.cell_faces[cell_index]) {
      if (face_index < 0 || static_cast<std::size_t>(face_index) >= mesh.faces.size()) {
        continue;
      }
      const Face& face = mesh.faces[static_cast<std::size_t>(face_index)];
      faces.push_back(face.owner == static_cast<int>(cell_index) ? face.nodes
                                                                 : reversed(face.nodes));
    }
    return faces;
  }
  return global_local_faces(cell);
}

std::uint64_t edge_key(int a, int b) {
  const std::uint32_t low = static_cast<std::uint32_t>(std::min(a, b));
  const std::uint32_t high = static_cast<std::uint32_t>(std::max(a, b));
  return (static_cast<std::uint64_t>(low) << 32) | high;
}

double scaled_jacobian(const std::vector<Vec3>& points, const Cell& cell,
                       const std::vector<std::vector<int>>& faces) {
  if (cell.type!="tet" && cell.type!="hex" && cell.type!="prism" && cell.type!="pyramid")
    return std::numeric_limits<double>::quiet_NaN();
  // Use the stored outward winding, not sorted vertex IDs or a geometric
  // reorientation which could hide an inverted corner. 固定大小栈数组避免每单元
  // 构造 std::map/std::set 的堆分配。
  constexpr std::size_t kMaxNodes = 16;
  const std::size_t node_count = cell.nodes.size();
  if (node_count == 0 || node_count > kMaxNodes) {
    return 0;
  }
  std::array<int, kMaxNodes> prev_order{};
  std::array<int, kMaxNodes> next_order{};
  std::array<bool, kMaxNodes> seen{};
  std::array<unsigned char, kMaxNodes> neighbour_count{};
  std::array<std::array<int, kMaxNodes>, kMaxNodes> neighbours{};
  auto local_index = [&](int id) -> int {
    for (std::size_t node = 0; node < node_count; ++node) {
      if (cell.nodes[node] == id) {
        return static_cast<int>(node);
      }
    }
    return -1;
  };
  auto add_neighbour = [&](int node, int neighbour) {
    for (unsigned char k = 0; k < neighbour_count[node]; ++k) {
      if (neighbours[node][k] == neighbour) {
        return;
      }
    }
    if (neighbour_count[node] < kMaxNodes) {
      neighbours[node][neighbour_count[node]++] = neighbour;
    }
  };
  std::size_t unique_nodes = 0;
  const std::vector<int>* cap = nullptr;
  for (const auto& face : faces) {
    if (face.empty()) {
      continue;
    }
    if (face.size() == 3) {
      cap = &face;
    }
    const std::size_t count = face.size();
    for (std::size_t i = 0; i < count; ++i) {
      const int node = local_index(face[i]);
      if (node < 0) {
        return 0;
      }
      const int prev = face[(i + count - 1) % count];
      const int next = face[(i + 1) % count];
      add_neighbour(node, prev);
      add_neighbour(node, next);
      if (!seen[node]) {
        seen[node] = true;
        prev_order[node] = prev;
        next_order[node] = next;
        ++unique_nodes;
      }
    }
  }
  if (unique_nodes != node_count) {
    return 0;
  }
  if (cell.type == "prism") {
    if (cap == nullptr || node_count != 6) {
      return 0;
    }
    std::array<Vec3, 6> p{};
    std::array<int, 3> top{};
    for (int i = 0; i < 3; ++i) {
      const int id = (*cap)[2 - i];
      const int node = local_index(id);
      int other = -1;
      for (unsigned char k = 0; k < neighbour_count[node]; ++k) {
        const int candidate = neighbours[node][k];
        bool in_cap = false;
        for (int vertex : *cap) {
          if (vertex == candidate) {
            in_cap = true;
            break;
          }
        }
        if (in_cap) {
          continue;
        }
        if (other >= 0) {
          return 0;
        }
        other = candidate;
      }
      if (other < 0) {
        return 0;
      }
      for (int j = 0; j < i; ++j) {
        if (top[j] == other) {
          return 0;
        }
      }
      top[i] = other;
      p[i] = points.at(static_cast<std::size_t>(id));
      p[i + 3] = points.at(static_cast<std::size_t>(other));
    }
    return prism_scaled_jacobian(p);
  }
  double best = 1.0;
  for (std::size_t index = 0; index < node_count; ++index) {
    const unsigned char count = neighbour_count[index];
    if (cell.type == "pyramid" && count == 4) {
      continue;
    }
    if (count != 3) {
      return 0;
    }
    const int prev = prev_order[index];
    const int next = next_order[index];
    int other = -1;
    for (unsigned char k = 0; k < count; ++k) {
      const int candidate = neighbours[index][k];
      if (candidate == prev || candidate == next) {
        continue;
      }
      if (other >= 0) {
        return 0;
      }
      other = candidate;
    }
    if (other < 0) {
      return 0;
    }
    const int id = cell.nodes[index];
    const Vec3 o = points.at(static_cast<std::size_t>(id));
    const Vec3 x = points.at(static_cast<std::size_t>(prev)) - o;
    const Vec3 y = points.at(static_cast<std::size_t>(next)) - o;
    const Vec3 z = points.at(static_cast<std::size_t>(other)) - o;
    const double denom = norm(x) * norm(y) * norm(z);
    if (!(denom > 0)) {
      return 0;
    }
    best = std::min(best, triple(x, y, z) / denom);
  }
  return best;
}

double face_twist(const std::vector<Vec3>& points, const std::vector<int>& face, const Vec3& normal,
                  const Vec3& centroid) {
  double worst = 1.0;
  const std::size_t count = face.size();
  for (std::size_t index = 0; index < count; ++index) {
    const Vec3& p = points[static_cast<std::size_t>(face[index])];
    const Vec3& q = points[static_cast<std::size_t>(face[(index + 1) % count])];
    const Vec3 cross_value{(p.y - centroid.y) * (q.z - centroid.z) -
                               (p.z - centroid.z) * (q.y - centroid.y),
                           (p.z - centroid.z) * (q.x - centroid.x) -
                               (p.x - centroid.x) * (q.z - centroid.z),
                           (p.x - centroid.x) * (q.y - centroid.y) -
                               (p.y - centroid.y) * (q.x - centroid.x)};
    const double area = 0.5 * norm(cross_value);
    if (area <= 0.0) {
      continue;
    }
    const Vec3 triangle_normal = cross_value / (2.0 * area);
    worst = std::min(worst, dot(triangle_normal, normal));
  }
  return worst;
}

struct WorstRecorder {
  std::map<std::string, std::vector<std::pair<double, int>>> values;
  void record(const std::string& name, double value, int where) {
    values[name].emplace_back(value, where);
  }
};

std::map<std::string, long long> count_types(const PolyMesh& mesh) {
  std::map<std::string, long long> counts;
  for (const Cell& cell : mesh.cells) {
    ++counts[cell.type];
  }
  return counts;
}

Violation make_violation(const std::string& check, const std::string& severity, double limit,
                         double value, const std::string& unit) {
  Violation violation;
  violation.check = check;
  violation.severity = severity;
  violation.limit = limit;
  violation.value = value;
  violation.unit = unit;
  return violation;
}

std::array<double,3> quantiles(std::vector<double>& v) {
  if (v.empty()) return {};
  std::sort(v.begin(),v.end());
  auto at=[&](double p) {
    const double pos=p*(v.size()-1);
    const auto i=static_cast<std::size_t>(pos);
    return std::lerp(v[i],v[std::min(i+1,v.size()-1)],pos-i);
  };
  return {at(.05),at(.5),at(.95)};
}

// Follow shared triangular faces, never nearest points. A column terminating
// on an exterior face or in a cycle is not a complete wall-to-core stack.
void measure_layers(CheckReport& report,const PolyMesh& mesh,const std::vector<Vec3>& centers,
                    const std::vector<Vec3>& normals,const std::vector<Vec3>& fc,
                    const std::vector<double>& area,int target,const std::vector<std::string>& walls) {
  const bool variable=!mesh.layer_depths.empty();
  if (variable) {
    if (target && target!=mesh.requested_layers) throw std::invalid_argument("配方与逐面层数计划不匹配");
    target=mesh.requested_layers;
  }
  if (!target && !report.topology.cell_types.contains("prism")) return;
  const bool known=target>0;
  std::map<std::string,std::vector<std::pair<int,int>>> depth;
  for (const auto& patch:mesh.patches) {
    const auto it=mesh.layer_depths.lower_bound(patch.start);
    const bool planned=it!=mesh.layer_depths.end() && it->first<patch.start+patch.count;
    const bool requested=std::find(walls.begin(),walls.end(),patch.name)!=walls.end();
    if (patch.type!="wall" || (known && !requested && !planned)) continue;
    WallLayers s; s.variable=variable;
    std::vector<double> heights,distances,ratios;
    auto& stacks=depth[patch.name];
    for (int f=patch.start;f<patch.start+patch.count;++f) {
      const auto& wall=mesh.faces.at(f);
      int id=wall.owner,cap=f,n=0,last=-1;
      s.area_m2+=area[f];
      // v3: measure real contacts once, whether the core follows the
      // whole polygon or the last level retains a triangulated disk.
      if (auto it=mesh.polygon_stacks.find(f);it!=mesh.polygon_stacks.end()) {
        const auto& stack=it->second;
        heights.push_back(dot(fc[f]-fc[stack.bases.at(1)],normals[f]));
        distances.push_back(dot(fc[f]-volume_center(mesh,id,centers[id]),normals[f]));
        ++s.columns;
        stacks.emplace_back(f,static_cast<int>(stack.cells.size()));
        last=stack.cells.back();
        const auto c=volume_center(mesh,last,centers[last]);
        for (int j:stack.caps) {
          const auto& top=mesh.faces[j];
          const int far=top.owner==last?top.neighbour:top.owner;
          const auto normal=normals[j]*(top.owner==last?1.:-1.);
          const double from=dot(fc[j]-c,normal),to=dot(volume_center(mesh,far,centers[far])-fc[j],normal);
          if (from>0 && to>0) {
            ratios.push_back(to/from);
            if (to/from>s.max_transition_ratio) {s.max_transition_ratio=to/from;s.worst_transition_face=j;}
          }
        }
        continue;
      }
      std::set<int> seen;
      if (wall.nodes.size()==3) while (id>=0 && id<static_cast<int>(mesh.cell_faces.size()) &&
            mesh.cells.at(id).type=="prism" && seen.insert(id).second) {
        int next=-1;
        for (int other:mesh.cell_faces[id]) if (other!=cap && mesh.faces[other].nodes.size()==3) {
          if (next!=-1) {next=-1;break;}
          next=other;
        }
        if (next<0) break;
        if (!n) {
          heights.push_back(dot(fc[f]-fc[next],normals[f]));
          distances.push_back(dot(fc[f]-volume_center(mesh,id,centers[id]),normals[f]));
          ++s.columns;
        }
        ++n; last=id; cap=next;
        const auto& face=mesh.faces[cap];
        id=face.owner==id ? face.neighbour : face.owner;
      }
      if (id<0 || mesh.cells.at(id).type=="prism") n=0;
      const int expected=variable?(mesh.layer_depths.contains(f)?mesh.layer_depths.at(f):0):target;
      if (n>0 && (!known || n==expected)) {
        const auto normal=normals[cap]*(mesh.faces[cap].owner==last?1.:-1.);
        const double from=dot(fc[cap]-volume_center(mesh,last,centers[last]),normal);
        const double to=dot(volume_center(mesh,id,centers[id])-fc[cap],normal);
        if (from>0 && to>0) {
          const double ratio=to/from;
          ratios.push_back(ratio);
          if (ratio>s.max_transition_ratio) {s.max_transition_ratio=ratio; s.worst_transition_face=cap;}
        }
      }
      if (!known) target=std::max(target,n);
      stacks.emplace_back(f,n);
    }
    if (!s.columns && !known) continue;
    s.first_height_m=quantiles(heights); s.center_distance_m=quantiles(distances);
    s.transition_samples=static_cast<int>(ratios.size()); s.transition_ratio=quantiles(ratios);
    report.wall_layers.emplace(patch.name,s);
  }
  for (auto& [name,s]:report.wall_layers) {
    s.layers=target; s.target_known=known;
    for (auto [f,n]:depth.at(name)) {
      ++s.depth_histogram[n];
      if (n==target && n>0) {s.complete_area_m2+=area[f]; ++s.complete_columns;}
      const int expected=variable?(mesh.layer_depths.contains(f)?mesh.layer_depths.at(f):0):target;
      if (!n && variable && mesh.layer_depths.contains(f) && !expected &&
          mesh.cells.at(mesh.faces.at(f).owner).type!="prism") {
        ++s.terminated_facets; s.terminated_area_m2+=area[f];
        if (s.terminated_faces.size()<32) s.terminated_faces.push_back(f);
      } else if (n>0 && n==expected) {
        ++s.planned_columns;s.planned_area_m2+=area[f];
        if (n<target) {++s.reduced_columns;if (s.reduced_faces.size()<32) s.reduced_faces.push_back(f);}
      } else if (s.missing_faces.size()<32) s.missing_faces.push_back(f);
    }
  }
}

}  // namespace

// The wedge determinant is affine over each triangular section and quadratic
// along each generator. Test both ends AND any interior minimum of all three
// quadratics. The sign is exhaustive; the scaled magnitude is sampled there.
double prism_scaled_jacobian(const std::array<Vec3,6>& p) {
  double best=1;
  for (int i=0;i<3;++i) {
    const int j=(i+1)%3,k=(i+2)%3;
    const Vec3 u=p[j]-p[i], v=p[k]-p[i], w=p[i+3]-p[i];
    const Vec3 du=(p[j+3]-p[i+3])-u, dv=(p[k+3]-p[i+3])-v;
    const double a=triple(du,dv,w), b=triple(du,v,w)+triple(u,dv,w);
    auto test=[&](double t) {
      const auto x=u+du*t, y=v+dv*t;
      const double denom=norm(x)*norm(y)*norm(w);
      const double d=triple(x,y,w);
      const double tol=1e-14*std::max(norm(u),norm(u+du))*std::max(norm(v),norm(v+dv))*norm(w);
      best=std::min(best,denom>0 && std::abs(d)>tol ? d/denom : 0.0);
    };
    test(0); test(1);
    if (a>0 && b<0 && -b<2*a) test(-b/(2*a));
  }
  return best;
}

Criteria dualized_layer_criteria() {
  Criteria criteria;
  // DualMesh 的边界多边形可以是凹多边形；按顶点平均的扇形 face_twist 不适用。
  criteria.min_twist = -1.0;
  criteria.non_orthogonal_warn = kGenerationAngleTarget;
  // 近壁薄多面体法向尺寸远小于切向尺寸，长宽比上限按实验路径放宽；
  // 拓扑、体积、非正交 90°、偏斜度、面权重与体积比硬失败保持不变。
  criteria.aspect_ratio_fail = 1.0e5;
  return criteria;
}

Criteria load_criteria(const std::string& json_text) {
  json root;
  try {
    root = json::parse(json_text);
  } catch (const json::parse_error& error) {
    throw std::runtime_error(std::string("invalid criteria JSON: ") + error.what());
  }
  if (!root.is_object()) {
    throw std::runtime_error("invalid criteria JSON: root must be an object");
  }
  static const std::set<std::string> known = {
      "non_orthogonal_warn", "non_orthogonal_fail",   "skewness_fail",
      "aspect_ratio_fail",   "min_volume",            "min_face_weight",
      "min_volume_ratio",    "min_twist",             "max_concavity",
      "boundary_openness",   "cell_openness",         "duplicate_tolerance",
      "scaled_jacobian_warn", "worst_count"};
  std::string unknown;
  for (auto iterator = root.begin(); iterator != root.end(); ++iterator) {
    if (known.find(iterator.key()) == known.end()) {
      unknown += (unknown.empty() ? "" : ", ") + iterator.key();
    }
  }
  if (!unknown.empty()) {
    throw std::invalid_argument("unknown criteria keys: [" + unknown + "]");
  }

  Criteria criteria;
  auto number = [&root](const char* key, double& target) {
    if (root.contains(key) && root[key].is_number()) {
      target = root[key].get<double>();
    }
  };
  number("non_orthogonal_warn", criteria.non_orthogonal_warn);
  number("non_orthogonal_fail", criteria.non_orthogonal_fail);
  number("skewness_fail", criteria.skewness_fail);
  number("aspect_ratio_fail", criteria.aspect_ratio_fail);
  number("min_volume", criteria.min_volume);
  number("min_face_weight", criteria.min_face_weight);
  number("min_volume_ratio", criteria.min_volume_ratio);
  number("min_twist", criteria.min_twist);
  number("max_concavity", criteria.max_concavity);
  number("boundary_openness", criteria.boundary_openness);
  number("cell_openness", criteria.cell_openness);
  number("duplicate_tolerance", criteria.duplicate_tolerance);
  number("scaled_jacobian_warn", criteria.scaled_jacobian_warn);
  if (root.contains("worst_count") && root["worst_count"].is_number_integer()) {
    criteria.worst_count = root["worst_count"].get<int>();
  }
  return criteria;
}

CheckReport check_mesh(const PolyMesh& mesh, const Criteria& criteria,int target_layers,
                       const std::vector<std::string>& walls) {
  CheckReport report;
  report.criteria = criteria;

  if (criteria.worst_count<0) throw std::invalid_argument("worst_count must be non-negative");
  for (const auto& p:mesh.points)
    if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z))
      throw std::invalid_argument("non-finite mesh point");
  const std::size_t face_count = mesh.faces.size();
  const std::size_t cell_count = mesh.cells.size();
  const Vec3 defaults;

  Vec3 lower = defaults;
  Vec3 upper = defaults;
  if (!mesh.points.empty()) {
    lower = upper = mesh.points.front();
    for (const Vec3& point : mesh.points) {
      lower.x = std::min(lower.x, point.x);
      lower.y = std::min(lower.y, point.y);
      lower.z = std::min(lower.z, point.z);
      upper.x = std::max(upper.x, point.x);
      upper.y = std::max(upper.y, point.y);
      upper.z = std::max(upper.z, point.z);
    }
  }
  const double diagonal = std::max(norm(upper - lower), 1.0);

  std::vector<Vec3> centroids(face_count);
  std::vector<Vec3> normals(face_count);
  std::vector<double> areas(face_count);
  geometry_slots(face_count, [&](std::size_t index) {
    const auto& f=mesh.faces[index];
    if (f.owner<0 || static_cast<std::size_t>(f.owner)>=cell_count || f.neighbour< -1 ||
        f.neighbour==f.owner || (f.neighbour>=0 && static_cast<std::size_t>(f.neighbour)>=cell_count))
      throw std::invalid_argument("invalid owner/neighbour for face "+std::to_string(index));
    for (int v:f.nodes) if (v<0 || static_cast<std::size_t>(v)>=mesh.points.size())
      throw std::invalid_argument("invalid point index on face "+std::to_string(index));
    const FaceGeometry geometry = face_geometry(mesh.points, mesh.faces[index].nodes);
    centroids[index] = geometry.centroid;
    normals[index] = geometry.normal;
    areas[index] = geometry.area;
  });

  // 面翘曲角（STAR-CCM+ 网格单元翘曲质量口径）：d = max |(x_i - x_{i+1})·n|，
  // L = sqrt(Area)，warp = 2 atan(d / L)。三角面恒为 0，多边形面反映平面度。
  std::vector<double> face_warp;
  face_warp.reserve(face_count);
  for (std::size_t index = 0; index < face_count; ++index) {
    const auto& f = mesh.faces[index];
    if (areas[index] <= 0.0 || f.nodes.size() < 3) continue;
    const double nl = norm(normals[index]);
    if (!(nl > 0.0)) continue;
    const Vec3 unit = normals[index] / nl;
    double d = 0.0;
    for (std::size_t j = 0; j < f.nodes.size(); ++j) {
      const Vec3& a = mesh.points[static_cast<std::size_t>(f.nodes[j])];
      const Vec3& b = mesh.points[static_cast<std::size_t>(f.nodes[(j + 1) % f.nodes.size()])];
      d = std::max(d, std::abs(dot(a - b, unit)));
    }
    const double length = std::sqrt(areas[index]);
    const double warp = 2.0 * std::atan(d / length) * kRadToDeg;
    face_warp.push_back(warp);
    if (warp > 20.0) ++report.metrics.warp_faces_over_20_deg;
    if (warp > 50.0) ++report.metrics.warp_faces_over_50_deg;
  }
  if (!face_warp.empty()) {
    report.metrics.max_face_warp_deg = *std::max_element(face_warp.begin(), face_warp.end());
    report.metrics.avg_face_warp_deg =
        std::accumulate(face_warp.begin(), face_warp.end(), 0.0) /
        static_cast<double>(face_warp.size());
    std::sort(face_warp.begin(), face_warp.end());
    report.metrics.p95_face_warp_deg =
        face_warp[static_cast<std::size_t>((face_warp.size() - 1) * 0.95)];
  }

  std::vector<Vec3> cell_centroids(cell_count);
  std::vector<double> volumes(cell_count, 0.0);
  std::vector<std::vector<std::vector<int>>> oriented_faces(cell_count);
  geometry_slots(cell_count, [&](std::size_t index) {
    const Cell& cell = mesh.cells[index];
    std::vector<int> unique = cell.nodes;
    std::sort(unique.begin(), unique.end());
    unique.erase(std::unique(unique.begin(), unique.end()), unique.end());
    Vec3 center;
    for (int node : unique) {
      if (node >= 0 && static_cast<std::size_t>(node) < mesh.points.size()) {
        center += mesh.points[static_cast<std::size_t>(node)];
      }
    }
    if (!unique.empty()) {
      center = center / static_cast<double>(unique.size());
    }
    cell_centroids[index] = center;
    oriented_faces[index] = stored_cell_faces(mesh, index, cell);
    volumes[index] = shell_volume(mesh.points, oriented_faces[index],center);
  });

  // Fluent 风格正交质量 Orthogonal Quality（OQ）：对每个单元取所有面：
  // 面法向与“单元质心→面质心”单位向量夹角余弦，以及内部面两侧
  // “面法向 vs 两单元质心连线”余弦的最小值；1 最佳，负值表示面不可见/凹单元。
  std::vector<double> cell_orthogonal_quality(cell_count, 1.0);
  for (std::size_t index = 0; index < face_count; ++index) {
    const Face& face = mesh.faces[index];
    if (face.owner < 0 || static_cast<std::size_t>(face.owner) >= cell_count ||
        areas[index] <= 0.0) {
      continue;
    }
    const double normal_length = norm(normals[index]);
    if (!(normal_length > 0.0)) continue;
    const Vec3 unit_normal = normals[index] / normal_length;
    const auto owner = static_cast<std::size_t>(face.owner);
    const Vec3 owner_to_face = centroids[index] - cell_centroids[owner];
    const double owner_length = norm(owner_to_face);
    if (owner_length > 0.0) {
      cell_orthogonal_quality[owner] =
          std::min(cell_orthogonal_quality[owner],
                   std::clamp(dot(unit_normal, owner_to_face) / owner_length, -1.0, 1.0));
    }
    if (face.neighbour < 0 || static_cast<std::size_t>(face.neighbour) >= cell_count) {
      continue;
    }
    const auto neighbour = static_cast<std::size_t>(face.neighbour);
    const Vec3 neighbour_to_face = centroids[index] - cell_centroids[neighbour];
    const double neighbour_length = norm(neighbour_to_face);
    if (neighbour_length > 0.0) {
      // neighbour 外法向与 owner 相反，因此面法向对 neighbour 的余弦取负。
      const double cosine = std::clamp(dot(unit_normal, neighbour_to_face) / neighbour_length,
                                       -1.0, 1.0);
      cell_orthogonal_quality[neighbour] =
          std::min(cell_orthogonal_quality[neighbour], -cosine);
    }
    const Vec3 owner_to_neighbour = cell_centroids[neighbour] - cell_centroids[owner];
    const double centre_distance = norm(owner_to_neighbour);
    if (centre_distance > 0.0) {
      const double cosine = std::clamp(dot(unit_normal, owner_to_neighbour) / centre_distance,
                                       -1.0, 1.0);
      cell_orthogonal_quality[owner] = std::min(cell_orthogonal_quality[owner], cosine);
      cell_orthogonal_quality[neighbour] = std::min(cell_orthogonal_quality[neighbour], cosine);
    }
  }
  double min_orthogonal_quality = 1.0;
  double avg_orthogonal_quality = 1.0;
  if (!cell_orthogonal_quality.empty()) {
    min_orthogonal_quality = *std::min_element(cell_orthogonal_quality.begin(),
                                               cell_orthogonal_quality.end());
    avg_orthogonal_quality =
        std::accumulate(cell_orthogonal_quality.begin(), cell_orthogonal_quality.end(), 0.0) /
        static_cast<double>(cell_orthogonal_quality.size());
  }

  std::vector<Violation> violations;
  if (!cell_count) violations.push_back(make_violation("empty_mesh","error",1,0,"cells"));
  WorstRecorder worst;

  // ---------------------------------------------------------------- 拓扑
  std::unordered_map<std::uint64_t, int> edge_faces;
  edge_faces.reserve(face_count * 4 + 8);
  std::vector<int> degenerate;
  for (std::size_t index = 0; index < face_count; ++index) {
    const std::vector<int>& face = mesh.faces[index].nodes;
    const std::size_t count = face.size();
    bool distinct = count >= 3;
    if (distinct && count <= 8) {
      for (std::size_t left = 0; left < count && distinct; ++left) {
        for (std::size_t right = left + 1; right < count; ++right) {
          if (face[left] == face[right]) {
            distinct = false;
            break;
          }
        }
      }
    } else if (distinct) {
      std::vector<int> sorted(face);
      std::sort(sorted.begin(), sorted.end());
      distinct = std::adjacent_find(sorted.begin(), sorted.end()) == sorted.end();
    }
    if (!distinct || areas[index] <= diagonal * diagonal * 1e-14) {
      degenerate.push_back(static_cast<int>(index));
    }
    for (std::size_t position = 0; position < count; ++position) {
      ++edge_faces[edge_key(face[position], face[(position + 1) % count])];
    }
  }
  long long max_edge_faces = 0;
  long long boundary_edges = 0;
  for (const auto& [key, count] : edge_faces) {
    max_edge_faces = std::max<long long>(max_edge_faces, count);
    if (count == 1) {
      ++boundary_edges;
    }
  }

  std::vector<int> orientation_errors, undefined_projection;
  for (std::size_t index = 0; index < face_count; ++index) {
    const Face& face = mesh.faces[index];
    if (face.neighbour < 0) {
      continue;
    }
    const std::size_t owner = static_cast<std::size_t>(face.owner);
    const std::size_t neighbour = static_cast<std::size_t>(face.neighbour);
    if (owner >= cell_count || neighbour >= cell_count) {
      continue;
    }
    const Vec3 direction = cell_centroids[neighbour] - cell_centroids[owner];
    const double projection = dot(normals[index], direction);
    if (projection < 0.0) {
      orientation_errors.push_back(static_cast<int>(index));
    } else if (projection == 0.0 && areas[index] > 0.0) {
      // 90 degrees is not an angle violation. In this singular case
      // face interpolation has no defined weight; never silently skip it.
      undefined_projection.push_back(static_cast<int>(index));
    }
  }

  long long duplicate_points = 0;
  const double tolerance = diagonal * criteria.duplicate_tolerance;
  if (tolerance > 0.0 && mesh.points.size() > 1) {
    // 空间哈希 + 27 邻域精确距离判定：量化分桶会让位于桶边界两侧、
    // 实际距离小于容差的近重合点落入不同桶而漏检；这里对每个点检查
    // 所在桶及相邻 26 个桶，并用并查集按真实距离 <= tolerance 合并。
    const std::size_t point_count = mesh.points.size();
    std::vector<int> parent(point_count);
    std::iota(parent.begin(), parent.end(), 0);
    std::function<int(int)> find_point = [&parent, &find_point](int node) {
      if (parent[static_cast<std::size_t>(node)] != node) {
        parent[static_cast<std::size_t>(node)] =
            find_point(parent[static_cast<std::size_t>(node)]);
      }
      return parent[static_cast<std::size_t>(node)];
    };
    auto unite = [&](int left, int right) {
      left = find_point(left);
      right = find_point(right);
      if (left != right) parent[static_cast<std::size_t>(left)] = right;
    };
    std::unordered_map<detail::GridKey, std::vector<int>, detail::GridKeyHash> buckets;
    buckets.reserve(point_count * 2 + 1);
    const double tolerance2 = tolerance * tolerance;
    for (std::size_t index = 0; index < point_count; ++index) {
      const Vec3& point = mesh.points[index];
      const detail::GridKey key{std::llround(point.x / tolerance),
                                std::llround(point.y / tolerance),
                                std::llround(point.z / tolerance)};
      for (long long dx = -1; dx <= 1; ++dx) {
        for (long long dy = -1; dy <= 1; ++dy) {
          for (long long dz = -1; dz <= 1; ++dz) {
            const auto bucket =
                buckets.find(detail::GridKey{key.x + dx, key.y + dy, key.z + dz});
            if (bucket == buckets.end()) continue;
            for (int other : bucket->second) {
              const Vec3& candidate = mesh.points[static_cast<std::size_t>(other)];
              const double delta_x = point.x - candidate.x;
              const double delta_y = point.y - candidate.y;
              const double delta_z = point.z - candidate.z;
              if (delta_x * delta_x + delta_y * delta_y + delta_z * delta_z <= tolerance2) {
                unite(static_cast<int>(index), other);
              }
            }
          }
        }
      }
      buckets[key].push_back(static_cast<int>(index));
    }
    // 每个连通簇只保留一个点，其余计为冗余重合点。
    for (std::size_t index = 0; index < point_count; ++index) {
      if (find_point(static_cast<int>(index)) != static_cast<int>(index)) ++duplicate_points;
    }
  }

  std::vector<int> parent(cell_count);
  std::iota(parent.begin(), parent.end(), 0);
  std::function<int(int)> find = [&parent, &find](int node) {
    if (parent[static_cast<std::size_t>(node)] != node) {
      parent[static_cast<std::size_t>(node)] = find(parent[static_cast<std::size_t>(node)]);
    }
    return parent[static_cast<std::size_t>(node)];
  };
  long long internal_faces = 0;
  for (const Face& face : mesh.faces) {
    if (face.neighbour < 0 || face.owner < 0 ||
        static_cast<std::size_t>(face.owner) >= cell_count ||
        static_cast<std::size_t>(face.neighbour) >= cell_count) {
      continue;
    }
    ++internal_faces;
    const int left = find(face.owner);
    const int right = find(face.neighbour);
    if (left != right) {
      parent[static_cast<std::size_t>(left)] = right;
    }
  }
  long long components = 0;
  if (cell_count > 0) {
    std::set<int> roots;
    for (std::size_t index = 0; index < cell_count; ++index) {
      roots.insert(find(static_cast<int>(index)));
    }
    components = static_cast<long long>(roots.size());
  }

  report.topology.points = static_cast<long long>(mesh.points.size());
  report.topology.faces = static_cast<long long>(face_count);
  report.topology.internal_faces = internal_faces;
  report.topology.boundary_faces = static_cast<long long>(face_count) - internal_faces;
  report.topology.cells = static_cast<long long>(cell_count);
  report.topology.cell_types = count_types(mesh);
  report.topology.duplicate_points = duplicate_points;
  report.topology.degenerate_faces = static_cast<long long>(degenerate.size());
  report.topology.max_edge_faces = max_edge_faces;
  report.topology.boundary_edges = boundary_edges;
  report.topology.disconnected_regions = components;
  report.topology.orientation_errors = static_cast<long long>(orientation_errors.size());

  auto trunced = [&criteria](const std::vector<int>& values) {
    std::vector<int> sample(values.begin(),
                            values.begin() + std::min<std::size_t>(values.size(),
                                                                 static_cast<std::size_t>(
                                                                     criteria.worst_count)));
    return sample;
  };

  if (!degenerate.empty()) {
    Violation violation = make_violation("degenerate_faces", "error", 0.0,
                                         static_cast<double>(degenerate.size()), "count");
    violation.sample = trunced(degenerate);
    violations.push_back(violation);
  }
  if (!undefined_projection.empty()) {
    Violation violation = make_violation("undefined_face_projection", "error", 0.0,
                                         static_cast<double>(undefined_projection.size()), "count");
    violation.sample = trunced(undefined_projection);
    violations.push_back(violation);
  }
  if (!orientation_errors.empty()) {
    Violation violation = make_violation("face_orientation", "error", 0.0,
                                         static_cast<double>(orientation_errors.size()), "count");
    violation.sample = trunced(orientation_errors);
    violations.push_back(violation);
  }
  if (duplicate_points > 0) {
    violations.push_back(make_violation("duplicate_points", "warning", 0.0,
                                        static_cast<double>(duplicate_points), "count"));
  }
  if (components > 1) {
    violations.push_back(make_violation("disconnected_cells", "warning", 1.0,
                                        static_cast<double>(components), "components"));
  }

  // ---------------------------------------------------------------- 几何指标
  double non_ortho_max = 0.0;
  double non_ortho_total = 0.0;
  long long non_ortho_violations = 0, non_ortho_warnings = 0;
  double skew_max=0, skew_sum=0;
  std::size_t skew_samples=0;
  double weight_min = 1.0;
  double volume_ratio_min = std::numeric_limits<double>::infinity();
  for (std::size_t index = 0; index < face_count; ++index) {
    const Face& face = mesh.faces[index];
    if (face.neighbour < 0 || face.owner < 0 || areas[index] <= 0.0 ||
        static_cast<std::size_t>(face.owner) >= cell_count ||
        static_cast<std::size_t>(face.neighbour) >= cell_count) {
      continue;
    }
    const Vec3 direction =
        cell_centroids[static_cast<std::size_t>(face.neighbour)] -
        cell_centroids[static_cast<std::size_t>(face.owner)];
    const double distance = norm(direction);
    if (distance <= 0.0) {
      continue;
    }
    const Vec3 normal = normals[index];
    const double cosine = std::clamp(dot(normal, direction) / distance, -1.0, 1.0);
    const double angle = std::acos(cosine) * kRadToDeg;
    non_ortho_max = std::max(non_ortho_max, angle);
    non_ortho_total += angle;
    if (angle > criteria.non_orthogonal_warn) ++non_ortho_warnings;
    if (angle > criteria.non_orthogonal_fail) {
      ++non_ortho_violations;
    }
    worst.record("non_orthogonality", angle, static_cast<int>(index));

    const double plane_cosine = dot(normal, direction);
    if (std::abs(plane_cosine) > 0.0) {
      const double parameter =
          dot(normal, centroids[index] - cell_centroids[static_cast<std::size_t>(face.owner)]) /
          plane_cosine;
      const Vec3 intersection =
          cell_centroids[static_cast<std::size_t>(face.owner)] + direction * parameter;
      const double skew = norm(centroids[index] - intersection) / distance;
      skew_max = std::max(skew_max, skew);
      report.metrics.skew_faces_over_limit+=skew>criteria.skewness_fail;
      skew_sum+=skew; ++skew_samples;
      worst.record("skewness", skew, static_cast<int>(index));

      double weight =
          dot(normal, centroids[index] - cell_centroids[static_cast<std::size_t>(face.owner)]) /
          plane_cosine;
      weight = std::clamp(weight, 0.0, 1.0);
      weight = std::min(weight, 1.0 - weight);
      report.metrics.low_weight_faces+=weight<criteria.min_face_weight;
      weight_min = std::min(weight_min, weight);
      worst.record("face_weight", weight, static_cast<int>(index));
    }

    const double owner_volume = std::abs(volumes[static_cast<std::size_t>(face.owner)]);
    const double neighbour_volume = std::abs(volumes[static_cast<std::size_t>(face.neighbour)]);
    if (std::max(owner_volume, neighbour_volume) > 0.0) {
      const double ratio = std::min(owner_volume, neighbour_volume) /
                           std::max(owner_volume, neighbour_volume);
      volume_ratio_min = std::min(volume_ratio_min, ratio);
      worst.record("volume_ratio", ratio, static_cast<int>(index));
    }
  }
  const double non_ortho_avg =
      non_ortho_total / static_cast<double>(std::max<long long>(1, internal_faces));

  std::vector<int> crossed;
  double twist_min = 1.0;
  for (std::size_t index = 0; index < face_count; ++index) {
    const auto& face=mesh.faces[index];
    if(face.neighbour<0 && crossed_planar_ring(mesh.points,face.nodes,normals[index]))crossed.push_back(int(index));
    if (areas[index] <= 0.0 || mesh.faces[index].nodes.size() < 4) {
      continue;
    }
    const double twist =
        face_twist(mesh.points, mesh.faces[index].nodes, normals[index], centroids[index]);
    twist_min = std::min(twist_min, twist);
    worst.record("face_twist", twist, static_cast<int>(index));
  }

  Vec3 boundary_vector;
  double boundary_area = 0.0;
  for (std::size_t index = 0; index < face_count; ++index) {
    const Face& face = mesh.faces[index];
    if (face.neighbour >= 0 || face.owner < 0 ||
        static_cast<std::size_t>(face.owner) >= cell_count) {
      continue;
    }
    boundary_vector += normals[index] * areas[index];
    boundary_area += areas[index];
  }
  const double boundary_openness =
      boundary_area > 0.0 ? norm(boundary_vector) / boundary_area : 0.0;

  double cell_openness = 0.0;
  double concavity_max = 0.0;
  double aspect_max = 0.0;
  double sj_min = std::numeric_limits<double>::infinity();
  double hex_sj_min = std::numeric_limits<double>::infinity();
  int sj_cell = -1;
  int hex_sj_cell = -1;
  int min_volume_cell = -1;
  std::vector<int> non_closed_cells, winding_conflicts, invalid_sj;
  std::map<std::string, std::vector<double>> sj_by_type;
  std::map<std::string, std::pair<double, double>> dihedral_by_type;
  struct CellEdgeUse {
    std::uint64_t key;
    int face;
    int direction;
  };
  std::vector<Vec3> face_normals;
  std::vector<CellEdgeUse> cell_edge_uses;
  cell_edge_uses.reserve(64);

  for (std::size_t index = 0; index < cell_count; ++index) {
    const Cell& cell = mesh.cells[index];
    const std::vector<std::vector<int>>& faces = oriented_faces[index];
    face_normals.clear();
    face_normals.reserve(faces.size());
    Vec3 closure;
    double face_area_sum = 0.0;
    for (const std::vector<int>& face : faces) {
      const FaceGeometry geometry = face_geometry(mesh.points, face);
      face_normals.push_back(geometry.normal);
      closure += geometry.normal * geometry.area;
      face_area_sum += geometry.area;
      if (geometry.area <= 0.0) {
        continue;
      }
      const Vec3 direction = geometry.centroid - cell_centroids[index];
      const double length = norm(direction);
      if (length <= 0.0) {
        continue;
      }
      const double cosine = std::clamp(dot(geometry.normal, direction) / length, -1.0, 1.0);
      const double angle = std::acos(cosine) * kRadToDeg;
      concavity_max = std::max(concavity_max, angle - 90.0);
    }
    if (face_area_sum > 0.0) {
      cell_openness = std::max(cell_openness, norm(closure) / face_area_sum);
    }

    cell_edge_uses.clear();
    double minimum_edge = std::numeric_limits<double>::infinity();
    double maximum_edge = 0.0;
    for (std::size_t face_index = 0; face_index < faces.size(); ++face_index) {
      const std::vector<int>& face = faces[face_index];
      const std::size_t count = face.size();
      for (std::size_t position = 0; position < count; ++position) {
        const int a = face[position];
        const int b = face[(position + 1) % count];
        cell_edge_uses.push_back(
            {edge_key(a, b), static_cast<int>(face_index), a < b ? 1 : -1});
        const double length = norm(mesh.points[static_cast<std::size_t>(a)] -
                                   mesh.points[static_cast<std::size_t>(b)]);
        minimum_edge = std::min(minimum_edge, length);
        maximum_edge = std::max(maximum_edge, length);
      }
    }
    if (maximum_edge > 0.0 && minimum_edge > 0.0) {
      const double aspect = maximum_edge / minimum_edge;
      aspect_max = std::max(aspect_max, aspect);
      worst.record("aspect_ratio", aspect, static_cast<int>(index));
    }

    const double sj = cell.type=="polyhedron" ? std::numeric_limits<double>::quiet_NaN() :
        scaled_jacobian(mesh.points,cell,faces);
    if (sj<=0) invalid_sj.push_back(static_cast<int>(index));
    if (std::isfinite(sj)) {
      sj_by_type[cell.type].push_back(sj);
      if (sj < sj_min) {
        sj_min = sj;
        sj_cell = static_cast<int>(index);
      }
      if (cell.type == "hex" && sj < hex_sj_min) {
        hex_sj_min = sj;
        hex_sj_cell = static_cast<int>(index);
      }
      worst.record("scaled_jacobian", sj, static_cast<int>(index));
    }

    std::sort(cell_edge_uses.begin(), cell_edge_uses.end(),
              [](const CellEdgeUse& left, const CellEdgeUse& right) {
                return left.key < right.key;
              });
    bool closed = !cell_edge_uses.empty(), conflict = false;
    double low = std::numeric_limits<double>::infinity();
    double high = -std::numeric_limits<double>::infinity();
    for (std::size_t begin = 0; begin < cell_edge_uses.size();) {
      std::size_t end = begin + 1;
      int balance = cell_edge_uses[begin].direction;
      while (end < cell_edge_uses.size() && cell_edge_uses[end].key == cell_edge_uses[begin].key) {
        balance += cell_edge_uses[end].direction;
        ++end;
      }
      if (end - begin != 2) {
        closed = false;
      } else {
        if (balance != 0) {
          conflict = true;
        }
        // 二面角：外法向夹角 θ 对应内二面角 180°-θ。
        const double cosine =
            std::clamp(dot(face_normals[static_cast<std::size_t>(cell_edge_uses[begin].face)],
                           face_normals[static_cast<std::size_t>(cell_edge_uses[begin + 1].face)]),
                       -1.0, 1.0);
        const double angle = 180.0 - std::acos(cosine) * kRadToDeg;
        low = std::min(low, angle);
        high = std::max(high, angle);
      }
      begin = end;
    }
    if (!closed) non_closed_cells.push_back(static_cast<int>(index));
    if (conflict) winding_conflicts.push_back(static_cast<int>(index));
    // Open or inconsistently wound cells have no reference-independent volume.
    // Keep the origin flux as a diagnostic for old files; never accept them.
    if (!closed || conflict) volumes[index]=shell_volume(mesh.points,faces,{});
    if (high >= low) {
      auto iterator = dihedral_by_type.find(cell.type);
      if (iterator == dihedral_by_type.end()) {
        dihedral_by_type[cell.type] = {low, high};
      } else {
        iterator->second.first = std::min(iterator->second.first, low);
        iterator->second.second = std::max(iterator->second.second, high);
      }
    }

    if (min_volume_cell < 0 || volumes[index] < volumes[static_cast<std::size_t>(min_volume_cell)]) {
      min_volume_cell = static_cast<int>(index);
    }
    worst.record("cell_volume", volumes[index], static_cast<int>(index));
  }

  report.topology.winding_conflict_cells = static_cast<long long>(winding_conflicts.size());
  if (!winding_conflicts.empty()) {
    auto v=make_violation("cell_edge_winding","error",0,winding_conflicts.size(),"cells");
    v.sample=trunced(winding_conflicts); v.count=static_cast<int>(winding_conflicts.size());
    violations.push_back(v);
  }
  report.topology.non_closed_cells = static_cast<long long>(non_closed_cells.size());
  if (!non_closed_cells.empty()) {
    Violation violation = make_violation("cell_edge_incidence", "error", 2.0,
                                         static_cast<double>(non_closed_cells.size()), "cells");
    violation.sample = trunced(non_closed_cells);
    violations.push_back(violation);
  }

  std::vector<int> negative;
  for (std::size_t index = 0; index < cell_count; ++index) {
    if (volumes[index] <= 0.0) {
      negative.push_back(static_cast<int>(index));
    }
  }
  double min_volume = 0.0;
  if (!volumes.empty()) {
    min_volume = *std::min_element(volumes.begin(), volumes.end());
  }
  if (!negative.empty()) {
    Violation violation =
        make_violation("non_positive_volume", "error", 0.0, min_volume, "m^3");
    violation.count = static_cast<int>(negative.size());
    violation.sample = trunced(negative);
    violations.push_back(violation);
  } else if (min_volume < criteria.min_volume) {
    Violation violation = make_violation("min_volume", "warning", criteria.min_volume, min_volume,
                                         "m^3");
    if (min_volume_cell >= 0) {
      violation.sample = {min_volume_cell};
    }
    violations.push_back(violation);
  }

  if (non_ortho_max > criteria.non_orthogonal_fail) {
    Violation violation = make_violation("non_orthogonality", "error",
                                         criteria.non_orthogonal_fail, non_ortho_max, "deg");
    violation.count = static_cast<int>(non_ortho_violations);
    violations.push_back(violation);
  } else if (non_ortho_max > criteria.non_orthogonal_warn) {
    Violation violation = make_violation("non_orthogonality", "warning",
                                         criteria.non_orthogonal_warn, non_ortho_max, "deg");
    violation.count = static_cast<int>(non_ortho_warnings);
    violations.push_back(violation);
  }
  if (skew_max > criteria.skewness_fail) {
    violations.push_back(
        make_violation("skewness", "error", criteria.skewness_fail, skew_max, "-"));
    violations.back().count=static_cast<int>(report.metrics.skew_faces_over_limit);
  }
  if (aspect_max > criteria.aspect_ratio_fail) {
    violations.push_back(make_violation("aspect_ratio", "error", criteria.aspect_ratio_fail,
                                        aspect_max, "-"));
  }
  if (weight_min < criteria.min_face_weight) {
    violations.push_back(
        make_violation("face_weight", "error", criteria.min_face_weight, weight_min, "-"));
    violations.back().count=static_cast<int>(report.metrics.low_weight_faces);
  }
  if (std::isfinite(volume_ratio_min) && volume_ratio_min < criteria.min_volume_ratio) {
    violations.push_back(make_violation("volume_ratio", "warning", criteria.min_volume_ratio,
                                        volume_ratio_min, "-"));
  }
  if(!crossed.empty()){
    auto v=make_violation("boundary_self_intersection","error",0.,double(crossed.size()),"faces");
    v.count=int(crossed.size());v.sample=trunced(crossed);violations.push_back(v);
  }
  if (twist_min < criteria.min_twist) {
    violations.push_back(
        make_violation("face_twist", "warning", criteria.min_twist, twist_min, "-"));
  }
  if (concavity_max > criteria.max_concavity) {
    violations.push_back(
        make_violation("cell_concavity", "error", criteria.max_concavity, concavity_max, "deg"));
  }
  if (boundary_openness > criteria.boundary_openness) {
    violations.push_back(make_violation("boundary_openness", "error", criteria.boundary_openness,
                                        boundary_openness, "-"));
  }
  if (cell_openness > criteria.cell_openness) {
    violations.push_back(
        make_violation("cell_openness", "error", criteria.cell_openness, cell_openness, "-"));
  }
  if (!invalid_sj.empty()) {
    auto v=make_violation("non_positive_jacobian","error",0,sj_min,"-");
    v.count=static_cast<int>(invalid_sj.size());
    invalid_sj.resize(std::min<std::size_t>(invalid_sj.size(),std::max(1,criteria.worst_count)));
    v.sample=invalid_sj; violations.push_back(v);
  }
  if (hex_sj_cell >= 0 && hex_sj_min < criteria.scaled_jacobian_warn) {
    Violation violation = make_violation("hex_scaled_jacobian", "warning",
                                         criteria.scaled_jacobian_warn, hex_sj_min, "-");
    violation.sample = {hex_sj_cell};
    violations.push_back(violation);
  }

  measure_layers(report,mesh,cell_centroids,normals,centroids,areas,target_layers,walls);
  for (const auto& [name,s]:report.wall_layers) {
    if (s.terminated_facets) {
      auto v=make_violation("feature_termination",s.columns?"warning":"error",0,s.terminated_facets,"faces");
      v.sample=s.terminated_faces; v.count=s.terminated_facets; violations.push_back(v);
    }
    if (s.missing_faces.empty()) continue;
    auto v=make_violation("incomplete_layers",s.target_known?"error":"warning",100,
                         s.area_m2>0?100*s.planned_area_m2/s.area_m2:0,"%");
    v.sample=s.missing_faces; violations.push_back(v);
  }
  int errors = 0;
  int warnings = 0;
  for (const Violation& violation : violations) {
    if (violation.severity == "error") {
      ++errors;
    } else {
      ++warnings;
    }
  }
  report.status = errors > 0 ? "failed" : (warnings > 0 ? "warning" : "ok");
  report.pass = errors == 0;

  report.metrics.max_non_orthogonality = non_ortho_max;
  report.metrics.avg_non_orthogonality = non_ortho_avg;
  report.metrics.non_orthogonality_faces_over_limit = non_ortho_violations;
  report.metrics.min_orthogonal_quality = min_orthogonal_quality;
  report.metrics.avg_orthogonal_quality = avg_orthogonal_quality;
  report.metrics.max_skewness = skew_max;
  report.metrics.avg_skewness=skew_samples?skew_sum/skew_samples:0;
  report.metrics.min_face_weight = weight_min;
  report.metrics.min_volume_ratio = std::isfinite(volume_ratio_min) ? volume_ratio_min : 0.0;
  report.metrics.has_volume_ratio = std::isfinite(volume_ratio_min);
  report.metrics.min_face_twist = twist_min;
  report.metrics.max_cell_concavity = std::max(0.0, concavity_max);
  report.metrics.boundary_openness = boundary_openness;
  report.metrics.max_cell_openness = cell_openness;
  report.metrics.max_aspect_ratio = aspect_max;
  report.metrics.min_cell_volume = min_volume;
  report.metrics.max_cell_volume=volumes.empty()?0:*std::max_element(volumes.begin(),volumes.end());
  double total_volume = 0.0;
  for (double volume : volumes) {
    total_volume += volume;
  }
  report.metrics.total_volume = total_volume;
  report.metrics.negative_volumes = static_cast<long long>(negative.size());
  report.metrics.has_scaled_jacobian = sj_cell >= 0;
  report.metrics.min_scaled_jacobian = sj_cell >= 0 ? sj_min : 0.0;
  report.metrics.has_hex_scaled_jacobian = hex_sj_cell >= 0;
  report.metrics.min_hex_scaled_jacobian = hex_sj_cell >= 0 ? hex_sj_min : 0.0;

  for (const auto& [type, values] : sj_by_type) {
    MetricSummary summary;
    summary.count = static_cast<long long>(values.size());
    summary.min = *std::min_element(values.begin(), values.end());
    summary.max = *std::max_element(values.begin(), values.end());
    summary.mean = std::accumulate(values.begin(), values.end(), 0.0) /
                   static_cast<double>(values.size());
    const auto dihedral = dihedral_by_type.find(type);
    if (dihedral != dihedral_by_type.end()) {
      summary.has_dihedral = true;
      summary.dihedral_min = dihedral->second.first;
      summary.dihedral_max = dihedral->second.second;
    }
    report.cell_quality[type] = summary;
  }
  for (const auto& [type, dihedral] : dihedral_by_type) {
    if (report.cell_quality.find(type) != report.cell_quality.end()) {
      continue;
    }
    MetricSummary summary;
    summary.count = 0;
    summary.has_dihedral = true;
    summary.dihedral_min = dihedral.first;
    summary.dihedral_max = dihedral.second;
    report.cell_quality[type] = summary;
  }

  for (const auto& [type,n]: report.topology.cell_types) {
    auto& s=report.cell_quality[type]; s.cell_count=n; s.sj_sample_count=s.count;
  }
  for (auto& [name, values] : worst.values) {
    const bool descending = name == "non_orthogonality" || name == "skewness" || name == "aspect_ratio";
    std::sort(values.begin(), values.end(), [descending](const auto& left, const auto& right) {
      return descending ? left.first > right.first : left.first < right.first;
    });
    if (values.size() > static_cast<std::size_t>(criteria.worst_count)) {
      values.resize(static_cast<std::size_t>(criteria.worst_count));
    }
  }
  for (auto& v:violations) if (v.sample.empty() && worst.values.contains(v.check) &&
      (v.check=="face_weight" || v.check=="non_orthogonality" || v.check=="skewness")) {
    for (auto [value,id]:worst.values.at(v.check))
      if (v.check=="face_weight" ? value<v.limit : value>v.limit) v.sample.push_back(id);
  }
  report.worst = worst.values;
  report.violations = violations;
  return report;
}

CheckReport product_report(const PolyMesh& mesh, CheckReport report) {
  if (!report.fv_diagnostics.empty()) return report;
  const fv::Stencil stencil(mesh);
  json extra;
  const double limit=report.criteria.skewness_fail;
  bool skew_ok=true;
  auto fail=[&](const std::string& check,double threshold,double value,int count,std::vector<int> sample) {
    report.violations.push_back({check,"error",threshold,value,"",count,std::move(sample)});
    report.pass=false;
    report.status="failed";
  };
  for (bool boundary:{false,true}) {
    double worst=0;
    int id=-1,count=0,invalid=0;
    std::vector<int> high,unsupported;
    for (int i=0;i<int(mesh.faces.size());++i) {
      if ((mesh.faces[i].neighbour<0)!=boundary) continue;
      const double v=stencil.skew(mesh,i);
      if (!std::isfinite(v)) {
        ++invalid;
        if (unsupported.size()<16) unsupported.push_back(i);
        continue;
      }
      if (v>limit) {
        ++count;
        if (high.size()<16) high.push_back(i);
      }
      if (v>worst) {worst=v;id=i;}
    }
    const std::string label=boundary?"boundary":"internal";
    extra[label]={{"maximum",worst},{"worst_face",id},{"over_limit",count},{"invalid",invalid},
                  {"over_limit_sample",high},{"invalid_sample",unsupported}};
    if (count) fail("fv_"+label+"_skew",limit,worst,count,high);
    if (invalid) fail("fv_"+label+"_support",0,invalid,invalid,unsupported);
    skew_ok &= !count && !invalid;
  }
  // Purely internal cells must span 3D without inventing boundary samples.
  // Boundary cells require a BC-specific stencil and are not counted here.
  int audited=0,deficient=0;
  std::vector<int> sample;
  json defects=json::array();
  for (int c=0;c<int(mesh.cell_faces.size());++c) {
    fv::DirectionRank span;
    bool interior=true;
    for (int j:mesh.cell_faces[c]) {
      const auto& f=mesh.faces[j];
      if (f.neighbour<0) {interior=false;break;}
      const int d=f.owner==c?f.neighbour:f.owner;
      if (span.rank<3) span.add(stencil.centres[d]-stencil.centres[c]);
    }
    if (!interior) continue;
    ++audited;
    if (span.rank==3) continue;
    ++deficient;
    if (sample.size()>=32) continue;
    sample.push_back(c);
    std::set<int> neighbours;
    for (int j:mesh.cell_faces[c]) {
      const auto& f=mesh.faces[j];
      neighbours.insert(f.owner==c?f.neighbour:f.owner);
    }
    defects.push_back({{"cell",c},{"rank",span.rank},{"faces",mesh.cell_faces[c].size()},{"neighbours",neighbours}});
  }
  if (deficient) fail("fv_interior_rank_deficient",0,deficient,deficient,sample);
  extra["threshold"]=limit;
  extra["pass"]=skew_ok;
  extra["external_verdict"]="not_evaluated";
  report.fv_diagnostics=json{{"fv_skew",extra},{"fv_stencil",{{"interior_cells",audited},
    {"deficient",deficient},{"sample",defects},{"direction_tolerance",1.e-10}}}}.dump();
  return report;
}

std::string CheckReport::to_json() const {
  json root;
  root["status"] = status;
  root["pass"] = pass;
  if (!fv_diagnostics.empty()) root.update(json::parse(fv_diagnostics));
  if (!layer_mode.empty()) root["layer_mode"] = layer_mode;

  json criteria_json;
  criteria_json["non_orthogonal_warn"] = criteria.non_orthogonal_warn;
  criteria_json["non_orthogonal_fail"] = criteria.non_orthogonal_fail;
  criteria_json["skewness_fail"] = criteria.skewness_fail;
  criteria_json["aspect_ratio_fail"] = criteria.aspect_ratio_fail;
  criteria_json["min_volume"] = criteria.min_volume;
  criteria_json["min_face_weight"] = criteria.min_face_weight;
  criteria_json["min_volume_ratio"] = criteria.min_volume_ratio;
  criteria_json["min_twist"] = criteria.min_twist;
  criteria_json["max_concavity"] = criteria.max_concavity;
  criteria_json["boundary_openness"] = criteria.boundary_openness;
  criteria_json["cell_openness"] = criteria.cell_openness;
  criteria_json["duplicate_tolerance"] = criteria.duplicate_tolerance;
  criteria_json["scaled_jacobian_warn"] = criteria.scaled_jacobian_warn;
  criteria_json["worst_count"] = criteria.worst_count;
  root["criteria"] = criteria_json;

  json topology_json;
  topology_json["points"] = topology.points;
  topology_json["faces"] = topology.faces;
  topology_json["internal_faces"] = topology.internal_faces;
  topology_json["boundary_faces"] = topology.boundary_faces;
  topology_json["cells"] = topology.cells;
  topology_json["cell_types"] = topology.cell_types;
  topology_json["duplicate_points"] = topology.duplicate_points;
  topology_json["degenerate_faces"] = topology.degenerate_faces;
  topology_json["non_closed_cells"] = topology.non_closed_cells;
  topology_json["max_edge_faces"] = topology.max_edge_faces;
  topology_json["boundary_edges"] = topology.boundary_edges;
  topology_json["disconnected_regions"] = topology.disconnected_regions;
  topology_json["winding_conflict_cells"] = topology.winding_conflict_cells;
  topology_json["orientation_errors"] = topology.orientation_errors;
  root["topology"] = topology_json;

  json metrics_json;
  metrics_json["max_non_orthogonality"] = metrics.max_non_orthogonality;
  metrics_json["avg_non_orthogonality"] = metrics.avg_non_orthogonality;
  metrics_json["non_orthogonality_faces_over_limit"] =
      metrics.non_orthogonality_faces_over_limit;
  metrics_json["min_orthogonal_quality"] = metrics.min_orthogonal_quality;
  metrics_json["avg_orthogonal_quality"] = metrics.avg_orthogonal_quality;
  metrics_json["avg_face_warp_deg"] = metrics.avg_face_warp_deg;
  metrics_json["p95_face_warp_deg"] = metrics.p95_face_warp_deg;
  metrics_json["max_face_warp_deg"] = metrics.max_face_warp_deg;
  metrics_json["warp_faces_over_20_deg"] = metrics.warp_faces_over_20_deg;
  metrics_json["warp_faces_over_50_deg"] = metrics.warp_faces_over_50_deg;
  metrics_json["max_skewness"] = metrics.max_skewness;
  metrics_json["avg_skewness"]=metrics.avg_skewness;
  metrics_json["low_weight_faces"]=metrics.low_weight_faces;
  metrics_json["skew_faces_over_limit"]=metrics.skew_faces_over_limit;
  metrics_json["min_face_weight"] = metrics.min_face_weight;
  metrics_json["min_volume_ratio"] = metrics.has_volume_ratio ? json(metrics.min_volume_ratio)
                                                              : json(nullptr);
  metrics_json["min_face_twist"] = metrics.min_face_twist;
  metrics_json["max_cell_concavity"] = metrics.max_cell_concavity;
  metrics_json["boundary_openness"] = metrics.boundary_openness;
  metrics_json["max_cell_openness"] = metrics.max_cell_openness;
  metrics_json["max_aspect_ratio"] = metrics.max_aspect_ratio;
  metrics_json["min_cell_volume"] = metrics.min_cell_volume;
  metrics_json["max_cell_volume"]=metrics.max_cell_volume;
  metrics_json["total_volume"] = metrics.total_volume;
  metrics_json["negative_volumes"] = metrics.negative_volumes;
  metrics_json["min_scaled_jacobian"] =
      metrics.has_scaled_jacobian ? json(metrics.min_scaled_jacobian) : json(nullptr);
  metrics_json["min_hex_scaled_jacobian"] =
      metrics.has_hex_scaled_jacobian ? json(metrics.min_hex_scaled_jacobian) : json(nullptr);
  root["metrics"] = metrics_json;

  json quality_json = json::object();
  for (const auto& [type, summary] : cell_quality) {
    json entry;
    entry["count"] = summary.count; // legacy: number of valid SJ samples
    entry["cell_count"]=summary.cell_count;
    entry["sj_sample_count"]=summary.sj_sample_count;
    if (summary.count > 0) {
      entry["min"] = summary.min;
      entry["mean"] = summary.mean;
      entry["max"] = summary.max;
    }
    if (summary.has_dihedral) {
      entry["dihedral_min"] = summary.dihedral_min;
      entry["dihedral_max"] = summary.dihedral_max;
    }
    quality_json[type] = entry;
  }
  root["cell_quality"] = quality_json;
  json coverage=json::object();
  for (const auto& [name,s]:wall_layers) {
    coverage[name]={{"target_layers",s.layers},{"target_source",s.variable?"local_plan":s.target_known?"recipe":"observed_max"},
      {"terminated_facets",s.terminated_facets},{"terminated_area_m2",s.terminated_area_m2},
      {"terminated_face_sample",s.terminated_faces},
      {"planned_columns",s.planned_columns},{"planned_coverage",s.area_m2>0?s.planned_area_m2/s.area_m2:0},
      {"reduced_columns",s.reduced_columns},{"reduced_face_sample",s.reduced_faces},
      {"wall_area_m2",s.area_m2},{"full_layer_area_m2",s.complete_area_m2},
      {"coverage",s.area_m2>0?s.complete_area_m2/s.area_m2:0},{"columns",s.columns},
      {"complete_columns",s.complete_columns},{"missing_face_sample",s.missing_faces},
      {"transition_samples",s.transition_samples},
      {s.variable?"neighbor_to_last_prism_normal_distance_ratio_p05_p50_p95":"core_to_last_prism_normal_distance_ratio_p05_p50_p95",s.transition_samples?json(s.transition_ratio):json(nullptr)},
      {"max_transition_ratio",s.transition_samples?json(s.max_transition_ratio):json(nullptr)},
      {"max_transition_face",s.transition_samples?json(s.worst_transition_face):json(nullptr)},
      {"first_height_m_p05_p50_p95",s.columns?json(s.first_height_m):json(nullptr)},
      {"normal_center_distance_m_p05_p50_p95",s.columns?json(s.center_distance_m):json(nullptr)}};
    for (auto [n,count]:s.depth_histogram) coverage[name]["depth_histogram"][std::to_string(n)]=count;
  }
  root["wall_layers"]=coverage;

  json violations_json = json::array();
  for (const Violation& violation : violations) {
    json entry;
    entry["check"] = violation.check;
    entry["severity"] = violation.severity;
    entry["limit"] = violation.limit;
    entry["value"] = violation.value;
    entry["unit"] = violation.unit;
    if (violation.count >= 0) {
      entry["count"] = violation.count;
    }
    entry["sample"] = violation.sample;
    violations_json.push_back(entry);
  }
  root["violations"] = violations_json;

  json worst_json = json::object();
  for (const auto& [name, values] : worst) {
    json entries = json::array();
    for (const auto& [value, index] : values) {
      entries.push_back(json::array({index, value}));
    }
    worst_json[name] = entries;
  }
  root["worst"] = worst_json;

  root["sources"] = json::array(
      {json{{"title", "OpenFOAM snappyHexMesh mesh quality controls"},
            {"url", "https://doc.openfoam.com/2606/tools/pre-processing/mesh/generation/"
                    "snappyhexmesh/meshquality/"},
            {"used_for",
             "maxNonOrtho 65, maxInternalSkewness 4, maxConcave 80, minVol 1e-13, "
             "minTwist 0.02, minFaceWeight 0.05, minVolRatio 0.01"}},
       json{{"title", "OpenFOAM primitiveMesh class reference"},
            {"url", "https://cpp.openfoam.org/v5/classFoam_1_1primitiveMesh.html"},
            {"used_for", "nonOrthThreshold_ 70 (generation target, not acceptance), skewThreshold_ 4, aspectThreshold_ 1000, "
                         "closedThreshold_ 1e-6"}},
       json{{"title", "The Verdict Geometric Quality Library"},
            {"url", "https://core.ac.uk/download/71305655.pdf"},
            {"used_for", "scaled Jacobian 与条件数定义、Verdict 函数命名"}},
       json{{"title", "Hex-Mesh Generation and Processing: A Survey (ACM TOG 2022)"},
            {"url", "https://dl.acm.org/doi/10.1145/3554920"},
            {"used_for", "scaled Jacobian 可接受区间 [0.5, 1]"}},
       json{{"title", "Shewchuk, What Is a Good Linear Element? (IMR 2002)"},
            {"url", "https://people.eecs.berkeley.edu/~jrs/jrspapers.html"},
            {"used_for", "单元形状与插值误差、刚度矩阵条件数的关系"}}});

  return root.dump(2);
}

std::string CheckReport::format_text() const {
  std::ostringstream stream;
  stream << "status: " << status << '\n';
  stream << "points=" << topology.points << " faces=" << topology.faces
         << " cells=" << topology.cells << " regions=" << topology.disconnected_regions << '\n';
  stream << "non-orthogonality max=" << metrics.max_non_orthogonality
         << " deg avg=" << metrics.avg_non_orthogonality << " deg\n";
  stream << "orthogonal-quality min=" << metrics.min_orthogonal_quality
         << " avg=" << metrics.avg_orthogonal_quality << '\n';
  stream << "skewness max=" << metrics.max_skewness
         << " face-weight min=" << metrics.min_face_weight << '\n';
  stream << "aspect-ratio max=" << metrics.max_aspect_ratio
         << " min-volume=" << metrics.min_cell_volume << " m^3\n";
  stream << "concavity max=" << metrics.max_cell_concavity
         << " deg openness boundary=" << metrics.boundary_openness
         << " cell=" << metrics.max_cell_openness << '\n';
  for (const auto& [name,s]:cell_quality) {
    stream<<name<<": cells="<<s.cell_count<<" SJ samples="<<s.sj_sample_count<<" min=";
    if (s.sj_sample_count) stream<<s.min; else stream<<"N/A";
    stream<<'\n';
  }
  for (const Violation& violation : violations) {
    stream << '[' << violation.severity << "] " << violation.check << ": " << violation.value
           << " (limit " << violation.limit << ", " << violation.unit << ")";
    if (!violation.sample.empty()) {
      stream << " sample=[";
      for (std::size_t index = 0; index < violation.sample.size(); ++index) {
        if (index > 0) {
          stream << ", ";
        }
        stream << violation.sample[index];
      }
      stream << ']';
    }
    stream << '\n';
  }
  return stream.str();
}

}  // namespace meshflow
