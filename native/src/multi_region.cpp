#include "meshflow/multi_region.hpp"
#include "meshflow/paths.hpp"
#include <fstream>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>

#include <nlohmann/json.hpp>

#include "meshflow/size_hint.hpp"
#include "spatial_grid.hpp"

namespace meshflow {
namespace {

using json = nlohmann::json;

double vector_norm(const Vec3& value) {
  return std::sqrt(value.x * value.x + value.y * value.y + value.z * value.z);
}

double vector_dot(const Vec3& a, const Vec3& b) {
  return a.x * b.x + a.y * b.y + a.z * b.z;
}

bool nearly_equal(double a, double b, double tolerance) {
  return std::abs(a - b) <= tolerance;
}

bool plane_match(const FaceRecord& a, const FaceRecord& b, double tolerance) {
  const double length_a = vector_norm(a.direction);
  const double length_b = vector_norm(b.direction);
  if (!(length_a > 0.0 && length_b > 0.0)) return true;
  const double alignment = std::abs(vector_dot(a.direction, b.direction)) / (length_a * length_b);
  if (alignment < 0.999999) return false;
  const Vec3 normal{a.direction.x / length_a, a.direction.y / length_a, a.direction.z / length_a};
  const Vec3 delta{b.centroid.x - a.centroid.x, b.centroid.y - a.centroid.y,
                   b.centroid.z - a.centroid.z};
  return std::abs(vector_dot(normal, delta)) <= tolerance;
}

bool cylinder_match(const FaceRecord& a, const FaceRecord& b, double tolerance) {
  if (!nearly_equal(a.radius, b.radius, tolerance + 1e-6 * std::max({a.radius, b.radius, 1.0})))
    return false;
  const double length_a = vector_norm(a.direction);
  const double length_b = vector_norm(b.direction);
  if (!(length_a > 0.0 && length_b > 0.0)) return true;
  const double alignment = std::abs(vector_dot(a.direction, b.direction)) / (length_a * length_b);
  if (alignment < 0.999999) return false;
  const Vec3 normal{a.direction.x / length_a, a.direction.y / length_a, a.direction.z / length_a};
  const Vec3 delta{b.axis_origin.x - a.axis_origin.x, b.axis_origin.y - a.axis_origin.y,
                   b.axis_origin.z - a.axis_origin.z};
  const Vec3 perpendicular{delta.x - normal.x * vector_dot(delta, normal),
                           delta.y - normal.y * vector_dot(delta, normal),
                           delta.z - normal.z * vector_dot(delta, normal)};
  return vector_norm(perpendicular) <= tolerance;
}

bool faces_match(const FaceRecord& a, const FaceRecord& b, double tolerance) {
  if (a.surface_type != b.surface_type) return false;
  const Vec3 delta{b.centroid.x - a.centroid.x, b.centroid.y - a.centroid.y,
                   b.centroid.z - a.centroid.z};
  if (vector_norm(delta) > tolerance) return false;
  for (int axis = 0; axis < 6; ++axis)
    if (!nearly_equal(a.bbox[axis], b.bbox[axis], tolerance)) return false;
  if (!nearly_equal(a.area, b.area, 1e-5 * std::max({a.area, b.area, 1e-30}))) return false;
  if (a.surface_type == "plane") return plane_match(a, b, tolerance);
  if (a.surface_type == "cylinder") return cylinder_match(a, b, tolerance);
  return true;
}

double union_diagonal(const std::vector<GeometryModel>& regions) {
  bool first = true;
  std::array<double, 6> bounds{};
  for (const GeometryModel& region : regions) {
    if (region.faces.empty()) continue;
    const auto box = region.bbox();
    if (first) {
      bounds = box;
      first = false;
      continue;
    }
    for (int k = 0; k < 3; ++k) {
      bounds[k] = std::min(bounds[k], box[k]);
      bounds[k + 3] = std::max(bounds[k + 3], box[k + 3]);
    }
  }
  if (first) return 1.0;
  const double dx = bounds[3] - bounds[0];
  const double dy = bounds[4] - bounds[1];
  const double dz = bounds[5] - bounds[2];
  return std::max(std::sqrt(dx * dx + dy * dy + dz * dz), 1e-12);
}

std::string sanitize_name(const std::string& name, const std::string& fallback) {
  std::string result;
  for (unsigned char c : name) {
    if (std::isalnum(c) || c == '_' || c == '-') result.push_back(static_cast<char>(c));
    else if (!result.empty() && result.back() != '_') result.push_back('_');
  }
  while (!result.empty() && result.back() == '_') result.pop_back();
  if (result.empty() || result == "-") return fallback;
  if (result.size() > 48) result.resize(48);
  return result;
}

std::string geometry_format(const std::string& path) {
  const auto dot = path.find_last_of('.');
  if (dot == std::string::npos) return {};
  std::string extension = path.substr(dot + 1);
  for (char& c : extension) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
  if (extension == "stp" || extension == "step") return "step";
  if (extension == "brep") return "brep";
  if (extension == "iges" || extension == "igs") return "iges";
  return {};
}

}  // namespace

std::vector<std::vector<int>> shared_face_keys(const std::vector<GeometryModel>& regions);

static MultiRegionPlan make_plan(const std::vector<GeometryModel>& regions,
                                  const std::vector<std::vector<int>>& keys,
                                  const std::vector<std::string>& names,
                                  const std::string& source_path,
                                  const std::string& units) {
  if (regions.size() < 2) throw std::invalid_argument("多区域导入需要至少两个封闭实体");

  MultiRegionPlan plan;
  for (std::size_t index = 0; index < regions.size(); ++index) {
    const std::string fallback = "region_" + std::to_string(index + 1);
    std::string name = sanitize_name(index < names.size() ? names[index] : std::string{}, fallback);
    std::string unique = name;
    int suffix = 2;
    while (std::find(plan.region_names.begin(), plan.region_names.end(), unique) !=
           plan.region_names.end()) {
      unique = name + "_" + std::to_string(suffix++);
    }
    plan.region_names.push_back(unique);
  }

  const double diagonal = union_diagonal(regions);
  const double tolerance = std::max(diagonal * 1e-6, 1e-9);
  auto grid_key = [tolerance](const Vec3& point) {
    return detail::GridKey{std::llround(point.x / tolerance), std::llround(point.y / tolerance),
                           std::llround(point.z / tolerance)};
  };
  auto finite = [](const Vec3& point) {
    return std::isfinite(point.x) && std::isfinite(point.y) && std::isfinite(point.z);
  };
  for (std::size_t a = 0; a < regions.size(); ++a) {
    for (std::size_t b = a + 1; b < regions.size(); ++b) {
      std::set<int> used_b;
      InterfacePair pair;
      pair.name = "interface_" + std::to_string(plan.interfaces.size() + 1);
      pair.region_a = plan.region_names[a];
      pair.region_b = plan.region_names[b];
      pair.selection_a = pair.name;
      pair.selection_b = pair.name;
      // 重合面质心距离必须 <= tolerance；用均匀网格只查 27 邻域桶，
      // 把逐面配对的 O(Fa×Fb) 降为近似线性，并保持按原面序取最近匹配的语义。
      std::unordered_map<detail::GridKey, std::vector<int>, detail::GridKeyHash> buckets;
      buckets.reserve(regions[b].faces.size() * 2 + 1);
      for (std::size_t index = 0; index < regions[b].faces.size(); ++index) {
        const Vec3& centroid = regions[b].faces[index].centroid;
        if (finite(centroid)) buckets[grid_key(centroid)].push_back(static_cast<int>(index));
      }
      std::vector<int> candidates;
      for (const FaceRecord& face_a : regions[a].faces) {
        const FaceRecord* best = nullptr;
        double best_distance = std::numeric_limits<double>::max();
        if (finite(face_a.centroid)) {
          const detail::GridKey key = grid_key(face_a.centroid);
          candidates.clear();
          for (long long dx = -1; dx <= 1; ++dx) {
            for (long long dy = -1; dy <= 1; ++dy) {
              for (long long dz = -1; dz <= 1; ++dz) {
                const auto bucket =
                    buckets.find(detail::GridKey{key.x + dx, key.y + dy, key.z + dz});
                if (bucket == buckets.end()) continue;
                candidates.insert(candidates.end(), bucket->second.begin(), bucket->second.end());
              }
            }
          }
          std::sort(candidates.begin(), candidates.end());
          candidates.erase(std::unique(candidates.begin(), candidates.end()), candidates.end());
          for (int index : candidates) {
            const FaceRecord& face_b = regions[b].faces[static_cast<std::size_t>(index)];
            if (used_b.contains(face_b.id)) continue;
            if (!keys.empty()) {
              if (keys[a].at(face_a.id)!=-keys[b].at(face_b.id)) continue;
            } else if (!faces_match(face_a,face_b,tolerance)) continue;
            const Vec3 delta{face_a.centroid.x - face_b.centroid.x,
                             face_a.centroid.y - face_b.centroid.y,
                             face_a.centroid.z - face_b.centroid.z};
            const double distance = vector_norm(delta);
            if (distance < best_distance) {
              best_distance = distance;
              best = &face_b;
            }
          }
        }
        if (best == nullptr) continue;
        used_b.insert(best->id);
        pair.faces_a.push_back(face_a.id);
        pair.faces_b.push_back(best->id);
        pair.area += face_a.area;
      }
      if (!pair.faces_a.empty()) plan.interfaces.push_back(std::move(pair));
    }
  }

  const std::string format = geometry_format(source_path);
  json region_entries = json::array();
  for (std::size_t index = 0; index < regions.size(); ++index) {
    const GeometryModel& model = regions[index];
    const std::string name = plan.region_names[index];
    json selections = json::array();
    std::set<int> interface_faces;
    for (const InterfacePair& pair : plan.interfaces) {
      std::vector<int> faces;
      if (pair.region_a == name) faces = pair.faces_a;
      else if (pair.region_b == name) faces = pair.faces_b;
      else continue;
      interface_faces.insert(faces.begin(), faces.end());
      const std::string selection = pair.region_a == name ? pair.selection_a : pair.selection_b;
      selections.push_back({{"name", selection},
                            {"selector", {{"kind", "cad_face"}, {"face_ids", faces}}},
                            {"patch_type", "patch"},
                            {"bc_type", "interface"}});
    }
    std::vector<int> walls;
    for (const FaceRecord& face : model.faces)
      if (!interface_faces.contains(face.id)) walls.push_back(face.id);
    if (!walls.empty()) {
      selections.push_back({{"name", "walls"},
                            {"selector", {{"kind", "cad_face"}, {"face_ids", walls}}},
                            {"patch_type", "wall"},
                            {"bc_type", "wall"}});
    }

    double global_size = 0.0;
    double min_size = 0.0;
    const size_hint::Plan hint = size_hint::analyze(model);
    if (hint.valid()) {
      const auto range = size_hint::range(hint, 1);
      global_size = range.maximum;
      min_size = range.minimum;
    } else {
      const auto box = model.bbox();
      const double dx = box[3] - box[0];
      const double dy = box[4] - box[1];
      const double dz = box[5] - box[2];
      global_size = std::max(std::sqrt(dx * dx + dy * dy + dz * dz) / 20.0, 1e-9);
      min_size = std::max(global_size / 10.0, 1e-12);
    }
    if (!(min_size > 0.0 && global_size >= min_size)) {
      global_size = std::max(global_size, 1e-9);
      min_size = std::max(std::min(min_size > 0.0 ? min_size : global_size / 10.0, global_size), 1e-12);
    }

    json geometry{{"path", source_path}, {"solid_id", model.selected_solid > 0 ? model.selected_solid
                                                                               : static_cast<int>(index + 1)}};
    if (!format.empty()) geometry["format"] = format;
    json region{{"name", name},
                {"geometry", geometry},
                {"algorithm", "polyhedral"},
                {"polyhedral", {{"enabled", true}, {"strategy", "native"}, {"max_faces", 16}}},
                {"sizing", {{"global_size", global_size}, {"min_size", min_size}}},
                {"selections", selections}};
    region_entries.push_back(std::move(region));
  }

  json interface_entries = json::array();
  for (const InterfacePair& pair : plan.interfaces) {
    interface_entries.push_back({{"name", pair.name},
                                 {"side_a", {{"region", pair.region_a}, {"selection", pair.selection_a}}},
                                 {"side_b", {{"region", pair.region_b}, {"selection", pair.selection_b}}},
                                 {"motion", "fixed"},
                                 {"conformity", "auto"}});
  }
  json recipe{{"schema_version", "1.0"},
              {"units", units},
              {"regions", region_entries},
              {"interfaces", interface_entries}};
  std::set<std::string> reached{plan.region_names.front()};
  for (size_t n=1;n<regions.size();++n) for (const auto& pair:plan.interfaces) {
    if (reached.contains(pair.region_a)) reached.insert(pair.region_b);
    if (reached.contains(pair.region_b)) reached.insert(pair.region_a);
  }
  plan.connected=reached.size()==regions.size();
  json contacts={{"connected",plan.connected},{"units",units},{"regions",plan.region_names},
    {"method",keys.empty()?"whole-face":"occt-general-fuse"},{"interfaces",json::array()}};
  for (const auto& pair:plan.interfaces)
    contacts["interfaces"].push_back({{"a",pair.region_a},{"b",pair.region_b},{"area",pair.area},
      {"faces_a",pair.faces_a},{"faces_b",pair.faces_b}});
  for (const auto& region:region_entries) for (const auto& sel:region["selections"])
    if (sel["bc_type"]=="wall") contacts["unmatched_walls"][region["name"].get<std::string>()]=sel["selector"]["face_ids"];
  plan.contacts_json=contacts.dump(2);
  plan.recipe_json = recipe.dump(2);
  return plan;
}

MultiRegionPlan plan_multi_region(const std::vector<GeometryModel>& regions,
    const std::vector<std::string>& names,const std::string& source,const std::string& units) {
  return make_plan(regions,{},names,source,units);
}

MultiRegionPlan prepare_multi_region(const GeometryModel& input,
    const std::filesystem::path& destination,const std::string& units) {
  const auto path=destination/"partition.brep";
  if (std::filesystem::exists(path) || std::filesystem::exists(destination/"contacts.json"))
    throw std::invalid_argument("use a fresh contact preview directory");
  std::filesystem::create_directories(destination);
  const auto draft=destination/"contact-candidates.json";
  if (std::filesystem::exists(draft)) throw std::invalid_argument("use a fresh contact preview directory");
  const auto evidence=planar_contact_preview(input);
  if (!(std::ofstream(draft,std::ios::binary)<<evidence<<'\n')) throw std::runtime_error("cannot write contact preview");
  auto partition=partition_solid_contacts(input);
  if (!partition.write_brep(path)) throw std::runtime_error("cannot write partition BREP");
  // Check actual serialized ordering and shared topology before committing IDs.
  const auto before=split_solid_models(partition);
  auto regions=split_solid_models(load_geometry(path,units));
  const auto keys=shared_face_keys(regions);
  if (before.size()!=regions.size() || keys!=shared_face_keys(before))
    throw std::runtime_error("分割 BREP 回读后区域或共面拓扑不一致");
  auto plan=make_plan(regions,keys,{},utf8(std::filesystem::absolute(path)),units);
  auto report=json::parse(plan.contacts_json);
  report["source"]=input.source;
  report["source_faces"]=input.faces.size();
  report["partition_faces"]=partition.faces.size();
  plan.contacts_json=report.dump(2);
  std::ofstream out(destination/"contacts.json",std::ios::binary);
  if (!(out<<plan.contacts_json<<'\n')) throw std::runtime_error("cannot write contacts.json");
  return plan;
}

}  // namespace meshflow
