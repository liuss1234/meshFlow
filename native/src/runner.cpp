#include "meshflow/paths.hpp"
#include "meshflow/runner.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <ctime>
#include <fstream>
#include <functional>
#include <iomanip>
#include <limits>
#include <numeric>
#include <optional>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>

#include <nlohmann/json.hpp>

#include "backend.hpp"
#include "meshflow/export.hpp"
#include "meshflow/geometry.hpp"
#include "meshflow/meshing.hpp"
#include "meshflow/parallel.hpp"
#include "meshflow/providers.hpp"
#include "meshflow/recipe.hpp"

namespace meshflow {
namespace {

using json = nlohmann::json;

std::string sha256_hex(const std::string& text) {
  static const std::uint32_t k[64] = {
      0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4,
      0xab1c5ed5, 0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe,
      0x9bdc06a7, 0xc19bf174, 0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f,
      0x4a7484aa, 0x5cb0a9dc, 0x76f988da, 0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7,
      0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967, 0x27b70a85, 0x2e1b2138, 0x4d2c6dfc,
      0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85, 0xa2bfe8a1, 0xa81a664b,
      0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070, 0x19a4c116,
      0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
      0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7,
      0xc67178f2};

  std::vector<std::uint32_t> h = {0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a,
                                  0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19};
  std::uint64_t bit_length = static_cast<std::uint64_t>(text.size()) * 8U;
  std::string padded = text;
  padded.push_back(static_cast<char>(0x80));
  while (padded.size() % 64 != 56) {
    padded.push_back('\0');
  }
  for (int shift = 56; shift >= 0; shift -= 8) {
    padded.push_back(static_cast<char>((bit_length >> shift) & 0xFFU));
  }

  auto rotr = [](std::uint32_t value, int bits) {
    return (value >> bits) | (value << (32 - bits));
  };

  for (std::size_t chunk = 0; chunk < padded.size(); chunk += 64) {
    std::uint32_t w[64] = {};
    for (int index = 0; index < 16; ++index) {
      const auto* bytes = reinterpret_cast<const unsigned char*>(padded.data() + chunk +
                                                                  index * 4);
      w[index] = (static_cast<std::uint32_t>(bytes[0]) << 24) |
                 (static_cast<std::uint32_t>(bytes[1]) << 16) |
                 (static_cast<std::uint32_t>(bytes[2]) << 8) |
                 static_cast<std::uint32_t>(bytes[3]);
    }
    for (int index = 16; index < 64; ++index) {
      const std::uint32_t s0 =
          rotr(w[index - 15], 7) ^ rotr(w[index - 15], 18) ^ (w[index - 15] >> 3);
      const std::uint32_t s1 =
          rotr(w[index - 2], 17) ^ rotr(w[index - 2], 19) ^ (w[index - 2] >> 10);
      w[index] = w[index - 16] + s0 + w[index - 7] + s1;
    }
    std::uint32_t a = h[0];
    std::uint32_t b = h[1];
    std::uint32_t c = h[2];
    std::uint32_t d = h[3];
    std::uint32_t e = h[4];
    std::uint32_t f = h[5];
    std::uint32_t g = h[6];
    std::uint32_t hh = h[7];
    for (int index = 0; index < 64; ++index) {
      const std::uint32_t s1 = rotr(e, 6) ^ rotr(e, 11) ^ rotr(e, 25);
      const std::uint32_t choose = (e & f) ^ ((~e) & g);
      const std::uint32_t temp1 = hh + s1 + choose + k[index] + w[index];
      const std::uint32_t s0 = rotr(a, 2) ^ rotr(a, 13) ^ rotr(a, 22);
      const std::uint32_t majority = (a & b) ^ (a & c) ^ (b & c);
      const std::uint32_t temp2 = s0 + majority;
      hh = g;
      g = f;
      f = e;
      e = d + temp1;
      d = c;
      c = b;
      b = a;
      a = temp1 + temp2;
    }
    h[0] += a;
    h[1] += b;
    h[2] += c;
    h[3] += d;
    h[4] += e;
    h[5] += f;
    h[6] += g;
    h[7] += hh;
  }

  std::ostringstream stream;
  for (std::uint32_t value : h) {
    stream << std::hex << std::setw(8) << std::setfill('0') << value;
  }
  return stream.str();
}

std::string sha256_file(const std::filesystem::path& path) {
  std::ifstream stream(path, std::ios::binary);
  if (!stream) {
    return {};
  }
  std::ostringstream buffer;
  buffer << stream.rdbuf();
  return sha256_hex(buffer.str());
}

std::string export_name(const std::string& name) {
  std::string cleaned;
  for (char character : name) {
    const bool allowed = std::isalnum(static_cast<unsigned char>(character)) || character == '_' ||
                         character == '.' || character == '-';
    cleaned.push_back(allowed ? character : '_');
  }
  if (cleaned.empty() || std::isdigit(static_cast<unsigned char>(cleaned.front()))) {
    cleaned = "patch_" + cleaned;
  }
  return cleaned.substr(0, 32);
}

std::string make_job_id() {
  const auto now = std::chrono::system_clock::now();
  const std::time_t seconds = std::chrono::system_clock::to_time_t(now);
  std::tm local{};
#ifdef _WIN32
  localtime_s(&local, &seconds);
#else
  localtime_r(&seconds, &local);
#endif
  std::ostringstream stream;
  stream << std::put_time(&local, "%Y%m%d-%H%M%S");
  std::random_device device;
  std::mt19937 generator(device());
  std::uniform_int_distribution<int> distribution(0, 0xFFFF);
  stream << '-' << std::hex << std::setw(4) << std::setfill('0') << distribution(generator);
  return stream.str();
}

json selection_names_json(const GeometryModel& model, const Recipe& recipe,
                          const std::map<std::string, std::vector<int>>& resolved) {
  json selections = json::array();
  for (const Selection& selection : recipe.selections) {
    json entry;
    entry["name"] = selection.name;
    entry["dimension"] = 2;
    const auto resolved_ids = resolved.find(selection.name);
    const std::vector<int> face_ids =
        resolved_ids == resolved.end() ? std::vector<int>{} : resolved_ids->second;
    entry["face_ids"] = face_ids;
    json face_names = json::array();
    json fingerprints = json::array();
    for (int face_id : face_ids) {
      const FaceRecord* face = model.face_by_id(face_id);
      if (face == nullptr) {
        continue;
      }
      face_names.push_back(face->name);
      json fingerprint;
      fingerprint["surface_type"] = face->surface_type;
      fingerprint["area"] = face->area;
      fingerprint["centroid"] = {face->centroid.x, face->centroid.y, face->centroid.z};
      fingerprint["bbox"] = face->bbox;
      fingerprint["digest"] = face->digest;
      fingerprints.push_back(fingerprint);
    }
    entry["face_names"] = face_names;
    entry["fingerprints"] = fingerprints;
    entry["patch_type"] = selection.patch_type;
    entry["bc_type"] = selection.bc_type;
    entry["export_name"] = export_name(selection.name);
    selections.push_back(entry);
  }
  return selections;
}

// Use one signed, topology-aware result for both the short and detailed
// report. Re-orienting faces here would hide negative volumes.
json mesh_quality_json(const CheckReport& report) {
  const auto& m=report.metrics;
  const auto& t=report.topology;
  json document = {{"cells",t.cells},{"faces",t.faces},{"internal_faces",t.internal_faces},
          {"boundary_faces",t.boundary_faces},{"cell_types",t.cell_types},
          {"min_volume",m.min_cell_volume},{"max_volume",m.max_cell_volume},{"total_volume",m.total_volume},
          {"negative_volumes",m.negative_volumes},{"max_non_orthogonality",m.max_non_orthogonality},
          {"avg_non_orthogonality",m.avg_non_orthogonality},{"max_skewness",m.max_skewness},
          {"avg_skewness",m.avg_skewness},
          {"avg_face_warp_deg",m.avg_face_warp_deg},{"p95_face_warp_deg",m.p95_face_warp_deg},
          {"max_face_warp_deg",m.max_face_warp_deg},
          {"warp_faces_over_20_deg",m.warp_faces_over_20_deg},
          {"warp_faces_over_50_deg",m.warp_faces_over_50_deg},
          {"status",report.status},{"pass",report.pass}};
  if (!report.layer_mode.empty()) document["layer_mode"] = report.layer_mode;
  return document;
}

// 实验路径输出纯多面体，不套用原生棱柱层的 wall_layers 覆盖率规则。
CheckReport check_result_quality(const PolyMesh& mesh, const MeshResult& result,
                                 const Recipe& recipe, int target_layers = -1) {
  if (!result.layer_mode.empty()) {
    CheckReport report = check_mesh(mesh, dualized_layer_criteria());
    report.layer_mode = result.layer_mode;
    return report;
  }
  if (result.prisms) {
    const int layers = target_layers >= 0 ? target_layers : recipe.boundary_layer->layers;
    return check_mesh(mesh, {}, layers, result.prisms->walls);
  }
  return check_mesh(mesh);
}

double measured_diagonal(const GeometryModel& model) {
  const auto box = model.bbox();
  const double dx = box[3] - box[0];
  const double dy = box[4] - box[1];
  const double dz = box[5] - box[2];
  return std::max(std::sqrt(dx * dx + dy * dy + dz * dz), 1e-12);
}

// 自动容错仅针对均匀尺寸的原生多面体单区流程：不改变带边界层/尺寸渐变/
// 局部尺寸的专用配方，避免干扰这些路径的尺寸契约。
bool auto_refine_eligible(const Recipe& recipe) {
  const bool native_polyhedral =
      recipe.algorithm == "polyhedral"
          ? recipe.polyhedral.strategy != "agglomerate"
          : (recipe.polyhedral.enabled && recipe.polyhedral.strategy == "native");
  return native_polyhedral && !recipe.boundary_layer && !recipe.sizing.growth &&
         recipe.sizing.local.empty() && recipe.sizing.disks.empty();
}

// 质量错误中只有可由尺寸加密改善的几何度量类错误才触发重试；
// 退化面、拓扑破洞、负体积等结构性问题重试无意义。
bool retryable_quality_failure(const CheckReport& report) {
  bool metric_error = false;
  for (const auto& violation : report.violations) {
    if (violation.severity != "error") continue;
    if (violation.check == "face_weight" || violation.check == "skewness" ||
        violation.check == "non_orthogonality" || violation.check == "volume_ratio" ||
        violation.check == "face_twist" || violation.check == "min_twist")
      metric_error = true;
    else
      return false;
  }
  return metric_error;
}

bool retryable_mesh_exception(const std::string& message) {
  return message.find("无法对非流形边界边构造对偶网格") != std::string::npos;
}

Recipe scaled_recipe(const Recipe& recipe, const GeometryModel& model, double factor) {
  Recipe scaled = recipe;
  const double diagonal = measured_diagonal(model);
  const double global =
      recipe.sizing.global_size.value_or(std::max(diagonal / 20.0, 1e-9));
  const double minimum = recipe.sizing.min_size.value_or(std::max(global / 10.0, 1e-12));
  scaled.sizing.global_size = global * factor;
  scaled.sizing.min_size = std::min(minimum * factor, *scaled.sizing.global_size);
  return scaled;
}

void write_text(const std::filesystem::path& path, const std::string& text) {
  std::filesystem::create_directories(path.parent_path());
  std::ofstream stream(path, std::ios::binary);
  if (!stream) {
    throw std::runtime_error("cannot write " + utf8(path));
  }
  stream << text;
}

std::string relative_path(const std::filesystem::path& path,
                          const std::filesystem::path& base) {
  std::error_code error;
  const std::filesystem::path relative = std::filesystem::relative(path, base, error);
  return error ? utf8(path) : utf8(relative);
}

void write_solver_export(const std::filesystem::path& target,
                         const std::map<std::string, std::filesystem::path>& regions,
                         const json& interfaces, const std::filesystem::path& output,
                         std::vector<std::string>& artifacts) {
  std::filesystem::create_directories(target);
  write_text(target / "interfaces.json", interfaces.dump(2));
  artifacts.push_back(utf8((target / "interfaces.json")));

  json region_entries = json::array();
  for (const auto& [name, region] : regions) {
    json entry;
    entry["name"] = name;
    entry["polymesh"] = relative_path(region, target);
    region_entries.push_back(entry);
  }
  json case_document;
  case_document["schema_version"] = "1.0";
  case_document["interfaces"] = "interfaces.json";
  case_document["regions"] = region_entries;
  case_document["exchange"] = interfaces["exchange"];
  if (interfaces.contains("assembly")) {
    case_document["assembly"] = json{
        {"polymesh", relative_path(output / "assembly" / "constant" / "polyMesh", target)},
        {"cgns", relative_path(output / "assembly" / "mesh.cgns", target)},
        {"cell_regions", relative_path(output / "assembly" / "cell_regions.json", target)}};
  }
  write_text(target / "case.json", case_document.dump(2));
  artifacts.push_back(utf8((target / "case.json")));
}

json make_interfaces(const json& entries) {
  json document;
  document["schema_version"] = "1.0";
  document["units"] = "m";
  document["exchange"] = json{{"method", "ordinary_field_interpolation"},
                              {"weights_owner", "solver"},
                              {"face_intersection", false},
                              {"overlap_area_weighting", false}};
  document["interfaces"] = entries;
  return document;
}

json prism_json(const PrismStats& layers) {
  json result{{"method", layers.freeform?"surface-front":layers.local_profile?"local-radial":layers.curved?"radial":"uniform"}, {"walls", layers.walls}, {"layers", layers.heights_m.size()},
              {"requested_thickness_m",layers.requested_thickness_m},{"compressed",layers.compressed},
              {"requested_growth",layers.requested_growth},{"actual_growth",layers.actual_growth},
              {"limiting_walls",layers.limiting_walls},{"fronts",layers.fronts},
              {"gap_m",layers.fronts?json(layers.gap_m):json(nullptr)},
              {"remaining_gap_m",layers.fronts?json(layers.remaining_gap_m):json(nullptr)},
              {"heights_m", layers.heights_m}, {"thickness_m", layers.thickness_m},
              {"interface_faces", layers.columns-layers.bare_facets}, {"prisms", layers.count()}};
  if (layers.freeform) {
    result["profile_scope"]="requested";
    result["selected_facets"]=layers.columns;
    if (layers.polygon_cells) {
      result["depth_histogram_scope"]="before_wall_packing";
      result["interface_faces_scope"]="before_wall_packing";
      result["polygon_wall_columns"]=layers.polygon_columns;
      result["polygon_layer_cells"]=layers.polygon_cells;
      result["final_layer_cells"]=layers.count()+layers.polygon_cells;
    }
    result["bare_facets"]=layers.bare_facets;
    result["transition_polyhedra"]=layers.transition_polyhedra;
    result["growth_range"]={layers.minimum_growth,layers.max_growth};
    result["thickness_range_m"]={layers.minimum_total_m,layers.max_thickness_m};
    result["adjusted_columns_by_wall"]=layers.adjusted_columns;
    result["reduced_columns"]=layers.reduced_columns;
    result["transition_tets"]=layers.transition_tets;
    result["transition_pyramids"]=layers.transition_pyramids;
    result["min_layers"]=layers.min_layers; result["gap_factor"]=layers.gap_factor;
    result["requested_heights_m"]=layers.heights_m;
    result["remaining_gap_source"]="ray_budget_not_measured";
    result.erase("actual_growth"); result.erase("heights_m"); result.erase("thickness_m");
    for (const auto& [n,count]:layers.depth_histogram) result["depth_histogram"][std::to_string(n)]=count;
  }
  if (layers.local_profile) {
    result["profile_scope"]="limiting_clearance";
    result["thickness_range_m"]={layers.thickness_m,layers.max_thickness_m};
    result["growth_range"]={layers.actual_growth,layers.max_growth};
    result["max_thickness_slope"]=layers.max_thickness_slope;
    result["adjusted_columns_by_wall"]=layers.adjusted_columns;
  }
  return result;
}

json grading_json(const GradingStats& s) {
  const auto& v=s.fv_guard;
  json guard{{"weak_contacts",v.weak_contacts},{"alternate_sites",v.alternate_sites},
             {"unresolved",v.unresolved},{"rollback_reasons",v.rollbacks},{"layer_vetoes",v.layer_vetoes}};
  guard["contacts"]={{"weak",v.contact_trials},{"placed_sites",v.placed_sites},
                     {"interior_stars",v.star_splits},{"unplaced",v.unplaced_contacts}};
  if (v.first_face>=0) guard["first_weak_before_ordering"]={{"face",v.first_face},
      {"owner_m",v.first_owner},{"neighbour_m",v.first_neighbour}};
  return {{"fv_guard",guard},{"slope",s.slope},{"tet_trial_sites",s.trial_sites},{"accepted_dual_updates",s.dual_moves},
          {"joint_columns",s.joined_columns},{"core_cancellations",s.core_cancellations},
          {"crest_splits",s.crest_splits},{"repartitions",s.repartitions},{"adaptive_caps",s.adaptive_caps},
          {"angular_moves",s.angular_moves},{"with_tet_stencil",s.from_scaffold},{"rejected_dual_updates",s.vetoed}};
}

json agglomeration_json(const MeshResult& result, const PolyMesh& mesh) {
  if (result.prisms && result.prisms->freeform) {
    json core{{"strategy",result.sweep_strategy},{"fill",result.agglomeration?"agglomerate":"tetrahedral"},
              {"remaining_tets",std::count_if(mesh.cells.begin(),mesh.cells.end(),
                [](const Cell& c){return c.type=="tet";})-result.prisms->transition_tets},
              {"cells_after",mesh.cells.size()-result.prisms->count()-mesh.transition_cells.size()-mesh.polygon_layer_cells.size()},
              {"polyhedra",std::count_if(mesh.cells.begin(),mesh.cells.end(),
                [](const Cell& c){return c.type=="polyhedron";})-result.prisms->transition_polyhedra-mesh.polygon_layer_cells.size()}};
    core["polygon_wall_columns"]=mesh.polygon_stacks.size();
    core["polygon_layer_cells"]=mesh.polygon_layer_cells.size();
    if(!mesh.polygon_stacks.empty()) {
      int fitted=0,contacts=0,fragments=0;
      double shared_area=0,polygon_area=0;
      for(const auto& [wall,stack]:mesh.polygon_stacks) {
        fitted+=stack.caps.size()==1;
        contacts+=static_cast<int>(stack.caps.size());
        if(stack.caps.size()>1)fragments+=static_cast<int>(stack.caps.size());
        for(int i:stack.caps){
          auto a=face_geometry(mesh.points,mesh.faces[i].nodes).area;
          polygon_area+=a;
          if(stack.caps.size()==1)shared_area+=a;
        }
      }
      for(const auto& [wall,depth]:mesh.layer_depths)
        if(depth>0 && !mesh.polygon_stacks.contains(wall)) ++contacts;
      core["fitted_columns"]=fitted;
      core["split_triangles"]=fragments;
      core["polygon_cap_area_m2"]=polygon_area;
      core["shared_polygon_area_m2"]=shared_area;
      if(result.grading){
        core["refitted_columns"]=result.grading->refitted_caps;
        core["inserted_cap_cells"]=result.grading->cap_inserts;
        core["joint_columns"]=result.grading->joined_columns;
        core["core_cancellations"]=result.grading->core_cancellations;
      }
      core["split_columns"]=mesh.polygon_stacks.size()-fitted;
      core["final_interface_faces"]=contacts;
    }
    if (result.agglomeration) {
      core["cells_before"]=result.agglomeration->cells_before;
      if (result.sweep_strategy=="freeform-dual") {
        core["fill"]="restricted-vertex-dual";
        core["dual_seeds"]=result.dual_seeds;
        core["rejected_seeds"]=result.rejected_seeds;
        core["graph_merges"]=result.agglomeration->merged_pairs;
        core["collar_exchanges"]=result.prisms->collar_exchanges;
      } else if(result.sweep_strategy=="freeform-graph")core["graph_merges"]=result.agglomeration->merged_pairs;
      else core["rejected_non_orthogonal"]=result.agglomeration->rejected_non_orthogonal;
    }
    return core;
  }
  if (result.prisms && !result.sweep_strategy.empty())
    return json{{"strategy",result.sweep_strategy},{"cells_after",mesh.cells.size()-result.prisms->count()},
                {"polyhedra",std::count_if(mesh.cells.begin(),mesh.cells.end(),[](const Cell& c){return c.type=="polyhedron";})}};
  if (result.dual_input_cells) {
    std::string strategy = "native";
    if (!result.backend_json.empty()) {
      const json trace = json::parse(result.backend_json);
      if (trace.value("volume", std::string{}) == "gmsh-dual") {
        strategy = "gmsh-dual";
      }
    }
    json poly = {{"strategy",strategy}, {"cells_before",result.dual_input_cells},
                 {"protected_seeds",result.rejected_seeds},
                 {"cells_after",mesh.cells.size() - (result.prisms ? result.prisms->count() : 0)},
                 {"polyhedra",std::count_if(mesh.cells.begin(),mesh.cells.end(),
                     [](const Cell& c){return c.type=="polyhedron";})}};
    if (!result.layer_mode.empty()) poly["layer_mode"] = result.layer_mode;
    return poly;
  }
  if (!result.agglomeration) return nullptr;
  const auto& stats = *result.agglomeration;
  return json{{"strategy", "agglomerate"}, {"max_faces", stats.max_faces},
              {"cells_before", stats.cells_before}, {"cells_after", stats.cells_before - stats.merged_pairs},
              {"merged_pairs", stats.merged_pairs}, {"polyhedra", stats.merged_pairs},
              {"rejected_non_orthogonal", stats.rejected_non_orthogonal}};
}

std::vector<std::string> collect_artifacts(const std::filesystem::path& path) {
  std::vector<std::string> artifacts;
  if (!std::filesystem::exists(path)) {
    return artifacts;
  }
  if (std::filesystem::is_regular_file(path)) {
    artifacts.push_back(utf8(path));
    return artifacts;
  }
  for (const auto& entry : std::filesystem::recursive_directory_iterator(path)) {
    if (entry.is_regular_file()) {
      artifacts.push_back(utf8(entry.path()));
    }
  }
  std::sort(artifacts.begin(), artifacts.end());
  return artifacts;
}

}  // namespace

namespace {
void name_patches(GeometryModel& model,const Recipe& recipe,
                  const std::map<std::string,std::vector<int>>& resolved) {
  std::map<int,std::string> aliases;
  for (const auto& spec:recipe.selections) if (!spec.patch_name.empty()) {
    const auto& ids=resolved.at(spec.name);
    if (ids.size()!=1 || !aliases.emplace(ids.front(),spec.patch_name).second)
      throw std::invalid_argument("patch_name 必须唯一指定一个 CAD 面："+spec.name);
  }
  if (aliases.empty()) return;
  std::set<std::string> assigned,existing;
  for (auto& face:model.faces) {
    auto it=aliases.find(face.id);
    if (it==aliases.end()) existing.insert(face.name);
    else {
      if (!assigned.insert(it->second).second) throw std::invalid_argument("重复边界名："+it->second);
      face.name=it->second;
    }
  }
  for (const auto& name:assigned) if (existing.contains(name))
    throw std::invalid_argument("边界名与未改名的 CAD 面冲突："+name);
}
RunResult run_multiregion_impl(const std::filesystem::path& recipe_path, const Recipe& recipe,
                               const std::filesystem::path& output_directory);
}  // namespace

RunResult run_recipe(const std::filesystem::path& recipe_path,
                     const std::filesystem::path& output_directory, int thread_override) {
  Recipe recipe = load_recipe(recipe_path);
  if (thread_override > 0) recipe.threads = thread_override;
  ScopedParallelThreads parallel_threads(recipe.threads);
  if (!recipe.regions.empty()) {
    return run_multiregion_impl(recipe_path, recipe, output_directory);
  }
  if (!recipe.geometry.has_value()) {
    throw std::runtime_error("recipe must define geometry");
  }

  std::filesystem::path geometry_path = from_utf8(recipe.geometry->path);
  if (geometry_path.is_relative()) {
    geometry_path = recipe_path.parent_path() / geometry_path;
  }

  GeometryModel model = load_geometry(geometry_path, recipe.units,recipe.geometry->solid_id,recipe.geometry->bounded_faces);
  const std::map<std::string, std::vector<int>> resolved = resolve_selections(model, recipe);
  name_patches(model,recipe,resolved);
  MeshResult result;
  CheckReport checked;
  bool have_checked = false;
  const auto start=std::chrono::steady_clock::now();
  auto write_failure=[&](const std::exception& e){
    auto log=output_directory/"backend_failure.json";
    if(!std::filesystem::exists(log)){
      std::filesystem::create_directories(output_directory);
      json failure={{"surface",recipe.backend.surface},{"volume",recipe.backend.volume},{"dual",recipe.backend.dual},
           {"fallback",false},{"error",e.what()},{"recipe_sha256",sha256_file(recipe_path)},
           {"seconds",std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()}};
      write_text(log,failure.dump(2,' ',false,json::error_handler_t::replace));
    }
  };
  auto generate_checked=[&](const Recipe& candidate,MeshResult& candidate_result,
                            CheckReport& candidate_quality){
    candidate_result=generate_mesh(model,candidate,resolved);
    order_internal_faces(candidate_result.mesh);
    candidate_quality=check_result_quality(candidate_result.mesh,candidate_result,candidate);
  };
  const bool allow_refine=auto_refine_eligible(recipe);
  bool used_refinement=false;
  std::string retry_reason;
  try {
    generate_checked(recipe,result,checked);
    have_checked=true;
  } catch(const std::exception& e){
    if(!(allow_refine && retryable_mesh_exception(e.what()))){
      write_failure(e);
      throw;
    }
    used_refinement=true;
    retry_reason=e.what();
  }
  if(!used_refinement && allow_refine && have_checked && !checked.pass &&
     retryable_quality_failure(checked)){
    used_refinement=true;
    retry_reason="质量检查未通过（面权重/偏斜度/非正交等可由加密改善的指标超限）";
  }
  if(used_refinement){
    constexpr double kFactor=0.6;
    const Recipe refined=scaled_recipe(recipe,model,kFactor);
    const bool had_initial=have_checked;
    try {
      MeshResult retried;
      CheckReport retried_quality;
      providers::TraceScope retry_trace("refinement");
      generate_checked(refined,retried,retried_quality);
      result=std::move(retried);
      checked=std::move(retried_quality);
      have_checked=true;
      result.warnings.push_back(
          "自动容错：初始网格问题（"+retry_reason+"），已按 0.6 倍全局/最小尺寸重试");
      backend::record(result,{{"auto_refine_factor","0.6"},{"auto_refine_reason",retry_reason}});
      if(!checked.pass)
        result.warnings.push_back("自动容错：0.6 倍尺寸重试后质量检查仍未通过");
    } catch(const std::exception& e){
      if(!had_initial){ write_failure(e); throw; }
      result.warnings.push_back("自动容错：0.6 倍尺寸重试失败，保留初次网格结果");
    }
  }

  RunResult run;
  run.job_id = make_job_id();
  run.output = output_directory;
  run.units = "m";
  run.warnings = result.warnings;
  run.cells = static_cast<long long>(result.mesh.cells.size());
  run.faces = static_cast<long long>(result.mesh.faces.size());
  run.points = static_cast<long long>(result.mesh.points.size());

  std::filesystem::create_directories(output_directory);
  const std::filesystem::path polymesh_dir = output_directory / "constant" / "polyMesh";
  write_polymesh(result.mesh, polymesh_dir);
  run.polymesh = polymesh_dir;

  if (result.prisms && result.prisms->depth_histogram.contains(0)) {
    const auto& p=*result.prisms;
    run.warnings.push_back("固定特征边："+std::to_string(p.depth_histogram.at(0))+" 个壁面三角形没有完整棱柱，含 "+
      std::to_string(p.transition_polyhedra)+" 个多面体收口、"+std::to_string(p.bare_facets)+" 个直接接核心的三角形");
  }
  if (result.prisms && result.prisms->compressed) {
    const auto& p=*result.prisms;
    if (p.freeform) {
      run.warnings.push_back("自由曲面已铺列保留首层，含终止区实际 "+std::to_string(p.depth_histogram.begin()->first)+"–"+
          std::to_string(p.depth_histogram.rbegin()->first)+" 层；局部减层 "+std::to_string(p.reduced_columns)+" / "+
          std::to_string(p.columns)+" 列，过渡金字塔 "+std::to_string(p.transition_pyramids)+"、四面体 "+std::to_string(p.transition_tets));
    } else if (p.local_profile) {
      std::size_t count=0;
      for (const auto& entry:p.adjusted_columns) count+=entry.second;
      run.warnings.push_back("已保留首层和层数，仅压缩 "+std::to_string(count)+" / "+std::to_string(p.columns)+
          " 列的外层；受限壁面 "+p.limiting_walls.front()+" ↔ "+p.limiting_walls.back()+
          "，单侧总厚 "+std::to_string(p.thickness_m*1000)+"–"+std::to_string(p.max_thickness_m*1000)+
          " mm，限制位置核心预留 "+std::to_string(p.remaining_gap_m*1000)+" mm");
    } else run.warnings.push_back("边界层已保留首层并压缩外层：增长率 "+std::to_string(p.requested_growth)+" → "+
        std::to_string(p.actual_growth)+"，单侧总厚 "+std::to_string(p.thickness_m*1000)+
        " mm，剩余间隙 "+std::to_string(p.remaining_gap_m*1000)+" mm");
  }
  run.quality = checked;
  const auto product=product_report(result.mesh,checked);
  run.product_status=product.status;
  write_text(output_directory/"product_checks.json",product.to_json());
  write_text(output_directory / "quality_checks.json", run.quality.to_json());
  write_text(output_directory / "quality.json", mesh_quality_json(run.quality).dump(2));

  json names;
  names["schema_version"] = "1.0";
  names["model"] = json{{"source", model.source},
                        {"solid_id",model.selected_solid},{"promoted_shells",model.promoted_shells},
                        {"bounded_faces",model.bounded_faces},{"max_support_error",model.max_support_error},
                        {"sha256", sha256_file(geometry_path)},
                        {"unit_name", model.unit_name},
                        {"length_unit_m", model.length_unit},
                        {"bbox", model.bbox()}};
  names["selections"] = selection_names_json(model, recipe, resolved);
  write_text(output_directory / "names.json", names.dump(2));

  // 配方原样保存，便于复现输入。
  {
    std::ifstream stream(recipe_path, std::ios::binary);
    std::ostringstream buffer;
    buffer << stream.rdbuf();
    write_text(output_directory / "recipe.json", buffer.str());
  }

  std::vector<std::string> export_paths;
  auto exports = recipe.export_specs;
  if (exports.empty()) exports = {{"polymesh", "constant/polyMesh"}, {"cgns", "mesh.cgns"}};
  export_paths.push_back(utf8(polymesh_dir));
  for (const ExportSpec& spec : exports) {
    std::filesystem::path target = from_utf8(spec.path);
    if (target.is_relative()) {
      target = output_directory / target;
    }
    if (spec.format == "polymesh") {
      if (target != polymesh_dir) {
        write_polymesh(result.mesh, target);
      }
      if (target != polymesh_dir) export_paths.push_back(utf8(target));
    } else if (spec.format == "solver") {
      write_solver_export(target, {{"region0", polymesh_dir}}, make_interfaces(json::array()),
                          output_directory, export_paths);
    } else if (spec.format == "vtk") {
      export_vtk(result.mesh, target);
      export_paths.push_back(utf8(target));
    } else if (spec.format == "cgns_qflux") {
      write_cgns(result.mesh, target, CgnsMode::qflux);
      export_paths.push_back(utf8(target));
    } else if (spec.format == "cgns" || spec.format == "cgns_compat") {
      const CgnsMode mode = spec.format == "cgns" ? CgnsMode::poly : CgnsMode::compat;
      try {
        write_cgns(result.mesh, target, mode);
        export_paths.push_back(utf8(target));
      } catch (const std::exception& error) {
        run.exports_complete=false;
        run.warnings.push_back(spec.format + " export skipped: " + error.what());
      }
    } else {
      run.exports_complete=false;
      run.warnings.push_back("export format '" + spec.format + "' is not implemented yet");
    }
  }

  json patches = json::array();
  for (const Patch& patch : result.mesh.patches) {
    patches.push_back(json{{"name", patch.name},
                           {"type", patch.type},
                           {"bc", patch.bc},
                           {"nFaces", patch.count},
                           {"startFace", patch.start}});
  }

  json meshing;
  meshing["algorithm"] = result.algorithm;
  if(!result.backend_json.empty())meshing["backend"]=json::parse(result.backend_json);
  meshing["moved_interior_points"]=result.moved_interior_points;
  meshing["quality_merges"]=result.quality_merges;
  meshing["global_size"] = result.global_size;
  meshing["min_size"] = result.min_size;
  meshing["boundary_layer"] = result.boundary_layer;
  if (!result.layer_mode.empty()) meshing["layer_mode"] = result.layer_mode;
  if (result.prisms) meshing["prism_layers"] = prism_json(*result.prisms);
  if(result.grading) meshing["dual_grading"]=grading_json(*result.grading);
  meshing["native"] = true;

  json stats;
  stats["cells"] = run.cells;
  stats["faces"] = run.faces;
  stats["internal_faces"] = run.quality.topology.internal_faces;
  stats["boundary_faces"] = run.quality.topology.boundary_faces;
  stats["cell_types"] = run.quality.topology.cell_types;
  stats["groups"] = json::object();
  stats["meshing"] = meshing;
  stats["polyhedral"] = agglomeration_json(result,result.mesh);

  std::vector<std::string> artifacts;
  for (const std::string& path : export_paths) {
    const std::vector<std::string> found = collect_artifacts(from_utf8(path));
    artifacts.insert(artifacts.end(), found.begin(), found.end());
  }
  artifacts.push_back(utf8((output_directory / "quality.json")));
  artifacts.push_back(utf8((output_directory / "quality_checks.json")));
  artifacts.push_back(utf8(output_directory/"product_checks.json"));
  artifacts.push_back(utf8((output_directory / "names.json")));
  artifacts.push_back(utf8((output_directory / "recipe.json")));
  std::sort(artifacts.begin(), artifacts.end());
  artifacts.erase(std::unique(artifacts.begin(), artifacts.end()), artifacts.end());
  run.artifacts = artifacts;

  json artifact_list = json::array();
  for (const std::string& path : artifacts) {
    const auto size = std::filesystem::file_size(from_utf8(path));
    artifact_list.push_back(
        json{{"path", path}, {"sha256", sha256_file(from_utf8(path))}, {"bytes", size}});
  }

  json manifest;
  manifest["schema_version"] = "1.0";
  manifest["job_id"] = run.job_id;
  manifest["exports_complete"]=run.exports_complete;
  manifest["product_status"]=run.product_status;
  manifest["status"] = !run.exports_complete ? "export_failed" : run.quality.pass ? "ok" : "quality_failed";
  manifest["quality_status"] = run.quality.status;
  manifest["units"] = run.units;
  manifest["versions"] = json{{"meshflow", "0.1.0-native"},
                              {"opencascade", "7.9.3"},
                              {"gmsh", "not called"},
                              {"cgns", "4.5.2"}};
  // Distinguish linked libraries from actual generation providers.
  if(!result.backend_json.empty()){
    const auto trace=json::parse(result.backend_json);
    manifest["versions"]["gmsh"]=trace.value("gmsh_version",std::string("not called"));
    for(const auto* key:{"surface","occ","fill","foam"}){
      if(!trace.contains(key)||!trace.at(key).is_object())continue;
      const auto& r=trace.at(key);
      if(r.contains("plugin")){
        manifest["versions"]["plugins"][key]={{"id",r.at("plugin")},{"version",r.at("version")},{"entry_sha256",r.at("entry_sha256")}};
        const auto& diag=r.at("diagnostics");
        // A wrapped volume worker returns {engine:netgen-mesher,version:...};
        // the independent surface stage reports {netgen:...} instead.
        if(diag.contains("netgen") || (diag.value("engine",std::string{})=="netgen-mesher" && diag.contains("version"))){
          const auto& version=diag.at(diag.contains("netgen")?"netgen":"version");
          manifest["versions"]["netgen_by_stage"][key]=version;
          manifest["versions"]["netgen"]=version;
        }
      }else if(r.contains("version")){
        const bool foam=std::string_view(key)=="foam";
        manifest["versions"][foam?"polyDualMesh":"netgen"]=r.at("version");
        if(!foam)manifest["versions"]["netgen_by_stage"][key]=r.at("version");
      }
    }
  }
  manifest["input_sha256"] = sha256_file(geometry_path);
  manifest["recipe_sha256"] = sha256_file(recipe_path);
  manifest["stats"] = stats;
  manifest["quality"] = mesh_quality_json(run.quality);
  manifest["patches"] = patches;
  manifest["artifacts"] = artifact_list;
  manifest["warnings"] = run.warnings;
  write_text(output_directory / "manifest.json", manifest.dump(2));

  run.ok = run.quality.pass && run.exports_complete;
  return run;
}

namespace {

struct RegionResult {
  std::string name;
  GeometryModel model;
  Recipe recipe;
  std::map<std::string, std::vector<int>> resolved;
  MeshResult result;
  PolyMesh mesh;
  std::filesystem::path geometry_path;
  std::filesystem::path polymesh_dir;
};

struct Assembly {
  PolyMesh mesh;
  std::map<std::string, std::pair<long long, long long>> ranges;
};

Recipe single_region_recipe(const Recipe& parent, const Region& region) {
  Recipe recipe;
  recipe.schema_version = parent.schema_version;
  recipe.threads = parent.threads;
  recipe.units = parent.units;
  recipe.geometry = region.geometry;
  recipe.algorithm = region.algorithm;
  recipe.backend = region.backend;
  recipe.selections = region.selections;
  recipe.sizing = region.sizing;
  recipe.boundary_layer = region.boundary_layer;
  recipe.polyhedral = region.polyhedral;
  return recipe;
}

std::filesystem::path region_geometry_path(const std::filesystem::path& recipe_path,
                                           const Region& region) {
  std::filesystem::path path = from_utf8(region.geometry.path);
  if (path.is_relative()) {
    path = recipe_path.parent_path() / path;
  }
  return path;
}

// from_cells sorts boundary faces by patch name. Carry the plan by its
// actual vertex key, never by a stale face number, during relabel/assembly.
struct LayerRemap {
  std::map<std::vector<int>,int> depths;
  std::set<int> transitions;
  std::map<std::vector<int>,std::vector<int>> stacks;
  int requested=0;
  void collect(const PolyMesh& src,const std::vector<int>* remap=nullptr,int offset=0) {
    if (src.layer_depths.empty()) return;
    if (requested && requested!=src.requested_layers)
      throw std::invalid_argument("共形装配的自由曲面层数目标不同，请分区域导出");
    requested=src.requested_layers;
    for (auto [i,d]:src.layer_depths) {
      auto key=src.faces.at(i).nodes;
      if (remap) for (int& id:key) id=remap->at(id);
      std::sort(key.begin(),key.end());
      if (auto it=src.polygon_stacks.find(i); it!=src.polygon_stacks.end()) {
        auto& column=stacks[key];
        for (int cell:it->second.cells) column.push_back(cell+offset);
      }
      if (!depths.emplace(key,d).second) throw std::runtime_error("装配后生长面重叠");
    }
    for (int c:src.transition_cells) transitions.insert(c+offset);
  }
  void apply(PolyMesh& dst) const {
    if (depths.empty()) return;
    for (const auto& p:dst.patches) if (p.type=="wall") {
      for (int i=p.start;i<p.start+p.count;++i) {
        auto key=dst.faces.at(i).nodes; std::sort(key.begin(),key.end());
        if (auto it=depths.find(key);it!=depths.end()) dst.layer_depths.emplace(i,it->second);
      }
    }
    if (depths.size()!=dst.layer_depths.size()) throw std::runtime_error("自由曲面生长壁不能作为区域交界面");
    dst.requested_layers=requested;dst.transition_cells=transitions;
    rebuild_layer_columns(dst);
    if (dst.polygon_stacks.size()!=stacks.size()) throw std::runtime_error("装配前后多边形层柱数不同");
    for (const auto& [wall,column]:dst.polygon_stacks) {
      auto key=dst.faces.at(wall).nodes;
      std::sort(key.begin(),key.end());
      if (!stacks.contains(key) || stacks.at(key)!=column.cells)
        throw std::runtime_error("装配后多边形柱不再连接原层单元");
    }
  }
};

std::map<std::pair<std::string, std::string>, std::string> label_interface_patches(
    std::map<std::string, RegionResult>& regions, const std::vector<Interface>& interfaces) {
  std::map<std::pair<std::string, std::string>, std::string> labels;
  for (const Interface& interface : interfaces) {
    const std::pair<InterfaceSide, std::string> sides[2] = {{interface.side_a, "_a"},
                                                            {interface.side_b, "_b"}};
    for (const auto& [side, suffix] : sides) {
      const std::pair<std::string, std::string> key{side.region, side.selection};
      if (labels.find(key) != labels.end()) {
        throw std::runtime_error("interface selection '" + side.region + "/" + side.selection +
                                 "' is reused");
      }
      labels[key] = interface.name + suffix;
    }
  }

  for (auto& [region_name, region] : regions) {
    auto lookup = region.mesh.boundary_lookup;
    auto patch_types = region.mesh.patch_types;
    for (const auto& [key, patch_name] : labels) {
      if (key.first != region_name) {
        continue;
      }
      std::set<std::string> cad_names;
      const auto resolved_ids = region.resolved.find(key.second);
      if (resolved_ids != region.resolved.end()) {
        for (int face_id : resolved_ids->second) {
          const FaceRecord* face = region.model.face_by_id(face_id);
          if (face != nullptr) {
            cad_names.insert(face->name);
          }
        }
      }
      for (auto& [face_key, cad_name] : lookup) {
        if (cad_names.find(cad_name) != cad_names.end()) {
          cad_name = patch_name;
        }
      }
      if (patch_types.contains(patch_name) && !cad_names.contains(patch_name))
        throw std::runtime_error("interface label conflicts with boundary: "+patch_name);
      patch_types[patch_name] = {"patch", "interface"};
    }
    LayerRemap plan; plan.collect(region.mesh);
    region.mesh = from_cells(region.mesh.points, region.mesh.cells, lookup, patch_types);
    plan.apply(region.mesh);
  }

  for (const Interface& interface : interfaces) {
    const InterfaceSide sides[2] = {interface.side_a, interface.side_b};
    for (const InterfaceSide& side : sides) {
      const std::string patch_name = labels.at({side.region, side.selection});
      const PolyMesh& mesh = regions.at(side.region).mesh;
      bool found = false;
      for (const Patch& patch : mesh.patches) {
        if (patch.name == patch_name && patch.count > 0) {
          found = true;
        }
      }
      if (!found) {
        throw std::runtime_error("interface '" + interface.name + "' produced an empty patch '" +
                                 patch_name + "'");
      }
    }
  }
  return labels;
}

struct PatchGeometry {
  std::vector<std::vector<int>> faces;
  std::vector<Vec3> centroids;
  std::vector<double> areas;
};

PatchGeometry patch_geometry(const PolyMesh& mesh, const std::string& name) {
  const Patch* patch = nullptr;
  for (const Patch& candidate : mesh.patches) {
    if (candidate.name == name) {
      patch = &candidate;
      break;
    }
  }
  if (patch == nullptr) {
    throw std::runtime_error("patch not found: " + name);
  }
  PatchGeometry geometry;
  for (int index = patch->start; index < patch->start + patch->count; ++index) {
    const std::vector<int>& nodes = mesh.faces[static_cast<std::size_t>(index)].nodes;
    const FaceGeometry face = face_geometry(mesh.points, nodes);
    geometry.faces.push_back(nodes);
    geometry.centroids.push_back(face.centroid);
    geometry.areas.push_back(face.area);
  }
  return geometry;
}

double point_triangle_distance(const Vec3& point, const Vec3& a, const Vec3& b, const Vec3& c) {
  const Vec3 ab = b - a;
  const Vec3 ac = c - a;
  const Vec3 ap = point - a;
  const double d1 = dot(ab, ap);
  const double d2 = dot(ac, ap);
  if (d1 <= 0.0 && d2 <= 0.0) {
    return norm(ap);
  }
  const Vec3 bp = point - b;
  const double d3 = dot(ab, bp);
  const double d4 = dot(ac, bp);
  if (d3 >= 0.0 && d4 <= d3) {
    return norm(bp);
  }
  const double vc = d1 * d4 - d3 * d2;
  if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0) {
    const double v = d1 / (d1 - d3);
    return norm(point - (a + ab * v));
  }
  const Vec3 cp = point - c;
  const double d5 = dot(ab, cp);
  const double d6 = dot(ac, cp);
  if (d6 >= 0.0 && d5 <= d6) {
    return norm(cp);
  }
  const double vb = d5 * d2 - d1 * d6;
  if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0) {
    const double w = d2 / (d2 - d6);
    return norm(point - (a + ac * w));
  }
  const double va = d3 * d6 - d5 * d4;
  if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0) {
    const double w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
    return norm(point - (b + (c - b) * w));
  }
  const double denominator = 1.0 / (va + vb + vc);
  const double v = vb * denominator;
  const double w = vc * denominator;
  return norm(point - (a + ab * v + ac * w));
}

struct BvhTriangle {
  Vec3 a;
  Vec3 b;
  Vec3 c;
  Vec3 center;
};

struct BvhNode {
  Vec3 lower;
  Vec3 upper;
  int left = -1;
  int right = -1;
  int begin = 0;
  int end = 0;
};

double point_aabb_distance_squared(const Vec3& point, const Vec3& lower, const Vec3& upper) {
  const double dx = std::max({lower.x - point.x, 0.0, point.x - upper.x});
  const double dy = std::max({lower.y - point.y, 0.0, point.y - upper.y});
  const double dz = std::max({lower.z - point.z, 0.0, point.z - upper.z});
  return dx * dx + dy * dy + dz * dz;
}

// AABB 层次包围盒把交界面质心到三角面的最近距离从 O(N*M) 降到
// O(N log M)，结果与逐三角形暴力比较严格一致。
class TriangleIndex {
 public:
  explicit TriangleIndex(const std::vector<BvhTriangle>& triangles) : triangles_(triangles) {
    order_.resize(triangles_.size());
    std::iota(order_.begin(), order_.end(), 0);
    nodes_.reserve(triangles_.size() / 4 + 4);
    if (!order_.empty()) {
      build(0, static_cast<int>(order_.size()));
    }
  }

  double nearest(const Vec3& point) const {
    if (triangles_.empty()) {
      return std::numeric_limits<double>::infinity();
    }
    double best = std::numeric_limits<double>::infinity();
    std::array<int, 64> stack{};
    int top = 0;
    stack[top++] = 0;
    while (top > 0) {
      const BvhNode& node = nodes_[static_cast<std::size_t>(stack[--top])];
      const double best_squared =
          std::isfinite(best) ? best * best * (1.0 + 1e-12) : std::numeric_limits<double>::infinity();
      if (point_aabb_distance_squared(point, node.lower, node.upper) >= best_squared) {
        continue;
      }
      if (node.left < 0) {
        for (int position = node.begin; position < node.end; ++position) {
          const BvhTriangle& triangle = triangles_[static_cast<std::size_t>(order_[position])];
          best = std::min(best, point_triangle_distance(point, triangle.a, triangle.b, triangle.c));
        }
        continue;
      }
      const double left_distance =
          point_aabb_distance_squared(point, nodes_[static_cast<std::size_t>(node.left)].lower,
                                      nodes_[static_cast<std::size_t>(node.left)].upper);
      const double right_distance =
          point_aabb_distance_squared(point, nodes_[static_cast<std::size_t>(node.right)].lower,
                                      nodes_[static_cast<std::size_t>(node.right)].upper);
      if (left_distance < right_distance) {
        if (right_distance < best_squared) stack[top++] = node.right;
        if (left_distance < best_squared) stack[top++] = node.left;
      } else {
        if (left_distance < best_squared) stack[top++] = node.left;
        if (right_distance < best_squared) stack[top++] = node.right;
      }
    }
    return best;
  }

 private:
  int build(int begin, int end) {
    const std::size_t first = static_cast<std::size_t>(order_[begin]);
    BvhNode node;
    node.begin = begin;
    node.end = end;
    node.lower = triangles_[first].a;
    node.upper = triangles_[first].a;
    Vec3 center_lower = triangles_[first].center;
    Vec3 center_upper = triangles_[first].center;
    auto extend = [](Vec3& lower, Vec3& upper, const Vec3& point) {
      lower.x = std::min(lower.x, point.x);
      lower.y = std::min(lower.y, point.y);
      lower.z = std::min(lower.z, point.z);
      upper.x = std::max(upper.x, point.x);
      upper.y = std::max(upper.y, point.y);
      upper.z = std::max(upper.z, point.z);
    };
    for (int position = begin; position < end; ++position) {
      const BvhTriangle& triangle = triangles_[static_cast<std::size_t>(order_[position])];
      extend(node.lower, node.upper, triangle.a);
      extend(node.lower, node.upper, triangle.b);
      extend(node.lower, node.upper, triangle.c);
      extend(center_lower, center_upper, triangle.center);
    }
    const int node_index = static_cast<int>(nodes_.size());
    nodes_.push_back(node);
    constexpr int kLeafSize = 8;
    if (end - begin <= kLeafSize) {
      return node_index;
    }
    const Vec3 center_extent = center_upper - center_lower;
    const int axis = center_extent.x >= center_extent.y && center_extent.x >= center_extent.z
                         ? 0
                         : (center_extent.y >= center_extent.z ? 1 : 2);
    const int middle = begin + (end - begin) / 2;
    auto coordinate = [axis](const Vec3& point) {
      return axis == 0 ? point.x : (axis == 1 ? point.y : point.z);
    };
    std::nth_element(order_.begin() + begin, order_.begin() + middle, order_.begin() + end,
                     [&](int left, int right) {
                       return coordinate(triangles_[static_cast<std::size_t>(left)].center) <
                              coordinate(triangles_[static_cast<std::size_t>(right)].center);
                     });
    const int left = build(begin, middle);
    const int right = build(middle, end);
    nodes_[static_cast<std::size_t>(node_index)].left = left;
    nodes_[static_cast<std::size_t>(node_index)].right = right;
    return node_index;
  }

  const std::vector<BvhTriangle>& triangles_;
  std::vector<int> order_;
  std::vector<BvhNode> nodes_;
};

std::vector<double> point_surface_distances(const std::vector<Vec3>& source,
                                            const std::vector<Vec3>& target_points,
                                            const std::vector<std::vector<int>>& faces) {
  std::vector<BvhTriangle> triangles;
  triangles.reserve(faces.size() * 2);
  for (const std::vector<int>& face : faces) {
    for (std::size_t index = 1; index + 1 < face.size(); ++index) {
      const Vec3& a = target_points[static_cast<std::size_t>(face[0])];
      const Vec3& b = target_points[static_cast<std::size_t>(face[index])];
      const Vec3& c = target_points[static_cast<std::size_t>(face[index + 1])];
      if (norm(cross(b - a, c - a)) > 1e-20) {
        triangles.push_back({a, b, c,
                             {(a.x + b.x + c.x) / 3.0, (a.y + b.y + c.y) / 3.0,
                              (a.z + b.z + c.z) / 3.0}});
      }
    }
  }
  std::vector<double> distances(source.size(), std::numeric_limits<double>::infinity());
  if (triangles.empty()) {
    return distances;
  }
  const TriangleIndex index(triangles);
  for (std::size_t point = 0; point < source.size(); ++point) {
    distances[point] = index.nearest(source[point]);
  }
  return distances;
}

json diagnose_interface(const PolyMesh& mesh_a, const std::string& patch_a,
                        const PolyMesh& mesh_b, const std::string& patch_b) {
  const PatchGeometry geometry_a = patch_geometry(mesh_a, patch_a);
  const PatchGeometry geometry_b = patch_geometry(mesh_b, patch_b);
  double area_a = 0.0;
  double area_b = 0.0;
  for (double area : geometry_a.areas) {
    area_a += area;
  }
  for (double area : geometry_b.areas) {
    area_b += area;
  }
  const double scale_a =
      geometry_a.areas.empty() ? 0.0 : std::sqrt(area_a / static_cast<double>(geometry_a.areas.size()));
  const double scale_b =
      geometry_b.areas.empty() ? 0.0 : std::sqrt(area_b / static_cast<double>(geometry_b.areas.size()));
  const double tolerance = std::max(1e-9, 0.1 * std::max(scale_a, scale_b));

  const std::vector<double> distance_a =
      point_surface_distances(geometry_a.centroids, mesh_b.points, geometry_b.faces);
  const std::vector<double> distance_b =
      point_surface_distances(geometry_b.centroids, mesh_a.points, geometry_a.faces);

  auto coverage = [tolerance](const std::vector<double>& distances,
                              const std::vector<double>& areas) {
    double total = 0.0;
    double covered = 0.0;
    for (std::size_t index = 0; index < distances.size(); ++index) {
      total += areas[index];
      if (distances[index] <= tolerance) {
        covered += areas[index];
      }
    }
    return total > 0.0 ? covered / total : 0.0;
  };
  auto weighted_mean = [](const std::vector<double>& distances,
                          const std::vector<double>& areas) {
    double total = 0.0;
    double sum = 0.0;
    for (std::size_t index = 0; index < distances.size(); ++index) {
      total += areas[index];
      sum += distances[index] * areas[index];
    }
    return total > 0.0 ? sum / total : 0.0;
  };
  auto maximum = [](const std::vector<double>& distances) {
    double best = 0.0;
    for (double distance : distances) {
      best = std::max(best, distance);
    }
    return best;
  };

  const double coverage_a = coverage(distance_a, geometry_a.areas);
  const double coverage_b = coverage(distance_b, geometry_b.areas);
  json diagnostics;
  diagnostics["method"] = "centroid_to_surface";
  diagnostics["coverage_a"] = coverage_a;
  diagnostics["coverage_b"] = coverage_b;
  diagnostics["coverage"] = std::min(coverage_a, coverage_b);
  diagnostics["max_gap_a"] = maximum(distance_a);
  diagnostics["max_gap_b"] = maximum(distance_b);
  diagnostics["mean_gap_a"] = weighted_mean(distance_a, geometry_a.areas);
  diagnostics["mean_gap_b"] = weighted_mean(distance_b, geometry_b.areas);
  diagnostics["tolerance"] = tolerance;
  diagnostics["characteristic_size_a"] = scale_a;
  diagnostics["characteristic_size_b"] = scale_b;
  diagnostics["size_ratio"] =
      std::max(scale_a, scale_b) / std::max(std::min(scale_a, scale_b), 1e-30);
  diagnostics["area_a"] = area_a;
  diagnostics["area_b"] = area_b;
  diagnostics["area_ratio"] =
      std::max(area_a, area_b) / std::max(std::min(area_a, area_b), 1e-30);
  return diagnostics;
}

std::vector<std::vector<std::tuple<long long, long long, long long>>> coordinate_faces(
    const PolyMesh& mesh, const std::string& patch_name, double tolerance) {
  const Patch* patch = nullptr;
  for (const Patch& candidate : mesh.patches) {
    if (candidate.name == patch_name) {
      patch = &candidate;
      break;
    }
  }
  if (patch == nullptr) {
    return {};
  }
  std::vector<std::vector<std::tuple<long long, long long, long long>>> result;
  for (int index = patch->start; index < patch->start + patch->count; ++index) {
    std::vector<std::tuple<long long, long long, long long>> key;
    for (int node : mesh.faces[static_cast<std::size_t>(index)].nodes) {
      const Vec3& point = mesh.points[static_cast<std::size_t>(node)];
      key.emplace_back(std::llround(point.x / tolerance), std::llround(point.y / tolerance),
                       std::llround(point.z / tolerance));
    }
    std::sort(key.begin(), key.end());
    result.push_back(key);
  }
  std::sort(result.begin(), result.end());
  return result;
}

bool naturally_conformal(const PolyMesh& mesh_a, const std::string& patch_a,
                         const PolyMesh& mesh_b, const std::string& patch_b) {
  auto diagonal = [](const PolyMesh& mesh) {
    if (mesh.points.empty()) {
      return 1.0;
    }
    Vec3 lower = mesh.points.front();
    Vec3 upper = mesh.points.front();
    for (const Vec3& point : mesh.points) {
      lower.x = std::min(lower.x, point.x);
      lower.y = std::min(lower.y, point.y);
      lower.z = std::min(lower.z, point.z);
      upper.x = std::max(upper.x, point.x);
      upper.y = std::max(upper.y, point.y);
      upper.z = std::max(upper.z, point.z);
    }
    return std::max(norm(upper - lower), 1.0);
  };
  const double tolerance = std::max(diagonal(mesh_a), diagonal(mesh_b)) * 1e-8;
  return coordinate_faces(mesh_a, patch_a, tolerance) ==
         coordinate_faces(mesh_b, patch_b, tolerance);
}

std::string resolved_conformity(const Interface& interface, const PolyMesh& mesh_a,
                                const std::string& patch_a, const PolyMesh& mesh_b,
                                const std::string& patch_b) {
  if (interface.conformity == "nonconformal" || interface.motion == "sliding") {
    return "nonconformal";
  }
  const bool supported = naturally_conformal(mesh_a, patch_a, mesh_b, patch_b);
  if (interface.conformity == "conformal" && !supported) {
    throw std::runtime_error("interface '" + interface.name +
                             "' forces conformal mode, but its interface faces do not have "
                             "naturally matching node/face topology");
  }
  return supported ? "conformal" : "nonconformal";
}

Assembly assemble_conformal(
    const Recipe& recipe, const std::map<std::string, RegionResult>& regions,
    const std::map<std::pair<std::string, std::string>, std::string>& labels,
    const std::vector<std::string>& region_order) {
  LayerRemap plan;
  std::vector<Vec3> all_points;
  for (const std::string& name : region_order) {
    const PolyMesh& mesh = regions.at(name).mesh;
    all_points.insert(all_points.end(), mesh.points.begin(), mesh.points.end());
  }
  double diagonal = 1.0;
  if (!all_points.empty()) {
    Vec3 lower = all_points.front();
    Vec3 upper = all_points.front();
    for (const Vec3& point : all_points) {
      lower.x = std::min(lower.x, point.x);
      lower.y = std::min(lower.y, point.y);
      lower.z = std::min(lower.z, point.z);
      upper.x = std::max(upper.x, point.x);
      upper.y = std::max(upper.y, point.y);
      upper.z = std::max(upper.z, point.z);
    }
    diagonal = std::max(norm(upper - lower), 1.0);
  }
  const double tolerance = diagonal * 1e-8;

  std::map<std::tuple<long long, long long, long long>, int> point_lookup;
  std::vector<Vec3> points;
  std::vector<Cell> cells;
  std::map<std::vector<int>, std::string> boundary_lookup;
  std::map<std::string, std::pair<std::string, std::string>> patch_types;
  std::set<std::string> conformal_patches;
  for (const auto& [key, patch_name] : labels) {
    conformal_patches.insert(patch_name);
  }
  std::map<std::string, std::pair<long long, long long>> ranges;

  for (const std::string& name : region_order) {
    const PolyMesh& mesh = regions.at(name).mesh;
    std::vector<int> node_map(mesh.points.size());
    for (std::size_t index = 0; index < mesh.points.size(); ++index) {
      const Vec3& point = mesh.points[index];
      const auto key = std::make_tuple(std::llround(point.x / tolerance),
                                       std::llround(point.y / tolerance),
                                       std::llround(point.z / tolerance));
      const auto iterator = point_lookup.find(key);
      if (iterator == point_lookup.end()) {
        const int mapped = static_cast<int>(points.size());
        point_lookup[key] = mapped;
        node_map[index] = mapped;
        points.push_back(point);
      } else {
        node_map[index] = iterator->second;
      }
    }
    const long long cell_start = static_cast<long long>(cells.size());
    plan.collect(mesh,&node_map,static_cast<int>(cell_start));
    for (const Cell& cell : mesh.cells) {
      Cell mapped;
      mapped.type = cell.type;
      for (int node : cell.nodes) {
        mapped.nodes.push_back(node_map[static_cast<std::size_t>(node)]);
      }
      if (!cell.faces.empty()) {
        for (const std::vector<int>& face : cell.faces) {
          std::vector<int> mapped_face;
          for (int node : face) {
            mapped_face.push_back(node_map[static_cast<std::size_t>(node)]);
          }
          mapped.faces.push_back(mapped_face);
        }
      }
      cells.push_back(std::move(mapped));
    }
    ranges[name] = {cell_start, static_cast<long long>(mesh.cells.size())};

    for (const auto& [key, patch_name] : mesh.boundary_lookup) {
      std::vector<int> mapped_key;
      for (int node : key) {
        mapped_key.push_back(node_map[static_cast<std::size_t>(node)]);
      }
      std::sort(mapped_key.begin(), mapped_key.end());
      const auto previous = boundary_lookup.find(mapped_key);
      if (previous != boundary_lookup.end() && previous->second != patch_name) {
        if (conformal_patches.find(previous->second) == conformal_patches.end() ||
            conformal_patches.find(patch_name) == conformal_patches.end()) {
          throw std::runtime_error("unconfigured shared boundary between '" + previous->second +
                                   "' and '" + patch_name + "'");
        }
      }
      boundary_lookup[mapped_key] = patch_name;
    }
    for (const auto& [patch_name, types] : mesh.patch_types) {
      patch_types[patch_name] = types;
    }
  }

  Assembly assembly;
  assembly.mesh = from_cells(points, cells, boundary_lookup, patch_types);
  plan.apply(assembly.mesh);

  long long expected_interfaces = 0;
  for (const Interface& interface : recipe.interfaces) {
    const std::string patch_name = labels.at({interface.side_a.region, interface.side_a.selection});
    for (const Patch& patch : regions.at(interface.side_a.region).mesh.patches) {
      if (patch.name == patch_name) {
        expected_interfaces += patch.count;
        break;
      }
    }
  }
  long long original_internal = 0;
  for (const std::string& name : region_order) {
    for (const Face& face : regions.at(name).mesh.faces) {
      if (face.neighbour >= 0) {
        ++original_internal;
      }
    }
  }
  long long assembly_internal = 0;
  for (const Face& face : assembly.mesh.faces) {
    if (face.neighbour >= 0) {
      ++assembly_internal;
    }
  }
  const long long added = assembly_internal - original_internal;
  if (added != expected_interfaces) {
    throw std::runtime_error("conformal assembly merged " + std::to_string(added) +
                             " interfaces; expected " + std::to_string(expected_interfaces));
  }
  for (const Patch& patch : assembly.mesh.patches) {
    if (conformal_patches.find(patch.name) != conformal_patches.end()) {
      throw std::runtime_error("conformal interface patches remained on the assembled boundary");
    }
  }
  assembly.ranges = ranges;
  return assembly;
}

json side_metadata(const RegionResult& region, const InterfaceSide& side,
                   const std::string& patch_name) {
  json metadata;
  metadata["region"] = side.region;
  metadata["selection"] = side.selection;
  metadata["patch"] = patch_name;
  std::set<std::string> surface_types;
  std::vector<int> face_ids;
  double cad_area = 0.0;
  const auto resolved_ids = region.resolved.find(side.selection);
  if (resolved_ids != region.resolved.end()) {
    for (int face_id : resolved_ids->second) {
      const FaceRecord* face = region.model.face_by_id(face_id);
      if (face == nullptr) {
        continue;
      }
      surface_types.insert(face->surface_type);
      face_ids.push_back(face->id);
      cad_area += face->area;
    }
  }
  metadata["geometry"] = json{{"surface_types", surface_types},
                              {"cad_face_ids", face_ids},
                              {"cad_area", cad_area}};
  return metadata;
}

json interface_document(
    const Recipe& recipe, const std::map<std::string, RegionResult>& regions,
    const std::map<std::pair<std::string, std::string>, std::string>& labels) {
  json entries = json::array();
  for (const Interface& interface : recipe.interfaces) {
    const std::string patch_a =
        labels.at({interface.side_a.region, interface.side_a.selection});
    const std::string patch_b =
        labels.at({interface.side_b.region, interface.side_b.selection});
    const PolyMesh& mesh_a = regions.at(interface.side_a.region).mesh;
    const PolyMesh& mesh_b = regions.at(interface.side_b.region).mesh;

    json entity;
    entity["name"] = interface.name;
    entity["motion"] = interface.motion;
    entity["requested_conformity"] = interface.conformity;
    entity["resolved_conformity"] =
        resolved_conformity(interface, mesh_a, patch_a, mesh_b, patch_b);
    entity["axis"] = interface.axis.has_value()
                         ? json::array({interface.axis->x, interface.axis->y, interface.axis->z})
                         : json(nullptr);
    entity["origin"] = interface.origin.has_value()
                           ? json::array({interface.origin->x, interface.origin->y,
                                          interface.origin->z})
                           : json(nullptr);
    entity["angular_velocity"] = interface.angular_velocity;
    entity["side_a"] = side_metadata(regions.at(interface.side_a.region), interface.side_a, patch_a);
    entity["side_b"] = side_metadata(regions.at(interface.side_b.region), interface.side_b, patch_b);
    entity["diagnostics"] = diagnose_interface(mesh_a, patch_a, mesh_b, patch_b);
    entries.push_back(entity);
  }

  return make_interfaces(entries);
}

std::filesystem::path region_target(const std::filesystem::path& base,
                                    const std::string& region_name) {
  const std::string text = utf8(base);
  if (text.find("{region}") != std::string::npos) {
    std::string replaced = text;
    const std::string token = "{region}";
    std::size_t position = 0;
    while ((position = replaced.find(token, position)) != std::string::npos) {
      replaced.replace(position, token.size(), region_name);
      position += region_name.size();
    }
    return from_utf8(replaced);
  }
  return base / from_utf8(region_name);
}

std::filesystem::path region_file(const std::filesystem::path& base,
                                  const std::string& region_name, const char* suffix) {
  const std::string text = utf8(base);
  if (text.find("{region}") != std::string::npos) {
    return region_target(base, region_name);
  }
  const std::string extension = base.has_extension() ? utf8(base.extension()) : suffix;
  return base.parent_path() /
         from_utf8(utf8(base.stem()) + "_" + region_name + extension);
}

RunResult run_multiregion_impl(const std::filesystem::path& recipe_path, const Recipe& recipe,
                               const std::filesystem::path& output_directory) {
  if (recipe.regions.size() < 2) {
    throw std::runtime_error("multi-region recipes require at least two regions");
  }

  RunResult run;
  run.job_id = make_job_id();
  run.output = output_directory;
  run.units = "m";

  std::map<std::string, RegionResult> regions;
  std::vector<std::string> region_order;
  for (const Region& region_spec : recipe.regions) {
    RegionResult region;
    region.name = region_spec.name;
    region.recipe = single_region_recipe(recipe, region_spec);
    region.geometry_path = region_geometry_path(recipe_path, region_spec);
    region.model = load_geometry(region.geometry_path, recipe.units,region_spec.geometry.solid_id,region_spec.geometry.bounded_faces);
    region.resolved = resolve_selections(region.model, region.recipe);
    name_patches(region.model,region.recipe,region.resolved);
    providers::TraceScope trace("region-"+std::to_string(region_order.size()+1));
    try {
      region.result = generate_mesh(region.model, region.recipe, region.resolved);
    } catch (const std::exception& e) {
      std::filesystem::create_directories(output_directory);
      json record={{"region",region.name},{"solid_id",region_spec.geometry.solid_id},
        {"bounded_faces",region_spec.geometry.bounded_faces},{"fallback",false},
        {"error",e.what()},{"recipe_sha256",sha256_file(recipe_path)}};
      write_text(output_directory/"backend_failure.json",record.dump(2,' ',false,json::error_handler_t::replace));
      throw std::runtime_error(region.name+": "+e.what());
    }
    region.mesh = std::move(region.result.mesh);
    region.polymesh_dir = output_directory / "regions" / region_spec.name / "constant" / "polyMesh";
    run.warnings.insert(run.warnings.end(), region.result.warnings.begin(),
                        region.result.warnings.end());
    region_order.push_back(region_spec.name);
    regions.emplace(region_spec.name, std::move(region));
  }

  const auto labels = label_interface_patches(regions, recipe.interfaces);
  for (auto& [name,region]:regions) order_internal_faces(region.mesh);
  json interfaces = interface_document(recipe, regions, labels);

  std::optional<Assembly> assembly;
  std::filesystem::path assembly_dir = output_directory / "assembly" / "constant" / "polyMesh";
  bool all_conformal = !recipe.interfaces.empty();
  for (const json& entry : interfaces["interfaces"]) {
    if (entry["resolved_conformity"] != "conformal") {
      all_conformal = false;
    }
  }
  if (all_conformal) {
    assembly = assemble_conformal(recipe, regions, labels, region_order);
    order_internal_faces(assembly->mesh);
    interfaces["assembly"] = json{{"polymesh", "assembly/constant/polyMesh"},
                                  {"cgns", "assembly/mesh.cgns"},
                                  {"cell_regions", "assembly/cell_regions.json"}};
  }

  std::filesystem::create_directories(output_directory);
  write_text(output_directory / "interfaces.json", interfaces.dump(2));
  {
    std::ifstream stream(recipe_path, std::ios::binary);
    std::ostringstream buffer;
    buffer << stream.rdbuf();
    write_text(output_directory / "recipe.json", buffer.str());
  }
  if (assembly.has_value()) {
    write_polymesh(assembly->mesh, assembly_dir);
    json ranges = json::object();
    for (const auto& [name, range] : assembly->ranges) {
      ranges[name] = json{{"start", range.first}, {"count", range.second}};
    }
    write_text(output_directory / "assembly" / "cell_regions.json", ranges.dump(2));
  }

  for (const std::string& name : region_order) {
    RegionResult& region = regions.at(name);
    write_polymesh(region.mesh, region.polymesh_dir);
    json names;
    names["schema_version"] = "1.0";
    names["model"] = json{{"source", region.model.source},
                          {"sha256", sha256_file(region.geometry_path)},
                          {"unit_name", region.model.unit_name},
                          {"length_unit_m", region.model.length_unit},
                          {"bbox", region.model.bbox()}};
    names["selections"] = selection_names_json(region.model, region.recipe, region.resolved);
    write_text(output_directory / "regions" / name / "names.json", names.dump(2));
    run.cells += static_cast<long long>(region.mesh.cells.size());
    run.faces += static_cast<long long>(region.mesh.faces.size());
    run.points += static_cast<long long>(region.mesh.points.size());
  }

  std::vector<std::string> artifact_paths;
  if (region_order.size() > 1) {
    json entries = json::array();
    for (const auto& name : region_order)
      entries.push_back({{"name", name}, {"folder", name}});
    const auto index = output_directory / "regions" / "meshflow-zones.json";
    write_text(index, json{{"zones", entries}}.dump(2));
    artifact_paths.push_back(utf8(index));
  }
  if (assembly.has_value()) {
    try {
      write_cgns(assembly->mesh, output_directory / "assembly" / "mesh.cgns", CgnsMode::poly);
      artifact_paths.push_back(utf8((output_directory / "assembly" / "mesh.cgns")));
    } catch (const std::exception& error) {
      run.warnings.push_back(std::string("conformal assembly CGNS export skipped: ") +
                             error.what());
    }
  }

  std::vector<ExportSpec> exports = recipe.export_specs;
  if (exports.empty()) {
    exports = {{"cgns", "mesh.cgns"}, {"solver", "solver"}};
  }
  for (const ExportSpec& spec : exports) {
    std::filesystem::path target = from_utf8(spec.path);
    if (target.is_relative()) {
      target = output_directory / target;
    }
    if (spec.format == "polymesh") {
      for (const std::string& name : region_order) {
        const std::filesystem::path directory = region_target(target, name);
        write_polymesh(regions.at(name).mesh, directory);
        artifact_paths.push_back(utf8(directory));
      }
    } else if (spec.format == "cgns_qflux") {
      MeshZones views;
      for (const auto& name : region_order) views.emplace(name, &regions.at(name).mesh);
      write_qflux_cgns(views, target);
      artifact_paths.push_back(utf8(target));
    } else if (spec.format == "cgns" || spec.format == "cgns_compat") {
      const CgnsMode mode = spec.format == "cgns" ? CgnsMode::poly : CgnsMode::compat;
      for (const std::string& name : region_order) {
        const std::filesystem::path path = region_file(target, name, ".cgns");
        try {
          write_cgns(regions.at(name).mesh, path, mode);
          artifact_paths.push_back(utf8(path));
        } catch (const std::exception& error) {
          run.exports_complete=false;
          run.warnings.push_back(spec.format + " export for region '" + name +
                                 "' skipped: " + error.what());
        }
      }
    } else if (spec.format == "solver") {
      std::map<std::string, std::filesystem::path> directories;
      for (const auto& [name, region] : regions) directories[name] = region.polymesh_dir;
      write_solver_export(target, directories, interfaces, output_directory, artifact_paths);
    } else if (spec.format == "vtk") {
      for (const auto& name : region_order) {
        const auto path = region_file(target, name, ".vtk");
        export_vtk(regions.at(name).mesh, path);
        artifact_paths.push_back(utf8(path));
      }
    } else {
      run.exports_complete=false;
      run.warnings.push_back("export format '" + spec.format +
                             "' is not implemented for multi-region cases");
    }
  }

  json quality;
  json region_quality = json::object();
  json products;
  run.product_status="ok";
  auto record_product=[&](const std::string& name,const PolyMesh& mesh,const CheckReport& native) {
    const auto product=product_report(mesh,native);
    products[name]=json::parse(product.to_json());
    if (!product.pass || (product.status=="warning" && run.product_status=="ok")) run.product_status=product.status;
  };
  for (const std::string& name : region_order) {
    const auto& region=regions.at(name);
    const int target=region.result.prisms?static_cast<int>(region.result.prisms->heights_m.size()):-1;
    auto checked=check_result_quality(region.mesh,region.result,region.recipe,target);
    region_quality[name]=mesh_quality_json(checked);
    record_product("region:"+name,region.mesh,checked);
  }
  quality["regions"] = region_quality;
  json interface_quality = json::object();
  bool interfaces_covered = true;
  for (const json& entry : interfaces["interfaces"]) {
    interface_quality[entry["name"]] = entry["diagnostics"];
    if (entry["diagnostics"]["coverage"].get<double>() <= 0.0) {
      interfaces_covered = false;
    }
  }
  quality["interfaces"] = interface_quality;
  bool quality_pass = true;
  for (const std::string& name : region_order) {
    if (!region_quality[name]["pass"].get<bool>()) {
      quality_pass = false;
      run.quality.status = "failed";
    }
  }
  if (assembly.has_value()) {
    auto checked=check_mesh(assembly->mesh);
    quality["assembly"] = mesh_quality_json(checked);
    record_product("assembly",assembly->mesh,checked);
    if (!quality["assembly"]["pass"].get<bool>()) {
      quality_pass = false;
      run.quality.status = "failed";
    }
  }
  quality["pass"] = quality_pass && interfaces_covered;
  run.quality.pass = quality_pass && interfaces_covered;
  if (!run.quality.pass) run.quality.status="failed";
  else {
    run.quality.status="ok";
    for (const auto& region:region_quality) if (region["status"]=="warning") run.quality.status="warning";
    if (assembly && quality["assembly"]["status"]=="warning") run.quality.status="warning";
  }
  if (!run.quality.pass) run.product_status="failed";
  products["product_status"]=run.product_status;
  write_text(output_directory/"product_checks.json",products.dump(2));
  artifact_paths.push_back(utf8(output_directory/"product_checks.json"));
  quality["status"]=run.quality.status;
  write_text(output_directory / "quality.json", quality.dump(2));

  json stats;
  stats["mode"] = "multiregion";
  stats["cells"] = run.cells;
  stats["faces"] = run.faces;
  json region_stats = json::object();
  for (const std::string& name : region_order) {
    const RegionResult& region = regions.at(name);
    json entry;
    entry["cells"] = region.mesh.cells.size();
    entry["faces"] = region.mesh.faces.size();
    entry["points"] = region.mesh.points.size();
    entry["polymesh"] = relative_path(region.polymesh_dir, output_directory);
    entry["groups"] = json::object();
    entry["meshing"] = json{{"algorithm", region.result.algorithm},
                            {"global_size", region.result.global_size},
                            {"min_size", region.result.min_size},
                            {"native", true}};
    entry["meshing"]["boundary_layer"] = region.result.boundary_layer;
    if(!region.result.layer_mode.empty())entry["meshing"]["layer_mode"] = region.result.layer_mode;
    if(!region.result.backend_json.empty())entry["meshing"]["backend"]=json::parse(region.result.backend_json);
    if(region.result.grading) entry["meshing"]["dual_grading"]=grading_json(*region.result.grading);
    if (region.result.prisms) entry["meshing"]["prism_layers"] = prism_json(*region.result.prisms);
    entry["polyhedral"] = agglomeration_json(region.result,region.mesh);
    entry["input_sha256"] = sha256_file(region.geometry_path);
    region_stats[name] = entry;
  }
  stats["regions"] = region_stats;
  if (assembly.has_value()) {
    long long internal = 0;
    for (const Face& face : assembly->mesh.faces) {
      if (face.neighbour >= 0) {
        ++internal;
      }
    }
    stats["assembly"] = json{{"cells", assembly->mesh.cells.size()},
                             {"faces", assembly->mesh.faces.size()},
                             {"internal_faces", internal},
                             {"polymesh", "assembly/constant/polyMesh"},
                             {"cell_regions", "assembly/cell_regions.json"}};
  }

  std::vector<std::string> artifacts;
  for (const std::string& path : artifact_paths) {
    const std::vector<std::string> found = collect_artifacts(from_utf8(path));
    artifacts.insert(artifacts.end(), found.begin(), found.end());
  }
  for (const char* extra : {"interfaces.json", "recipe.json", "quality.json"}) {
    artifacts.push_back(utf8((output_directory / extra)));
  }
  for (const std::string& name : region_order) {
    artifacts.push_back(utf8((output_directory / "regions" / name / "names.json")));
  }
  if (assembly.has_value()) {
    artifacts.push_back(utf8((output_directory / "assembly" / "cell_regions.json")));
  }
  std::sort(artifacts.begin(), artifacts.end());
  artifacts.erase(std::unique(artifacts.begin(), artifacts.end()), artifacts.end());

  json artifact_list = json::array();
  for (const std::string& path : artifacts) {
    std::error_code error;
    const auto size = std::filesystem::file_size(from_utf8(path), error);
    artifact_list.push_back(json{{"path", path},
                                 {"sha256", sha256_file(from_utf8(path))},
                                 {"bytes", error ? 0 : size}});
  }
  run.artifacts = artifacts;

  json patches = json::array();
  for (const std::string& name : region_order) {
    for (const Patch& patch : regions.at(name).mesh.patches) {
      patches.push_back(json{{"region", name},
                             {"name", patch.name},
                             {"type", patch.type},
                             {"bc", patch.bc},
                             {"nFaces", patch.count},
                             {"startFace", patch.start}});
    }
  }

  json manifest;
  manifest["schema_version"] = "1.0";
  manifest["job_id"] = run.job_id;
  manifest["exports_complete"]=run.exports_complete;
  manifest["product_status"]=run.product_status;
  manifest["status"] = !run.exports_complete ? "export_failed" : run.quality.pass ? "ok" : "quality_failed";
  manifest["quality_status"] = run.quality.status;
  manifest["units"] = run.units;
  std::string gmsh_version = "not called";
  for (const std::string& name : region_order) {
    const std::string& backend_json = regions.at(name).result.backend_json;
    if (backend_json.empty()) {
      continue;
    }
    const json trace = json::parse(backend_json);
    if (trace.contains("gmsh_version")) {
      gmsh_version = trace.at("gmsh_version").get<std::string>();
      break;
    }
  }
  manifest["versions"] = json{{"meshflow", "0.1.0-native"},
                              {"opencascade", "7.9.3"},
                              {"gmsh", gmsh_version},
                              {"cgns", "4.5.2"}};
  manifest["recipe_sha256"] = sha256_file(recipe_path);
  manifest["stats"] = stats;
  manifest["quality"] = quality;
  manifest["patches"] = patches;
  manifest["artifacts"] = artifact_list;
  manifest["warnings"] = run.warnings;
  write_text(output_directory / "manifest.json", manifest.dump(2));

  run.ok = run.quality.pass && run.exports_complete;
  return run;
}

}  // namespace

}  // namespace meshflow

