#pragma once
#include "meshflow/recipe.hpp"
#include "meshflow/polymesh.hpp"
#include <filesystem>
#include <map>
#include <string>
#include <vector>

namespace meshflow::providers {
// The same immutable route descriptions drive CLI validation and GUI choices.
struct Route {
  std::string title, surface, volume, dual;
  bool layers;
  std::string unavailable;
  std::map<std::string, double> parameters;
};
struct Stage {
  std::string id, version, kind, digest;
  std::filesystem::path entry;
  bool layers = false;
  bool spatial = false; // understands disk samples and pinned port sites
  std::map<std::string,std::pair<double,double>> limits;
};
std::vector<Route> routes();
std::string describe();
std::string digest(const std::filesystem::path&);
// gmsh 5 实验路径：仅在显式开启参数时允许 BoundaryLayer → DualMesh。
inline bool gmsh_dual_boundary_layer(const Backend& backend) {
  if (backend.volume != "gmsh-dual") return false;
  const auto parameter = backend.parameters.find("boundary_layer");
  return parameter != backend.parameters.end() && parameter->second == 1.0;
}
// gmsh 5 直接输出六面体主导混合网格或全六面体网格的显式内核。
inline bool gmsh_hex_mesh(const Backend& backend) {
  return backend.volume == "gmsh-hybrid" || backend.volume == "gmsh-hex";
}
void validate(const Backend&, bool layers, bool disks);
Stage plugin(const std::string& id, const std::string& kind);
// CPU diagnostics may only be enabled by the process host, not a recipe.
struct Options {
  std::filesystem::path sites, trace;
  bool skip_joint = false;
};
void configure(Options);
const Options& options();
class TraceScope {
 public:
  explicit TraceScope(const std::string& child);
  ~TraceScope();
  TraceScope(const TraceScope&) = delete;
  TraceScope& operator=(const TraceScope&) = delete;
 private:
  std::filesystem::path previous_;
};
void capture(const PolyMesh&, const std::string& stage);
}  // namespace meshflow::providers
