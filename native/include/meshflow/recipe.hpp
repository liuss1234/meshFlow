#pragma once

#include <filesystem>
#include <optional>
#include <map>
#include <string>
#include <vector>

#include "meshflow/mesh.hpp"

namespace meshflow {

// 与 Python 端 models.py 保持一致的配方契约。
struct Selector {
  std::string kind = "predicate";  // cad_face | predicate | region
  std::optional<int> face_id;
  std::vector<int> face_ids;
  std::optional<std::string> surface_type;
  std::optional<double> min_area;
  std::optional<double> max_area;
  std::optional<Vec3> centroid;
  double centroid_tol = 1e-2;
  std::vector<double> bbox;  // 6 分量：xmin ymin zmin xmax ymax zmax
};

struct Selection {
  std::string name;
  Selector selector;
  std::string patch_type = "wall";
  std::string bc_type = "generic";
  std::string patch_name;  // optional single CAD face alias, not a grouping instruction
};

struct LocalSizing {
  std::string selection;
  double size = 0.0;
};

// Finite disk of influence in CAD units, independent of face splitting.
struct SizingDisk {
  Vec3 center, normal;
  double radius = 0, size = 0;
};

struct Sizing {
  std::optional<double> global_size;
  std::optional<double> min_size;
  std::optional<double> growth;
  std::vector<LocalSizing> local;
  std::vector<SizingDisk> disks;
};

struct BoundaryLayer {
  std::string selection;
  std::optional<double> first_layer_height;
  int layers = 5;
  double growth_ratio = 1.2;
  std::optional<double> total_thickness;
  std::string collision_mode="strict"; // strict | compress | stair
  int min_layers=1;
  bool terminate_at_features=false;
  double gap_factor=1.; // minimum core clearance in local edge lengths (stair)
  bool polygon_walls=false; // combine complete stacks on smooth wall patches
  bool honeycomb=false; // restricted vertex dual with a conformal collar
};

struct Polyhedral {
  bool enabled = false;
  std::string strategy = "none";  // agglomerate | native | none
  int max_faces = 16;
};

struct ExportSpec {
  std::string format;  // polymesh | cgns | cgns_qflux | cgns_compat | solver | vtk
  std::string path;
};

struct GeometrySpec {
  std::string path;
  std::optional<std::string> format;  // step | brep | iges
  int solid_id=0;
  std::vector<int> bounded_faces{};
};

// Backend is separate from legacy algorithm (requested output family).
struct Backend {
  std::string surface = "gmsh";
  std::string volume = "auto";
  std::string dual = "native";
  std::map<std::string,double> parameters;
};

struct Region {
  Backend backend;
  std::string name;
  GeometrySpec geometry;
  std::string algorithm = "netgen";  // netgen | polyhedral | cartesian（未实现）
  std::vector<Selection> selections;
  Sizing sizing;
  std::optional<BoundaryLayer> boundary_layer;
  Polyhedral polyhedral;
};

struct InterfaceSide {
  std::string region;
  std::string selection;

  bool operator==(const InterfaceSide& other) const {
    return region == other.region && selection == other.selection;
  }
};

struct Interface {
  std::string name;
  InterfaceSide side_a;
  InterfaceSide side_b;
  std::string motion = "fixed";     // fixed | mrf | sliding
  std::string conformity = "auto";  // auto | conformal | nonconformal
  std::optional<Vec3> axis;
  std::optional<Vec3> origin;
  double angular_velocity = 0.0;
};

struct Recipe {
  Backend backend;
  // 可选并行线程数（"parallel": {"threads": N}）；0 表示不指定/沿用当前进程设置。
  int threads = 0;
  std::string schema_version = "1.0";
  std::string units = "mm";
  std::optional<GeometrySpec> geometry;
  std::string algorithm = "netgen";
  std::vector<Selection> selections;
  Sizing sizing;
  std::optional<BoundaryLayer> boundary_layer;
  Polyhedral polyhedral;
  std::vector<Region> regions;
  std::vector<Interface> interfaces;
  std::vector<ExportSpec> export_specs;  // JSON 键为 export
};

// JSON 语法/类型错误抛出 std::runtime_error，语义校验失败抛出 std::invalid_argument。
Recipe parse_recipe(const std::string& json_text);
Recipe load_recipe(const std::filesystem::path& path);
void validate_recipe(const Recipe& recipe);

}  // namespace meshflow
