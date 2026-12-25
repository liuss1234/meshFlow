// OCCT 几何导入：STEP/BREP -> 可枚举的面记录（面积、质心、包围盒、指纹）。
#pragma once

#include <array>
#include <filesystem>
#include <memory>
#include <string>
#include <vector>

#include "meshflow/mesh.hpp"

namespace meshflow {

// 隐藏 OCCT 的 TopoDS_Shape，避免把几何内核头文件带到上层模块。
class GeometryShape;

struct FaceRecord {
  int id = 0;
  std::string name;
  std::string surface_type;
  double area = 0.0;
  Vec3 centroid;
  std::array<double, 6> bbox{};  // xmin ymin zmin xmax ymax zmax
  std::string digest;
  Vec3 direction{}, axis_origin{}; // Plane normal or surface axis in CAD coordinates
  double radius=0, major_radius=0; // cylinder or minor radius; torus centreline radius
};

struct SolidRecord {
  int id = 0;
  double volume = 0.0;
  std::array<double, 6> bbox{};
};

struct GeometryModel {
  std::string source;
  int promoted_shells=0;
  int selected_solid=0;
  std::vector<int> bounded_faces;
  double max_support_error=0;
  std::shared_ptr<GeometryShape> shape;
  std::vector<FaceRecord> faces;
  std::vector<SolidRecord> solids;
  std::string unit_name = "MM";
  double length_unit = 0.001;  // 1 几何单位等于多少米

  std::array<double, 6> bbox() const;
  const FaceRecord* face_by_id(int id) const;
  // 把形状按 OCCT BREP 写出（供 gmsh 导入），返回是否成功。
  bool write_brep(const std::filesystem::path& path) const;
  // 从缓存 BREP 按需恢复 OCCT 形状（几何预览缓存命中时 shape 为空，不重复解析 STEP）。
  bool attach_brep_shape(const std::filesystem::path& path);
};

// STEP 采用 OCCT 默认系统单位（毫米），BREP 采用 recipe 声明的单位。
GeometryModel load_geometry(const std::filesystem::path& path, const std::string& units = "mm",
                            int solid_id=0, const std::vector<int>& bounded_faces={});

// 从已加载的多实体几何按实体顺序拆分为单实体模型，面编号在每个实体内从 1 开始，
// 与 load_geometry(path, units, solid_id) 的局部面编号一致，不重复读取文件。
std::vector<GeometryModel> split_solid_models(const GeometryModel& model);

// 供三维视口使用的曲面三角化；triangle_face 保存 CAD 面 id（从 1 开始）。
struct TessellatedGeometry {
  std::vector<Vec3> vertices;
  struct Triangle {
    int nodes[3] = {0, 0, 0};
    int face_id = 0;
  };
  std::vector<Triangle> triangles;
};

// linear_deflection <= 0 时按包围盒对角线的 0.2% 取值。
TessellatedGeometry tessellate_geometry(const GeometryModel& model,
                                        double linear_deflection = 0.0);

}  // namespace meshflow
