// 多区域导入规划：把同一文件中的多个封闭实体拆为区域，并按贴合面自动配对交界面。
#pragma once

#include <string>
#include <vector>

#include "meshflow/geometry.hpp"

namespace meshflow {

struct InterfacePair {
  std::string name;
  std::string region_a, region_b;
  std::string selection_a, selection_b;
  std::vector<int> faces_a, faces_b;  // 各区域内的局部 CAD 面编号
  double area = 0.0;                  // CAD 单位的贴合面积
};

struct MultiRegionPlan {
  std::vector<std::string> region_names;
  std::vector<InterfacePair> interfaces;
  std::string recipe_json;
  std::string contacts_json;
  bool connected = false;
};

// Non-destructive OCCT General Fuse: keep each volume, imprint common face
// partitions and retain residual walls. The returned BREP is a case input.
// Independent planar overlap diagnostics, never a substitute for a valid imprint.
std::string planar_contact_preview(const GeometryModel& model);
GeometryModel partition_solid_contacts(const GeometryModel& input);
MultiRegionPlan prepare_multi_region(const GeometryModel& input,
    const std::filesystem::path& destination, const std::string& units);

// regions 必须来自 split_solid_models（面编号为各实体局部编号）。
// 自动配对几何重合的贴合面，生成 fixed + auto 交界面、接口/壁面命名选择和完整配方 JSON。
MultiRegionPlan plan_multi_region(const std::vector<GeometryModel>& regions,
                                  const std::vector<std::string>& names,
                                  const std::string& source_path,
                                  const std::string& units);

}  // namespace meshflow
