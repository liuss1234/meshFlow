// 整案运行：配方 -> 几何导入 -> 体网格 -> 质量校验 -> 导出（polyMesh/CGNS）-> manifest。
#pragma once

#include <filesystem>
#include <map>
#include <string>
#include <vector>

#include "meshflow/checks.hpp"
#include "meshflow/polymesh.hpp"

namespace meshflow {

struct RunResult {
  bool ok = false;
  std::string job_id;
  std::string units = "m";
  std::filesystem::path output;
  std::filesystem::path polymesh;
  std::vector<std::string> warnings;
  std::vector<std::string> artifacts;
  long long cells = 0;
  long long faces = 0;
  long long points = 0;
  CheckReport quality;
};

// 配方与输出目录；几何相对路径按配方文件所在目录解析。
// 多区域配方在原生 runner 尚未实现时明确失败，不产生半成品案例。
RunResult run_recipe(const std::filesystem::path& recipe_path,
                     const std::filesystem::path& output_directory);

}  // namespace meshflow
