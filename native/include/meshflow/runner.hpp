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
  bool exports_complete = true;
  std::string product_status = "not_evaluated";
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
// 单区域与多区域共用运行入口；非零命令行线程数优先于原始配方。
RunResult run_recipe(const std::filesystem::path& recipe_path,
                     const std::filesystem::path& output_directory, int thread_override = 0);

}  // namespace meshflow
