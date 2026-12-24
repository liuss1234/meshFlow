// CGNS 导出：poly 模式写 NGON_n/NFACE_n，compat 模式写固定单元段（Fluent 友好）。
#pragma once

#include <filesystem>
#include <map>
#include <string>

#include "meshflow/polymesh.hpp"

namespace meshflow {

enum class CgnsMode {
  poly,    // 任意多面体：NGON_n + NFACE_n
  qflux,   // NGON_n 按边界分段；NFACE_n 段名与网格区同名
  compat,  // 固定单元段：tet/prism/hex/pyramid + 边界三角形/四边形
};

// Legacy ASCII unstructured grid，支持混合单元与显式多面体。
void export_vtk(const PolyMesh& mesh, const std::filesystem::path& path);

// Non-owning view: keep large, independently meshed zones in their original storage.
using MeshZones = std::map<std::string, const PolyMesh*>;
void write_qflux_cgns(const MeshZones& zones, const std::filesystem::path& path);

// 多区域写出：每个 zone 名称经安全化处理后必须唯一。
void write_cgns(const std::map<std::string, PolyMesh>& zones, const std::filesystem::path& path,
                CgnsMode mode = CgnsMode::poly);
void write_cgns(const PolyMesh& mesh, const std::filesystem::path& path,
                CgnsMode mode = CgnsMode::poly);

}  // namespace meshflow
