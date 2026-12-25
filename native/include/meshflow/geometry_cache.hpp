// 大型几何导入缓存：保存面元数据与预览三角化，命中后免去重复 STEP 转换。
#pragma once

#include <filesystem>

#include "meshflow/geometry.hpp"

namespace meshflow {

// 二进制缓存只保存 GeometryModel 的元数据与 TessellatedGeometry（不保存 OCCT shape），
// 需要实体形状时再通过 GeometryModel::attach_brep_shape 按需加载。
bool write_geometry_cache(const std::filesystem::path& path, const GeometryModel& model,
                          const TessellatedGeometry& tessellation);
bool read_geometry_cache(const std::filesystem::path& path, GeometryModel* model,
                         TessellatedGeometry* tessellation);

}  // namespace meshflow
