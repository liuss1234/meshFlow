#include "meshflow/geometry_cache.hpp"

#include <cstdint>
#include <fstream>
#include <limits>
#include <string>

namespace meshflow {
namespace {

constexpr char kMagic[4] = {'M', 'F', 'G', 'C'};
constexpr std::uint32_t kVersion = 1;
constexpr std::uint64_t kMaxItems = 200000000ULL;

template <typename T>
bool write_value(std::ostream& out, const T& value) {
  out.write(reinterpret_cast<const char*>(&value), static_cast<std::streamsize>(sizeof(T)));
  return static_cast<bool>(out);
}

template <typename T>
bool read_value(std::istream& in, T* value) {
  return static_cast<bool>(
      in.read(reinterpret_cast<char*>(value), static_cast<std::streamsize>(sizeof(T))));
}

bool write_string(std::ostream& out, const std::string& value) {
  const auto size = static_cast<std::uint64_t>(value.size());
  return write_value(out, size) &&
         (size == 0 || static_cast<bool>(
                           out.write(value.data(), static_cast<std::streamsize>(size))));
}

bool read_string(std::istream& in, std::string* value) {
  std::uint64_t size = 0;
  if (!read_value(in, &size) || size > (1ULL << 20)) return false;
  value->resize(static_cast<std::size_t>(size));
  if (size == 0) return true;
  return static_cast<bool>(
      in.read(value->data(), static_cast<std::streamsize>(size)));
}

bool write_vec3(std::ostream& out, const Vec3& value) {
  return write_value(out, value.x) && write_value(out, value.y) && write_value(out, value.z);
}

bool read_vec3(std::istream& in, Vec3* value) {
  return read_value(in, &value->x) && read_value(in, &value->y) && read_value(in, &value->z);
}

bool write_bbox(std::ostream& out, const std::array<double, 6>& value) {
  for (double item : value) {
    if (!write_value(out, item)) return false;
  }
  return true;
}

bool read_bbox(std::istream& in, std::array<double, 6>* value) {
  for (double& item : *value) {
    if (!read_value(in, &item)) return false;
  }
  return true;
}

}  // namespace

bool write_geometry_cache(const std::filesystem::path& path, const GeometryModel& model,
                          const TessellatedGeometry& tessellation) {
  std::ofstream out(path, std::ios::binary | std::ios::trunc);
  if (!out) return false;
  out.write(kMagic, sizeof(kMagic));
  if (!write_value(out, kVersion)) return false;
  if (!write_string(out, model.unit_name) || !write_value(out, model.promoted_shells) ||
      !write_value(out, model.selected_solid) ||
      !write_value(out, model.max_support_error) || !write_value(out, model.length_unit)) {
    return false;
  }
  if (!write_value(out, static_cast<std::uint64_t>(model.bounded_faces.size()))) return false;
  for (int id : model.bounded_faces) {
    if (!write_value(out, id)) return false;
  }
  if (!write_value(out, static_cast<std::uint64_t>(model.solids.size()))) return false;
  for (const SolidRecord& solid : model.solids) {
    if (!write_value(out, solid.id) || !write_value(out, solid.volume) ||
        !write_bbox(out, solid.bbox)) {
      return false;
    }
  }
  if (!write_value(out, static_cast<std::uint64_t>(model.faces.size()))) return false;
  for (const FaceRecord& face : model.faces) {
    if (!write_value(out, face.id) || !write_string(out, face.name) ||
        !write_string(out, face.surface_type) || !write_value(out, face.area) ||
        !write_vec3(out, face.centroid) || !write_bbox(out, face.bbox) ||
        !write_string(out, face.digest) || !write_vec3(out, face.direction) ||
        !write_vec3(out, face.axis_origin) || !write_value(out, face.radius) ||
        !write_value(out, face.major_radius)) {
      return false;
    }
  }
  if (!write_value(out, static_cast<std::uint64_t>(tessellation.vertices.size()))) return false;
  for (const Vec3& vertex : tessellation.vertices) {
    if (!write_vec3(out, vertex)) return false;
  }
  if (!write_value(out, static_cast<std::uint64_t>(tessellation.triangles.size()))) return false;
  for (const TessellatedGeometry::Triangle& triangle : tessellation.triangles) {
    if (!write_value(out, triangle.nodes[0]) || !write_value(out, triangle.nodes[1]) ||
        !write_value(out, triangle.nodes[2]) || !write_value(out, triangle.face_id)) {
      return false;
    }
  }
  return static_cast<bool>(out.flush());
}

bool read_geometry_cache(const std::filesystem::path& path, GeometryModel* model,
                         TessellatedGeometry* tessellation) {
  if (model == nullptr || tessellation == nullptr) return false;
  std::ifstream in(path, std::ios::binary);
  if (!in) return false;
  char magic[4] = {};
  std::uint32_t version = 0;
  if (!in.read(magic, sizeof(magic)) || std::string(magic, sizeof(magic)) !=
                                           std::string(kMagic, sizeof(kMagic)) ||
      !read_value(in, &version) || version != kVersion) {
    return false;
  }
  GeometryModel loaded;
  TessellatedGeometry loaded_tessellation;
  std::uint64_t count = 0;
  if (!read_string(in, &loaded.unit_name) || !read_value(in, &loaded.promoted_shells) ||
      !read_value(in, &loaded.selected_solid) || !read_value(in, &loaded.max_support_error) ||
      !read_value(in, &loaded.length_unit) || !read_value(in, &count) || count > kMaxItems) {
    return false;
  }
  loaded.bounded_faces.reserve(static_cast<std::size_t>(count));
  for (std::uint64_t i = 0; i < count; ++i) {
    int id = 0;
    if (!read_value(in, &id)) return false;
    loaded.bounded_faces.push_back(id);
  }
  if (!read_value(in, &count) || count > kMaxItems) return false;
  loaded.solids.reserve(static_cast<std::size_t>(count));
  for (std::uint64_t i = 0; i < count; ++i) {
    SolidRecord solid;
    if (!read_value(in, &solid.id) || !read_value(in, &solid.volume) ||
        !read_bbox(in, &solid.bbox)) {
      return false;
    }
    loaded.solids.push_back(solid);
  }
  if (!read_value(in, &count) || count > kMaxItems) return false;
  loaded.faces.reserve(static_cast<std::size_t>(count));
  for (std::uint64_t i = 0; i < count; ++i) {
    FaceRecord face;
    if (!read_value(in, &face.id) || !read_string(in, &face.name) ||
        !read_string(in, &face.surface_type) || !read_value(in, &face.area) ||
        !read_vec3(in, &face.centroid) || !read_bbox(in, &face.bbox) ||
        !read_string(in, &face.digest) || !read_vec3(in, &face.direction) ||
        !read_vec3(in, &face.axis_origin) || !read_value(in, &face.radius) ||
        !read_value(in, &face.major_radius)) {
      return false;
    }
    loaded.faces.push_back(std::move(face));
  }
  if (!read_value(in, &count) || count > kMaxItems) return false;
  loaded_tessellation.vertices.reserve(static_cast<std::size_t>(count));
  for (std::uint64_t i = 0; i < count; ++i) {
    Vec3 vertex;
    if (!read_vec3(in, &vertex)) return false;
    loaded_tessellation.vertices.push_back(vertex);
  }
  if (!read_value(in, &count) || count > kMaxItems) return false;
  loaded_tessellation.triangles.reserve(static_cast<std::size_t>(count));
  for (std::uint64_t i = 0; i < count; ++i) {
    TessellatedGeometry::Triangle triangle;
    if (!read_value(in, &triangle.nodes[0]) || !read_value(in, &triangle.nodes[1]) ||
        !read_value(in, &triangle.nodes[2]) || !read_value(in, &triangle.face_id)) {
      return false;
    }
    loaded_tessellation.triangles.push_back(triangle);
  }
  *model = std::move(loaded);
  *tessellation = std::move(loaded_tessellation);
  return true;
}

}  // namespace meshflow
