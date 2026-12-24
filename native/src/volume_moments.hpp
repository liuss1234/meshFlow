#pragma once
#include "meshflow/polymesh.hpp"

namespace meshflow {
// Integrate the signed first moment using the same centroid fan as the
// area/volume tests. A local reference keeps thin, translated cells stable.
inline Vec3 volume_center(const PolyMesh& mesh, int id, Vec3 ref) {
  Vec3 sum;
  double total = 0;
  for (int i : mesh.cell_faces.at(id)) {
    const auto& face = mesh.faces.at(i);
    const auto& ids = face.nodes;
    if (ids.size() < 3) continue;
    const Vec3 a = face_geometry(mesh.points, ids).centroid - ref;
    for (std::size_t j = 0; j < ids.size(); ++j) {
      const Vec3 b = mesh.points.at(ids[j]) - ref;
      const Vec3 c = mesh.points.at(ids[(j + 1) % ids.size()]) - ref;
      const double weight = (face.owner == id ? 1 : -1) * dot(a, cross(b, c));
      total += weight;
      sum += (a + b + c) * weight;
    }
  }
  return total > 0 ? ref + sum / (4 * total) : ref;
}
}  // namespace meshflow
