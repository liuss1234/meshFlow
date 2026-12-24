#include "meshflow/surface_check.hpp"

#include <algorithm>
#include <cstdint>
#include <unordered_map>
#include <unordered_set>

#include "meshflow/mesh.hpp"

namespace meshflow {
namespace {

std::uint64_t edge_key(int a, int b) {
  const std::uint32_t low = static_cast<std::uint32_t>(std::min(a, b));
  const std::uint32_t high = static_cast<std::uint32_t>(std::max(a, b));
  return (static_cast<std::uint64_t>(low) << 32) | high;
}

struct TriKey {
  int a = 0;
  int b = 0;
  int c = 0;
  bool operator==(const TriKey&) const = default;
};

struct TriKeyHash {
  std::size_t operator()(const TriKey& key) const noexcept {
    std::uint64_t hash =
        static_cast<std::uint64_t>(static_cast<std::uint32_t>(key.a)) * 0x9e3779b97f4a7c15ULL;
    hash ^= static_cast<std::uint64_t>(static_cast<std::uint32_t>(key.b)) * 0xc2b2ae3d27d4eb4fULL +
            (hash << 6) + (hash >> 2);
    hash ^= static_cast<std::uint64_t>(static_cast<std::uint32_t>(key.c)) * 0x165667b19e3779f9ULL +
            (hash << 6) + (hash >> 2);
    return static_cast<std::size_t>(hash ^ (hash >> 32));
  }
};

}  // namespace

SurfaceDiagnostics diagnose_surface(const TessellatedGeometry& surface) {
  SurfaceDiagnostics result;
  result.vertices = static_cast<long long>(surface.vertices.size());
  result.triangles = static_cast<long long>(surface.triangles.size());
  if (surface.triangles.empty()) {
    return result;
  }
  const long long vertex_limit = result.vertices;
  std::unordered_map<std::uint64_t, int> edge_counts;
  edge_counts.reserve(surface.triangles.size() * 3 + 1);
  std::unordered_set<TriKey, TriKeyHash> seen_triangles;
  seen_triangles.reserve(surface.triangles.size() * 2 + 1);

  for (std::size_t index = 0; index < surface.triangles.size(); ++index) {
    const auto& triangle = surface.triangles[index];
    const int a = triangle.nodes[0];
    const int b = triangle.nodes[1];
    const int c = triangle.nodes[2];
    const bool valid = a >= 0 && b >= 0 && c >= 0 && a < vertex_limit && b < vertex_limit &&
                       c < vertex_limit;
    if (!valid) {
      ++result.degenerate_triangles;
      result.degenerate_faces.push_back(static_cast<int>(index));
      continue;
    }
    bool degenerate = a == b || b == c || c == a;
    if (!degenerate) {
      const Vec3& pa = surface.vertices[static_cast<std::size_t>(a)];
      const Vec3& pb = surface.vertices[static_cast<std::size_t>(b)];
      const Vec3& pc = surface.vertices[static_cast<std::size_t>(c)];
      const Vec3 u{pb.x - pa.x, pb.y - pa.y, pb.z - pa.z};
      const Vec3 v{pc.x - pa.x, pc.y - pa.y, pc.z - pa.z};
      const double u2 = dot(u, u);
      const double v2 = dot(v, v);
      // 与 gmsh surface_from_gmsh 相同的相对退化判据，避免把极扁平但合法的细长三角误判。
      degenerate = !(norm(cross(u, v)) > 1e-12 * std::max({u2, v2, 0.0}));
    }
    if (degenerate) {
      ++result.degenerate_triangles;
      result.degenerate_faces.push_back(static_cast<int>(index));
    }
    std::array<int, 3> sorted{a, b, c};
    std::sort(sorted.begin(), sorted.end());
    if (!seen_triangles.insert(TriKey{sorted[0], sorted[1], sorted[2]}).second) {
      ++result.duplicate_triangles;
      result.duplicate_faces.push_back(static_cast<int>(index));
    }
    // 退化/重复三角形仍计入边的邻接，避免把原本共享的边误标为自由边。
    ++edge_counts[edge_key(a, b)];
    ++edge_counts[edge_key(b, c)];
    ++edge_counts[edge_key(c, a)];
  }

  std::unordered_set<std::uint64_t> listed;
  listed.reserve(edge_counts.size());
  for (const auto& triangle : surface.triangles) {
    const int nodes[3] = {triangle.nodes[0], triangle.nodes[1], triangle.nodes[2]};
    for (int corner = 0; corner < 3; ++corner) {
      const int a = nodes[corner];
      const int b = nodes[(corner + 1) % 3];
      if (a < 0 || b < 0 || a >= vertex_limit || b >= vertex_limit) continue;
      const std::uint64_t key = edge_key(a, b);
      const auto entry = edge_counts.find(key);
      if (entry == edge_counts.end()) continue;
      if (entry->second == 1) {
        if (listed.insert(key).second) {
          ++result.free_edges;
          result.free_edge_nodes.push_back({a, b});
        }
      } else if (entry->second > 2) {
        if (listed.insert(key).second) {
          ++result.multi_edges;
          result.multi_edge_nodes.push_back({a, b});
        }
      }
    }
  }
  result.watertight = result.free_edges == 0 && result.multi_edges == 0 &&
                      result.degenerate_triangles == 0 && result.duplicate_triangles == 0;
  return result;
}

}  // namespace meshflow
