#include "meshflow/mesh.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>

namespace meshflow {

double dot(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }

Vec3 cross(const Vec3& a, const Vec3& b) {
  return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

double norm(const Vec3& value) { return std::sqrt(dot(value, value)); }

FaceGeometry face_geometry(const std::vector<Vec3>& points, const std::vector<int>& nodes) {
  FaceGeometry geometry;
  if (nodes.size() < 3) {
    return geometry;
  }
  const auto& origin = points.at(nodes.front());
  Vec3 centroid;
  Vec3 normal;
  for (std::size_t index = 0; index < nodes.size(); ++index) {
    const Vec3& current = points[nodes[index]];
    const Vec3& next = points[nodes[(index + 1) % nodes.size()]];
    centroid += current - origin;
    normal += cross(current - origin, next - origin);
  }
  geometry.centroid = origin + centroid / static_cast<double>(nodes.size());
  // Newell 法向长度为面积两倍，这里约定 normal 已归一化、area 为真实面积。
  const double length = norm(normal);
  geometry.area = 0.5 * length;
  if (length > 0.0) {
    geometry.normal = normal / length;
  }
  return geometry;
}

double shell_volume(const std::vector<Vec3>& points, const std::vector<std::vector<int>>& loops,
                    const Vec3& reference) {
  // Centroid fan for warped polygons: invariant to cyclic shifts and opposite
  // on the two sides of a shared face. A local reference avoids cancellation.
  double sum = 0;
  for (const auto& loop : loops) {
    const auto g = face_geometry(points, loop);
    sum += dot(g.centroid - reference, g.normal) * g.area;
  }
  return sum / 3;
}

double orient_closed_shell(const std::vector<Vec3>& points, std::vector<std::vector<int>>& loops) {
  if (loops.size() < 4) throw std::invalid_argument("too few faces for a closed cell");
  struct Use { std::size_t face; int direction; bool paired = false; };
  std::map<std::pair<int,int>,Use> edges;
  std::vector<std::vector<std::pair<std::size_t,int>>> links(loops.size());
  for (std::size_t i=0; i<loops.size(); ++i) {
    const auto& f=loops[i];
    if (f.size()<3) throw std::invalid_argument("degenerate face loop");
    for (std::size_t j=0; j<f.size(); ++j) {
      const int a=f[j], b=f[(j+1)%f.size()], dir=a<b ? 1 : -1;
      if (a==b || a<0 || static_cast<std::size_t>(a)>=points.size() ||
          std::find(f.begin(),f.begin()+j,a)!=f.begin()+j)
        throw std::invalid_argument("invalid or repeated face vertex");
      auto [it, first]=edges.try_emplace(std::minmax(a,b),Use{i,dir});
      if (first) continue;
      auto& other=it->second;
      if (other.paired || other.face==i) throw std::invalid_argument("non-manifold cell edge");
      other.paired=true;
      const int relation=-dir*other.direction;
      links[i].emplace_back(other.face,relation);
      links[other.face].emplace_back(i,relation);
    }
  }
  std::vector<int> signs(loops.size());
  std::vector<std::size_t> queue{0}; signs[0]=1;
  for (std::size_t k=0; k<queue.size(); ++k) {
    const auto i=queue[k];
    if (links[i].size()!=loops[i].size()) throw std::invalid_argument("open cell edge");
    for (const auto& [j,relation]:links[i]) {
      const int sign=signs[i]*relation;
      if (!signs[j]) { signs[j]=sign; queue.push_back(j); }
      else if (signs[j]!=sign) throw std::invalid_argument("non-orientable cell shell");
    }
  }
  if (queue.size()!=loops.size()) throw std::invalid_argument("disconnected cell shell");
  for (std::size_t i=0; i<loops.size(); ++i)
    if (signs[i]<0) std::reverse(loops[i].begin(),loops[i].end());
  const double volume=shell_volume(points,loops,points.at(loops.front().front()));
  if (!std::isfinite(volume)) throw std::invalid_argument("non-finite shell volume");
  if (volume<0) for (auto& loop:loops) std::reverse(loop.begin(),loop.end());
  return std::abs(volume);
}

double signed_cell_volume(const std::vector<Vec3>& points, const std::vector<Face>& faces,
                          const std::vector<int>& cell_faces) {
  double volume = 0.0;
  for (int face_index : cell_faces) {
    if (face_index < 0 || static_cast<std::size_t>(face_index) >= faces.size()) {
      continue;
    }
    const std::vector<int>& nodes = faces[face_index].nodes;
    if (nodes.size() < 3) {
      continue;
    }
    const auto plane = face_geometry(points, nodes);
    volume += dot(plane.centroid, plane.normal) * plane.area / 3.0;
  }
  return volume;
}

Vec3 cell_centroid(const std::vector<Vec3>& points, const std::vector<Face>& faces,
                   const std::vector<int>& cell_faces) {
  Vec3 sum;
  std::size_t count = 0;
  for (int face_index : cell_faces) {
    if (face_index < 0 || static_cast<std::size_t>(face_index) >= faces.size()) {
      continue;
    }
    for (int node : faces[face_index].nodes) {
      sum += points[node];
      ++count;
    }
  }
  if (count == 0) {
    return sum;
  }
  return sum / static_cast<double>(count);
}

std::vector<std::vector<int>> cell_local_faces(const Cell& cell) {
  if (!cell.faces.empty()) {
    return cell.faces;
  }
  std::vector<std::vector<int>> local;
  if (cell.type == "tet") {
    local = {{0, 2, 1}, {0, 1, 3}, {1, 2, 3}, {0, 3, 2}};
  } else if (cell.type == "hex") {
    local = {{0, 3, 2, 1}, {4, 5, 6, 7}, {0, 1, 5, 4},
             {1, 2, 6, 5}, {2, 3, 7, 6}, {3, 0, 4, 7}};
  } else if (cell.type == "prism") {
    local = {{0, 2, 1}, {3, 4, 5}, {0, 1, 4, 3}, {1, 2, 5, 4}, {2, 0, 3, 5}};
  } else if (cell.type == "pyramid") {
    local = {{0, 3, 2, 1}, {0, 1, 4}, {1, 2, 4}, {2, 3, 4}, {3, 0, 4}};
  }
  for (std::vector<int>& face : local) {
    for (int& node : face) {
      node = cell.nodes[static_cast<std::size_t>(node)];
    }
  }
  return local;
}

std::vector<int> orient_face(const std::vector<Vec3>& points, const std::vector<int>& nodes,
                             const Vec3& cell_center) {
  const FaceGeometry geometry = face_geometry(points, nodes);
  if (dot(geometry.normal, cell_center - geometry.centroid) > 0.0) {
    return {nodes.rbegin(), nodes.rend()};
  }
  return nodes;
}

double cell_volume(const std::vector<Vec3>& points, const std::vector<Face>& faces,
                   const std::vector<int>& cell_faces) {
  std::vector<std::vector<int>> loops;
  for (int i:cell_faces) loops.push_back(faces.at(i).nodes);
  return orient_closed_shell(points, loops);
}

std::string infer_cell_type(const std::vector<int>& face_sizes) {
  std::vector<int> sizes = face_sizes;
  std::sort(sizes.begin(), sizes.end());
  if (sizes == std::vector<int>{3, 3, 3, 3}) {
    return "tet";
  }
  if (sizes == std::vector<int>{3, 3, 3, 3, 4}) {
    return "pyramid";
  }
  if (sizes == std::vector<int>{3, 3, 4, 4, 4}) {
    return "prism";
  }
  if (sizes == std::vector<int>{4, 4, 4, 4, 4, 4}) {
    return "hex";
  }
  return "polyhedron";
}

double cell_volume(const std::vector<Vec3>& points, const Cell& cell) {
  std::vector<int> unique = cell.nodes;
  std::sort(unique.begin(), unique.end());
  unique.erase(std::unique(unique.begin(), unique.end()), unique.end());
  if (unique.size() < 4) {
    return 0.0;
  }
  auto loops=cell_local_faces(cell);
  return orient_closed_shell(points,loops);
}

}  // namespace meshflow
