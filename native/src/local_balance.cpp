#include <algorithm>
#include <cmath>
#include <map>

#include "layer_dual.hpp"
#include "meshflow/checks.hpp"
#include "ordered_nodes.hpp"
#include "volume_moments.hpp"

namespace meshflow {
namespace {
// Repartition a stranded collar cell without crossing the frozen front.
// A shared triangle and a point on the segment towards an interior kernel
// span a positive tetrahedral subvolume. The two cells exchange that volume
// and its first moment; simply triangulating a plane would not do this.
struct Measure {
  double v = 0;
  Vec3 x, c;
};
class Repartition {
  PolyMesh& m;
  int limit;
  Criteria q;
  std::map<int, Measure> cache;
  Measure state(int id) {
    auto [it, add] = cache.try_emplace(id);
    auto& s = it->second;
    if (add) {
      for (int v : m.cells[id].nodes) s.x += m.points[v];
      s.x = s.x / m.cells[id].nodes.size();
      s.c = volume_center(m, id, s.x);
      for (int i : m.cell_faces[id]) {
        const auto& f = m.faces[i];
        auto g = face_geometry(m.points, f.nodes);
        s.v += (f.owner == id ? 1 : -1) * g.area * dot(g.normal, g.centroid - s.x) / 3.;
      }
    }
    return s;
  }
  bool core(int c) const {
    return c >= 0 && (m.cells[c].type == "polyhedron" || m.cells[c].type == "tet") &&
           !m.transition_cells.contains(c) && int(m.cell_faces[c].size()) + 2 <= limit;
  }
  struct Choice {
    int i = -1;
    Vec3 x;
    Measure u, v;
    double score = 0;
  };
  void consider(int i, Choice& best) {
    const auto& f = m.faces[i];
    const int a = f.owner, b = f.neighbour;
    if (f.nodes.size() != 3 || !core(a) || !core(b)) return;
    const auto ga = face_geometry(m.points, f.nodes);
    const auto A = state(a), B = state(b);
    // The donor centre must see every triangle of its oriented skin.
    // Test the fan itself rather than a single average for a warped face.
    auto kernel = [&](int c, Vec3 center) {
      for (int j : m.cell_faces[c]) {
        const auto& face = m.faces[j];
        const auto& loop = face.nodes;
        const Vec3 r = face_geometry(m.points, loop).centroid - center;
        for (std::size_t k = 0; k < loop.size(); ++k) {
          auto u = m.points[loop[k]] - center, v = m.points[loop[(k + 1) % loop.size()]] - center;
          if ((c == face.owner ? 1. : -1.) * dot(r, cross(u, v)) <= 0) return false;
        }
      }
      return true;
    };
    if (!kernel(a, A.c) || !kernel(b, B.c)) return;
    const int mid = int(m.points.size());
    m.points.emplace_back();
    for (Vec3 target : {A.c, B.c})
      for (double t : {.55, .4, .25, .15, .08}) {
        const Vec3 x = ga.centroid + (target - ga.centroid) * t;
        m.points.back() = x;
        const double dv = dot(ga.normal, x - ga.centroid) * ga.area / 3.;
        if (std::abs(dv) < .01 * std::min(A.v, B.v)) continue;
        auto adjust = [&](int id, Measure s, double v) {
          s.x += (x - s.x) / (m.cells[id].nodes.size() + 1);
          s.c += ((ga.centroid * 3. + x) * .25 - s.c) * (v / (s.v + v));
          s.v += v;
          return s;
        };
        auto u = adjust(a, A, dv), v = adjust(b, B, -dv);
        if (std::min(u.v, v.v) < q.min_volume) continue;
        double score = 1.;
        auto accept = [&](FaceGeometry g, Measure p, Measure r) {
          if (std::min(p.v, r.v) < q.min_volume_ratio * std::max(p.v, r.v)) return false;
          auto valid = [&](Vec3 c, Vec3 d) {
            const auto e = d - c, w = g.centroid - c;
            const double h = dot(e, g.normal), L = norm(e);
            if (!(h > .13 * L)) return false;
            const double z = dot(w, g.normal) / h, weight = std::min(z, 1 - z),
                         skew = norm(w - e * z) / L;
            score = std::min(score, std::min(h / L, weight * 5.) / (1. + .1 * skew));
            return weight > q.min_face_weight + .0001 && skew < q.skewness_fail * .99;
          };
          return valid(p.x, r.x) && valid(p.c, r.c);
        };
        auto valid = [&] {
          for (int j = 0; j < 3; ++j)
            if (!accept(face_geometry(m.points, {f.nodes[j], f.nodes[(j + 1) % 3], mid}), u, v))
              return false;
          for (int c : {a, b})
            for (int j : m.cell_faces[c])
              if (j != i) {
                const auto& face = m.faces[j];
                const auto P = c == a ? u : v;
                auto g = face_geometry(m.points, face.nodes);
                if (face.owner != c) g.normal = g.normal * (-1.);
                const int far = face.owner == c ? face.neighbour : face.owner;
                if (dot(g.normal, g.centroid - P.x) <= 0 || dot(g.normal, g.centroid - P.c) <= 0)
                  return false;
                if (far >= 0 && !accept(g, P, far == a ? u : far == b ? v : state(far)))
                  return false;
              }
          return true;
        };
        if (!valid()) continue;
        score *= std::pow(std::min(u.v, v.v) / std::max(u.v, v.v), .2);
        if (score > best.score) best = {i, x, u, v, score};
      }
    m.points.pop_back();
  }

 public:
  Repartition(PolyMesh& mesh, int max_faces) : m(mesh), limit(max_faces) {}
  std::size_t run() {
    if (m.patches.empty() || !m.polygon_stacks.empty()) return 0;
    const int nf = int(m.faces.size());
    for (int c = 0; c < int(m.cells.size()); ++c)
      if (m.cells[c].type == "tet" && core(c)) {
        Choice best;
        for (int i : m.cell_faces[c]) consider(i, best);
        if (best.i < 0) continue;
        const auto f = m.faces[best.i];
        const int a = f.owner, b = f.neighbour, x = int(m.points.size());
        m.points.push_back(best.x);
        cache[a] = best.u;
        cache[b] = best.v;
        for (int id : {a, b}) {
          m.cells[id].nodes.push_back(x);
          m.cells[id].type = "polyhedron";
        }
        for (int j = 0; j < 3; ++j) {
          Face part{{f.nodes[j], f.nodes[(j + 1) % 3], x}, a, b};
          if (!j)
            m.faces[best.i] = part;
          else {
            for (int id : {a, b}) m.cell_faces[id].push_back(int(m.faces.size()));
            m.faces.push_back(part);
          }
        }
      }
    const int extra = int(m.faces.size()) - nf;
    if (!extra) return 0;
    std::rotate(m.faces.begin() + m.patches.front().start, m.faces.begin() + nf, m.faces.end());
    for (auto& p : m.patches) p.start += extra;
    std::map<int, int> plan;
    for (auto [f, n] : m.layer_depths) plan.emplace(f + extra, n);
    m.layer_depths = std::move(plan);
    build_cells(m);
    for (auto& cell : m.cells)
      if (cell.type != "polyhedron") cell.nodes = ordered_nodes(cell);
    return extra / 2;
  }
};
}  // namespace
std::size_t balance_residuals(PolyMesh& m, int max_faces) {
  return Repartition(m, max_faces).run();
}
}  // namespace meshflow
