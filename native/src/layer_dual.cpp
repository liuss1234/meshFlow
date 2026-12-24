#include "layer_dual.hpp"

#include <array>
#include <cmath>
#include <map>

#include "dual_topology.hpp"
#include "meshflow/checks.hpp"

namespace meshflow {
namespace {
using namespace dual_topology;
using Loop = std::vector<int>;
struct Interface {
  int a, b, local;
};

// Vertex dual away from the wall, with one conformal transition region per
// mixed tetrahedron. B = pinned scaffold vertex; W = active dual seed.
// Shared points are indexed topologically, never welded by a tolerance.
class DualPass {
  const PolyMesh& m;
  LayerDual out;
  const std::vector<Vec3>& shifts;
  std::vector<int> seed, original, residual, center, source;
  std::map<Edge, int> cuts;
  std::map<std::array<int, 3>, int> mids;
  std::map<Edge, Links> stars;
  std::vector<Interface> interfaces;
  int point(Vec3 x, Vec3 d) {
    out.offsets.push_back(d);
    out.points.push_back(x);
    return static_cast<int>(out.points.size()) - 1;
  }
  int cell(int id) {
    source.push_back(id);
    out.cells.emplace_back();
    return static_cast<int>(out.cells.size()) - 1;
  }
  void emit(int a, int b, const Loop& loop) {
    if (b >= 0) interfaces.push_back({a, b, static_cast<int>(out.cells.at(a).faces.size())});
    add_face(out.cells.at(a), loop);
    if (b >= 0) add_face(out.cells.at(b), loop);
  }
  // Use a slightly inset edge cut and a crowned interface rather than a
  // flat isosurface. These are dimensionless placement heuristics, not CAD
  // offsets. The pair and triple points approach barycentric dual positions,
  // tilting the shared faces towards the corresponding seed.
  int cut(int b, int w) {
    auto [it, add] = cuts.try_emplace({b, w}, -1);
    if (add) it->second = point(m.points[b] * .54 + m.points[w] * .46,
                                shifts[b] * .54 + shifts[w] * .46);
    return it->second;
  }
  int mid(int b, int u, int v) {
    auto [it, add] = mids.try_emplace({b, std::min(u, v), std::max(u, v)}, -1);
    if (add) it->second = point(m.points[b] * .39 + (m.points[u] + m.points[v]) * .305,
                                shifts[b] * .39 + (shifts[u] + shifts[v]) * .305);
    return it->second;
  }
  void partition(int c) {
    std::array<int, 4> B{}, W{};
    int k = 0, n = 0;
    Vec3 wb, ww, db, dw;
    for (int v : m.cells[c].nodes) {
      if (seed[v] >= 0) {
        W[k++] = v;
        ww += m.points[v]; dw += shifts[v];
      } else {
        B[n++] = v;
        wb += m.points[v]; db += shifts[v];
      }
    }
    if (n) residual[c] = cell(c);
    if (k == 0) return;
    if (k == 4) {
      center[c] = point(ww * .25, dw * .25);
      return;
    }
    // With two seeds the clipped interface is ruled along the B-B edge.
    // Its two face points connect directly; no redundant collinear vertex.
    int C = center[c] = k == 2 ? mid(B[0], W[0], W[1])
                               : (k == 1 ? point(wb / 6. + ww * .5, db / 6. + dw * .5)
                                         : point(wb * .28 + ww * .24, db * .28 + dw * .24));
    for (int j = 0; j < k; ++j) {
      int w = W[j];
      auto face = [&](const Loop& loop) { emit(residual[c], seed[w], loop); };
      if (k == 1)
        for (int r = 0; r < 3; ++r) face({cut(B[r], w), cut(B[(r + 1) % 3], w), C});
      if (k == 2) face({cut(B[0], w), cut(B[1], w), mid(B[1], w, W[1 - j]), C});
      if (k == 3)
        face({cut(B[0], w), mid(B[0], w, W[(j + 1) % 3]), C, mid(B[0], w, W[(j + 2) % 3])});
    }
  }
  void connect(const Face& f) {
    const int c = f.owner, d = f.neighbour;
    std::array<int, 3> B{}, W{};
    int k = 0, n = 0;
    for (int v : f.nodes)
      if (seed[v] < 0)
        B[n++] = v;
      else
        W[k++] = v;
    auto face = [&](const Loop& loop) { emit(residual[c], d < 0 ? -1 : residual[d], loop); };
    if (!k) {
      face({original[B[0]], original[B[1]], original[B[2]]});
      return;
    }
    if (d < 0) throw std::logic_error("dual seed on frozen boundary");
    if (k == 1) {
      face({original[B[0]], original[B[1]], cut(B[1], W[0]), cut(B[0], W[0])});
      return;
    }
    if (k == 2) {
      const int b = B[0], u = W[0], v = W[1], id = mid(b, u, v);
      for (int w : {u, v}) face({original[b], cut(b, w), id});
      auto& e = stars[std::minmax(u, v)];
      for (int a : {c, d})
        if (center[a] != id) e.emplace_back(center[a], id);
      return;
    }
    for (int r = 0; r < 3; ++r)
      stars[std::minmax(W[r], W[(r + 1) % 3])].emplace_back(center[c], center[d]);
  }
  // Signed first moment of each proposed star. Its generator is an interior
  // witness, not the centre used in either of the two quality tests below.
  Vec3 moment(const Cell& cell, Vec3 mean, Vec3 witness, double& measure) const {
    Vec3 total;
    double volume = 0;
    for (const auto& loop : cell.faces) {
      const auto g = face_geometry(out.points, loop);
      const double sign = dot(g.normal, g.centroid - witness) > 0 ? 1 : -1;
      const auto a = g.centroid - mean;
      for (std::size_t j = 0; j < loop.size(); ++j) {
        const auto b = out.points[loop[j]] - mean,
                   c = out.points[loop[(j + 1) % loop.size()]] - mean;
        const double d = dot(a, cross(b, c)) * sign;
        volume += d;
        total += (a + b + c) * d;
      }
    }
    if (!(volume > 0)) throw std::runtime_error("退化的对偶候选单元");
    measure = volume / 6.;
    return mean + total / (4 * volume);
  }
  bool screen(std::vector<bool>& blocked) const {
    const Criteria limits;
    const int count = static_cast<int>(out.cells.size());
    const int duals = static_cast<int>(out.seeds);
    std::vector<double> volume(count);
    std::vector<Vec3> mean(count), centroid(count), witness(count);
    for (int i = 0; i < count; ++i) {
      const auto& cell = out.cells[i];
      Vec3 x;
      for (int v : cell.nodes) x += out.points[v];
      x = x / cell.nodes.size();
      mean[i] = x;
      witness[i] = i < duals ? m.points[source[i]] : x;
      centroid[i] = moment(cell, x, witness[i], volume[i]);
    }
    bool retry = false;
    for (auto [a, b, j] : interfaces) {
      if (a >= duals && b >= duals && center[source[a]] < 0 && center[source[b]] < 0) continue;
      const auto& loop = out.cells[a].faces[j];
      auto g = face_geometry(out.points, loop);
      // Veto a folded fan even if its vector area happens to point outward.
      bool folded = false;
      if (loop.size() > 3)
        for (std::size_t k = 0; k < loop.size(); ++k) {
          auto r = cross(out.points[loop[k]] - g.centroid,
                         out.points[loop[(k + 1) % loop.size()]] - g.centroid);
          if (dot(r, g.normal) <= limits.min_twist * norm(r)) {
            folded = true;
            break;
          }
        }
      if (dot(g.normal, witness[b] - witness[a]) < 0) g.normal = g.normal * (-1.);
      auto ok = [&](const std::vector<Vec3>& x) {
        const auto d = x[b] - x[a], r = g.centroid - x[a];
        double L = norm(d), h = dot(g.normal, d);
        if (!(h > .20 * L)) return false;  // generation buffer, not the acceptance threshold
        const double t = dot(g.normal, r) / h;
        return std::min(t, 1 - t) > limits.min_face_weight + .005 &&
               norm(r - d * t) < .95 * limits.skewness_fail * L;
      };
      // A tiny clipped corner against a large dual star cannot reliably be
      // repaired by absorbing the corner into a nearby prism. Veto that
      // generator and repartition its whole star on the original scaffold.
      // Residual/residual faces can still change during graph packing.
      const bool abrupt = (a < duals || b < duals) &&
                          std::min(volume[a], volume[b]) <
                              limits.min_volume_ratio * std::max(volume[a], volume[b]);
      if (!abrupt && !folded && ok(mean) && ok(centroid)) continue;
      retry = true;
      if (a < duals) blocked[source[a]] = true;
      if (b < duals) blocked[source[b]] = true;
      if (a >= duals && b >= duals)
        for (int id : {a, b})
          for (int v : m.cells[source[id]].nodes) blocked[v] = true;
    }
    return !retry;
  }

 public:
  DualPass(const PolyMesh& primal,const std::vector<Vec3>& moves)
      : m(primal), shifts(moves),
        seed(m.points.size(), -1),
        original(m.points.size(), -1),
        residual(m.cells.size(), -1),
        center(m.cells.size(), -1) {}
  LayerDual run(std::vector<bool>& blocked) {
    for (int i = 0; i < int(seed.size()); ++i)
      if (blocked[i])
        original[i] = point(m.points[i],shifts[i]);
      else
        seed[i] = cell(i);
    out.seeds = out.cells.size();
    for (int c = 0; c < int(m.cells.size()); ++c) partition(c);
    for (const auto& f : m.faces) connect(f);
    for (auto& [edge, links] : stars) {
      if (links.empty()) throw std::runtime_error("empty dual star");
      auto loop = take_chain(links);
      if (!links.empty() || loop.front() != loop.back()) throw std::runtime_error("open dual star");
      loop.pop_back();
      emit(seed[edge.first], seed[edge.second], loop);
    }
    stars.clear();
    cuts.clear();
    mids.clear();
    bool retry_primitive = false;
    for (auto& c : out.cells) {
      auto& ids = c.nodes;
      std::sort(ids.begin(), ids.end());
      ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
      Loop sizes;
      for (const auto& x : c.faces) sizes.push_back(static_cast<int>(x.size()));
      c.type = infer_cell_type(sizes);
      const auto id = static_cast<std::size_t>(&c - out.cells.data());
      // A sparse vertex star can have the face counts of a primitive
      // (e.g. the dual of an octahedron). Repartition rather than assuming
      // it is a layer hex or silently relabelling a primitive as polyhedral.
      if (id < out.seeds && c.type != "polyhedron") {
        blocked[source[id]] = true;
        retry_primitive = true;
      } else if (c.type != "polyhedron" && c.type != "tet") {
        throw std::runtime_error("unexpected layer-dual residual type");
      }
    }
    if (!screen(blocked) || retry_primitive) return {};
    return std::move(out);
  }
};
}  // namespace

LayerDual restricted_dual(const PolyMesh& m, std::size_t front_size,
                          const std::vector<Vec3>& shifts) {
  if(shifts.size()!=m.points.size()) throw std::invalid_argument("invalid scaffold displacement field");
  if (front_size > m.points.size() || m.cells.empty())
    throw std::invalid_argument("invalid frozen front");
  std::vector<bool> blocked(m.points.size());
  for (const auto& c : m.cells)
    if (c.type != "tet" || c.nodes.size() != 4)
      throw std::invalid_argument("expected tetrahedral scaffold");
  for (const auto& f : m.faces) {
    if (f.nodes.size() != 3) throw std::invalid_argument("expected triangular scaffold faces");
    if (f.neighbour < 0)
      for (int i : f.nodes) blocked.at(i) = true;
  }
  for (std::size_t v = 0; v < blocked.size(); ++v)
    if (blocked[v] != (v < front_size))
      throw std::invalid_argument("inconsistent front addressing");
  // Rebuild from the same frozen tetrahedra after each monotone veto. Never
  // delete part of a star or change a layer stack to make a candidate fit.
  for (int pass = 0; pass < 12; ++pass) {
    auto out = DualPass(m,shifts).run(blocked);
    if (out.cells.empty()) continue;
    out.rejected = m.points.size() - front_size - out.seeds;
    return out;
  }
  throw std::runtime_error("蜂窝核心局部过渡无法通过质量检查，请细化面网格");
}
}  // namespace meshflow
