#include <algorithm>
#include <cmath>
#include <map>
#include <numbers>
#include <set>
#include <stdexcept>
#include <vector>

#include "meshflow/checks.hpp"
#include "fv_stencil.hpp"
#include "meshflow/polyhedral.hpp"
#include "ordered_nodes.hpp"
#include "volume_moments.hpp"

namespace meshflow {
namespace {
// Shared-face graph, with a partition over the original cells. A trial only
// changes labels: no changes to geometry or face addressing until commit.
class LayerCore {
  PolyMesh& m;
  const int limit;
  const Criteria criteria;
  // Center tests follow checks.cpp. Reserve a buffer; never accept a
  // lower weight or a larger angle merely to reach a target cell count.
  static constexpr int geometry_only = -2;
  const bool avoid_warnings;
  double cap_limit;
  double cutoff = std::cos((avoid_warnings ? criteria.non_orthogonal_warn : kGenerationAngleTarget) *
                           std::numbers::pi / 180.);
  std::vector<int> label;
  std::vector<std::vector<int>> group;
  std::vector<Vec3> center, centroid, atom_moment;
  std::vector<FaceGeometry> geom;
  std::vector<bool> fixed, busy;
  int opposite(int f, int c) const {
    const auto& face = m.faces[f];
    return face.owner == c ? face.neighbour : face.owner;
  }
  bool single(int c) const {
    return c >= 0 && !fixed[c] && group[c].size() == 1 && m.cells[group[c][0]].type == "tet";
  }
  Vec3 mean(const std::vector<int>& nodes) const {
    Vec3 sum;
    for (int v : nodes) sum += m.points[v];
    return sum / static_cast<double>(nodes.size());
  }
  std::vector<double> volumes, atom_volume;
  void update(int c) {
    volumes[c] = 0.;
    for (int a : group[c]) volumes[c] += atom_volume[a];
    if (group[c].empty()) return;
    Vec3 moment;
    for (int a : group[c]) moment += atom_moment[a];
    centroid[c] = moment / volumes[c];
    if (group[c].size() == 1) {
      center[c] = mean(m.cells[group[c][0]].nodes);
      return;
    }
    std::vector<int> ids;
    for (int a : group[c])
      for (int v : m.cells[a].nodes)
        if (std::find(ids.begin(), ids.end(), v) == ids.end()) ids.push_back(v);
    center[c] = mean(ids);
  }
  // Positive score = oriented, closed and star shaped. Check against the
  // actual adjacent cells, including frozen layer caps and termination rims.
  double assess(int c, int skip = -1, bool compact = false) const {
    double skin = 0., volume = 0., cosine = 1., weight = .5, skew = 0.;
    std::vector<int> faces, vertices;
    const Vec3 p = center[c];
    for (int a : group[c])
      for (int i : m.cell_faces[a]) {
        int b = opposite(i, a), d = b < 0 ? -1 : label[b];
        if (c == d) continue;
        const auto& f = m.faces[i];
        const auto& g = geom[i];
        const Vec3 n = g.normal * (a == f.owner ? 1. : -1.), r = g.centroid - p;
        // In a non-symmetric aggregate the volume centroid can cross a
        // face even when the mean of its vertices is on the correct side.
        const auto offset = g.centroid - centroid[c];
        const double projected = dot(n, offset);
        if (!(projected > 1.e-6 * norm(offset))) return 0.;
        // Do not create a long aggregate whose centre projects far outside
        // the remaining small boundary triangle. No wall point is moved.
        if (d < 0 && f.nodes.size() == 3 &&
            fv::relative_skew(m, i, g, offset - n * projected, .4 * projected) > 3.9) return 0.;
        const double h = dot(n, r);
        if (!(h > 1.e-6 * norm(r))) return 0.;
        if (d >= 0 && d != skip && skip != geometry_only) {
          if (std::min(volumes[c], volumes[d]) <
              criteria.min_volume_ratio * std::max(volumes[c], volumes[d]))
            return 0.;
          const auto delta = centroid[d] - centroid[c];
          const double height = dot(n, delta), length = norm(delta);
          if (!(height > (cutoff + .002) * length)) return 0.;
          // The closest core neighbour should stay in the collar. Avoid
          // absorbing a second row in the wall-normal direction, even if
          // the generic interpolation weight would still be acceptable.
          if (cap_limit>0 && f.nodes.size()==3 && m.cells[b].type=="prism" &&
              projected > cap_limit * (height - projected)) return 0.;
          const double t = projected / height;
          if (std::min(t, 1. - t) < criteria.min_face_weight + .001 ||
              norm(offset - delta * t) > criteria.skewness_fail * .95 * length)
            return 0.;
          const auto v = center[d] - p;
          const auto L = norm(v), H = dot(v, n);
          if (!(H > (cutoff + .002) * L)) return 0.;
          const double alpha = h / H;
          cosine = std::min(cosine, H / L);
          weight = std::min(weight, std::min(alpha, 1. - alpha));
          skew = std::max(skew, norm(r - v * alpha) / L);
          if (weight < criteria.min_face_weight + .001 || skew > criteria.skewness_fail * .95)
            return 0.;
        }
        skin += g.area;
        volume += g.area * h / 3;
        faces.push_back(i);
        for (int v : f.nodes)
          if (std::find(vertices.begin(), vertices.end(), v) == vertices.end()) vertices.push_back(v);
      }
    if (int(faces.size()) > limit || faces.size() < 6) return 0.;
    for (int a : group[c])
      for (int v : m.cells[a].nodes)
        if (std::find(vertices.begin(), vertices.end(), v) == vertices.end()) return 0.;
    // Normalized isoperimetric compactness (one on a sphere). The first
    // matching pass prefers compact pairs; the later passes retain all
    // actual closure, face-limit, weight, skew and angle constraints.
    const double shape = 6 * std::sqrt(std::numbers::pi) * volume / (skin * std::sqrt(skin));
    if (compact && (shape < .24 || cosine < .46 || weight < .075 || skew > 1.8)) return 0.;
    std::vector<std::vector<int>> loops;
    for (int i : faces) loops.push_back(m.faces[i].nodes);
    try {
      if (!(orient_closed_shell(m.points, loops) > 0)) return 0.;
    } catch (const std::invalid_argument&) {
      return 0.;
    }
    return shape * std::sqrt(cosine) * (.7 + std::min(.3, weight)) / (1. + .15 * skew);
  }
  void move(int a, int c, int d) {
    if (tracking) {
      saved.try_emplace(c, group[c]);
      saved.try_emplace(d, group[d]);
    }
    auto& src = group[c];
    src.erase(std::find(src.begin(), src.end(), a));
    group[d].push_back(a);
    label[a] = d;
    update(c);
    update(d);
  }
  bool absorb(int c, bool pair_only = false) {
    const int a = group[c][0];
    double best = 0.;
    int dst = -1;
    for (int i : m.cell_faces[a]) {
      int b = opposite(i, a);
      if (b < 0) continue;
      const int d = label[b];
      if (fixed[d] || (pair_only && !single(d))) continue;
      move(a, c, d);
      const double score = assess(d, -1, pair_only);
      move(a, d, c);
      if (score > best) {
        best = score;
        dst = d;
      }
    }
    if (dst < 0) return false;
    move(a, c, dst);
    return true;
  }
  // Augment the matching: borrow an adjacent fine cell, and try to place
  // the displaced singleton elsewhere. Roll back the entire path on failure.
  bool shift(int c, int depth, int& budget) {
    if (absorb(c)) return true;
    if (!depth || --budget < 0) return false;
    busy[c] = true;
    const int a = group[c][0];
    for (int i : m.cell_faces[a]) {
      int b = opposite(i, a);
      if (b < 0) continue;
      const int d = label[b];
      if (fixed[d] || busy[d] || group[d].size() < 2) continue;
      move(b, d, c);
      const bool lone = single(d);
      const bool ok =
          assess(c, lone ? d : -1) > 0 && (lone ? shift(d, depth - 1, budget) : assess(d) > 0);
      if (ok) {
        busy[c] = false;
        return true;
      }
      move(b, c, d);
    }
    busy[c] = false;
    return false;
  }
  std::map<int, std::vector<int>> saved;
  bool tracking = false;
  // A pair can be inadmissible while a larger, balanced cluster passes.
  // Transactionally move a connected set, rematch displaced cells and check
  // every affected group. No partial grouping is kept if the search fails.
  bool regroup(int c, const std::vector<int>& chosen) {
    tracking = true;
    std::set<int> donors;
    for (int b : chosen)
      if (label[b] != c) {
        int d = label[b];
        donors.insert(d);
        move(b, d, c);
      }
    busy[c] = true;
    bool ok = assess(c, geometry_only) > 0;
    for (int d : donors)
      if (ok && single(d)) {
        int budget = 80;
        ok = shift(d, 5, budget);
      }
    if (ok)
      for (int d : donors)
        if (!group[d].empty() && !assess(d)) ok = false;
    ok = ok && assess(c) > 0;
    busy[c] = false;
    tracking = false;
    if (!ok)
      for (auto& [id, parts] : saved) {
        group[id] = std::move(parts);
        for (int b : group[id]) label[b] = id;
        update(id);
      }
    saved.clear();
    return ok;
  }
  // Bounded breadth-first enumeration of small face-connected cavities.
  bool star(int c, int bound) {
    std::vector<std::vector<int>> queue{group[c]};
    std::set<std::vector<int>> seen;
    // Try a small neighbourhood before relaxing the optional cap-distance
    // target. Reserve the full search for genuinely stranded tetrahedra.
    const std::size_t max_trials = cap_limit>0 && cap_limit<18 ? 80 : 1800;
    for (std::size_t k = 0; k < queue.size(); ++k) {
      const auto current = queue[k];
      if (current.size() > 1 && regroup(c, current)) return true;
      if (int(current.size()) >= bound || queue.size() >= max_trials) continue;
      for (int a : current)
        for (int i : m.cell_faces[a]) {
          const int b = opposite(i, a);
          if (b < 0 || fixed[label[b]] || std::binary_search(current.begin(), current.end(), b))
            continue;
          auto next = current;
          next.insert(std::lower_bound(next.begin(), next.end(), b), b);
          if (queue.size() < max_trials && seen.insert(next).second) queue.push_back(std::move(next));
        }
    }
    return false;
  }

  void commit() {
    int next = 0;
    std::set<int> transitions;
    std::vector<int> remap(group.size(), -1);
    for (int c = 0; c < int(group.size()); ++c)
      if (!group[c].empty()) {
        if (m.transition_cells.contains(c)) transitions.insert(next);
        remap[c] = next++;
      }
    int out = 0;
    for (int i = 0; i < int(m.faces.size()); ++i) {
      auto& f = m.faces[i];
      f.owner = remap[label[f.owner]];
      if (f.neighbour >= 0) {
        f.neighbour = remap[label[f.neighbour]];
        if (f.neighbour == f.owner) continue;
        if (f.neighbour < f.owner) {
          std::swap(f.owner, f.neighbour);
          std::reverse(f.nodes.begin(), f.nodes.end());
        }
      }
      if (i != out) m.faces[out] = std::move(f);
      ++out;
    }
    // Only internal faces disappeared, so boundary addressing shifts by
    // exactly this many slots. Keep the real top caps and wall triangles.
    const int skipped = int(m.faces.size()) - out;
    std::map<int, int> plan;
    for (auto [i, n] : m.layer_depths) plan.emplace(i - skipped, n);
    for (auto& p : m.patches) p.start -= skipped;
    m.faces.resize(out);
    m.layer_depths = std::move(plan);
    m.transition_cells = std::move(transitions);
    build_cells(m);
    // build_cells indexes vertices in face-encounter order. Restore the
    // primitive API, particularly the three (j, j+3) wedge side edges.
    for (auto& cell : m.cells)
      if (cell.type != "polyhedron") cell.nodes = ordered_nodes(cell);
  }

 public:
  LayerCore(PolyMesh& mesh, int max_faces, bool warn, bool grade)
      : m(mesh), limit(max_faces), avoid_warnings(warn), cap_limit(grade?10.:0.) {
    geom.reserve(m.faces.size());
    for (const auto& f : m.faces) geom.push_back(face_geometry(m.points, f.nodes));
    for (int c = 0; c < int(m.cells.size()); ++c) {
      const auto& cell = m.cells[c];
      const Vec3 p = mean(cell.nodes);
      double V = 0;
      for (int i : m.cell_faces[c]) {
        const auto& g = geom[i];
        V += (m.faces[i].owner == c ? 1 : -1) * g.area * dot(g.normal, g.centroid - p) / 3.;
      }
      volumes.push_back(V);
      atom_volume.push_back(V);
      label.push_back(c);
      group.push_back({c});
      center.push_back(p);
      centroid.push_back(cell.type == "tet" ? p : volume_center(m, c, p));
      atom_moment.push_back(centroid.back() * V);
      fixed.push_back(m.transition_cells.contains(c) ||
                      (cell.type != "tet" && cell.type != "polyhedron"));
      busy.push_back(false);
    }
  }
  void run() {
    // Match constrained cells first, then grow and improve the matching
    // with short augmenting paths. The IDs break ties deterministically.
    for (int step : {-1, 0, 1, 3}) {
      std::vector<std::pair<int, int>> order;
      for (int c = 0; c < int(group.size()); ++c)
        if (single(c)) {
          int degree = 0, a = group[c][0];
          for (int i : m.cell_faces[a]) {
            int b = opposite(i, a);
            degree += b >= 0 && single(label[b]);
          }
          order.emplace_back(degree, c);
        }
      std::sort(order.begin(), order.end());
      for (const auto& [degree, c] : order)
        if (single(c)) {
          int budget = 300;
          if (step < 0)
            absorb(c, true);
          else
            shift(c, step, budget);
        }
    }
    for (int size : {4, 7})
      for (int c = 0; c < int(group.size()); ++c)
        if (single(c)) star(c, size);
    // Retry only stranded tetrahedra, not the successful compact pairs.
    if (!avoid_warnings) {
      for (double angle = kGenerationAngleTarget + 5.; angle <= criteria.non_orthogonal_fail;
           angle += 5.) {
        cutoff = std::cos(angle * std::numbers::pi / 180.);
        for (int c = 0; c < int(group.size()); ++c)
          if (single(c)) star(c, 7);
      }
    }
    // Tight grading is a preference, not a reason to strand a tetrahedron.
    // Relax the target only on unresolved cavities. assess() still enforces
    // both centres, volume, face weight, skewness and non-orthogonality.
    if (cap_limit>0 && !avoid_warnings) {
      for (double ratio : {12., 14., 16., 18., 20.}) {
        cap_limit=ratio;
        for (int c=0;c<int(group.size());++c) if (single(c)) {
          int budget=300;
          if (!shift(c,3,budget)) star(c,7);
        }
      }
    }
    commit();
  }
};
}  // namespace

void pack_layer_core(PolyMesh& mesh, int max_faces, bool avoid_warnings, bool graded) {
  if (mesh.layer_depths.empty() || mesh.cells.size() != mesh.cell_faces.size())
    throw std::invalid_argument("layer core requires joined mesh and layer addressing");
  if (max_faces < 6) return;
  LayerCore(mesh, max_faces, avoid_warnings, graded).run();
}
}  // namespace meshflow
