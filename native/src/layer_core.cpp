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

namespace meshflow {
namespace {
// Shared-face graph, with a partition over the original cells. A trial only
// changes labels: no changes to geometry or face addressing until commit.
class LayerCore {
  PolyMesh& m;
  const int limit;
  const Criteria criteria;
  FvGuardStats* stats;
  // Center tests follow checks.cpp. Reserve a buffer; never accept a
  // lower weight or a larger angle merely to reach a target cell count.
  static constexpr int geometry_only = -2;
  const bool avoid_warnings;
  double cap_limit;
  double cutoff = std::cos((avoid_warnings ? criteria.non_orthogonal_warn : kGenerationAngleTarget) *
                           std::numbers::pi / 180.);
  std::vector<int> label;
  std::vector<std::vector<int>> group;
  std::vector<Vec3> center;
  std::vector<fv::CellMoment> atoms;
  mutable std::vector<fv::CellMoment> cache;
  mutable std::vector<bool> dirty;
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
  // Labels are tentative. Cache only until the next move (including undo).
  // In particular, do not sum the old centroids of warped donor cells.
  fv::CellMoment moment(int c) const {
    if (group[c].size()==1) return atoms[group[c].front()];
    if (dirty[c]) {
      std::vector<FaceGeometry> skin;
      for (int a:group[c]) for (int i:m.cell_faces[a]) {
        const int b=opposite(i,a);
        if (b>=0 && label[b]==c) continue;
        auto& g=skin.emplace_back(geom[i]);
        if (m.faces[i].owner!=a) g.normal=g.normal*(-1.);
      }
      cache[c]=fv::moment(skin.size(),[&](std::size_t k){return skin[k];});
      dirty[c]=false;
    }
    return cache[c];
  }
  double veto() const {if (stats) ++stats->layer_vetoes;return 0.;}
  void update(int c) {
    dirty[c]=true;
    if (group[c].empty()) return;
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
    const auto here=moment(c);
    fv::DirectionRank rank;
    bool internal=true;
    if (!(here.volume>0)) return veto();
    for (int a : group[c])
      for (int i : m.cell_faces[a]) {
        int b = opposite(i, a), d = b < 0 ? -1 : label[b];
        if (c == d) continue;
        const auto& f = m.faces[i];
        const auto& g = geom[i];
        const Vec3 n = g.normal * (a == f.owner ? 1. : -1.), r = g.centroid - p;
        // The vertex fan is used only for the geometric shape score.
        const double h=dot(n,r);
        if (!(h>1.e-6*norm(r))) return 0.;
        const FaceGeometry outward{g.centroid,n,g.area};
        if (d<0) {
          internal=false;
          const auto x=fv::measure(m,f.nodes,outward,here.centre,nullptr);
          if (!x.valid() || x.skew>criteria.skewness_fail) return veto();
        } else if (d!=skip && skip!=geometry_only) {
          const auto there=moment(d);
          if (rank.rank<3) rank.add(there.centre-here.centre);
          if (!(std::min(here.volume,there.volume)>=criteria.min_volume_ratio*
                std::max(here.volume,there.volume))) return veto();
          const auto x=fv::measure(m,f.nodes,outward,here.centre,&there.centre);
          if (!x.valid() || !(x.cosine>cutoff+.002) || x.weight<criteria.min_face_weight+.001 ||
              x.skew>criteria.skewness_fail*.95) return veto();
          if (cap_limit>0 && f.nodes.size()==3 && m.cells[b].type=="prism") {
            if (x.owner>cap_limit*x.neighbour) return veto();
            constexpr double severe=std::cos(80.*std::numbers::pi/180.);
            if (x.cosine<severe) {
              const auto original=fv::measure(m,f.nodes,outward,atoms[a].centre,&atoms[b].centre);
              if (x.cosine+1.e-10<original.cosine) return veto();
            }
          }
          // Keep the old compact-pair preference as a tie-breaker, not
          // another interpolation/quality gate based on vertex averages.
          const auto span=center[d]-p;
          const double H=dot(n,span),L=norm(span);
          if (!(H>0)) return veto();
          const double alpha=h/H;
          cosine=std::min(cosine,H/L);
          weight=std::min(weight,std::min(alpha,1.-alpha));
          skew=std::max(skew,norm(r-span*alpha)/L);
        }
        skin += g.area;
        volume += g.area * h / 3;
        faces.push_back(i);
        for (int v : f.nodes)
          if (std::find(vertices.begin(), vertices.end(), v) == vertices.end()) vertices.push_back(v);
      }
    if (skip==-1 && internal && rank.rank<3) return veto();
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
    // A recursive augmenting path may also have changed a donor not in
    // chosen. Revalidate the final labels together before releasing undo.
    for (const auto& [id,previous]:saved)
      if (ok && !group[id].empty() && !assess(id)) ok=false;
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
  LayerCore(PolyMesh& mesh, int max_faces, bool warn, bool grade,FvGuardStats* guard)
      : m(mesh), limit(max_faces), stats(guard), avoid_warnings(warn), cap_limit(grade?10.:0.) {
    cache.resize(m.cells.size());dirty.assign(m.cells.size(),true);
    geom.reserve(m.faces.size());
    for (const auto& f:m.faces) geom.push_back(fv::geometry(m,f.nodes));
    for (int c=0;c<int(m.cells.size());++c) {
      const auto& cell=m.cells[c];
      const auto& shell=m.cell_faces[c];
      atoms.push_back(fv::moment(shell.size(),[&](std::size_t k) {
        const int i=shell[k];auto g=geom[i];
        if (m.faces[i].owner!=c) g.normal=g.normal*(-1.);
        return g;
      }));
      label.push_back(c);
      group.push_back({c});
      center.push_back(mean(cell.nodes));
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
    // volume, face weight, skewness and non-orthogonality.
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

void pack_layer_core(PolyMesh& mesh, int max_faces, bool avoid_warnings, bool graded,FvGuardStats* guard_stats) {
  if (mesh.layer_depths.empty() || mesh.cells.size() != mesh.cell_faces.size())
    throw std::invalid_argument("layer core requires joined mesh and layer addressing");
  if (max_faces < 6) return;
  LayerCore(mesh, max_faces, avoid_warnings, graded,guard_stats).run();
}
}  // namespace meshflow
