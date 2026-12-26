#include "dual_grading.hpp"
#include "fv_stencil.hpp"
#include "layer_dual.hpp"
#include "meshflow/checks.hpp"
#include "ordered_nodes.hpp"
#include "volume_moments.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <limits>
#include <map>
#include <numbers>
#include <numeric>
#include <set>
// Joint layer/core repair. Work on a frozen face graph, accepting disjoint
// cell cavities only. All candidates see their neighbours' current moments.
// No face in a physical patch, CAD point or layer vertex may be moved.
// The second stage follows the worst-first local improvement principle of
// Klingner & Shewchuk (2007), with finite-volume rather than tet objectives.

namespace meshflow {
namespace {
using Ids = std::vector<int>;
using Edge = std::pair<int, int>;
void dedup(Ids &a) {
  std::sort(a.begin(), a.end());
  a.erase(std::unique(a.begin(), a.end()), a.end());
}
struct Moment {
  Vec3 mean, mass, fv;
  double volume = 0, support = 0;
};
struct Measures {
  double cosine = 1., native = 1., mass = 1., weight = .5, skew = 0., fv_skew = 0., ratio = 1., growth = 0.;
};
struct JointCavity {
  // Three centres: native vertex mean, signed volume centroid, and FV projected moment.

  PolyMesh &m;
  int budget;
  enum class Mode { base, core, cap, interfaceFit };
  Mode mode;
  Criteria lim;
  const double warn = std::cos(lim.non_orthogonal_warn * std::numbers::pi / 180.);
  const double severe = std::cos(80. * std::numbers::pi / 180.);
  fv::Stencil st;
  std::vector<FaceGeometry> g;
  std::vector<Moment> state;
  std::vector<bool> locked, layer, cap;
  std::vector<Ids> touching;
  int other(int i, int c) const {
    auto &f = m.faces[i];
    return f.owner == c ? f.neighbour : f.owner;
  }
  Moment cell(int c) const {
    Moment z;
    const auto &nodes = m.cells[c].nodes;
    for (int v : nodes)
      z.mean += m.points[v];
    z.mean = z.mean / nodes.size();
    z.mass = volume_center(m, c, z.mean);
    for (int j : m.cell_faces[c])
      z.volume += dot(g[j].normal, g[j].centroid - z.mean) * g[j].area * (m.faces[j].owner == c ? 1. : -1.);
    z.volume /= 3.;
    z.fv = st.centres[c];
    z.support = st.volumes[c];
    return z;
  }
  JointCavity(PolyMesh &mesh, int limit, Mode pass = Mode::base)
      : m(mesh), budget(limit), mode(pass), st(m), g(m.faces.size()), state(m.cells.size()),
        locked(m.points.size()), layer(m.cells.size()), cap(m.faces.size()), touching(m.points.size()) {
    for (int i = 0; i < int(m.faces.size()); ++i) {
      auto &f = m.faces[i];
      g[i] = face_geometry(m.points, f.nodes);
      if (f.neighbour < 0)
        for (int v : f.nodes)
          locked[v] = true;
    }
    for (int c = 0; c < int(m.cells.size()); ++c) {
      layer[c] = m.is_layer(c);
      state[c] = cell(c);
      if (layer[c] || m.transition_cells.contains(c))
        for (int v : m.cells[c].nodes)
          locked[v] = true;
    }
    for (int i = 0; i < int(m.faces.size()); ++i) {
      auto &f = m.faces[i];
      if (f.neighbour < 0) continue;
      if (layer[f.owner] != layer[f.neighbour]) {
        int l = layer[f.owner] ? f.owner : f.neighbour;
        cap[i] = m.cells[l].type == "prism" && f.nodes.size() == 3;
      }
    }
    for (const auto &[w, s] : m.polygon_stacks)
      for (int i : s.caps)
        cap[i] = true;
  }
  double angle(int i) const {
    const auto &f = m.faces[i];
    if (f.neighbour < 0) return 1.;
    auto d = state[f.neighbour].fv - state[f.owner].fv;
    return dot(g[i].normal, d) / norm(d);
  }
  Measures metrics(const Face &f, const FaceGeometry &geom, const FaceGeometry &fg, const Moment &a,
                   const Moment *b, int dir) const {
    Measures z;
    auto h = fg.centroid - a.fv;
    const double y = dot(h, fg.normal);
    if (!(y > 0)) {
      z.weight = -1.;
      return z;
    }
    if (!b) {
      z.fv_skew = fv::relative_skew(m, f.nodes, fg, h - fg.normal * y, .4 * y);
      if (!(dot(geom.centroid - a.mean, geom.normal) > 0 && dot(geom.centroid - a.mass, geom.normal) > 0))
        z.weight = -1.;
      return z;
    }
    auto measure = [&](Vec3 u, Vec3 v, const FaceGeometry &plane, bool fv) {
      auto span = v - u, offset = plane.centroid - u;
      double D = dot(span, geom.normal), L = norm(span);
      if (!(D > 0)) {
        z.weight = -1.;
        return -1.;
      }
      double t = dot(offset, geom.normal) / D;
      if (!fv)
        z.weight = std::min({z.weight, t, 1 - t});
      else if (!(t > 0 && t < 1))
        z.weight = -1.;
      if (fv)
        z.fv_skew = fv::relative_skew(m, f.nodes, plane, offset - span * t, .2 * L);
      else
        z.skew = std::max(z.skew, norm(offset - span * t) / L);
      return D / L;
    };
    z.native = measure(a.mean, b->mean, geom, false);
    z.mass = measure(a.mass, b->mass, geom, false);
    z.cosine = measure(a.fv, b->fv, fg, true);
    if (dir) {
      double t = dot(geom.centroid - a.mass, geom.normal), u = dot(b->mass - geom.centroid, geom.normal);
      z.growth = dir == 1 ? u / t : t / u;
    }
    z.ratio = std::min(a.volume, b->volume) / std::max(a.volume, b->volume);
    return z;
  }
  Measures values(int i) const {
    const auto &f = m.faces[i];
    return metrics(f, g[i], st.faces[i], state[f.owner], f.neighbour < 0 ? nullptr : &state[f.neighbour],
                   cap[i] ? (layer[f.owner] ? 1 : -1) : 0);
  }
  // Keep a new warning from appearing. When repairing an extreme face,
  // compare the whole stencil instead of freezing each pre-existing warning.
  // Squared hinge loss. Near 80 degrees the extra term dominates the 65-degree
  // tail. Hard bounds below still apply to *every* surviving contact.
  double debt(const Measures &z) const {
    auto cost = [&](double c) {
      double a = std::max(warn - c, 0.), b = std::max(severe + .015 - c, 0.);
      return a * a + 550. * b * b;
    };
    return cost(z.cosine) + .04 * cost(z.native) + .04 * cost(z.mass);
  }
  bool safe(const Measures &old, const Measures &x, bool extreme = false, double floor = -1.) const {
    constexpr double e = 1e-10;
    auto bound = [&](double c) {
      if (!extreme || c >= warn) return std::min(c, warn);
      if (c >= severe) return std::min(c, severe + .001);
      return std::min(c, std::max(floor, 0.));
    };
    return x.weight >= lim.min_face_weight && x.weight + e >= std::min(.052, old.weight) &&
           x.skew <= std::min(lim.skewness_fail - .02, std::max(1., old.skew)) + e &&
           x.fv_skew <= std::min(lim.skewness_fail - .01, std::max(2.5, old.fv_skew)) + e &&
           x.ratio >= lim.min_volume_ratio && x.ratio + e >= std::min(.015, old.ratio) &&
           x.cosine + e >= bound(old.cosine) && x.native + e >= bound(old.native) &&
           x.mass + e >= bound(old.mass) && x.growth <= std::max(2.5, old.growth) + e;
  }
  // An outward, closed two-manifold with spherical Euler characteristic,
  // strictly positive signed triangle fans, and a usable FV support volume.
  bool integrate(const std::vector<Face> &skin, Moment &r, int &obstruction) const {
    Ids ids;
    std::set<Edge> edges;
    Vec3 ref;
    for (auto &f : skin) {
      int a = f.nodes.back();
      for (int b : f.nodes) {
        if (!edges.emplace(a, b).second) return false;
        ids.push_back(b);
        a = b;
      }
      auto z = face_geometry(m.points, f.nodes);
      ref += fv::area_center(m, f.nodes, z);
    }
    for (auto [a, b] : edges)
      if (!edges.contains({b, a})) return false;
    dedup(ids);
    if (ids.size() + skin.size() != edges.size() / 2 + 2) return false;
    for (int v : ids)
      r.mean += m.points[v];
    r.mean = r.mean / ids.size();
    ref = ref / skin.size();
    for (auto &f : skin) {
      auto geom = face_geometry(m.points, f.nodes);
      auto a = geom.centroid - r.mean;
      if (!(dot(geom.normal, a) > 0)) {
        obstruction = f.neighbour;
        return false;
      }
      auto p = m.points[f.nodes.back()] - r.mean;
      for (int v : f.nodes) {
        auto q = m.points[v] - r.mean;
        double w = dot(a, cross(p, q));
        if (!(w > 0)) {
          obstruction = f.neighbour;
          return false;
        }
        r.volume += w;
        r.mass += (a + p + q) * w;
        p = q;
      }
      auto b = fv::area_center(m, f.nodes, geom) - ref;
      auto w = dot(geom.normal, b) * geom.area;
      r.support += w;
      r.fv += b * w;
    }
    if (!(r.volume > 6 * lim.min_volume && r.support > 3 * lim.min_volume)) return false;
    r.mass = r.mean + r.mass / (4 * r.volume);
    r.volume /= 6.;
    r.fv = ref + r.fv * (.75 / r.support);
    r.support /= 3.;
    return true;
  }
  std::vector<int> parent;
  std::vector<bool> skip, busy;

  // Cancel *all* internal faces of the trial union. A donor on the opposite
  // side of a failing face can be included for an extreme-angle repair only.
  // No connectivity is changed until both the union and the last slab pass.
  bool combine(const std::set<int> &group, int target, const PolygonStack *col = nullptr,
               const Ids &ring = {}, int depth = 0) {
    const int top = col ? col->cells.back() : -1;
    for (int c : group)
      if (c < 0 || busy[c] || layer[c] || m.transition_cells.contains(c)) return false;
    if (top >= 0 && busy[top]) return false;
    std::vector<Face> hull;
    Ids keep, drop;
    double oldV = 0.;
    auto append = [&](int i, int c) {
      Face f = m.faces[i];
      if (f.owner != c) {
        std::reverse(f.nodes.begin(), f.nodes.end());
        std::swap(f.owner, f.neighbour);
      }
      hull.push_back(std::move(f));
    };
    for (int c : group) {
      oldV += state[c].volume;
      for (int j : m.cell_faces[c]) {
        int t = other(j, c);
        if (group.contains(t) || (col && t == top)) {
          if (c < t || t == top) drop.push_back(j);
          continue;
        }
        append(j, c);
        keep.push_back(j);
      }
    }
    if (col) hull.push_back({Ids(ring.rbegin(), ring.rend()), *group.begin(), top});
    if (hull.size() < 6 || int(hull.size()) > budget) return false;
    if (hull.size() == 6 &&
        std::all_of(hull.begin(), hull.end(), [](const Face &f) { return f.nodes.size() == 4; }))
      return false;
    auto grow = [&](int obstruction) {
      if (depth >= 3 || obstruction < 0 || layer[obstruction] || group.contains(obstruction) ||
          busy[obstruction])
        return false;
      if (col || target < 0 || angle(target) >= severe) return false;
      auto expanded = group;
      expanded.insert(obstruction);
      return combine(expanded, target, col, ring, depth + 1);
    };
    int obstruction = -1;
    Moment merged;
    if (!integrate(hull, merged, obstruction)) return grow(obstruction);
    Moment slab;
    Face contact;
    int common = -1;
    if (col) {
      common = col->caps.front();
      contact = {ring, top, *group.begin()};
      std::vector<Face> layer_skin{contact};
      for (int j : m.cell_faces[top])
        if (!group.contains(other(j, top))) {
          append(j, top);
          layer_skin.push_back(std::move(hull.back()));
          hull.pop_back();
        }
      if (!integrate(layer_skin, slab, obstruction)) return false;
    }
    if (std::abs(merged.volume - oldV + (col ? slab.volume - state[top].volume : 0.)) > 1.e-8 * oldV)
      return false;
    const auto include = [&](int c) -> const Moment * {
      if (c < 0) return nullptr;
      if (group.contains(c)) return &merged;
      return c == top ? &slab : &state[c];
    };
    // A shell may still have many triangles after all its contacts on
    // one side collapse to the same neighbour. Check the merged stencil
    // and every adjacent cell losing two or more distinct neighbours.
    if (!m.polygon_stacks.empty()) {
      fv::DirectionRank rank;
      std::map<int,std::set<int>> neighbours;
      bool interior=true;
      for (const auto& f:hull) {
        if (f.neighbour<0) {interior=false;continue;}
        rank.add(include(f.neighbour)->fv-merged.fv);
        neighbours[f.neighbour].insert(f.owner);
      }
      if (interior && rank.rank<3) return false;
      for (const auto& [c,links]:neighbours) if (links.size()>1) {
        fv::DirectionRank span;
        bool inside=true;
        for (int j:m.cell_faces[c]) {
          const int d=other(j,c);
          if (d<0) {inside=false;break;}
          span.add(include(d)->fv-include(c)->fv);
        }
        if (inside && span.rank<3) return false;
      }
    }
    int jumps = 0, back_jumps = 0;
    double merit = 0;
    bool deep = target >= 0 && angle(target) < severe;
    for (int i : drop) {
      const auto q = values(i);
      jumps -= q.ratio < .125;
      if (!cap[i]) back_jumps -= q.ratio < .125;
      merit += debt(q);
    }
    auto check = [&](int j) {
      auto &f = m.faces[j];
      auto x = metrics(f, g[j], st.faces[j], *include(f.owner), include(f.neighbour),
                       cap[j] ? (layer[f.owner] ? 1 : -1) : 0);
      auto old = values(j);
      const int diff = int(x.ratio < .125) - int(old.ratio < .125);
      jumps += diff;
      if (!cap[j]) back_jumps += diff;
      if (j == target && x.cosine < (deep ? severe + .003 : warn)) return false;
      // For a reconstructed cap, preserve high-angle and long-distance
      // bounds on *each* neighbour; do not just improve the front face.
      switch (mode) {
      case Mode::base:
        if (!safe(old, x, deep, severe)) return false;
        break;
      case Mode::core:
        if (!rescue(old, x)) return false;
        break;
      case Mode::cap:
        if (!hard(x) || x.cosine + 1e-10 < std::min(warn, old.cosine) ||
            x.growth > std::max(2.5, old.growth) || x.skew > std::max(1.25, old.skew) + 1e-10 ||
            x.fv_skew > std::max(2.75, old.fv_skew) + 1e-10)
          return false;
        break;
      case Mode::interfaceFit:
        if (!hard(x) || x.cosine + 1.e-9 < std::min(old.cosine, warn) ||
            x.native + 1.e-9 < std::min(old.native, warn) ||
            x.fv_skew > std::max(2.5, old.fv_skew) + 1.e-9 || x.growth > std::max(2.5, old.growth) + 1.e-9)
          return false;
        break;
      }
      merit += debt(old) - debt(x);
      return true;
    };
    for (int j : keep)
      if (!check(j))
        return grow(group.contains(m.faces[j].owner) ? m.faces[j].neighbour : m.faces[j].owner);
    if (col) {
      for (int j : m.cell_faces[top])
        if (!group.contains(other(j, top)) && !check(j)) return false;
      auto z = face_geometry(m.points, contact.nodes), fg = z;
      fg.centroid = fv::area_center(m, contact.nodes, z);
      auto x = metrics(contact, z, fg, slab, &merged, 1);
      double r = 0;
      for (int i : col->caps)
        r = std::max(r, values(i).growth);
      Measures blank;
      blank.weight = .051;
      blank.ratio = .015;
      blank.growth = r;
      if ((mode == Mode::cap ? (!hard(x) || x.growth > std::max(3., r)) : !safe(blank, x)) ||
          x.cosine < .85)
        return false;
      jumps += x.ratio < .125;
    }
    if (mode == Mode::base && (jumps > 0 || back_jumps > 0 || merit < 1.e-7)) return false;
    if (mode == Mode::cap && (back_jumps > 0 || merit < -.05)) return false;
    if (mode == Mode::interfaceFit && (jumps > 0 || back_jumps > 0)) return false;
    if (mode == Mode::core && merit < -1.e-7) return false;
    for (int c : group) {
      busy[c] = true;
      parent[c] = *group.begin();
      state[c] = merged;
    }
    for (int i : drop)
      skip[i] = true;
    if (col) {
      skip[common] = false;
      m.faces[common] = std::move(contact);
      state[top] = slab;
      busy[top] = true;
      g[common] = face_geometry(m.points, m.faces[common].nodes);
      st.update_face(m, common);
    }

    return true;
  }
  bool has_edge(int c, int a, int b) const {
    for (int i : m.cell_faces[c]) {
      const auto &r = m.faces[i].nodes;
      int u = r.back();
      for (int v : r) {
        if ((a == u && b == v) || (a == v && b == u)) return true;
        u = v;
      }
    }
    return false;
  }
  bool disk(const PolygonStack &s) {
    if (s.caps.size() < 3 || s.caps.size() + 2 != m.faces[s.bases.back()].nodes.size()) return false;
    std::set<Edge> rim;
    std::vector<Edge> cuts;
    std::set<int> owners;
    int top = s.cells.back();
    bool hot = false;
    for (int j : s.caps) {
      hot |= angle(j) < warn;
      owners.insert(other(j, top));
      auto &f = m.faces[j];
      int u = f.nodes.back();
      for (int v : f.nodes) {
        Edge e = f.owner == top ? Edge{u, v} : Edge{v, u};
        if (rim.erase({e.second, e.first}))
          cuts.push_back(e);
        else if (!rim.insert(e).second)
          return false;
        u = v;
      }
    }
    if ((!hot && mode == Mode::base) || rim.size() != m.faces[s.bases.back()].nodes.size()) return false;
    Ids ring;
    int u = rim.begin()->first;
    while (!rim.empty()) {
      auto i = rim.lower_bound({u, -1});
      if (i == rim.end() || i->first != u || std::find(ring.begin(), ring.end(), u) != ring.end())
        return false;
      ring.push_back(u);
      u = i->second;
      rim.erase(i);
    }
    if (u != ring.front() || cuts.size() + 1 != s.caps.size()) return false;
    // Same warpage and re-entrant edge guard as the insertion path. Only a
    // simple n-2 disk can be replaced without moving the layer perimeter.
    const auto face = face_geometry(m.points, ring);
    const auto mid = face_geometry(m.points, m.faces[s.bases.back()].nodes).centroid;
    const double h = dot(face.normal, face.centroid - mid);
    if (!(h > 0)) return false;
    for (size_t k = 0; k < ring.size(); ++k) {
      const auto x = m.points[ring[k]] - face.centroid,
                 y = m.points[ring[(k + 1) % ring.size()]] - face.centroid;
      const auto prev = m.points[ring[(k + ring.size() - 1) % ring.size()]] - face.centroid;
      if (std::abs(dot(x, face.normal)) > .39 * h ||
          !(dot(face.normal, cross(x, y)) > .75 * norm(cross(x, y))) ||
          dot(face.normal, cross(x - prev, y - x)) < -.33 * norm(x - prev) * norm(y - x))
        return false;
    }
    // Include cells touching just a diagonal; otherwise it becomes a hanging edge.
    for (auto [a, b] : cuts)
      for (int c : touching[a])
        if (c != top && has_edge(c, a, b)) owners.insert(c);
    return combine(owners, -1, &s, ring);
  }
  // Readdress the whole mesh once, including depth plans and transition IDs.
  // build_cells re-traces each column from its wall, not from stale face IDs.
  void commit() {
    Ids remap(parent.size(), -1), pt(m.points.size(), -1);
    int k = 0;
    for (int c = 0; c < int(parent.size()); ++c)
      if (parent[c] == c) remap[c] = k++;
    std::vector<Face> faces;
    std::map<int, int> layers;
    std::set<int> transitions;
    for (int c : m.transition_cells)
      transitions.insert(remap[c]);
    int removed = 0;
    for (int i = 0; i < int(m.faces.size()); ++i) {
      if (skip[i]) {
        ++removed;
        continue;
      }
      auto &f = m.faces[i];
      f.owner = remap[parent[f.owner]];
      if (f.neighbour >= 0) {
        f.neighbour = remap[parent[f.neighbour]];
        if (f.neighbour < f.owner) {
          std::swap(f.owner, f.neighbour);
          std::reverse(f.nodes.begin(), f.nodes.end());
        }
      }
      if (auto it = m.layer_depths.find(i); it != m.layer_depths.end())
        layers[int(faces.size())] = it->second;
      for (int v : f.nodes)
        pt[v] = 1;
      faces.push_back(std::move(f));
    }
    k = 0;
    for (int v = 0; v < int(pt.size()); ++v)
      if (pt[v] > 0) {
        m.points[k] = m.points[v];
        pt[v] = k++;
      }
    m.points.resize(k);
    for (auto &f : faces)
      for (int &v : f.nodes)
        v = pt[v];
    for (auto &p : m.patches)
      p.start -= removed;
    m.faces = std::move(faces);
    m.layer_depths = std::move(layers);
    m.transition_cells = std::move(transitions);
    m.boundary_lookup.clear();
    build_cells(m);
    for (auto &c : m.cells)
      if (c.type != "polyhedron") c.nodes = ordered_nodes(c);
  }
  // Gradient of cos(theta) with respect to a free vertex. The face-vector
  // term is exact for an affine triangle; the centre term is a predictor
  // only. Accept after re-integrating all cells affected by the move.
  Vec3 direction(int v, int i) const {
    const auto &f = m.faces[i];
    const auto &a = state[f.owner];
    const auto &b = state[f.neighbour];
    auto delta = b.fv - a.fv;
    double length = norm(delta);
    auto d = delta / length;
    auto n = g[i].normal;
    double z = dot(n, d);
    auto it = std::find(f.nodes.begin(), f.nodes.end(), v);
    if (it != f.nodes.end()) {
      int k = int(it - f.nodes.begin()), l = int(f.nodes.size());
      auto chord = m.points[f.nodes[(k + 1) % l]] - m.points[f.nodes[(k + l - 1) % l]];
      return cross(chord, d - n * z) / g[i].area;
    }
    auto contains = [&](int c) {
      const auto &nodes = m.cells[c].nodes;
      return std::find(nodes.begin(), nodes.end(), v) != nodes.end();
    };
    double sign = double(contains(f.neighbour)) - double(contains(f.owner));
    return (n - d * z) * sign;
  }
  // Once topology is settled, reduce the worst remaining jumps by moving
  // only interior generators. Include every overlapping owner in the star.
  using Contacts = std::map<int, std::vector<std::pair<double, double>>>;
  struct Jump {
    double peak = 1, error = 0, tail = 0;
  };
  Jump jump(int c, const Contacts &refs) const {
    Jump z;
    if (!refs.contains(c)) return z;
    const double h = std::cbrt(state[c].volume);
    for (auto [length, w] : refs.at(c)) {
      const double r = std::max(length / h, h / length);
      z.peak = std::max(z.peak, r);
      z.error += w * std::pow(std::log(r), 2);
      if (r > 2) z.tail += w;
    }
    return z;
  }
  void relax_contacts(const Contacts &refs) {
    for (int c = 0; c < int(m.cells.size()); ++c)
      for (int u : m.cells[c].nodes)
        if (!locked[u]) touching[u].push_back(c);
    for (int pass = 0; pass < 3; ++pass) {
      std::vector<std::pair<double, int>> order;
      for (auto &[c, _] : refs)
        if (core_cell(c) && jump(c, refs).peak > 3.) order.emplace_back(-jump(c, refs).peak, c);
      std::sort(order.begin(), order.end());
      int changed = 0;
      for (auto [_, c] : order)
        for (int v : m.cells[c].nodes) {
          if (jump(c, refs).peak <= 3.) break;
          if (!locked[v] && improve(v, m.cell_faces[c].front(), &refs, c)) ++changed;
        }
      if (!changed) break;
    }
  }
  bool improve(int v, int target, const Contacts *refs = nullptr, int owner = -1, bool support = false, bool spacing = false) {
    if (locked[v]) return false;
    const auto &cells = touching[v];
    Ids faces, star;
    std::vector<Moment> old;
    std::vector<FaceGeometry> orig;
    double radius = std::numeric_limits<double>::max();
    for (int c : cells) {
      old.push_back(state[c]);
      for (int i : m.cell_faces[c]) {
        star.push_back(i);
        auto &loop = m.faces[i].nodes;
        if (m.faces[i].owner != c || std::find(loop.begin(), loop.end(), v) == loop.end()) continue;
        faces.push_back(i);
        orig.push_back(g[i]);
        for (int u : loop)
          if (v != u) radius = std::min(radius, norm(m.points[v] - m.points[u]));
      }
    }
    dedup(star);
    if (faces.empty() || !(radius > 0)) return false;
    std::vector<Measures> prev;
    double floor = severe;
    for (int i : star) {
      prev.push_back(values(i));
      auto &q = prev.back();
      floor = std::min({floor, q.native, q.mass, q.cosine});
    }
    Vec3 normal = g[target].normal, Grad = refs ? m.points[v] - state[owner].mass : direction(v, target),
         start = m.points[v];
    auto score = [&]() {
      Jump z;
      if (refs)
        for (int c : cells) {
          auto x = jump(c, *refs);
          z.peak = std::max(z.peak, x.peak);
          z.error += x.error;
          z.tail += x.tail;
        }
      return z;
    };
    const auto prior = score();
    const double peak = refs ? jump(owner, *refs).peak : 0.;
    double was = angle(target);
    const double old_skew = support ? st.skew(m, target) : 0.;
    const double old_weight = spacing ? values(target).weight : 0.;
    auto refresh = [&](Vec3 x) {
      m.points[v] = x;
      for (int j : faces) {
        g[j] = face_geometry(m.points, m.faces[j].nodes);
        st.update_face(m, j);
      }
      for (int c : cells) {
        st.update_cell(m, c);
        state[c] = cell(c);
      }
    };
    // 局部长宽比保护：多轮平滑累积容易把某条边压到微米级（触发质量检查
    // aspect_ratio>1000 硬失败）。限制移动后相关单元的长宽比不得劣化到 150
    // 以上；原本已高于 150 的薄单元只允许改善或持平。
    struct CellAspect {
      double fixed_min = std::numeric_limits<double>::infinity();
      double fixed_max = 0.0;
      std::vector<int> near;  // 与 v 直接相连的单元顶点
      double allow = 1e300;
    };
    std::vector<CellAspect> aspect_guard;
    aspect_guard.reserve(cells.size());
    for (int c : cells) {
      CellAspect info;
      for (int fi : m.cell_faces[c]) {
        const auto& loop = m.faces[fi].nodes;
        for (size_t j = 0; j < loop.size(); ++j) {
          const int a = loop[j], b = loop[(j + 1) % loop.size()];
          if (a == v || b == v) {
            const int w = a == v ? b : a;
            if (w != v) info.near.push_back(w);
          } else {
            const double L = norm(m.points[a] - m.points[b]);
            info.fixed_min = std::min(info.fixed_min, L);
            info.fixed_max = std::max(info.fixed_max, L);
          }
        }
      }
      std::sort(info.near.begin(), info.near.end());
      info.near.erase(std::unique(info.near.begin(), info.near.end()), info.near.end());
      double emin = info.fixed_min, emax = info.fixed_max;
      for (int w : info.near) {
        const double L = norm(m.points[v] - m.points[w]);
        emin = std::min(emin, L);
        emax = std::max(emax, L);
      }
      const double before = emin > 0.0 ? emax / emin : 1.0;
      info.allow = before >= 150.0 ? before : 150.0;
      aspect_guard.push_back(std::move(info));
    }
    auto trial = [&](Vec3 step) {
      refresh(start + step);
      if (refs) {
        auto z = score();
        if (!(jump(owner, *refs).peak < peak - .0001 && z.peak <= prior.peak && z.error < prior.error &&
              z.tail <= prior.tail))
          return false;
      } else if (spacing) {
        if (!(values(target).weight > old_weight+1.e-6)) return false;
      } else if (support) {
        if (!(st.skew(m, target) < std::min(lim.skewness_fail - .02, old_skew - .001))) return false;
      } else if (!(angle(target) > was + 1.e-6))
        return false;
      for (size_t k = 0; k < faces.size(); ++k) {
        int i = faces[k];
        const auto &r = g[i];
        if (!(r.area > .65 * orig[k].area && dot(r.normal, orig[k].normal) > .92)) return false;
        const auto &loop = m.faces[i].nodes;
        if (loop.size() <= 3) continue;
        Vec3 p = m.points[loop.back()] - r.centroid;
        for (int u : loop) {
          auto q = m.points[u] - r.centroid;
          auto face = cross(p, q);
          if (!(dot(r.normal, face) > .15 * norm(face))) return false;
          p = q;
        }
      }
      for (size_t k = 0; k < cells.size(); ++k) {
        int c = cells[k];
        const auto &q = state[c];
        if (!(q.volume > std::max(lim.min_volume, .75 * old[k].volume) &&
              q.volume >= std::min(1.4 * lim.min_volume, old[k].volume) && q.support > lim.min_volume))
          return false;
        {
          const CellAspect& ag = aspect_guard[k];
          double emin = ag.fixed_min, emax = ag.fixed_max;
          for (int w : ag.near) {
            const double L = norm(m.points[v] - m.points[w]);
            emin = std::min(emin, L);
            emax = std::max(emax, L);
          }
          if (emin > 0.0 && emax / emin > ag.allow) return false;
        }
        for (int i : m.cell_faces[c]) {
          const auto &f = m.faces[i];
          double sign = f.owner == c ? 1. : -1.;
          auto x = g[i].centroid - q.mean;
          if (!(sign * dot(g[i].normal, x) > 0)) return false;
          Vec3 p = m.points[f.nodes.back()] - q.mean;
          for (int u : f.nodes) {
            Vec3 y = m.points[u] - q.mean;
            if (!(sign * dot(x, cross(p, y)) > 0)) return false;
            p = y;
          }
        }
      }
      double loss = 0;
      for (size_t k = 0; k < star.size(); ++k) {
        const auto z = values(star[k]);
        const auto &w = prev[k];
        if (refs) {
          if (!hard(z) || z.cosine + 1.e-10 < std::min(warn, w.cosine) ||
              z.native + 1.e-10 < std::min(warn, w.native) ||
              z.fv_skew > std::max(2.5, w.fv_skew) + 1.e-10 ||
              z.growth > std::max(2.5, w.growth) + 1.e-10 || (w.ratio >= .125 && z.ratio < .125))
            return false;
        } else if (spacing) {
          // Several free sites may share the required displacement. An
          // intermediate proposal must reduce the existing shortfall and
          // must not introduce a new one anywhere in the one-ring.
          constexpr double eps=1.e-10;
          if (!(z.weight>0 && z.weight+eps>=std::min(w.weight,lim.min_face_weight) &&
                z.ratio+eps>=std::min(w.ratio,.125) &&
                z.skew<=std::max(1.,w.skew)+eps && z.fv_skew<=std::max(2.5,w.fv_skew)+eps &&
                z.native+eps>=std::min(warn,w.native) && z.mass+eps>=std::min(warn,w.mass) &&
                z.cosine+eps>=std::min(warn,w.cosine) && z.growth<=std::max(2.5,w.growth)+eps)) return false;
        } else if (support) {
          if (!safe(w, z) || (w.ratio >= .125 && z.ratio < .125)) return false;
        } else if (mode == Mode::core) {
          // Max-min line search: an already worse face cannot deteriorate.
          const double bound =
              w.cosine < was ? w.cosine : std::min(std::max(was, w.cosine - .002), severe + .00001);
          if (!hard(z) || z.cosine + 1.e-10 < bound) return false;
        } else if (!safe(w, z, true, floor) || (w.ratio >= .125 && z.ratio < .125))
          return false;
        loss += debt(z) - debt(w);
      }
      return spacing || support || refs || mode == Mode::core || loss < -1.e-8;
    };
    const Vec3 axes[] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    std::vector<Vec3> dirs{Grad};
    if (spacing) {
      // The cap normal is frozen. Start with its exact normal projection,
      // then permit a tangential component for an oblique tetrahedron.
      Vec3 inward=normal*(m.faces[target].owner==owner ? 1. : -1.);
      dirs={inward, g[target].centroid-start};
      for (const auto& axis:axes) for (double a:{-.5,.5}) dirs.push_back(inward+axis*a);
    } else if (refs) {
      dirs.push_back(Grad * (-1.));
      for (auto d : axes) {
        dirs.push_back(d);
        dirs.push_back(d * (-1.));
      }
    } else {
      if (cap[target]) dirs.push_back(Grad - normal * dot(normal, Grad));
      Vec3 sum;
      for (int i : star)
        if (angle(i) < severe + .015) {
          auto t = direction(v, i);
          if (norm(t) > 0) sum += t * ((severe + .015 - angle(i)) / norm(t));
        }
      dirs.insert(dirs.begin(), sum);
      for (int x : {-1, 0, 1})
        for (int y : {-1, 0, 1})
          for (int z : {-1, 0, 1})
            if (x || y || z) dirs.push_back({double(x), double(y), double(z)});
      if (!cap[target])
        for (Vec3 axis : axes) {
          Vec3 q = cross(axis, Grad);
          dirs.push_back(q);
          dirs.push_back(q * (-1.));
        }
    }
    for (auto d : dirs)
      if (norm(d) > 1.e-15) {
        d = d * (radius / norm(d));
        for (double alpha : {.28, .14, .07, .035, .012, .004, .001})
          if (trial(d * alpha)) return true;
      }
    refresh(start);
    return false;
  }
  // A small triangular contact behind a cap can be orthogonal and still
  // miss its finite-volume support. Never move the layer, rim or skin.
  // Keep the same closed-star/volume, ratio, skew and angle guards as for
  // interior quality moves; only the objective is different.
  int place_first_row(const Ids& seeds) {
    for (int c=0;c<int(m.cells.size());++c)
      for (int v:m.cells[c].nodes) if (!locked[v]) touching[v].push_back(c);
    int moved=0;
    for (int i:seeds) {
      const auto& f=m.faces[i];
      const int core=layer[f.owner]?f.neighbour:f.owner;
      if (m.transition_cells.contains(core)) continue;
      for (int pass=0;pass<3 && values(i).weight<lim.min_face_weight;++pass) {
        int saved=moved;
        for (int v:m.cells[core].nodes) {
          if (values(i).weight>=lim.min_face_weight) break;
          if (!locked[v] && improve(v,i,nullptr,core,false,true)) ++moved;
        }
        if (moved==saved) break;
      }
    }
    return moved;
  }
  int repair_support() {
    Ids bad;
    for (int i = 0; i < int(m.faces.size()); ++i) {
      const auto &f = m.faces[i];
      if (f.neighbour >= 0 && !layer[f.owner] && !layer[f.neighbour] &&
          st.skew(m, i) > lim.skewness_fail) bad.push_back(i);
    }
    if (bad.empty()) return 0;
    for (int c = 0; c < int(m.cells.size()); ++c)
      for (int v : m.cells[c].nodes) if (!locked[v]) touching[v].push_back(c);
    int moved = 0;
    for (int i : bad) {
      auto &f = m.faces[i];
      Ids candidates = f.nodes;
      for (int c : {f.owner, f.neighbour})
        for (int v : m.cells[c].nodes)
          if (!locked[v] && std::find(candidates.begin(), candidates.end(), v) == candidates.end())
            candidates.push_back(v);
      for (int v : candidates) {
        if (st.skew(m, i) <= lim.skewness_fail) break;
        if (improve(v, i, nullptr, -1, true)) ++moved;
      }
    }
    return moved;
  }
  int smooth() {
    for (int c = 0; c < int(m.cells.size()); ++c)
      for (int v : m.cells[c].nodes)
        if (!locked[v]) touching[v].push_back(c);
    int moves = 0;
    for (int pass = 0; pass < (mode == Mode::core ? 8 : 10); ++pass) {
      std::vector<std::pair<double, int>> bad;
      for (int i = 0; i < int(m.faces.size()); ++i) {
        double t = angle(i);
        if (t < severe && (mode != Mode::core || critical_face(i))) bad.push_back({t, i});
      }
      std::sort(bad.begin(), bad.end());
      int initial = moves;
      for (const auto &entry : bad) {
        int i = entry.second;
        if (angle(i) >= severe) continue;
        const auto &f = m.faces[i];
        std::vector<int> ids = f.nodes;
        for (int c : {f.owner, f.neighbour})
          if (!layer[c])
            for (int u : m.cells[c].nodes)
              if (!locked[u] && std::find(ids.begin(), ids.end(), u) == ids.end()) ids.push_back(u);
        for (int v : ids) {
          if (angle(i) >= severe + (mode == Mode::core ? .001 : .01)) break;
          if (improve(v, i)) ++moves;
        }
      }
      if (initial == moves) break;
    }
    return moves;
  }
  bool run(GradingStats &stats) {
    parent.resize(m.cells.size());
    std::iota(parent.begin(), parent.end(), 0);
    busy.resize(m.cells.size());
    skip.resize(m.faces.size());
    for (int c = 0; c < int(m.cells.size()); ++c)
      for (int v : m.cells[c].nodes)
        touching[v].push_back(c);
    int shared = 0, extreme = 0;
    for (auto &[w, s] : m.polygon_stacks)
      if (disk(s)) ++shared;
    bool needs_smoothing = false;
    Ids hot;
    for (int i = 0; i < int(m.faces.size()); ++i)
      if (!skip[i]) {
        double c = angle(i);
        needs_smoothing |= c < severe;
        if (c < severe || (cap[i] && c < warn)) hot.push_back(i);
      }
    std::sort(hot.begin(), hot.end(),
              [&](int x, int y) { return std::pair{angle(x), x} < std::pair{angle(y), y}; });
    for (int i : hot) {
      if (skip[i] || angle(i) >= (cap[i] ? warn : severe)) continue;
      auto &f = m.faces[i];
      if (!cap[i] && combine({f.owner, f.neighbour}, i)) {
        ++extreme;
        continue;
      }
      bool ok = false;
      for (int c : {f.owner, f.neighbour}) {
        if (layer[c] || busy[c]) continue;
        for (int j : m.cell_faces[c]) {
          int d = other(j, c);
          if (d < 0 || d == other(i, c)) continue;
          if (combine({c, d}, i) || (!cap[i] && combine({c, d, other(i, c)}, i))) {
            ++extreme;
            ok = true;
            break;
          }
        }
        if (ok) break;
      }
      if (!ok && angle(i) < severe && !cap[i]) {
        // Include the full cyclic fan around each edge or vertex of the bad face.
        int v = f.nodes.back();
        for (int u : f.nodes) {
          std::set<int> around, across;
          for (int c : touching[u])
            if (!layer[c] && !m.transition_cells.contains(c)) {
              around.insert(c);
              if (has_edge(c, u, v)) across.insert(c);
            }
          if ((across.size() > 2 && combine(across, i)) ||
              (around.size() > 2 && around.size() <= 10 && combine(around, i))) {
            ++extreme;
            break;
          }
          v = u;
        }
      }
    }
    if (shared || extreme) {
      const auto start = m.cells.size();
      commit();
      stats.joined_columns += shared;
      stats.refitted_caps += shared;
      stats.core_cancellations += start - m.cells.size();
    }
    return needs_smoothing;
  }

  // Search bounded connected cell sets, including supporting wedges outside
  // the immediate pair. Unlike growing through one obstructing face, this
  // can find alternative unions when two sides constrain one another.
  bool connected(int i) {
    auto &f = m.faces[i];
    std::set<std::set<int>> seen;
    std::vector<std::set<int>> queue;
    auto add = [&](std::set<int> g) {
      if (seen.insert(g).second) queue.push_back(g);
    };
    for (int c : {f.owner, f.neighbour})
      if (!busy[c] && !layer[c] && !m.transition_cells.contains(c)) add({c});
    for (size_t k = 0; k < queue.size() && k < 600; k++) {
      auto group = queue[k];
      if (group.size() > 1 && combine(group, i, nullptr, {}, 4)) return true;
      if (group.size() >= 5) continue;
      for (int c : group)
        for (int j : m.cell_faces[c]) {
          int d = other(j, c);
          if (d < 0 || busy[d] || layer[d] || group.contains(d) || m.transition_cells.contains(d) ||
              m.cell_faces[d].size() > 14)
            continue;
          auto t = group;
          t.insert(d);
          add(std::move(t));
        }
    }
    return false;
  }
  bool core_cell(int c) const {
    return c >= 0 && (busy.empty() || !busy[c]) && !layer[c] && !m.transition_cells.contains(c);
  }
  // Keep every external polygon, replace only the internal partition.
  // Enumerate closed separators on the two-manifold outer shell. Search
  // small shells only, bounding both cost and added non-planarity.
  bool cut(int target, const std::set<int> &group) {
    auto src = m.faces[target];
    int a = src.owner, b = src.neighbour;
    Ids keep, drop;
    std::vector<Face> shell;
    double original = 0;
    for (int c : group) {
      if (!core_cell(c)) return false;
      original += state[c].volume;
      for (int i : m.cell_faces[c]) {
        int d = other(i, c);
        if (group.contains(d)) {
          if (c < d) drop.push_back(i);
          continue;
        }
        Face f = m.faces[i];
        if (f.owner != c) {
          std::swap(f.owner, f.neighbour);
          std::reverse(f.nodes.begin(), f.nodes.end());
        }
        keep.push_back(i);
        shell.push_back(f);
      }
    }
    const int N = int(keep.size());
    if (N < 8 || N > 16) return false;
    struct Arc {
      int u, v, l, r;
    };
    std::vector<Arc> graph;
    std::map<Edge, int> edges;
    for (int k = 0; k < N; k++) {
      auto &loop = shell[k].nodes;
      int x = loop.back();
      for (int y : loop) {
        if (!edges.emplace(Edge{x, y}, k).second) return false;
        if (auto j = edges.find({y, x}); j != edges.end()) graph.push_back({x, y, k, j->second});
        x = y;
      }
    }
    if (2 * graph.size() != edges.size()) return false;
    int baseline = 0;
    double before = 0;
    for (int i : drop) {
      before += debt(values(i));
      baseline += angle(i) < warn;
    }
    for (int i : keep) {
      before += debt(values(i));
      baseline += angle(i) < warn;
    }
    auto feasible = [&](int mask, const std::vector<Ids> &partition) {
      std::vector<Face> skins[2];
      Moment cm[2];
      for (int k = 0; k < N; ++k)
        skins[(mask >> k) & 1].push_back(shell[k]);
      for (auto &r : partition) {
        skins[0].push_back({r, a, b});
        skins[1].push_back({Ids(r.rbegin(), r.rend()), b, a});
      }
      for (int side : {0, 1}) {
        auto &skin = skins[side];
        int fail = -1;
        if (skin.size() < 6 || int(skin.size()) > budget) return false;
        if (skin.size() == 6 &&
            std::all_of(skin.begin(), skin.end(), [](auto &f) { return f.nodes.size() == 4; }))
          return false;
        if (!integrate(skin, cm[side], fail)) return false;
      }
      if (std::abs(cm[0].volume + cm[1].volume - original) > 1e-8 * original) return false;
      double after = 0;
      int high = 0;
      for (auto &ring : partition) {
        Face f{ring, a, b};
        auto z = face_geometry(m.points, ring), fg = z;
        fg.centroid = fv::area_center(m, ring, z);
        auto q = metrics(f, z, fg, cm[0], &cm[1], 0);
        if (!hard(q) || q.cosine < severe + .01 || q.native < severe || q.mass < severe || q.fv_skew > 2.5)
          return false;
        high += q.cosine < warn;
        after += debt(q);
      }
      for (int k = 0; k < N; ++k) {
        int i = keep[k];
        const auto &f = m.faces[i];
        const auto &x = cm[(mask >> k) & 1];
        bool left = group.contains(f.owner);
        auto u = metrics(f, g[i], st.faces[i], left ? x : state[f.owner],
                         f.neighbour < 0 ? nullptr : (left ? &state[f.neighbour] : &x),
                         cap[i] ? (layer[f.owner] ? 1 : -1) : 0);
        auto old = values(i);
        if (!rescue(old, u) || (cap[i] && u.growth > std::max(old.growth * 1.1, 4.))) return false;
        high += u.cosine < warn;
        after += debt(u);
      }
      if (after >= before || high > baseline + 1) return false;
      for (int c : group) {
        busy[c] = true;
        parent[c] = c == b ? b : a;
      }
      for (int i : drop)
        skip[i] = true;
      for (int k = 0; k < N; k++) {
        int i = keep[k];
        auto &f = m.faces[i];
        int id = (mask >> k) & 1 ? b : a;
        (group.contains(f.owner) ? f.owner : f.neighbour) = id;
      }
      state[a] = cm[0];
      state[b] = cm[1];
      for (int k = 0; k < int(partition.size()); k++) {
        int j = drop[k];
        skip[j] = false;
        m.faces[j] = {partition[k], a, b};
        g[j] = face_geometry(m.points, partition[k]);
        st.update_face(m, j);
      }
      return true;
    };
    for (int mask = 1; mask < (1 << (N - 1)); ++mask) {
      int side = std::popcount(unsigned(mask));
      if (std::min(side, N - side) + int(drop.size()) < 6) continue;
      int count = 0;
      std::array<Edge, 9> rim;
      for (auto &e : graph) {
        int left = mask >> e.l & 1, right = mask >> e.r & 1;
        if (left == right) continue;
        rim[count++] = left ? Edge{e.u, e.v} : Edge{e.v, e.u};
        if (count > 8) break;
      }
      if (count < 3 || count > 8) continue;
      Ids loop;
      int u = rim.front().first;
      for (int k = 0; k < count; k++) {
        if (std::find(loop.begin(), loop.end(), u) != loop.end()) break;
        int next = -1;
        for (int h = 0; h < count; h++)
          if (rim[h].first == u) {
            next = rim[h].second;
            break;
          }
        if (next < 0) break;
        loop.push_back(u);
        u = next;
      }
      if (int(loop.size()) != count || u != loop.front()) continue;
      auto f = face_geometry(m.points, loop);
      if (!(f.area > 0)) continue;
      bool simple = true;
      auto v = m.points[loop.back()] - f.centroid;
      for (int j : loop) {
        auto w = m.points[j] - f.centroid;
        auto e = cross(v, w);
        if (!(dot(e, f.normal) > .7 * norm(e))) simple = false;
        v = w;
      }
      if (simple && std::min(side, N - side) >= 5 && feasible(mask, {loop})) return true;
      if (count > 3 && count <= int(drop.size()) + 2)
        for (int b = 0; b < count; ++b) {
          std::vector<Ids> partition;
          for (int h = 1; h < count - 1; h++) {
            int x = loop[(b + h) % count], y = loop[(b + h + 1) % count];
            if (h > 1) {
              bool exists = edges.contains({loop[b], x});
              for (int c : touching[x])
                if (!group.contains(c) && has_edge(c, x, loop[b])) exists = true;
              if (exists) break;
            }
            partition.push_back({loop[b], x, y});
          }
          if (int(partition.size()) == count - 2 && feasible(mask, partition)) return true;
        }
    }
    return false;
  }
  int repartition() {
    parent.resize(m.cells.size());
    std::iota(parent.begin(), parent.end(), 0);
    busy.resize(m.cells.size());
    skip.resize(m.faces.size());
    std::vector<std::pair<double, int>> list;
    for (int i = 0; i < int(m.faces.size()); i++) {
      auto &f = m.faces[i];
      if (angle(i) < severe && core_cell(f.owner) && core_cell(f.neighbour)) list.emplace_back(angle(i), i);
    }
    if (list.empty()) return 0;
    for (int c = 0; c < int(m.cells.size()); ++c)
      for (int v : m.cells[c].nodes)
        touching[v].push_back(c);
    std::sort(list.begin(), list.end());
    int changes = 0;
    for (auto [d, i] : list) {
      auto f = m.faces[i];
      int a = f.owner, b = f.neighbour;
      if (skip[i] || !core_cell(a) || !core_cell(b) || angle(i) >= severe) continue;
      if (cut(i, {a, b})) {
        ++changes;
        continue;
      }
      std::set<int> extra;
      for (int c : {a, b})
        for (int j : m.cell_faces[c]) {
          int k = other(j, c);
          if (k != a && k != b && core_cell(k)) extra.insert(k);
        }
      for (int e : extra)
        if (cut(i, {a, b, e})) {
          ++changes;
          break;
        }
      if (!busy[a])
        for (int e : extra) {
          for (int t : extra)
            if (e < t && cut(i, {a, b, e, t})) {
              ++changes;
              break;
            }
          if (busy[a]) break;
        }
    }
    if (changes) commit();
    return changes;
  }
  bool hard(const Measures &q) const {
    return q.weight >= lim.min_face_weight && q.skew < lim.skewness_fail && q.fv_skew < lim.skewness_fail &&
           q.ratio >= lim.min_volume_ratio && q.cosine > 0 && q.native > 0 && q.mass > 0;
  }
  bool rescue(const Measures &q, const Measures &x) const {
    if (!hard(x) || x.cosine + 1.e-10 < std::min(q.cosine, severe + .003)) return false;

    return true;
  }

  int open_star() {
    parent.resize(m.cells.size());
    std::iota(parent.begin(), parent.end(), 0);
    busy.resize(m.cells.size());
    skip.resize(m.faces.size());
    std::set<int> vertex;
    for (int i = 0; i < int(m.faces.size()); ++i)
      if (angle(i) < severe && core_cell(m.faces[i].owner) && core_cell(m.faces[i].neighbour))
        for (int c : {m.faces[i].owner, m.faces[i].neighbour})
          for (int v : m.cells[c].nodes)
            if (!locked[v]) vertex.insert(v);
    std::vector<std::pair<double, int>> list;
    for (int i = 0; i < int(m.faces.size()); ++i) {
      auto &f = m.faces[i];
      if (!core_cell(f.owner) || !core_cell(f.neighbour)) continue;
      for (int v : f.nodes)
        if (vertex.contains(v)) {
          auto q = values(i);
          list.emplace_back(std::min({q.ratio, q.weight, q.cosine}), i);
          break;
        }
    }
    std::sort(list.begin(), list.end());
    int count = 0;
    for (auto [h, i] : list) {
      auto &f = m.faces[i];
      int a = f.owner, b = f.neighbour;
      if (!core_cell(a) || !core_cell(b)) continue;
      if (combine({a, b}, i, nullptr, {}, 4)) {
        ++count;
        continue;
      }
      if (h > .25) continue;
      for (int c : {a, b}) {
        for (int j : m.cell_faces[c]) {
          int d = other(j, c);
          if (d == a || d == b || !core_cell(d)) continue;
          if (combine({a, b, d}, i, nullptr, {}, 4)) {
            ++count;
            break;
          }
        }
        if (busy[c]) break;
      }
    }
    if (count) commit();
    return count;
  }

  bool critical_face(int i) const {
    const auto &f = m.faces[i];
    return core_cell(f.owner) && core_cell(f.neighbour) && angle(i) < severe;
  }
  bool residual_core() const {
    for (int i = 0; i < int(m.faces.size()); ++i)
      if (critical_face(i)) return true;
    return false;
  }
  int join_remaining() {
    parent.resize(m.cells.size());
    std::iota(parent.begin(), parent.end(), 0);
    busy.resize(m.cells.size());
    skip.resize(m.faces.size());
    std::vector<std::pair<double, int>> bad;
    for (int i = 0; i < int(m.faces.size()); ++i)
      if (critical_face(i)) bad.emplace_back(angle(i), i);
    std::sort(bad.begin(), bad.end());
    int count = 0;
    for (auto [_, i] : bad)
      if (!skip[i] && critical_face(i) && connected(i)) ++count;
    if (count) commit();
    return count;
  }
  int share_remaining(bool direct_only = false) {
    parent.resize(m.cells.size());
    std::iota(parent.begin(), parent.end(), 0);
    busy.resize(m.cells.size());
    skip.resize(m.faces.size());
    for (int c = 0; c < int(m.cells.size()); ++c)
      for (int v : m.cells[c].nodes)
        touching[v].push_back(c);
    int count = 0;
    for (const auto &[wall, stack] : m.polygon_stacks) {
      if (direct_only &&
          (stack.caps.size() < 3 || !std::all_of(stack.caps.begin(), stack.caps.end(), [&](int j) {
             return other(j, stack.cells.back()) == other(stack.caps.front(), stack.cells.back());
           })))
        continue;
      if (disk(stack)) ++count;
    }
    if (count) commit();
    return count;
  }

  // Refine a folded crest without smoothing a CAD edge across its two
  // patches. Each new generator is the SAME convex combination of the
  // other three at every level. The entire lateral perimeter stays put.
  struct Strip {
    Ids cells, levels;
    std::vector<std::array<int, 3>> rings;
    std::vector<std::array<int, 3>> sides;
    int core = -1;
  };
  Strip trace(int wall) const {
    Strip t;
    int j = wall, c = m.faces[wall].owner;
    auto w = m.faces[j].nodes;
    if (w.size() != 3) return {};
    std::array<int, 3> ring = {w[2], w[1], w[0]};
    for (int level = 0; level < m.requested_layers; ++level) {
      if (c < 0 || m.cells[c].type != "prism") return {};
      t.cells.push_back(c);
      t.levels.push_back(j);
      t.rings.push_back(ring);
      std::array<int, 3> sides{-1, -1, -1}, up{-1, -1, -1};
      int next = -1;
      for (int i : m.cell_faces[c])
        if (i != j) {
          auto &a = m.faces[i].nodes;
          if (a.size() == 3) {
            next = i;
            continue;
          }
          if (a.size() != 4) return {};
          for (int k = 0; k < 3; k++) {
            auto it = std::find(a.begin(), a.end(), ring[k]);
            if (it == a.end()) continue;
            int r = int(it - a.begin());
            for (int d : {1, 3})
              if (a[(r + d) % 4] == ring[(k + 1) % 3]) {
                sides[k] = i;
                up[k] = a[(r + 4 - d) % 4];
              }
          }
        }
      if (next < 0 || *std::min_element(sides.begin(), sides.end()) < 0) return {};
      t.sides.push_back(sides);
      ring = up;
      j = next;
      c = other(j, c);
    }
    if (c < 0 || layer[c] || m.transition_cells.contains(c) || m.cells[c].type != "polyhedron") return {};
    t.core = c;
    t.rings.push_back(ring);
    t.levels.push_back(j);
    return t;
  }
  using Swap = std::map<int, std::vector<Face>>;
  bool split(const Strip &t, int idx, double h, double bias, Swap &edits, int a, int first) {
    const int N = int(t.cells.size());
    for (int k = 0; k <= N; k++) {
      auto r = t.rings[k];
      auto x = m.points[r[idx]], y = m.points[r[(idx + 1) % 3]], z = m.points[r[(idx + 2) % 3]];
      m.points.push_back(x * ((1 - h) * .5 + bias) + y * ((1 - h) * .5 - bias) + z * h);
    }
    auto id = [&](int k, int l) { return k == N ? t.core : l == 0 ? t.cells[k] : first + 2 * k + l - 1; };
    for (int k = 0; k <= N; k++)
      for (int l = 0; l < 3; l++) {
        int b = (l + 1) % 3, x = t.rings[k][l], y = t.rings[k][b];
        if (k == 0)
          edits[t.levels[k]].push_back({{y, x, a + k}, id(k, l), -1});
        else
          edits[t.levels[k]].push_back({{x, y, a + k}, id(k - 1, l), id(k, l)});
        if (k == N) continue;
        int j = t.sides[k][l], u = t.rings[k + 1][l], v = t.rings[k + 1][b];
        std::array<Vec3, 6> pts{m.points[x], m.points[y], m.points[a + k],
                                m.points[u], m.points[v], m.points[a + k + 1]};
        if (!(prism_scaled_jacobian(pts) > .035)) return false;
        Face f = edits.contains(j) ? edits[j][0] : m.faces[j];
        (f.owner == t.cells[k] ? f.owner : f.neighbour) = id(k, l);
        edits[j] = {f};
        edits[-1].push_back({{y, a + k, a + k + 1, v}, id(k, l), id(k, b)});
      }
    return true;
  }
  bool valid_seam(const Swap &edits, const std::set<int> &affected) const {
    std::map<int, std::vector<Face>> skins;
    std::map<int, Moment> updated;
    for (int c : affected)
      if (c < int(state.size()))
        for (int j : m.cell_faces[c])
          if (!edits.contains(j)) {
            Face f = m.faces[j];
            if (f.owner != c) {
              std::swap(f.owner, f.neighbour);
              std::reverse(f.nodes.begin(), f.nodes.end());
            }
            skins[c].push_back(std::move(f));
          }
    for (auto &[j, fs] : edits)
      for (auto &f : fs) {
        if (affected.contains(f.owner)) skins[f.owner].push_back(f);
        if (affected.contains(f.neighbour))
          skins[f.neighbour].push_back({Ids(f.nodes.rbegin(), f.nodes.rend()), f.neighbour, f.owner});
      }
    for (int c : affected) {
      int fail = -1;
      if (int(skins[c].size()) > budget || !integrate(skins[c], updated[c], fail)) return false;
    }
    for (auto &[c, fs] : skins)
      for (auto &f : fs) {
        auto &a = updated[c];
        auto r = face_geometry(m.points, f.nodes), u = r;
        u.centroid = fv::area_center(m, f.nodes, r);
        int d = f.neighbour;
        auto b = d < 0 ? nullptr : (affected.contains(d) ? &updated[d] : &state[d]);
        auto v = metrics(f, r, u, a, b, 0);

        if (c >= int(layer.size()) && v.cosine < .24) return false;
        if (!(v.cosine > severe)) {
          if (c >= int(state.size()) || d < 0 || d >= int(state.size())) return false;
          if (affected.contains(d) && layer[c] && layer[d]) return false;
          bool unchanged = false;
          for (int j : m.cell_faces[c])
            if (other(j, c) == d) {
              auto u = m.faces[j].nodes, w = f.nodes;
              dedup(u);
              dedup(w);
              if (u == w && v.cosine >= values(j).cosine - 1.e-4) unchanged = true;
            }
          if (!unchanged) return false;
        }
        if (!(v.native > .08 && v.mass > 0 && v.weight >= lim.min_face_weight &&
              v.ratio >= lim.min_volume_ratio && v.fv_skew < 3.98 && v.skew < lim.skewness_fail))
          return false;
      }
    return true;
  }
  void apply_seam(Swap &changes) {
    std::vector<Face> out;
    std::map<int, int> depth;
    auto add = [&](Face f) {
      if (f.neighbour >= 0 && f.owner > f.neighbour) {
        std::reverse(f.nodes.begin(), f.nodes.end());
        std::swap(f.owner, f.neighbour);
      }
      out.push_back(std::move(f));
    };
    auto use = [&](int j) {
      auto emit = [&](Face &f) {
        if (m.layer_depths.contains(j)) depth[int(out.size())] = m.layer_depths.at(j);
        add(std::move(f));
      };
      if (changes.contains(j))
        for (auto &f : changes.at(j))
          emit(f);
      else
        emit(m.faces[j]);
    };
    out.reserve(m.faces.size() + changes.size() * 2);
    for (int i = 0; i < m.patches.front().start; ++i)
      use(i);
    for (auto &f : changes.at(-1))
      add(std::move(f));
    for (auto &patch : m.patches) {
      int start = patch.start;
      patch.start = int(out.size());
      for (int j = start; j < start + patch.count; j++)
        use(j);
      patch.count = int(out.size()) - patch.start;
    }
    m.layer_depths = std::move(depth);
    m.faces = std::move(out);
    m.boundary_lookup.clear();
    build_cells(m);
    for (auto &c : m.cells)
      if (c.type != "polyhedron") c.nodes = ordered_nodes(c);
  }
  int fold() {
    if (m.layer_depths.empty() || m.requested_layers < 1 || m.patches.empty()) return 0;
    std::map<int, int> walls;
    Ids bad;
    for (int j = 0; j < int(m.faces.size()); ++j) {
      auto &f = m.faces[j];
      if (f.neighbour >= 0 && f.nodes.size() == 4 && m.cells[f.owner].type == "prism" &&
          m.cells[f.neighbour].type == "prism" && (st.skew(m, j) > lim.skewness_fail || values(j).cosine < severe)) {
        bad.push_back(j);
        walls[f.owner] = walls[f.neighbour] = -1;
      }
    }
    if (bad.empty()) return 0;
    for (auto [w, d] : m.layer_depths)
      if (d == m.requested_layers && m.faces[w].nodes.size() == 3) {
        auto col = trace(w);
        for (int c : col.cells)
          if (walls.contains(c)) walls[c] = w;
      }
    int total = 0, next = int(m.cells.size());
    Swap all;
    std::set<int> used, reserved;
    for (int j : bad) {
      auto &f = m.faces[j];
      int w = walls.at(f.owner), v = walls.at(f.neighbour);
      if (w < 0 || v < 0 || used.contains(w) || used.contains(v)) continue;
      auto x = trace(w), y = trace(v);
      if (used.contains(-1 - x.core) || used.contains(-1 - y.core)) {
        continue;
      }
      auto edge = [&](const Strip &s) {
        for (auto &r : s.sides)
          for (int l = 0; l < 3; l++)
            if (r[l] == j) return l;
        return -1;
      };
      int i = edge(x), l = edge(y);
      if (i < 0 || l < 0) continue;
      auto orig = m.points.size();
      int N = m.requested_layers;
      auto test = [&](int mode, double h, double bias) {
        m.points.resize(orig);
        int start = next;
        Swap edits;
        std::set<int> cells;
        auto ref = [&](const Strip &a, int index, double b) {
          cells.insert(a.core);
          cells.insert(a.cells.begin(), a.cells.end());
          if (!split(a, index, h, b, edits, int(m.points.size()), start)) return false;
          for (int k = 0; k < 2 * N; k++)
            cells.insert(start++);
          return true;
        };
        if ((mode & 1) && !ref(x, i, bias)) return false;
        if ((mode & 2) && !ref(y, l, -bias)) return false;
        for (int c : cells)
          if (c < int(m.cells.size()))
            for (int k : m.cell_faces[c])
              if (reserved.contains(other(k, c))) return false;
        if (!valid_seam(edits, cells)) return false;
        reserved.insert(cells.begin(), cells.end());
        for (auto &[id, fs] : edits) {
          if (id != -1 && all.contains(id)) {
            if (fs.size() != 1 || all[id].size() != 1) throw std::runtime_error("overlap");
            auto &other = all[id][0];
            if (fs[0].owner != m.faces[id].owner) other.owner = fs[0].owner;
            if (fs[0].neighbour != m.faces[id].neighbour) other.neighbour = fs[0].neighbour;
          } else
            for (auto &f : fs)
              all[id].push_back(std::move(f));
        }

        next = start;
        used.insert(w);
        used.insert(v);
        used.insert(-1 - x.core);
        used.insert(-1 - y.core);
        total += (mode == 3 ? 2 : 1);
        return true;
      };
      bool ok = false;
      for (int mode : {1, 2, 3}) {
        for (double h : {.45, .35, 1. / 3, .32, .375, .4, .55, .25, .65, .18}) {
          for (double b : {0., .025, -.025, .05, -.05, .1, -.1, .15, -.15})
            if (test(mode, h, b)) {
              ok = true;
              break;
            }
          if (ok) break;
        }
        if (ok) break;
      }
      if (!ok) {
        m.points.resize(orig);
      }
    }
    if (total) apply_seam(all);
    return total;
  }

  // One side of an alternating non-conformal interface fit. All overlaps
  // of every participating cell enter the log-size objective, even when
  // several distinct faces of that cell belong to the same patch.
  bool fit(const Contacts &refs) {
    parent.resize(m.cells.size());
    std::iota(parent.begin(), parent.end(), 0);
    busy.resize(m.cells.size());
    skip.resize(m.faces.size());
    std::vector<std::pair<double, int>> priority;
    for (auto &[c, list] : refs) {
      double peak = 0;
      for (auto [h, w] : list)
        peak = std::max(peak, h / std::cbrt(state[c].volume));
      if (peak > 1.45) priority.emplace_back(-peak, c);
    }
    std::sort(priority.begin(), priority.end());
    int count = 0;
    for (auto [peak, c] : priority) {
      if (!core_cell(c)) continue;
      std::vector<std::pair<double, std::set<int>>> trials;
      auto offer = [&](const std::set<int> &cells) {
        double V = 0;
        for (int i : cells)
          V += state[i].volume;
        double h = std::cbrt(V);
        double before = 0, after = 0, oldMax = 0, newMax = 0, oldArea = 0, newArea = 0;
        for (int i : cells)
          if (refs.contains(i))
            for (auto [h2, w] : refs.at(i)) {
              double a = std::abs(std::log(std::cbrt(state[i].volume) / h2)),
                     b = std::abs(std::log(h / h2));
              before += w * a * a;
              after += w * b * b;
              oldMax = std::max(oldMax, a);
              newMax = std::max(newMax, b);
              if (a > std::log(2.)) oldArea += w;
              if (b > std::log(2.)) newArea += w;
            }
        if (after < .96 * before && newMax < oldMax && newArea <= oldArea)
          trials.push_back({after / before + .2 * newMax, cells});
      };
      auto try_best = [&]() {
        std::sort(trials.begin(), trials.end());
        for (auto &trial : trials)
          if (combine(trial.second, -2, nullptr, {}, 4)) return true;
        return false;
      };
      std::set<int> near;
      for (int j : m.cell_faces[c]) {
        int k = other(j, c);
        if (core_cell(k) && near.insert(k).second) offer({k, c});
      }
      if (try_best()) {
        ++count;
        continue;
      }
      if (peak > -1.8) continue;
      trials.clear();
      for (int k : near)
        for (int j : m.cell_faces[k]) {
          int d = other(j, k);
          if (d != c && core_cell(d)) offer({c, k, d});
        }
      if (try_best()) ++count;
    }
    if (count) commit();
    return count != 0;
  }
  // Remove tiny isolated fragments in the local interface neighbourhood,
  // without absorbing any of the interface owners into an interior union.
  bool slivers(const Contacts &refs) {
    parent.resize(m.cells.size());
    std::iota(parent.begin(), parent.end(), 0);
    busy.resize(m.cells.size());
    skip.resize(m.faces.size());
    std::set<int> band;
    for (auto &[c, _] : refs)
      band.insert(c);
    for (int r = 0; r < 3; ++r) {
      auto old = band;
      for (int c : old)
        for (int j : m.cell_faces[c]) {
          int k = other(j, c);
          if (core_cell(k)) band.insert(k);
        }
    }
    std::vector<std::pair<double, int>> order;
    for (int c : band)
      if (!refs.contains(c) && state[c].volume < 4 * lim.min_volume) order.emplace_back(state[c].volume, c);
    std::sort(order.begin(), order.end());
    int count = 0;
    for (auto [_, c] : order)
      if (core_cell(c)) {
        std::vector<std::pair<double, int>> adjacent;
        for (int j : m.cell_faces[c]) {
          int k = other(j, c);
          if (core_cell(k) && !refs.contains(k)) adjacent.emplace_back(-g[j].area, k);
        }
        std::sort(adjacent.begin(), adjacent.end());
        for (auto [area, k] : adjacent) {
          if (combine({c, k}, -2, nullptr, {}, 4)) {
            ++count;
            break;
          }
        }
      }
    if (count) commit();
    return count != 0;
  }
};
} // namespace
// A re-imported, triangulated lid may have a boundary neighbour. The
// unrestricted roof insertion rejects boundary cavities, but disk() can
// rejoin the original single-owner shell without editing any exterior face.
std::size_t restore_shared_lids(PolyMesh &mesh, int max_faces) {
  if (mesh.polygon_stacks.empty() || max_faces < 6) return 0;
  return JointCavity(mesh, max_faces, JointCavity::Mode::cap).share_remaining(true);
}
int place_first_row(PolyMesh& m,int max_faces) {
  Ids seeds;
  const double threshold=Criteria{}.min_face_weight;
  auto mean=[&](int c){Vec3 x;for(int v:m.cells[c].nodes)x+=m.points[v];return x/m.cells[c].nodes.size();};
  for (int i=0;i<int(m.faces.size());++i) {
    const auto& f=m.faces[i];
    if (f.neighbour<0 || f.nodes.size()!=3 || m.is_layer(f.owner)==m.is_layer(f.neighbour)) continue;
    const auto g=face_geometry(m.points,f.nodes);
    const double a=dot(g.normal,g.centroid-mean(f.owner)),b=dot(g.normal,mean(f.neighbour)-g.centroid);
    if (a>0 && b>0 && std::min(a,b)<threshold*(a+b)) seeds.push_back(i);
  }
  return seeds.empty()?0:JointCavity(m,max_faces).place_first_row(seeds);
}

void improve_joint_core(PolyMesh &m, int max_faces, GradingStats &stats) {
  // Drop the old stencil before rebuilding it on the compacted addressing.
  const bool smooth = JointCavity(m, max_faces).run(stats);
  if (smooth) stats.angular_moves += JointCavity(m, max_faces).smooth();
  using Mode = JointCavity::Mode;
  if (smooth && JointCavity(m, max_faces).residual_core()) {
    auto start = m.cells.size();
    order_internal_faces(m);
    for (int pass = 0; pass < 7; ++pass) {
      auto change = pass % 2 ? JointCavity(m, max_faces, Mode::core).open_star()
                             : JointCavity(m, max_faces, Mode::core).repartition();
      if (pass % 2 == 0) stats.repartitions += change;
      auto joins = JointCavity(m, max_faces, Mode::core).join_remaining();
      auto moves = JointCavity(m, max_faces, Mode::core).smooth();
      stats.angular_moves += moves;
      if ((!change && !joins && !moves) || !JointCavity(m, max_faces).residual_core()) break;
    }
    stats.core_cancellations += start - m.cells.size();
  }
  if (!m.polygon_stacks.empty()) {
    auto start = m.cells.size();
    auto shared = JointCavity(m, max_faces, Mode::cap).share_remaining();
    stats.joined_columns += shared;
    stats.refitted_caps += shared;
    stats.core_cancellations += start - m.cells.size();
    start = m.cells.size();
    stats.adaptive_caps = rebuild_layer_caps(m, max_faces, true);
    stats.refitted_caps += stats.adaptive_caps;
    stats.cap_inserts += m.cells.size() - start;
  }
  if (!m.polygon_stacks.empty()) stats.angular_moves += JointCavity(m, max_faces).repair_support();
  if (!m.layer_depths.empty())
    for (int pass = 0; pass < 3; ++pass) {
      int changed = JointCavity(m, max_faces).fold();
      if (!changed) break;
      stats.crest_splits += changed;
    }
}

std::size_t match_boundary_sizes(PolyMesh &mesh, int max_faces, const std::vector<SizeContact> &targets) {
  if (targets.empty() || mesh.patches.empty() || max_faces < 6)
    throw std::invalid_argument("Invalid size fit input");
  const auto start = mesh.cells.size();
  const int prefix = mesh.patches.front().start;
  auto refs = [&]() {
    JointCavity::Contacts r;
    for (auto [id, length, weight] : targets) {
      if (id < prefix || id - prefix >= int(mesh.faces.size()) - mesh.patches.front().start ||
          !(length > 0 && weight > 0 && std::isfinite(length) && std::isfinite(weight)))
        throw std::invalid_argument("Invalid interface overlap");
      auto &f = mesh.faces[mesh.patches.front().start + (id - prefix)];
      if (f.neighbour >= 0) throw std::invalid_argument("Expected a boundary face");
      r[f.owner].emplace_back(length, weight);
    }
    return r;
  };
  for (int i = 0; i < 3; ++i)
    if (!JointCavity(mesh, max_faces, JointCavity::Mode::interfaceFit).fit(refs())) break;
  JointCavity(mesh, max_faces, JointCavity::Mode::interfaceFit).slivers(refs());
  JointCavity(mesh, max_faces, JointCavity::Mode::interfaceFit).relax_contacts(refs());
  order_internal_faces(mesh);
  build_cells(mesh);
  return start - mesh.cells.size();
}
} // namespace meshflow
