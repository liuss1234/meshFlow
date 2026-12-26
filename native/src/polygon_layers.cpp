#include "fv_stencil.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <set>

#include "layer_dual.hpp"
#include "meshflow/checks.hpp"
#include "ordered_nodes.hpp"
#include "volume_moments.hpp"

namespace meshflow {
namespace {
using Loop = std::vector<int>;
using Edge = std::pair<int, int>;
struct Column {
  Loop cells, bases;
  int cap = -1;
};
struct Mass {
  Vec3 mean, center;
  double volume = 0;
};
struct Slice {
  Loop ring;
  Mass mass;
};

// Assemble the boundary of a connected disk by cancelling reverse half edges.
// The orientation is that of the constituent triangles (out of this layer).
Loop outline(const PolyMesh& m, const std::vector<Column>& cols, const Loop& ids, int k) {
  std::set<Edge> edges;
  for (int i : ids) {
    const bool top = k == int(cols[i].cells.size());
    const auto& f = m.faces[top ? cols[i].cap : cols[i].bases[k]];
    for (int t = 0; t < 3; ++t) {
      int u = f.nodes[t], v = f.nodes[(t + 1) % 3];
      if (f.owner != (top ? cols[i].cells.back() : cols[i].cells[k])) std::swap(u, v);
      if (!edges.erase({v, u}) && !edges.emplace(u, v).second) return {};
    }
  }
  if (edges.size() < 5 || edges.size() > 8 ||
      (edges.size() != ids.size() && edges.size() != ids.size() + 2))
    return {};
  Loop ring;
  int start = edges.begin()->first, v = start;
  while (!edges.empty()) {
    auto it = edges.lower_bound({v, -1});
    if (it == edges.end() || it->first != v || std::find(ring.begin(), ring.end(), v) != ring.end())
      return {};
    ring.push_back(v);
    v = it->second;
    edges.erase(it);
  }
  if (v != start) return {};
  return ring;
}

class WallPacking {
  PolyMesh& m;
  const int depth, max_faces;
  // Below the 65 degree warning for both centre conventions. Retain the
  // previous, less restrictive gate only on a fallback split interface.
  static constexpr double aligned_cos = .423;
  std::vector<Column> cols;
  std::vector<Mass> mass;
  std::vector<int> parent;
  std::vector<bool> removed;
  const Criteria lim;
  int other(int f, int c) const {
    const auto& a = m.faces[f];
    return a.owner == c ? a.neighbour : a.owner;
  }
  bool valid_face(const FaceGeometry& g, const Mass& a, const Mass& b,
                  double min_cos = .285) const {
    if (std::min(a.volume, b.volume) < lim.min_volume_ratio * std::max(a.volume, b.volume))
      return false;
    auto ok = [&](Vec3 x, Vec3 y) {
      const auto r = g.centroid - x, d = y - x;
      const double h = dot(g.normal, d), L = norm(d);
      if (!(h > min_cos * L)) return false;
      const double t = dot(g.normal, r) / h;
      return std::min(t, 1 - t) > lim.min_face_weight + .001 &&
             norm(r - d * t) < .87 * lim.skewness_fail * L;
    };
    return ok(a.mean, b.mean) && ok(a.center, b.center);
  }
  const Mass& neighbour(int c) {
    auto& a = mass[c];
    if (a.volume > 0) return a;
    for (int v : m.cells[c].nodes) a.mean += m.points[v];
    a.mean = a.mean / m.cells[c].nodes.size();
    a.center = volume_center(m, c, a.mean);
    for (int i : m.cell_faces[c]) {
      const auto& f = m.faces[i];
      auto g = face_geometry(m.points, f.nodes);
      a.volume += (f.owner == c ? 1 : -1) * dot(g.normal, g.centroid - a.mean) * g.area / 3.;
    }
    return a;
  }
  FaceGeometry outside(int j, int c) const {
    const auto& f = m.faces[j];
    auto g = face_geometry(m.points, f.nodes);
    if (f.owner != c) g.normal = g.normal * (-1.);
    return g;
  }
  // Re-integrate the actual candidate, including the split top. An average
  // of the old cell centres would not account for curved merged wall faces.
  bool integrate(const std::vector<std::pair<const Loop*, bool>>& skin, Mass& a) const {
    Loop vertices;
    for (auto [loop, rev] : skin)
      for (int v : *loop) vertices.push_back(v);
    std::sort(vertices.begin(), vertices.end());
    vertices.erase(std::unique(vertices.begin(), vertices.end()), vertices.end());
    for (int v : vertices) a.mean += m.points[v];
    a.mean = a.mean / vertices.size();
    for (auto [loop, reverse] : skin) {
      auto g = face_geometry(m.points, *loop);
      const auto x = g.centroid - a.mean;
      const double sign = reverse ? -1. : 1.;
      if (!(dot(g.normal, x) * sign > 1e-6 * norm(x))) return false;
      for (std::size_t j = 0; j < loop->size(); ++j) {
        const auto y = m.points[(*loop)[j]] - a.mean,
                   z = m.points[(*loop)[(j + 1) % loop->size()]] - a.mean;
        if (loop->size() > 3) {
          const auto facet = cross(y - x, z - x);
          if (!(dot(facet, g.normal) > lim.min_twist * norm(facet))) return false;
        }
        const double v = sign * dot(x, cross(y, z));
        if (!(v > 0)) return false;
        a.volume += v;
        a.center += (x + y + z) * v;
      }
    }
    if (!(a.volume > 0)) return false;
    a.center = a.mean + a.center / (4. * a.volume);
    a.volume /= 6.;
    return a.volume >= lim.min_volume;
  }
  // Only original top vertices can seed a fan or a diagonal. During the
  // pass cell_faces is kept current for donors; new core cells only need
  // their accepted moments. Renumber once, after processing every patch.
  std::vector<Loop> incidence;
  std::vector<Face> inserts;
  using Edits = std::map<int, std::vector<Loop>>;
  // An open strip has no interior vertex. Lift the midpoints of its
  // diagonals into the core and retriangulate their entire edge stars.
  bool ridge(const Loop& caps, const Loop& discard, const Loop& ring, Edits& changes,
             std::vector<Vec3>& origins) {
    std::set<Edge> boundary;
    for (size_t i = 0; i < ring.size(); i++)
      boundary.insert(std::minmax(ring[i], ring[(i + 1) % ring.size()]));
    std::map<Edge, int> mids;
    for (int f : caps) {
      const auto& t = m.faces[f].nodes;
      int mid[3] = {-1, -1, -1}, count = 0, first = 0;
      for (int i = 0; i < 3; ++i) {
        Edge e = std::minmax(t[i], t[(i + 1) % 3]);
        if (boundary.contains(e)) continue;
        auto [it, fresh] = mids.emplace(e, int(m.points.size() + origins.size()));
        if (fresh) origins.push_back((m.points[e.first] + m.points[e.second]) * .5);
        mid[i] = it->second;
        first = i;
        count++;
      }
      if (!count) return false;
      if (count == 2)
        while (mid[first] < 0 || mid[(first + 1) % 3] < 0) first = (first + 1) % 3;
      int u = t[first], v = t[(first + 1) % 3], w = t[(first + 2) % 3];
      int x = mid[first], y = mid[(first + 1) % 3], z = mid[(first + 2) % 3];
      if (count == 1)
        changes[f] = {{u, x, w}, {x, v, w}};
      else if (count == 2)
        changes[f] = {{u, x, w}, {x, v, y}, {x, y, w}};
      else
        changes[f] = {{u, x, z}, {v, y, x}, {w, z, y}, {x, y, z}};
    }
    if (mids.size() + 1 != caps.size()) return false;
    for (auto [e, mid] : mids) {
      auto [u, v] = e;
      std::set<int> seen;
      for (int c : incidence[u])
        for (int j : m.cell_faces[c]) {
          if (!seen.insert(j).second || std::find(caps.begin(), caps.end(), j) != caps.end() ||
              std::find(discard.begin(), discard.end(), j) != discard.end())
            continue;
          auto& f = m.faces[j];
          auto& t = f.nodes;
          int n = int(t.size());
          for (int k = 0; k < n; k++)
            if ((t[k] == u && t[(k + 1) % n] == v) || (t[k] == v && t[(k + 1) % n] == u)) {
              if (f.neighbour < 0 || changes.contains(j)) return false;
              for (int l = 1; l < n; l++)
                changes[j].push_back({mid, t[(k + l) % n], t[(k + l + 1) % n]});
            }
        }
    }
    return true;
  }
  // Local transition-cell insertion (cf. Owen & Saigal, 2001,
  // doi:10.1016/S0045-7825(00)00330-3). Here the base is an n-gon, not
  // a quad. Replace the split interface by one face; its old triangles
  // become the inclined roof of a new core polyhedron. Neither the wall
  // nor its layer heights are moved. A failed trial restores all points.
  bool fit(const Loop& ids, std::vector<Slice>& rows, const Loop& skin_faces) {
    auto& layer = rows.back();
    const int base_cell = cols[ids.front()].cells.back();
    auto cap = outline(m, cols, ids, depth);
    if (cap.size() != layer.ring.size()) return false;
    const auto plane = face_geometry(m.points, cap);
    const auto normal = plane.normal;
    const double h = dot(normal, plane.centroid - face_geometry(m.points, layer.ring).centroid);
    if (!(h > 0)) return false;
    for (int v : cap)
      if (std::abs(dot(m.points[v] - plane.centroid, normal)) > .39 * h) return false;
    Loop faces;
    for (int i : ids) faces.push_back(cols[i].cap);
    Edits edits;
    std::vector<Vec3> origins;
    const int np = int(m.points.size());
    int apex = -1;
    Vec3 saved;
    Loop affected;
    if (ids.size() == cap.size()) {
      for (int j : faces) {
        int v = -1;
        for (int u : m.faces[j].nodes)
          if (std::find(cap.begin(), cap.end(), u) == cap.end()) v = u;
        if (v < 0 || (apex >= 0 && apex != v)) return false;
        apex = v;
      }
      saved = m.points[apex];
      for (int c : incidence[apex])
        if (!std::any_of(ids.begin(), ids.end(), [&](int i) { return c == cols[i].cells.back(); }))
          affected.push_back(c);
    } else {
      if (!ridge(faces, skin_faces, cap, edits, origins)) return false;
      for (int i : ids) affected.push_back(other(cols[i].cap, cols[i].cells.back()));
      for (auto& [j, _] : edits)
        if (std::find(faces.begin(), faces.end(), j) == faces.end()) {
          affected.push_back(m.faces[j].owner);
          affected.push_back(m.faces[j].neighbour);
        }
      std::sort(affected.begin(), affected.end());
      affected.erase(std::unique(affected.begin(), affected.end()), affected.end());
    }
    using Skin = std::vector<std::pair<const Loop*, bool>>;
    Skin slab{{&layer.ring, false}, {&cap, false}};
    std::vector<std::pair<int, int>> sides;
    for (int i : ids) {
      int c = cols[i].cells.back();
      for (int j : m.cell_faces[c])
        if (m.faces[j].nodes.size() == 4 &&
            std::find(skin_faces.begin(), skin_faces.end(), j) == skin_faces.end()) {
          slab.emplace_back(&m.faces[j].nodes, m.faces[j].owner != c);
          sides.emplace_back(j, c);
        }
    }
    Mass top;
    if (!integrate(slab, top) ||
        !valid_face(face_geometry(m.points, layer.ring), top, rows[depth - 2].mass))
      return false;
    for (auto [j, c] : sides)
      if (!valid_face(outside(j, c), top, neighbour(other(j, c)), aligned_cos)) return false;
    for (int c : affected) {
      if (c < 0 || c >= int(m.cells.size())) return false;
      if (m.cells[c].type != "polyhedron" || m.transition_cells.contains(c)) return false;
      neighbour(c);
      for (int j : m.cell_faces[c]) {
        if (m.faces[j].neighbour < 0) return false;
        int d = other(j, c);
        neighbour(d);
      }
    }
    if (affected.empty()) return false;
    std::vector<Mass> trial(affected.size());
    auto append = [&](Skin& skin, int j, int c) {
      auto& f = m.faces[j];
      if (!edits.contains(j))
        skin.emplace_back(&f.nodes, f.owner != c);
      else
        for (const auto& l : edits.at(j)) skin.emplace_back(&l, f.owner != c);
    };
    Skin roof{{&cap, true}};
    for (int i : ids) append(roof, cols[i].cap, cols[i].cells.back());
    std::vector<Skin> skins(affected.size());
    if (int(roof.size()) > max_faces) return false;
    // Record the other side of every tentative face once. Two donors can
    // share a moving face, so compare two trial centres, not one stale one.
    Mass collar;
    std::vector<std::vector<const Mass*>> opposite(affected.size());
    for (size_t i = 0; i < affected.size(); i++) {
      int c = affected[i];
      for (int j : m.cell_faces[c]) {
        append(skins[i], j, c);
        int d = other(j, c);
        auto it = std::find(affected.begin(), affected.end(), d);
        const Mass* far = it == affected.end() ? &mass[d] : &trial[it - affected.begin()];
        if (std::find(faces.begin(), faces.end(), j) != faces.end()) far = &collar;
        opposite[i].resize(skins[i].size(), far);
      }
      if (int(skins[i].size()) > max_faces && skins[i].size() > m.cell_faces[c].size())
        return false;
    }
    if (apex < 0)
      m.points.resize(np + origins.size());
    else
      origins.push_back(plane.centroid +
                        (saved - plane.centroid - normal * dot(saved - plane.centroid, normal)) *
                            .15);
    // In a straight pyramid the volume centre is H/4 above its base;
    // H=2.5h targets a 1.25 normal-distance ratio to the h/2 last layer.
    // Backtrack in the available core; inset only the inserted ridge.
    for (double inset : {.38, 0.}) {
      if (apex >= 0 && inset > 0) continue;
      for (double scale : {2.5, 2., 1.6, 1.3, 1., .8, .6}) {
        for (size_t k = 0; k < origins.size(); ++k)
          m.points[apex >= 0 ? apex : np + k] =
              origins[k] + (plane.centroid - origins[k]) * inset + normal * (scale * h);
        collar = {};
        if (!integrate(roof, collar) || !valid_face(plane, top, collar, .85)) continue;
        bool ok = true;
        for (size_t i = 0; i < affected.size(); i++) {
          trial[i] = {};
          if (!integrate(skins[i], trial[i]) || trial[i].volume < .30 * mass[affected[i]].volume ||
              trial[i].volume < lim.min_volume) {
            ok = false;
            break;
          }
        }
        if (!ok) continue;
        for (size_t i = 0; i < affected.size() && ok; ++i) {
          for (size_t k = 0; k < skins[i].size(); ++k) {
            auto [l, reverse] = skins[i][k];
            auto g = face_geometry(m.points, *l);
            if (reverse) g.normal = g.normal * (-1.);
            if (!valid_face(g, trial[i], *opposite[i][k], aligned_cos)) {
              ok = false;
              break;
            }
          }
        }
        if (!ok) continue;
        // A tall roof of triangles against one donor is still only one
        // neighbour. Backtrack before committing a rank-deficient collar.
        fv::DirectionRank span;
        span.add(top.center-collar.center);
        for (int i:ids) {
          const int donor=other(cols[i].cap,cols[i].cells.back());
          auto it=std::find(affected.begin(),affected.end(),donor);
          if (it!=affected.end()) span.add(trial[it-affected.begin()].center-collar.center);
        }
        if (span.rank<3) continue;
        int newcell = int(parent.size());
        parent.push_back(newcell);
        mass.push_back(collar);
        for (int i = 0; i < int(affected.size()); i++) mass[affected[i]] = trial[i];
        for (int i : ids) {
          auto& f = m.faces[cols[i].cap];
          int c = cols[i].cells.back();
          if (f.owner == c)
            f.owner = newcell;
          else
            f.neighbour = newcell;
        }
        for (auto& [j, parts] : edits) {
          auto& f = m.faces[j];
          int a = f.owner, b = f.neighbour;
          f.nodes = std::move(parts.front());
          for (size_t k = 1; k < parts.size(); ++k) {
            int next = int(m.faces.size());
            m.faces.push_back({std::move(parts[k]), a, b});
            removed.push_back(false);
            if (a != newcell) m.cell_faces[a].push_back(next);
            if (b != newcell) m.cell_faces[b].push_back(next);
          }
        }
        layer.mass = top;
        inserts.push_back({std::move(cap), base_cell, newcell});
        return true;
      }
    }
    if (apex >= 0)
      m.points[apex] = saved;
    else
      m.points.resize(np);
    return false;
  }
  bool merge(const Loop& ids, bool require_fit) {
    if (ids.size() < 3 || ids.size() > 8) return false;
    for (int i : ids)
      if (removed[cols[i].bases.front()] || parent[cols[i].cells[0]] != cols[i].cells[0])
        return false;
    std::vector<Slice> rows(depth);
    for (int k = 0; k < depth; k++) {
      auto& loop = rows[k].ring;
      loop = outline(m, cols, ids, k);
      if (loop.empty()) return false;
      auto g = face_geometry(m.points, loop);
      double perimeter = 0;
      for (std::size_t i = 0; i < loop.size(); ++i) {
        auto u = m.points[loop[i]] - g.centroid,
             v = m.points[loop[(i + 1) % loop.size()]] - g.centroid;
        if (dot(cross(u, v), g.normal) < .75 * norm(cross(u, v))) return false;
        // Reject re-entrant strips instead of merely counting edges: a
        // fan can be star-shaped while having a deeply concave perimeter.
        auto prev = m.points[loop[(i + loop.size() - 1) % loop.size()]] - g.centroid;
        if (dot(g.normal, cross(u - prev, v - u)) < -.33 * norm(u - prev) * norm(v - u))
          return false;
        perimeter += norm(u - v);
      }
      if (g.area < .035 * perimeter * perimeter) return false;
      double area = 0;
      for (int i : ids) {
        auto t = outside(cols[i].bases[k], cols[i].cells[k]);
        if (dot(g.normal, t.normal) < .98) return false;
        area += t.area;
      }
      if (g.area < .996 * area) return false;
    }
    auto base = face_geometry(m.points, rows[0].ring);
    const double h =
        dot(base.normal, base.centroid - face_geometry(m.points, rows[1].ring).centroid);
    if (!(h > 0)) return false;
    for (int i : ids) {
      auto x = outside(cols[i].bases[0], cols[i].cells[0]);
      auto y = outside(cols[i].bases[1], cols[i].cells[1]);
      if (std::abs(dot(x.normal, x.centroid - y.centroid) - h) > .08 * h ||
          std::abs(dot(base.normal, x.centroid - base.centroid)) > .35 * h)
        return false;
    }
    bool can_split = true;
    Loop discard;
    for (int k = 0; k < depth; ++k) {
      auto& row = rows[k];
      std::vector<std::pair<const Loop*, bool>> skin{{&row.ring, false}};
      if (k + 1 < depth) skin.emplace_back(&rows[k + 1].ring, true);
      std::vector<std::pair<int, int>> outer;
      for (int i : ids) {
        const auto& col = cols[i];
        int c = col.cells[k];
        for (int j : m.cell_faces[c]) {
          const auto& f = m.faces[j];
          if (f.nodes.size() != 4 && j != col.cap) continue;
          const int far = other(j, c);
          if (far < 0) return false;
          if (std::any_of(ids.begin(), ids.end(), [&](int p) { return cols[p].cells[k] == far; })) {
            if (f.owner == c) discard.push_back(j);
            continue;
          }
          skin.emplace_back(&f.nodes, f.owner != c);
          outer.emplace_back(j, c);
        }
      }
      if (outer.size() != row.ring.size() + (k + 1 == depth ? ids.size() : 0) ||
          !integrate(skin, row.mass))
        return false;
      if (k > 0 && !valid_face(face_geometry(m.points, row.ring), row.mass, rows[k - 1].mass))
        return false;
      for (auto [j, c] : outer) {
        int far = other(j, c);
        auto g = outside(j, c);
        const auto& adjacent = neighbour(far);
        if (!valid_face(g, row.mass, adjacent, m.faces[j].nodes.size() == 3 ? .285 : aligned_cos)) {
          if (m.faces[j].nodes.size() == 3)
            can_split = false;
          else
            return false;
        }
        if (m.faces[j].nodes.size() == 3) {
          // A split contact is viable only when the projected centre line
          // stays close to each triangle, not merely to the whole cap.
          const auto span = adjacent.center - row.mass.center;
          const auto offset = g.centroid - row.mass.center;
          const double height = dot(g.normal, span);
          if (!(height > 0.) || fv::relative_skew(m, j, g, offset - span * (dot(g.normal, offset) / height),
                                                   .2 * norm(span)) > 3.9) can_split = false;
          double before = dot(g.normal, g.centroid - neighbour(c).center);
          double after = dot(g.normal, g.centroid - row.mass.center);
          // A split contact plane on a curved wall need not be parallel
          // to the mean cap. Limit its change and never worsen an already
          // large normal-distance jump at the core interface.
          if (after < .70 * before || after > 1.30 * before ||
              (after < before && dot(g.normal, adjacent.center - g.centroid) > 12. * after))
            can_split = false;
        }
      }
    }
    if (!fit(ids, rows, discard) && (require_fit || !can_split)) return false;
    // Commit all rows together. The perimeter side quads never change.
    for (int f : discard) removed[f] = true;
    for (int k = 0; k < depth; ++k) {
      const int first = cols[ids.front()].cells[k], base_id = cols[ids.front()].bases[k];
      auto& face = m.faces[base_id];
      face.nodes = std::move(rows[k].ring);
      if (face.owner != first) std::reverse(face.nodes.begin(), face.nodes.end());
      for (int i : ids) {
        int c = cols[i].cells[k];
        parent[c] = first;
        mass[c] = rows[k].mass;
        if (c != first) removed[cols[i].bases[k]] = true;
      }
    }
    return true;
  }
  // A disk on the last row can face several DIFFERENT core cells. Route
  // its interior diagonals through raised edge nodes, updating the entire
  // diagonal stars (including cells that only touched an edge). Only the
  // perimeter of the old disk survives at the layer/core interface.
  using Shell = std::vector<std::pair<const Loop*,bool>>;
  // Finite-volume support is not implied by a positive vertex-mean fan,
  // especially on a warped quad. Re-evaluate the affected stencil as well.
  bool adaptive=false;
  std::map<int,Vec3> fv_centers;
  bool projected(const Shell& skin,Vec3 anchor,Vec3& center) const {
    Vec3 moment;
    double weight=0;
    for(auto [loop,reverse]:skin){
      auto g=face_geometry(m.points,*loop);
      auto d=fv::area_center(m,*loop,g)-anchor;
      double w=g.area*dot(d,g.normal)*(reverse?-1.:1.);
      if(!(w>0))return false;
      weight+=w;moment+=d*w;
    }
    if(!(weight>0))return false;
    center=anchor+moment*(.75/weight);
    return true;
  }
  bool refit(const PolygonStack& col, std::vector<bool>& used) {
    const int top=col.cells.back(), next=int(parent.size()), apex=int(m.points.size());
    const auto& pieces=col.caps;
    if(pieces.size()<3 || pieces.size()+2!=m.faces[col.bases.back()].nodes.size())return false;
    std::map<Edge,int> edges;
    std::set<Edge> cuts;
    std::set<int> donors;
    for(int j:pieces){
      const auto& f=m.faces[j]; const int c=other(j,top);
      if(c<0 || used[c] || m.cells[c].type!="polyhedron" || (adaptive && (m.transition_cells.contains(c)||m.is_layer(c))))return false;
      donors.insert(c);
      int u=f.nodes.back();
      for(int v:f.nodes){
        Edge e=f.owner==top ? Edge{u,v}:Edge{v,u};
        if(edges.erase({e.second,e.first}))cuts.insert(std::minmax(u,v));
        else if(!edges.emplace(e,c).second)return false;
        u=v;
      }
    }
    if(edges.size()!=pieces.size()+2 || cuts.size()+1!=pieces.size() ||
       int(edges.size())+1>max_faces)return false;
    Loop ring;
    int u=edges.begin()->first.first;
    for(size_t k=0;k<edges.size();++k){
      auto it=edges.lower_bound({u,-1});
      if(it==edges.end() || it->first.first!=u || std::find(ring.begin(),ring.end(),u)!=ring.end())return false;
      ring.push_back(u); u=it->first.second;
    }
    if(u!=ring.front())return false;
    const auto g=face_geometry(m.points,ring);
    const double h=dot(g.normal,g.centroid-face_geometry(m.points,m.faces[col.bases.back()].nodes).centroid);
    if(!(h>0))return false;
    for(int v:ring)if(std::abs(dot(m.points[v]-g.centroid,g.normal))>.39*h)return false;
    std::map<int,Edge> pierced;
    for(auto e:cuts){
      for(int c:incidence[e.first])for(int j:m.cell_faces[c]){
        if(removed[j] || std::find(pieces.begin(),pieces.end(),j)!=pieces.end())continue;
        const auto& f=m.faces[j];int a=f.nodes.back();
        for(int b:f.nodes){
          if(Edge{std::min(a,b),std::max(a,b)}==e){
            if(f.neighbour<0 || (pierced.contains(j) && pierced[j]!=e))return false;
            pierced[j]=e;
            for(int k:{f.owner,f.neighbour}){
              if(k>=int(used.size()) || used[k] || m.is_layer(k) || m.transition_cells.contains(k) || m.cells[k].type!="polyhedron")return false;
              donors.insert(k);
            }
          }
          a=b;
        }
      }
    }
    // If the triangles already have a common core owner no transition
    // cell is needed: replace the entire disk in both shells at once.
    const bool direct=donors.size()==1 && pierced.empty();
    std::set<int> cavity=donors;
    cavity.insert(top);
    for(int c:cavity){
      neighbour(c);
      for(int j:m.cell_faces[c]){
        if(other(j,c)<0)return false;
        int d=other(j,c);
        if(!fv_centers.contains(d)){
          Shell old;
          for(int i:m.cell_faces[d])old.emplace_back(&m.faces[i].nodes,m.faces[i].owner!=d);
          Vec3 center;
          if(!projected(old,neighbour(d).mean,center))return false;
          fv_centers.emplace(d,center);
        }
      }
    }
    if(!direct)cavity.insert(next);
    // Each trial owns its candidate surface until all cells agree. The
    // original mesh is untouched except for temporary points at the end.
    std::map<Edge,int> peak;
    std::vector<Vec3> anchors;
    for(auto e:cuts){
      peak[e]=apex+int(anchors.size());
      anchors.push_back((m.points[e.first]+m.points[e.second])*.5);
    }
    std::vector<Vec3> bias;
    std::map<int,int> degree;
    for(auto [a,b]:cuts){++degree[a];++degree[b];}
    for(auto [a,b]:cuts)bias.push_back((m.points[a]-m.points[b])*std::clamp(degree[a]-degree[b],-1,1));
    // Fit a new first row to the actual capacity along each diagonal.
    // Donor projections measure available normal clearance. The lateral
    // component follows the side faces that must stay star-shaped.
    std::vector<Vec3> aims,balanced;
    if(adaptive){
      int k=0;
      for(auto edge:cuts){
        auto a=anchors[k++];Vec3 mean;double space=4*h;int count=0;
        for(auto [i,e]:pierced)if(e==edge){
          for(int c:{m.faces[i].owner,m.faces[i].neighbour})space=std::min(space,dot(g.normal,mass[c].center-a));
          for(int v:m.faces[i].nodes)if(v!=edge.first&&v!=edge.second){
            auto d=m.points[v]-a;double z=dot(d,g.normal);
            if(z>h*.4){mean+=d/z;++count;}
          }
        }
        auto dir=count?mean/double(count):g.normal;
        auto slip=dir-g.normal;dir=g.normal+slip*std::min(1.,.8/std::max(norm(slip),1e-12));
        aims.push_back(dir*std::clamp(.8*space,h*.9,h*3.3));
        // Fit a second rail to the actual first-row volume centres. Weight
        // shorter normal clearances more strongly; do not average the same
        // donor twice when a diagonal crosses a fan of split faces.
        std::set<int> incident;
        for(auto [j,e]:pierced)if(e==edge){
          incident.insert(m.faces[j].owner);incident.insert(m.faces[j].neighbour);
        }
        Vec3 lateral;double sum=0.;int donors_above=0;
        for(int c:incident){
          const auto delta=fv_centers.at(c)-a;
          const double height=dot(g.normal,delta);
          if(height<=0.)continue;
          lateral+=(delta-g.normal*height)/height;
          sum+=1./height;++donors_above;
        }
        auto tangent=sum>0 ? lateral/sum : Vec3{};
        const double z=sum>0?std::clamp(.70*donors_above/sum,h*.85,h*3.):h;
        balanced.push_back(g.normal*z+tangent*std::min(.6,.45*z/std::max(1.e-14,norm(tangent))));
      }
    }
    // Start with intact polygonal roofs and side faces. Split just the
    // ears, or just the middle of the strip, when the fan would invert.
    enum Middle { intact, across, forward, backward };
    enum Ends { none, first, second, both };
    struct Roof { Middle middle; Ends ends; };
    const Roof variants[]={{intact,none},{across,none},{forward,none},{backward,none},
                           {across,first},{across,second},{intact,both},{across,both}};
    for(auto [middle,ends]:variants)for(bool fan:{false,true}){
      std::vector<Face> pending{{ring,top,direct?*donors.begin():next}};
      if(!direct){
        int ear=0;
        for(int j:pieces){
          const auto& f=m.faces[j];Loop polygon,t=f.nodes;
          if(f.owner!=top)std::reverse(t.begin(),t.end());
          int a=t.back();
          for(int b:t){
            Edge e=std::minmax(a,b);
            if(peak.contains(e))polygon.push_back(peak.at(e));
            polygon.push_back(b); a=b;
          }
          int d=other(j,top);
          if(polygon.size()==4)++ear;
          if(polygon.size()==4 && (ends==both || (ends==first && ear==1) || (ends==second && ear==2))){
            while(polygon[0]<apex)std::rotate(polygon.begin(),polygon.begin()+1,polygon.end());
            pending.push_back({{polygon[0],polygon[1],polygon[2]},next,d});
            pending.push_back({{polygon[0],polygon[2],polygon[3]},next,d});
          }else if(polygon.size()==5 && middle!=intact){
            while(polygon[0]<apex || polygon[2]<apex)std::rotate(polygon.begin(),polygon.begin()+1,polygon.end());
            pending.push_back({{polygon[0],polygon[1],polygon[2]},next,d});
            if(middle==forward || middle==backward){
              if(middle==backward){
                pending.push_back({{polygon[0],polygon[2],polygon[4]},next,d});
                pending.push_back({{polygon[2],polygon[3],polygon[4]},next,d});
              }else{
                pending.push_back({{polygon[0],polygon[2],polygon[3]},next,d});
                pending.push_back({{polygon[0],polygon[3],polygon[4]},next,d});
              }
            }else pending.push_back({{polygon[0],polygon[2],polygon[3],polygon[4]},next,d});
          }else if(polygon.size()==6 && middle!=intact){
            if(polygon[0]<apex)std::rotate(polygon.begin(),polygon.begin()+1,polygon.end());
            for(int r:{0,2,4})pending.push_back({{polygon[r],polygon[r+1],polygon[(r+2)%6]},next,d});
            pending.push_back({{polygon[0],polygon[2],polygon[4]},next,d});
          }else pending.push_back({std::move(polygon),next,d});
        }
        for(auto [j,e]:pierced){
          const auto& f=m.faces[j];Loop q=f.nodes;
          for(size_t k=0;k<q.size();++k){
            int a=q.back(),b=q.front();
            if((e.first==a && e.second==b) || (e.second==a && e.first==b))break;
            std::rotate(q.begin(),q.begin()+1,q.end());
          }
          int mid=peak.at(e);
          if(fan){
            for(size_t k=1;k<q.size();++k)pending.push_back({{mid,q[k-1],q[k]},f.owner,f.neighbour});
          }else{
            q.push_back(mid);pending.push_back({std::move(q),f.owner,f.neighbour});
          }
        }
      }
      if(adaptive){
        int net=-int(pieces.size());for(auto [j,e]:pierced)net-=m.faces[j].nodes.size()==3;
        for(auto& f:pending)net+=f.nodes.size()==3;
        if(net>0)continue;
      }
      std::map<int,Shell> skin;
      std::map<int,Mass> trial;
      for(int c:cavity){
        trial[c]={};
        if(c!=next)for(int j:m.cell_faces[c]){
          if(pierced.contains(j) || std::find(pieces.begin(),pieces.end(),j)!=pieces.end())continue;
          auto& f=m.faces[j];skin[c].emplace_back(&f.nodes,f.owner!=c);
        }
      }
      for(auto& f:pending){
        skin[f.owner].emplace_back(&f.nodes,false);
        skin[f.neighbour].emplace_back(&f.nodes,true);
      }
      bool legal=true;
      for(auto& [c,s]:skin){
        Loop sizes;
        for(const auto& entry:s)sizes.push_back(int(entry.first->size()));
        // Do not replace a split disk with a four- or five-face shell
        // whose shape is supported only by the warpage of its roof.
        if(infer_cell_type(sizes)!="polyhedron" || sizes.size()<6)legal=false;
        if(int(s.size())>max_faces && (c==next || s.size()>m.cell_faces[c].size()))legal=false;
        // A single, closed two-manifold; reject folds, pinched edges and
        // overlapping fans before testing metric feasibility.
        std::set<Edge> half;
        for(auto [q,flip]:s){int a=q->back();for(int b:*q){
          if(!half.insert(flip?Edge{b,a}:Edge{a,b}).second)legal=false;
          a=b;
        }}
        for(auto [a,b]:half)if(!half.contains({b,a}))legal=false;
      }
      if(!legal)continue;
      if(!direct)m.points.resize(apex+anchors.size());
      std::map<int,Vec3> projected_trial;
      auto test=[&](){
        for(auto& [c,b]:trial){
          b={};
          if(!integrate(skin[c],b))return false;
          if(c!=next && b.volume<.55*mass[c].volume)return false;
        }
        auto get=[&](int c)->const Mass&{return trial.contains(c)?trial.at(c):mass[c];};
        for(const auto& f:pending){
          auto geom=face_geometry(m.points,f.nodes);
          if(!valid_face(geom,get(f.owner),get(f.neighbour),f.owner==top?.85:aligned_cos))return false;
        }
        for(int c:cavity)if(c!=next)for(int j:m.cell_faces[c]){
          if(pierced.contains(j) || std::find(pieces.begin(),pieces.end(),j)!=pieces.end())continue;
          const auto& f=m.faces[j];
          auto geom=face_geometry(m.points,f.nodes);
          double threshold=aligned_cos;
          if(adaptive){
            auto cos=[&](Vec3 v){return dot(geom.normal,v)/norm(v);};
            auto& a=mass[f.owner];auto& b=mass[f.neighbour];
            threshold=std::min({threshold,cos(b.mean-a.mean)-1.e-10,cos(b.center-a.center)-1.e-10});
          }
          if(!valid_face(geom,get(f.owner),get(f.neighbour),threshold))return false;
        }
        for(const auto& [c,b]:trial)
          if(!projected(skin[c],b.mean,projected_trial[c]))return false;
        auto center=[&](int c){return cavity.contains(c)?projected_trial.at(c):fv_centers.at(c);};
        if (!direct) {
          fv::DirectionRank span;
          for (const auto& face:pending) {
            if (face.owner==next) span.add(center(face.neighbour)-center(next));
            else if (face.neighbour==next) span.add(center(face.owner)-center(next));
          }
          if (span.rank<3) return false;
        }
        auto supported=[&](const Face& f,bool existing=false){
          auto geom=face_geometry(m.points,f.nodes);
          geom.centroid=fv::area_center(m,f.nodes,geom);
          auto start=center(f.owner),span=center(f.neighbour)-start,r=geom.centroid-start;
          double height=dot(geom.normal,span),d=dot(geom.normal,r);
          double threshold=aligned_cos;
          if(adaptive&&existing){auto v=fv_centers.at(f.neighbour)-fv_centers.at(f.owner);threshold=std::min(threshold,dot(geom.normal,v)/norm(v)-1.e-10);}
          if(!(height>threshold*norm(span) && std::min(d,height-d)>lim.min_face_weight*height))return false;
          return fv::relative_skew(m,f.nodes,geom,r-span*(d/height),.2*norm(span))<lim.skewness_fail-.05;
        };
        for(const auto& f:pending)if(!supported(f))return false;
        for(int c:cavity)if(c!=next)for(int j:m.cell_faces[c]){
          if(!pierced.contains(j) && std::find(pieces.begin(),pieces.end(),j)==pieces.end() && !supported(m.faces[j],true))return false;
        }
        return true;
      };
      // The ridge is steered towards shared corners of the strip. A tilt
      // allows two neighbours with unequal clearances to give up different
      // amounts of space. All distances are in last-layer heights.
      const std::array templates=std::array<std::array<double,3>,9>{{
         {0,0,0},{0,.25,0},{0,0,.28},{0,0,-.28},{.14,0,0},{-.14,0,0},
         {0,-.14,0},{.14,.2,0},{-.14,.2,0}}};
      for(auto [shift,inset,tilt]:templates)for(double ratio:{2.5,2.,1.5,1.15,3.,3.5,-1.,-.72,-1.3}){
        if(ratio<0 && (!adaptive || direct || shift!=0 || tilt!=0))continue;
        if(!direct&&!adaptive)for(int k=0;k<int(anchors.size());++k)m.points[apex+k]=anchors[k]+(g.centroid-anchors[k])*inset+g.normal*(ratio*h*(1.+tilt*(k%2?1.:-1.)))+bias[k]*shift;
        if(adaptive&&!direct){
          for(int k=0;k<int(anchors.size());++k){
            Vec3 d=ratio<0 ? balanced[k]*(-ratio) : (ratio==3.5?g.normal*(h*1.85):aims[k]*(ratio*.5));
            m.points[apex+k]=anchors[k]+(g.centroid-anchors[k])*inset+d*(1.+tilt*(k%2?1.:-1.))+bias[k]*shift;
          }
        }
        if(!test()){if(direct)return false;continue;}
        for(int j:pieces)removed[j]=true;
        for(auto [j,e]:pierced)removed[j]=true;
        for(int c:donors)used[c]=true;
        if(!direct){parent.push_back(next);mass.push_back({});}
        for(auto& [c,b]:trial){mass[c]=b;fv_centers[c]=projected_trial.at(c);}
        for(auto& f:pending){m.faces.push_back(std::move(f));removed.push_back(false);}
        return true;
      }
      if(direct)break;
      m.points.resize(apex);
    }
    return false;
  }

  void collect(int f) {
    Column col;
    int c = m.faces[f].owner;
    for (int k = 0; k < depth; k++) {
      if (c < 0 || m.cells[c].type != "prism") return;
      col.cells.push_back(c);
      col.bases.push_back(f);
      int cap = -1;
      for (int j : m.cell_faces[c])
        if (j != f && m.faces[j].nodes.size() == 3) cap = j;
      if (cap < 0) return;
      f = cap;
      c = other(f, c);
    }
    if (c < 0 || m.cells[c].type != "polyhedron" || m.transition_cells.contains(c)) return;
    col.cap = f;
    cols.push_back(std::move(col));
  }
  void commit(std::vector<Vec3>* offsets) {
    Loop remap(parent.size(), -1), points(m.points.size(), -1);
    int next = 0;
    std::set<int> transition;
    for (int i = 0; i < int(parent.size()); i++)
      if (parent[i] == i) {
        remap[i] = next++;
        if (m.transition_cells.contains(i)) transition.insert(remap[i]);
      }
    std::map<int, int> levels;
    std::vector<Face> packed;
    packed.reserve(m.faces.size() + inserts.size());
    int out = 0;
    auto copy = [&](int i) {
      if (removed[i]) return;
      auto& f = m.faces[i];
      f.owner = remap[parent[f.owner]];
      if (f.neighbour >= 0) {
        f.neighbour = remap[parent[f.neighbour]];
        if (f.neighbour < f.owner) {
          std::swap(f.owner, f.neighbour);
          std::reverse(f.nodes.begin(), f.nodes.end());
        }
      } else if (auto it = m.layer_depths.find(i); it != m.layer_depths.end())
        levels[out] = it->second;
      for (int v : f.nodes) points[v] = 1;
      packed.push_back(std::move(f));
      ++out;
    };
    for (int i = 0; i < m.patches.front().start; i++) copy(i);
    // Ridge faces were appended beyond the patches; emit all internal faces first.
    for (int i = m.patches.back().start + m.patches.back().count; i < int(m.faces.size()); i++)
      copy(i);
    for (auto& f : inserts) {
      f.owner = remap[parent[f.owner]];
      f.neighbour = remap[f.neighbour];
      for (int v : f.nodes) points[v] = 1;
      packed.push_back(std::move(f));
      ++out;
    }
    for (auto& patch : m.patches) {
      const int start = patch.start;
      patch.start = out;
      for (int i = start; i < start + patch.count; i++) copy(i);
      patch.count = out - patch.start;
    }
    m.faces = std::move(packed);
    // New ridge and layer points have no tetrahedral stencil. Carry the
    // remaining displacements through the identical compaction permutation.
    if(offsets) offsets->resize(points.size());
    out = 0;
    for (int i = 0; i < int(points.size()); i++)
      if (points[i] >= 0) {
        if(offsets) (*offsets)[out]=(*offsets)[i];
        points[i] = out;
        m.points[out++] = m.points[i];
      }
    m.points.resize(out);
    if(offsets) offsets->resize(out);
    for (auto& f : m.faces)
      for (int& v : f.nodes) v = points[v];
    m.layer_depths = std::move(levels);
    m.transition_cells = std::move(transition);
    m.boundary_lookup.clear();
    build_cells(m);
    for (auto& c : m.cells)
      if (c.type != "polyhedron") c.nodes = ordered_nodes(c);
  }

 public:
  WallPacking(PolyMesh& mesh, int face_limit)
      : m(mesh),
        depth(m.requested_layers),
        max_faces(face_limit),
        mass(m.cells.size()),
        parent(m.cells.size()),
        removed(m.faces.size()) {
    for (int c = 0; c < int(parent.size()); c++) parent[c] = c;
  }
  std::size_t rebuild(bool second=false) {
    adaptive=second;
    if(m.polygon_stacks.empty())return 0;
    incidence.resize(m.points.size());
    std::vector<bool> candidate(m.points.size()),used(m.cells.size());
    for(const auto& [_,s]:m.polygon_stacks)if(s.caps.size()>1)
      for(int i:s.caps)for(int v:m.faces[i].nodes)candidate[v]=true;
    for(int c=0;c<int(m.cells.size());++c)for(int v:m.cells[c].nodes)
      if(candidate[v])incidence[v].push_back(c);
    std::size_t accepted=0;
    for(const auto& [_,s]:m.polygon_stacks)if(refit(s,used))++accepted;
    if(accepted)commit(nullptr);
    return accepted;
  }

  void run(std::vector<Vec3>* offsets) {
    if (depth < 2 || m.patches.empty() || !m.polygon_stacks.empty()) return;
    incidence.resize(m.points.size());
    std::vector<bool> candidate(m.points.size());
    for (const auto& cell : m.cells)
      if (cell.type == "prism")
        for (int v : cell.nodes) candidate[v] = true;
    for (int c = 0; c < int(m.cells.size()); ++c)
      for (int v : m.cells[c].nodes)
        if (candidate[v]) incidence[v].push_back(c);
    bool changed = false;
    for (const auto& patch : m.patches) {
      cols.clear();
      for (int i = patch.start; i < patch.start + patch.count; ++i)
        if (m.layer_depths.contains(i) && m.layer_depths.at(i) == depth) collect(i);
      std::map<int, Loop> stars;
      std::map<Edge, Loop> edges;
      std::vector<Loop> orig;
      for (int i = 0; i < int(cols.size()); ++i) {
        const auto& ring = m.faces[cols[i].bases[0]].nodes;
        orig.push_back(ring);
        for (int k = 0; k < 3; k++) {
          stars[ring[k]].push_back(i);
          edges[std::minmax(ring[k], ring[(k + 1) % 3])].push_back(i);
        }
      }
      std::vector<Loop> adjacent(cols.size());
      for (auto& [edge, ids] : edges)
        if (ids.size() == 2) {
          adjacent[ids[0]].push_back(ids[1]);
          adjacent[ids[1]].push_back(ids[0]);
        }
      std::vector<bool> done(cols.size());
      auto attempt = [&](const Loop& list, bool require_fit = false) {
        for (int i : list)
          if (done[i]) return false;
        if (merge(list, require_fit)) {
          changed = true;
          for (int i : list) done[i] = true;
          return true;
        }
        return false;
      };
      // Advancing across the opposite edge of each accepted fan tiles
      // regular lattices without scattering isolated triangles.
      std::set<int> tried;
      for (int val : {6, 5, 7, 8})
        for (auto& [start, group] : stars)
          if (int(group.size()) == val && !tried.contains(start)) {
            Loop q{start};
            for (size_t j = 0; j < q.size(); j++) {
              int v = q[j];
              if (!tried.insert(v).second) continue;
              auto& fan = stars.at(v);
              if (fan.size() < 5 || fan.size() > 8 || !attempt(fan, true)) continue;
              for (int f : fan) {
                int u = -1, w = -1;
                for (int x : orig[f])
                  if (x != v) {
                    w = u;
                    u = x;
                  }
                for (int k : edges.at(std::minmax(u, w)))
                  if (k != f)
                    for (int x : orig[k])
                      if (x != u && x != w) q.push_back(x);
              }
            }
          }
      // In the residual strips start from the most constrained end, then
      // favour groups covering triangles with few remaining options.
      std::vector<Loop> candidates;
      auto add = [&](Loop list) {
        for (int f : list)
          if (done[f]) return;
        std::sort(list.begin(), list.end());
        candidates.push_back(std::move(list));
      };
      for (auto& [v, group] : stars)
        if (group.size() >= 5 && group.size() <= 8) add(group);
      for (int i = 0; i < int(cols.size()); ++i)
        if (!done[i]) {
          Loop open;
          for (int j : adjacent[i])
            if (!done[j]) open.push_back(j);
          if (open.size() == 3) add({i, open[0], open[1], open[2]});
          for (int j : open)
            for (int k : open) {
              if (j < k) add({i, j, k});
              if (j != k && i < j)
                for (int b : adjacent[j])
                  if (!done[b] && b != i && b != k) add({k, i, j, b});
            }
        }
      std::vector<Loop> options(cols.size());
      for (int i = 0; i < int(candidates.size()); ++i)
        for (int f : candidates[i]) options[f].push_back(i);
      for (bool fit_only : {true, false}) {
        std::set<Edge> queue;
        for (int i = 0; i < int(cols.size()); ++i)
          if (!options[i].empty()) queue.emplace(int(options[i].size()), i);
        std::vector<bool> alive(candidates.size(), true);
        std::vector<int> remaining;
        for (auto& v : options) remaining.push_back(int(v.size()));
        auto eliminate = [&](int id) {
          if (!alive[id]) return;
          alive[id] = false;
          for (int f : candidates[id]) {
            queue.erase({remaining[f], f});
            if (--remaining[f] > 0) queue.emplace(remaining[f], f);
          }
        };
        if (!fit_only)
          for (int i = 0; i < int(cols.size()); ++i)
            if (done[i])
              for (int id : options[i]) eliminate(id);
        while (!queue.empty()) {
          const int f = queue.begin()->second;
          int best = -1;
          double score = -1;
          for (int id : options[f])
            if (alive[id]) {
              double value = 0;
              for (int j : candidates[id]) value += 1. / remaining[j];
              if (value > score) {
                score = value;
                best = id;
              }
            }
          if (attempt(candidates[best], fit_only)) {
            for (int j : candidates[best])
              for (int id : options[j]) eliminate(id);
          } else
            eliminate(best);
        }
      }
    }
    if (changed) commit(offsets);
  }
};
}  // namespace
void pack_wall_columns(PolyMesh& mesh, int max_faces, std::vector<Vec3>* offsets) {
  WallPacking(mesh, max_faces).run(offsets);
}
std::size_t rebuild_layer_caps(PolyMesh& mesh,int max_faces,bool adaptive) {
  auto n=WallPacking(mesh,max_faces).rebuild(adaptive);
  return n || adaptive ? n : restore_shared_lids(mesh,max_faces);
}
}  // namespace meshflow
