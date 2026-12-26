#pragma once
#include "fv_stencil.hpp"
#include "meshflow/checks.hpp"
#include <numbers>
#include <set>

namespace meshflow::fv {
// One dual interpolation site, before the mesh is emitted. Connectivity and
// addressing are immutable. Rejected trials restore the point AND all moments.
class SiteTrial {
  PolyMesh& mesh;
  Stencil& st;
  int vertex;
  Vec3 original;
  std::vector<int> incident, shell, neighbours;
  std::vector<Contact> prior;
  std::vector<double> old_volume;
  std::vector<FaceGeometry> old_planes;
  bool frozen=false;
  void set(Vec3 x) {
    mesh.points[vertex]=x;
    for (int i:incident) st.update_face(mesh,i);
    for (int c:cells) st.update_cell(mesh,c);
  }
  const char* check(const Criteria& q) const {
    double before=0,after=0;
    for (std::size_t k=0;k<cells.size();++k) {
      const double v=st.volumes[cells[k]];
      if (!(v>q.min_volume && v>.65*old_volume[k])) return "volume";
      before+=old_volume[k]; after+=v;
    }
    if (!(std::abs(before-after)<=1.e-9*before)) return "conservation";
    for (std::size_t k=0;k<incident.size();++k) {
      const int i=incident[k];const auto& g=st.faces[i];
      if (!(g.area>.6*old_planes[k].area && dot(g.normal,old_planes[k].normal)>.90)) return "plane";
      const auto& loop=mesh.faces[i].nodes;
      auto p=mesh.points[loop.back()]-g.centroid;
      for (int v:loop) {
        const auto x=mesh.points[v]-g.centroid, n=cross(p,x);
        if (!(dot(n,g.normal)>q.min_twist*norm(n))) return "twist";
        if (std::abs(dot(x-p,g.normal))>std::tan(25.*std::numbers::pi/180.)*std::sqrt(g.area)) return "warp";
        p=x;
      }
    }
    const double warn=std::cos(q.non_orthogonal_warn*std::numbers::pi/180.);
    for (std::size_t k=0;k<shell.size();++k) {
      const int i=shell[k];const auto& f=mesh.faces[i];const auto x=st.contact(mesh,i);
      if (!x.valid()) return "support";
      if (x.skew>q.skewness_fail) return "skew";
      if (f.neighbour<0) continue;
      if (x.weight<q.min_face_weight) return "weight";
      if (x.cosine+1.e-10<std::min(warn,prior[k].cosine)) return "angle";
      const auto a=st.volumes[f.owner],b=st.volumes[f.neighbour];
      if (!(std::min(a,b)>=q.min_volume_ratio*std::max(a,b))) return "ratio";
    }
    for (int c:neighbours) {
      DirectionRank span;
      bool interior=true;
      for (int i:mesh.cell_faces[c]) {
        const auto& f=mesh.faces[i];
        if (f.neighbour<0) {interior=false;break;}
        span.add(st.centres[f.owner==c?f.neighbour:f.owner]-st.centres[c]);
        if (span.rank==3) break;
      }
      if (interior && span.rank<3) return "rank";
    }
    return nullptr;
  }
 public:
  std::vector<int> cells;
  SiteTrial(PolyMesh& m,Stencil& s,int v,const std::vector<int>& faces):
      mesh(m),st(s),vertex(v),original(m.points[v]),incident(faces) {
    std::set<int> touched,skin,ring;
    for (int i:incident) {
      const auto& f=m.faces[i];
      if (f.neighbour<0) {frozen=true;return;}
      touched.insert(f.owner);touched.insert(f.neighbour);
      old_planes.push_back(st.faces[i]);
    }
    for (int c:touched) {
      if (m.is_layer(c) || m.transition_cells.contains(c)) {frozen=true;return;}
      cells.push_back(c);old_volume.push_back(st.volumes[c]);
      skin.insert(m.cell_faces[c].begin(),m.cell_faces[c].end());
    }
    for (int i:skin) {
      const auto& f=m.faces[i];
      shell.push_back(i);prior.push_back(st.contact(m,i));
      ring.insert(f.owner);if (f.neighbour>=0) ring.insert(f.neighbour);
    }
    neighbours.assign(ring.begin(),ring.end());
  }
  bool movable() const { return !frozen && !cells.empty(); }
  // Commit once or retry another barycentric rule on the original star.
  const char* propose(Vec3 point,const Criteria& q) {
    if (frozen || cells.empty()) return "fixed";
    set(point);
    const char* rejection=check(q);
    if (rejection) set(original);
    else frozen=true;
    return rejection;
  }
};
} // namespace meshflow::fv

