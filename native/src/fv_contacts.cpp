#include "fv_contacts.hpp"
#include "fv_site.hpp"
#include "ordered_nodes.hpp"
#include <numbers>
#include <unordered_map>

namespace meshflow::fv {
namespace {
using Incidence = std::unordered_map<int,std::vector<int>>;

// The stencil of a clipped dual is not necessarily a primal tetrahedron.
// A vertex off the face can change its support, even for a fixed face loop.
// Use a deterministic positive-radius direct search (Fibonacci sphere).
bool place(PolyMesh& m, Stencil& s, int id, const Incidence& incident,
           FvGuardStats& stats, std::vector<Vec3>& offsets, const Criteria& q) {
  const auto& face=m.faces[id];
  std::vector<int> candidates=face.nodes;
  for (int c:{face.owner,face.neighbour}) {
    const auto& nodes=m.cells[c].nodes;
    candidates.insert(candidates.end(),nodes.begin(),nodes.end());
  }
  std::set<int> seen;
  for (int v:candidates) {
    if (!seen.insert(v).second) continue;
    const auto& faces=incident.at(v);
    SiteTrial trial(m,s,v,faces);
    if (!trial.movable()) continue;
    const auto p=m.points[v];
    double h=std::numeric_limits<double>::infinity();
    for (int i:faces) for (int u:m.faces[i].nodes)
      if (u!=v) h=std::min(h,norm(m.points[u]-p));
    if (!(h>0 && std::isfinite(h))) continue;
    constexpr int samples=100;
    const double golden=std::numbers::pi*(3.-std::sqrt(5.));
    for (double a:{.002,.005,.01,.02,.04,.065,.10,.15,.20,.25,.35,.50}) {
      for (int j=0;j<samples;++j) {
        const double z=1.-(2.*j+1.)/samples, r=std::sqrt(1.-z*z);
        const Vec3 direction{r*std::cos(j*golden),r*std::sin(j*golden),z};
        if (auto why=trial.propose(p+direction*(a*h),q)) {
          ++stats.rollbacks[why];
          continue;
        }
        // A fitted site no longer needs its old tentative scaffold shift.
        if (v<int(offsets.size())) offsets[v]={};
        return true;
      }
    }
  }
  return false;
}

// Positive barycentric coordinates give the four signed volume fractions of
// an interior 1-to-4 stellar subdivision. Only a residual core tetrahedron
// immediately behind a layer cap is eligible. All four outer loops, including
// the cap, remain byte-for-byte identical up to owner-oriented winding.
struct Star {
  int cell;
  std::array<int,4> face{}, opposite{}, other{};
  Vec3 site{};
  double score=-1.;

  std::vector<int> separator(int point,int a,int b) const {
    std::vector<int> ring{point};
    for (int j=0;j<4;++j) if (j!=a && j!=b) ring.push_back(opposite[j]);
    return ring;
  }

  bool prepare(const PolyMesh& m,const std::set<int>& reserved) {
    if (reserved.contains(cell) || m.is_layer(cell) || m.transition_cells.contains(cell) ||
        m.cells[cell].nodes.size()!=4 || m.cell_faces[cell].size()!=4) return false;
    std::set<int> adjacent, vertices;
    for (int k=0;k<4;++k) {
      face[k]=m.cell_faces[cell][k];
      const auto& f=m.faces[face[k]];
      other[k]=f.owner==cell?f.neighbour:f.owner;
      if (other[k]<0 || reserved.contains(other[k]) || f.nodes.size()!=3 ||
          !adjacent.insert(other[k]).second) return false;
      const auto& nodes=m.cells[cell].nodes;
      auto it=std::find_if(nodes.begin(),nodes.end(),[&](int v){
        return std::find(f.nodes.begin(),f.nodes.end(),v)==f.nodes.end();
      });
      if (it==nodes.end() || !vertices.insert(*it).second) return false;
      opposite[k]=*it;
    }
    return true;
  }

  void evaluate(PolyMesh& m,const Stencil& s,const Criteria& q,const std::array<int,4>& w,int n) {
    const int point=int(m.points.size())-1;
    Vec3 p{};
    for (int k=0;k<4;++k) p+=m.points[opposite[k]]*(double(w[k])/n);
    m.points[point]=p;
    std::array<Vec3,4> centres;
    std::array<DirectionRank,4> ranks{};
    double quality=1.;
    const double bound=std::max(score,std::cos(q.non_orthogonal_warn*std::numbers::pi/180.));
    for (int k=0;k<4;++k) {
      const auto& f=m.faces[face[k]];
      auto g=s.faces[face[k]];
      if (f.owner!=cell) g.normal=g.normal*(-1.);
      centres[k]=s.centres[cell]+(p-m.points[opposite[k]])*.25;
      const double v=s.volumes[cell]*w[k]/n, u=s.volumes[other[k]];
      const auto x=measure(m,f.nodes,g,centres[k],&s.centres[other[k]]);
      if (!(v>q.min_volume && std::min(v,u)>=q.min_volume_ratio*std::max(v,u)) ||
          !x.valid() || x.weight<q.min_face_weight || x.skew>q.skewness_fail || x.cosine<=bound) return;
      quality=std::min(quality,x.cosine);
      ranks[k].add(s.centres[other[k]]-centres[k]);
    }
    for (int a=0;a<4;++a) for (int b=0;b<a;++b) {
      auto loop=separator(point,a,b);
      auto g=geometry(m,loop);
      const Vec3 d=centres[b]-centres[a];
      if (dot(d,g.normal)<0.) g.normal=g.normal*(-1.);
      const auto x=measure(m,loop,g,centres[a],&centres[b]);
      if (!x.valid() || x.weight<q.min_face_weight || x.skew>q.skewness_fail || x.cosine<=bound ||
          std::min(w[a],w[b])<q.min_volume_ratio*std::max(w[a],w[b])) return;
      ranks[a].add(d); ranks[b].add(d*(-1.));
      quality=std::min(quality,x.cosine);
    }
    for (int k=0;k<4;++k) {
      if (ranks[k].rank<3) return;
      DirectionRank rank;
      for (int i:m.cell_faces[other[k]]) {
        const auto& f=m.faces[i];
        const int far=f.owner==other[k]?f.neighbour:f.owner;
        if (far<0) { rank.rank=3; break; } // boundary stencil
        rank.add((far==cell?centres[k]:s.centres[far])-s.centres[other[k]]);
      }
      if (rank.rank<3) return;
    }
    score=quality;
    site=p;
  }

  bool select(PolyMesh& m,const Stencil& s,const Criteria& q) {
    m.points.emplace_back();
    constexpr int n=16;
    for (int a=1;a<n-2;++a) for (int b=1;b<n-a-1;++b) for (int c=1;c<n-a-b;++c)
      evaluate(m,s,q,{a,b,c,n-a-b-c},n);
    m.points.pop_back();
    return score>0.;
  }

  void emit_cells(PolyMesh& m,std::vector<Face>& extra,int& next) const {
    const int point=int(m.points.size());
    m.points.push_back(site);
    const std::array<int,4> ids{cell,next,next+1,next+2};
    next+=3;
    for (int k=0;k<4;++k) {
      auto& f=m.faces[face[k]];
      if (f.owner==cell) f.owner=ids[k]; else f.neighbour=ids[k];
      if (f.owner>f.neighbour) {
        std::swap(f.owner,f.neighbour);
        std::reverse(f.nodes.begin(),f.nodes.end());
      }
      for (int j=0;j<k;++j) {
        auto ring=separator(point,j,k);
        // The j-th child contains opposite[k], the k-th contains opposite[j].
        const Vec3 d=m.points[opposite[j]]-m.points[opposite[k]];
        if (dot(d,geometry(m,ring).normal)<0.) std::reverse(ring.begin(),ring.end());
        extra.push_back({std::move(ring),ids[j],ids[k]});
      }
    }
  }
};

void commit(PolyMesh& m,const std::vector<Star>& stars,std::vector<Vec3>& offsets) {
  int next=int(m.cells.size());
  std::vector<Face> extra;
  for (const auto& star:stars) star.emit_cells(m,extra,next);
  const int shift=int(extra.size());
  const auto first=std::find_if(m.faces.begin(),m.faces.end(),[](const Face& f){return f.neighbour<0;});
  m.faces.insert(first,std::make_move_iterator(extra.begin()),std::make_move_iterator(extra.end()));
  for (auto& patch:m.patches) patch.start+=shift;
  std::map<int,int> depths;
  for (auto [i,n]:m.layer_depths) depths.emplace(i+shift,n);
  m.layer_depths.swap(depths);
  if (!offsets.empty()) offsets.resize(m.points.size());
  build_cells(m);
  for (auto& c:m.cells) if (c.type!="polyhedron") c.nodes=ordered_nodes(c);
}
} // namespace

void place_contacts(PolyMesh& m,FvGuardStats& stats,std::vector<Vec3>& offsets) {
  const Criteria q;
  Stencil s(m);
  std::vector<int> weak;
  Incidence incident;
  for (int i=0;i<int(m.faces.size());++i) {
    const auto& f=m.faces[i];
    if (f.neighbour<0) continue;
    const auto x=s.contact(m,i);
    if (!x.valid() || x.weight>=q.min_face_weight) continue;
    weak.push_back(i);
    for (int c:{f.owner,f.neighbour}) for (int v:m.cells[c].nodes) incident.try_emplace(v);
  }
  if (weak.empty()) return;
  for (int i=0;i<int(m.faces.size());++i) for (int v:m.faces[i].nodes)
    if (auto it=incident.find(v);it!=incident.end()) it->second.push_back(i);
  std::vector<int> locked;
  for (int i:weak) {
    if (s.contact(m,i).weight>=q.min_face_weight) continue;
    ++stats.contact_trials;
    if (place(m,s,i,incident,stats,offsets,q)) ++stats.placed_sites;
    else locked.push_back(i);
  }
  std::set<int> reserved;
  std::vector<Star> stars;
  for (int i:locked) {
    if (s.contact(m,i).weight>=q.min_face_weight) continue;
    const auto& f=m.faces[i];
    Star star{m.is_layer(f.owner)?f.neighbour:f.owner};
    if (m.is_layer(f.owner)!=m.is_layer(f.neighbour) && star.prepare(m,reserved) && star.select(m,s,q)) {
      stars.push_back(star);
      reserved.insert(star.cell);
      reserved.insert(star.other.begin(),star.other.end());
      ++stats.star_splits;
    } else ++stats.unplaced_contacts;
  }
  if (!stars.empty()) commit(m,stars,offsets);
}
} // namespace meshflow::fv
