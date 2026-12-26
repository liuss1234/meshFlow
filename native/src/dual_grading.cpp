#include "dual_grading.hpp"
#include "fv_stencil.hpp"
#include "meshflow/checks.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <queue>

namespace meshflow {
namespace {
using Ids = std::vector<int>;
void unique(Ids& a) {
  std::sort(a.begin(), a.end());
  a.erase(std::unique(a.begin(),a.end()),a.end());
}
Vec3 limit_step(Vec3 d, double r) {
  const double L=norm(d);
  return L>r ? d*(r/L) : d;
}
struct Tet {
  double determinant, mean_ratio;
};
Tet shape(const std::vector<Vec3>& p, const Ids& v) {
  const auto a=p[v[1]]-p[v[0]], b=p[v[2]]-p[v[0]], c=p[v[3]]-p[v[0]];
  const double J=dot(a,cross(b,c));
  const auto sq=[](Vec3 d){return dot(d,d);};
  const double s=sq(a)+sq(b)+sq(c)+sq(b-a)+sq(c-b)+sq(a-c);
  const double t=std::cbrt(.5*std::abs(J));
  return {J,s>0 ? 12*t*t/s : 0.};
}
} // namespace

// Netgen's local-h / grading and MoveImprove are the reference, not a copy
// of its octree. Work on the tetra edge graph so h cannot leak through a wall.
// Multi-source Dijkstra gives the largest admissible h <= every source cone.
std::vector<Vec3> fit_tetra_sites(const PolyMesh& m,double grading,
                                 const std::vector<double>& last,GradingStats& stats) {
  const auto& p=m.points;
  const int np=int(p.size());
  if (!std::isfinite(grading) || grading<0 || last.size()>p.size())
    throw std::invalid_argument("invalid dual grading input");
  const bool layer=!last.empty();
  std::vector<Ids> star(np),adj(np);
  std::vector<double> h(np,std::numeric_limits<double>::infinity()),weight(np),measure(np);
  std::vector<Vec3> preferred(np);
  std::vector<bool> fixed(np);
  std::vector<Tet> initial;
  initial.reserve(m.cells.size());
  for(int i=0;i<int(m.cells.size());++i) {
    const auto& t=m.cells[i];
    if(t.type!="tet" || t.nodes.size()!=4)throw std::invalid_argument("grading requires linear tetrahedra");
    initial.push_back(shape(p,t.nodes));
    for(int a:t.nodes){
      star.at(a).push_back(i);
      measure[a]+=std::abs(initial.back().determinant)/24;
      for(int b:t.nodes)if(a!=b)adj[a].push_back(b);
    }
  }
  for(auto& a:adj)unique(a);
  for(const auto& f:m.faces)if(f.neighbour<0){
    const auto g=face_geometry(p,f.nodes);
    const double scale=std::sqrt(4*g.area/std::sqrt(3.)); // equal-area equilateral side
    double thick=0;
    for(int v:f.nodes){
      fixed[v]=true;
      if(layer && size_t(v)<last.size())thick+=last[v]/3.;
    }
    // Limit the normal target but not the in-plane pitch of a stretched layer.
    const double seed=layer && thick>0 ? std::clamp(4*thick,.45*scale,scale) : scale;
    for(int v:f.nodes)h[v]=std::min(h[v],seed);
    for(int v:m.cells[f.owner].nodes) {
      if(std::find(f.nodes.begin(),f.nodes.end(),v)!=f.nodes.end())continue;
      const Vec3 d=p[v]-g.centroid;
      const double depth=-dot(d,g.normal);
      if(!(depth>0) || (layer && !(thick>0)))continue;
      // A boundary vertex has only a half-star. Give it room in a full dual;
      // a clipped dual instead needs a shorter normal step above the last cap.
      double target=seed;
      if(!layer){
        double sum=0;
        for(int u:f.nodes)sum+=measure[u]/3.;
        if(!(sum>0))continue;
        target=std::max(depth,scale*std::clamp(std::cbrt(measure[v]/sum)*.62,.8,1.25));
      } else target=std::min(depth,seed);
      preferred[v]+=(g.normal*(depth-target)-(d+g.normal*depth)*.18)*g.area;
      weight[v]+=g.area;
    }
  }
  using Item=std::pair<double,int>;
  std::priority_queue<Item,std::vector<Item>,std::greater<Item>> queue;
  for(int v=0;v<np;++v)if(fixed[v])queue.emplace(h[v],v);
  while(!queue.empty()){
    auto [s,v]=queue.top();queue.pop();
    if(s>h[v])continue;
    for(int u:adj[v]){
      double bound=s+grading*norm(p[u]-p[v]);
      if(bound<h[u]){h[u]=bound;queue.emplace(bound,u);}
    }
  }
  // Projected one-ring relaxation. Backtrack against the original signed
  // determinant and mean ratio, including tets modified by earlier trials.
  auto x=p;
  stats.slope=grading;
  for(int v=0;v<np;++v)if(!fixed[v] && weight[v]>0 && h[v]>0){
    Vec3 force;
    double shortest=h[v];
    for(int u:adj[v]){
      auto d=x[u]-x[v]; double L=norm(d);
      shortest=std::min(shortest,L);
      if(L>0)force+=d*(1.-.5*(h[v]+h[u])/L);
    }
    Vec3 step=limit_step(preferred[v]*(.65/weight[v])+force*(.2/adj[v].size()),.21*shortest);
    if(!(norm(step)>1e-9*h[v]))continue;
    for(double alpha:{1.,.5,.25,.125}){
      x[v]=p[v]+step*alpha;
      bool valid=true;
      for(int c:star[v]){
        const Tet t=shape(x,m.cells[c].nodes),ref=initial[c];
        if(!(ref.determinant!=0 && t.determinant/ref.determinant>.72 && t.mean_ratio>=std::min(ref.mean_ratio,std::max(.45,.88*ref.mean_ratio)))){
          valid=false;break;
        }
      }
      if(valid){++stats.trial_sites;break;}
      x[v]=p[v];
    }
  }
  for(int v=0;v<np;++v)x[v]=x[v]-p[v];
  return x;
}

namespace {
struct State { Vec3 mean,center; double volume=0; };
struct CentreGuard {double cosine=1.,weight=.5,skew=0.;};
struct Guard {
  std::array<CentreGuard,2> centres;
  double vol_ratio=1.,twist=1.;
};
struct Drive {Vec3 d;double weight=0;};
// One shared point is a transaction. Every incident cell and every face of
// those cells participates, including faces whose vertices do not move.
class DualFit {
  PolyMesh& m;
  const bool layer,redistribute;
  const std::vector<double>* goals=nullptr;
  double deficit(int c)const{
    double target=(*goals)[c];
    return s[c].volume>0 ? std::max(0.,std::log(target/s[c].volume)):0.;
  }
  double buffer_loss(const Ids& cells)const{
    double loss=0;
    if(goals)for(int c:cells){
      const double shortage=deficit(c);
      loss+=3*shortage*shortage;
    }
    return loss;
  }
  const Criteria q;
  std::vector<bool> pinned,stack,polygon_cap;
  std::vector<State> s;
  std::vector<FaceGeometry> geom;
  std::vector<Drive> drive;
  std::vector<Ids> incidence;
  std::vector<double> shortest;
  Guard budget;
  fv::Stencil stencil;
  std::vector<double> fv_cos;
  const double warn=std::cos(q.non_orthogonal_warn*std::numbers::pi/180.);

  State state(int c) const {
    State r;
    for(int v:m.cells[c].nodes)r.mean+=m.points[v];
    r.mean=r.mean/m.cells[c].nodes.size();
    Vec3 moment;
    for(int i:m.cell_faces[c]){
      const auto& f=m.faces[i]; const auto& loop=f.nodes;
      const Vec3 a=geom[i].centroid-r.mean;
      Vec3 b=m.points[loop.back()]-r.mean;
      for(int v:loop){
        const Vec3 z=m.points[v]-r.mean;
        const double d=dot(a,cross(b,z))*(f.owner==c?1.:-1.);
        r.volume+=d; moment+=(a+b+z)*d; b=z;
      }
    }
    if(r.volume>0)r.center=r.mean+moment/(4*r.volume);
    r.volume/=6.;return r;
  }
  double twist(int i) const {
    const auto& g=geom[i]; const auto& loop=m.faces[i].nodes;
    double value=1.; Vec3 a=m.points[loop.back()]-g.centroid;
    for(int v:loop){
      const Vec3 b=m.points[v]-g.centroid, n=cross(a,b);
      if(!(norm(n)>0))return -1.;
      value=std::min(value,dot(n,g.normal)/norm(n));a=b;
    }
    return value;
  }
  // Only real caps. Lateral exposed quads and closure cells are not caps.
  int cap(int i) const {
    const auto& f=m.faces[i];
    if(!layer || f.neighbour<0 || stack[f.owner]==stack[f.neighbour])return -1;
    const int side=stack[f.owner]?f.owner:f.neighbour;
    if(!polygon_cap[i] && (m.cells[side].type!="prism" || f.nodes.size()!=3))return -1;
    return stack[f.owner]?f.neighbour:f.owner;
  }
  double ratio(int i,int core) const {
    const auto& f=m.faces[i];const auto& g=geom[i];
    const int near=f.owner==core?f.neighbour:f.owner;
    const Vec3 n=g.normal*(f.owner==core?-1.:1.);
    const double h=dot(g.centroid-s[near].center,n);
    return h>0 ? dot(s[core].center-g.centroid,n)/h : -1.;
  }
  void add(int v,Vec3 d,double w){
    if(!pinned[v]){drive[v].d+=d*w;drive[v].weight+=w;}
  }
  void propose(int i){
    const auto& f=m.faces[i];if(f.neighbour<0)return;
    const auto& g=geom[i];const auto& a=s[f.owner];const auto& b=s[f.neighbour];
    if(goals){
      // Outward face pressure on undersized, clipped dual stars. Restrict
      // the force to interior DOFs; never slide a point on the CAD surface.
      double p=deficit(f.owner)-deficit(f.neighbour);
      if(p==0 || !(std::min(a.volume,b.volume)>0))return;
      double h=std::cbrt(std::min(a.volume,b.volume));
      for(int v:f.nodes)add(v,g.normal*(.42*h*std::clamp(p,-1.,1.)),g.area);
      return;
    }
    if(layer){
      const int c=cap(i);
      if(c<0){
        // The clipped dual can leave a small cap neighbour next to a large
        // uncut star. Compressing the former alone exports the jump one
        // face deeper. Redistribute space on actual core/core faces too.
        if(!redistribute || stack[f.owner] || stack[f.neighbour])return;
        const double lo=std::min(a.volume,b.volume),hi=std::max(a.volume,b.volume);
        if(!(lo>0 && hi>12*lo))return;
        const double pressure=.28*std::cbrt(lo)*std::min(1.,std::log(hi/(12*lo)));
        auto d=g.normal*(a.volume<b.volume?pressure:-pressure);
        for(int v:f.nodes)add(v,d,g.area);
        return;
      }
      const double r=ratio(i,c); if(!(r>2.))return;
      const Vec3 n=g.normal*(c==f.owner?-1.:1.);
      const Vec3 delta=(b.center-a.center)*(c==f.owner?-1.:1.);
      const double D=dot(delta,n);
      if(!(D>0))return;
      // Draw the unconstrained side of the first core cell towards its cap.
      // Correct lateral offset as well: pure normal compression increases
      // non-orthogonality of oblique / triangulated contacts.
      const double shrink=std::min(.42,(r-2.)/(r+1.));
      auto d=n*(-D*shrink)-(delta-n*D)*(.35+shrink);
      for(int v:m.cells[c].nodes)add(v,d,g.area);
    } else {
      double lo=std::min(a.volume,b.volume),hi=std::max(a.volume,b.volume);
      if(!(lo>0 && hi>3.375*lo))return;
      // Volume derivative of a planar face with respect to normal offset
      // is its area. Transfer space to the smaller dual; keep CAD fixed.
      double amplitude=.32*std::cbrt(lo)*std::min(1.,std::cbrt(hi/lo)-1.5);
      auto d=g.normal*(a.volume<b.volume?amplitude:-amplitude);
      for(int v:f.nodes)add(v,d,g.area);
    }
  }
  // Evaluate both centre conventions. Limit each marginal metric to the
  // better of the previous global extremum and a quality buffer. A face
  // already outside a buffer cannot get worse or create another warning.
  struct Score {double loss=0;Guard worst;bool valid=true;};
  Score score(int i) const {
    Score x;
    const auto& f=m.faces[i];const auto& g=geom[i];
    const auto& a=s[f.owner];
    if(f.neighbour<0)return x;
    const auto& b=s[f.neighbour];
    x.worst.vol_ratio=std::min(a.volume,b.volume)/std::max(a.volume,b.volume);
    const double jump=std::max(0.,1.-3.375*x.worst.vol_ratio);
    x.loss=(layer?.06:1.)*jump*jump;
    // A bounded jump penalty alone becomes insensitive at large ratios.
    // A log-volume tail still distinguishes e.g. 1:20 from 1:60.
    if(layer && x.worst.vol_ratio<.125){
      const double tail=std::log(.125/x.worst.vol_ratio);
      x.loss+=.42*tail*tail;
    }
    int c=cap(i);
    if(c>=0){
      double r=ratio(i,c);
      if(!(r>0))x.valid=false;
      const double excess=std::max(0.,r-1.8);
      x.loss+=.6*excess*excess;
    }
    auto check=[&](Vec3 u,Vec3 v,CentreGuard& quality){
      const auto d=v-u, offset=g.centroid-u;
      const double h=dot(d,g.normal),L=norm(d);
      if(!(h>0)){x.valid=false;return;}
      const double w=dot(offset,g.normal)/h;
      quality.cosine=std::min(quality.cosine,h/L);
      quality.weight=std::min({quality.weight,w,1.-w});
      quality.skew=std::max(quality.skew,norm(offset-d*w)/L);
      const double tilt=std::max(0.,.7-h/L);
      x.loss+=(c>=0?20.:.25)*tilt*tilt;
    };
    check(a.mean,b.mean,x.worst.centres[0]); check(a.center,b.center,x.worst.centres[1]);
    return x;
  }
  double support_cos(int i) const {
    const auto& f=m.faces[i];
    if(f.neighbour<0)return 1.;
    auto d=stencil.centres[f.neighbour]-stencil.centres[f.owner];
    return dot(stencil.faces[i].normal,d)/norm(d);
  }
  void prepare(){
    for(const auto& entry:m.polygon_stacks)
      for(int i:entry.second.caps)polygon_cap.at(i)=true;
    for(int c=0;c<int(s.size());++c){
      stack[c]=m.is_layer(c);
      if(stack[c] || m.cells[c].type!="polyhedron" || m.transition_cells.contains(c))
        for(int v:m.cells[c].nodes)pinned[v]=true;
    }
    for(int i=0;i<int(m.faces.size());++i){
      const auto& f=m.faces[i];geom[i]=face_geometry(m.points,f.nodes);
      if(f.neighbour<0)for(int v:f.nodes)pinned[v]=true;
    }
    for(int c=0;c<int(s.size());++c)s[c]=state(c);
    for(int i=0;i<int(m.faces.size());++i){
      const auto& f=m.faces[i];if(f.neighbour<0)continue;
      if(layer || goals)fv_cos[i]=support_cos(i);
      const auto g=score(i).worst;
      for(int k:{0,1}){
        auto& limit=budget.centres[k]; const auto& z=g.centres[k];
        limit.cosine=std::min(limit.cosine,z.cosine);
        limit.skew=std::max(limit.skew,z.skew);
        limit.weight=std::min(limit.weight,z.weight);
      }
      budget.vol_ratio=std::min(budget.vol_ratio,g.vol_ratio);
      budget.twist=std::min(budget.twist,twist(i));
      propose(i);
    }
    for(auto& limit:budget.centres){
      limit.cosine=std::max(warn,limit.cosine);
      limit.weight=std::max(.08,limit.weight);
      limit.skew=std::min(.75,limit.skew);
    }
    budget.vol_ratio=std::max(.02,budget.vol_ratio);
    budget.twist=std::max(.12,budget.twist);
    for(int i=0;i<int(m.faces.size());++i){
      const auto& f=m.faces[i];int u=f.nodes.back();
      for(int v:f.nodes){
        if(drive[v].weight>0)incidence[v].push_back(i);
        double L=norm(m.points[u]-m.points[v]);
        shortest[u]=std::min(shortest[u],L);shortest[v]=std::min(shortest[v],L);u=v;
      }
    }
  }
  bool move(int v, Vec3 step){
    Ids cells,ring;
    for(int i:incidence[v]){cells.push_back(m.faces[i].owner);cells.push_back(m.faces[i].neighbour);}
    unique(cells);
    std::vector<State> saved;
    for(int c:cells){
      if(c<0 || !(s[c].volume>(goals?0.:q.min_volume)))return false;
      saved.push_back(s[c]);
      ring.insert(ring.end(),m.cell_faces[c].begin(),m.cell_faces[c].end());
    }
    unique(ring);
    const Vec3 original=m.points[v];
    std::vector<FaceGeometry> start;
    for(int i:incidence[v]){
      if(twist(i)<budget.twist-1e-12)return false;
      start.push_back(geom[i]);
    }
    const double old_buffer=buffer_loss(cells);
    double old_loss=old_buffer;
    std::vector<Score> prev;std::vector<double> caps;
    for(int i:ring){
      const auto x=score(i); if(!x.valid)return false;
      prev.push_back(x);old_loss+=x.loss;
      int c=cap(i); caps.push_back(c>=0?ratio(i,c):0.);
    }
    if(!(old_loss>1e-10))return false;
    // 局部长宽比保护：禁止移动把相关单元压成极扁单元（质量检查 1000 判失败）。
    // 已高于 150 的薄单元只允许改善或持平，低于 150 的单元最多放宽到 150。
    std::vector<double> aspect_allow;
    aspect_allow.reserve(cells.size());
    for(int c:cells){
      if(c<0){aspect_allow.push_back(1e300);continue;}
      double emin=std::numeric_limits<double>::infinity(),emax=0.0;
      for(int fi:m.cell_faces[c]){
        const auto& loop=m.faces[fi].nodes;
        for(std::size_t j=0;j<loop.size();++j){
          const double L=norm(m.points[loop[j]]-m.points[loop[(j+1)%loop.size()]]);
          emin=std::min(emin,L);emax=std::max(emax,L);
        }
      }
      const double before=emin>0.0?emax/emin:1.0;
      aspect_allow.push_back(before>=150.0?before:150.0);
    }
    bool fv_changed=false;
    auto refresh=[&](){
      for(int i:incidence[v])stencil.update_face(m,i);
      for(int c:cells)stencil.update_cell(m,c);
    };
    auto trial=[&](double alpha){
      m.points[v]=original+step*alpha;
      for(size_t k=0;k<start.size();++k){
        int i=incidence[v][k];const auto& f=m.faces[i];
        geom[i]=face_geometry(m.points,f.nodes);
        if(!(geom[i].area>.6*start[k].area && dot(geom[i].normal,start[k].normal)>.91 && twist(i)>=budget.twist-1e-12))return false;
      }
      for(size_t k=0;k<cells.size();++k){
        int c=cells[k]; s[c]=state(c);
        double floor=goals?std::min(q.min_volume,saved[k].volume):q.min_volume;
        if(!(s[c].volume>std::max(floor,.66*saved[k].volume)))return false;
        if(c>=0){
          double emin=std::numeric_limits<double>::infinity(),emax=0.0;
          for(int fi:m.cell_faces[c]){
            const auto& loop=m.faces[fi].nodes;
            for(std::size_t j=0;j<loop.size();++j){
              const double L=norm(m.points[loop[j]]-m.points[loop[(j+1)%loop.size()]]);
              emin=std::min(emin,L);emax=std::max(emax,L);
            }
          }
          if(emin>0.0 && emax/emin>aspect_allow[k])return false;
        }
      }
      double loss=buffer_loss(cells);
      if(goals && !(loss<old_buffer))return false;
      for(size_t k=0;k<ring.size();++k){
        const int i=ring[k]; const auto value=score(i);
        const auto& a=prev[k].worst; const auto& b=value.worst;
        for(int j:{0,1}){
          const auto& u=a.centres[j];const auto& z=b.centres[j];const auto& limit=budget.centres[j];
          if(z.cosine+1e-12<std::min(limit.cosine,u.cosine) ||
             z.weight+1e-12<std::min(limit.weight,u.weight) ||
             z.skew>std::max(limit.skew,u.skew)+1e-12)return false;
        }
        if(!value.valid ||
           b.vol_ratio<std::min(budget.vol_ratio,a.vol_ratio) ||
           (a.vol_ratio>=.125 && b.vol_ratio<.125))return false;
        if(caps[k]>0 && ratio(i,cap(i))>std::max(2.,caps[k])+1e-10)return false;
        loss+=value.loss;
      }
      if(!(loss<old_loss-1.e-9))return false;
      // Preserve the finite-volume support check from the guarded dual.
      fv_changed=true; refresh();
      for(int c:cells)if(!(stencil.volumes[c]>0))return false;
      for(int i:ring){
        const auto x=stencil.contact(m,i);
        if(!x.valid() || x.skew>q.skewness_fail-.02 || x.weight<q.min_face_weight)return false;
        const auto& f=m.faces[i];
        if (f.neighbour>=0) {
          const auto a=stencil.volumes[f.owner],b=stencil.volumes[f.neighbour];
          if (!(std::min(a,b)>=q.min_volume_ratio*std::max(a,b))) return false;
        }
        if((layer || goals) && !(support_cos(i)+1e-12>=std::min(warn,fv_cos[i])))return false;
      }
      if(layer || goals)for(int i:ring)fv_cos[i]=support_cos(i);
      return true;
    };
    for(double alpha:{1.,.5,.25,.125})if(trial(alpha))return true;
    m.points[v]=original;
    if(fv_changed)refresh();
    for(size_t k=0;k<start.size();++k)geom[incidence[v][k]]=start[k];
    for(size_t k=0;k<cells.size();++k)s[cells[k]]=saved[k];
    return false;
  }
public:
  DualFit(PolyMesh& mesh,bool layered,bool second=false):m(mesh),layer(layered),redistribute(second),pinned(m.points.size()),stack(m.cells.size()),polygon_cap(m.faces.size()),
      s(m.cells.size()),geom(m.faces.size()),drive(m.points.size()),incidence(m.points.size()),
      shortest(m.points.size(),std::numeric_limits<double>::infinity()),stencil(m),fv_cos(layered ? m.faces.size() : 0){}
  void run(const std::vector<Vec3>& offsets,GradingStats& stats,const std::vector<double>* targets=nullptr){
    goals=targets;
    if(goals)fv_cos.resize(m.faces.size());
    prepare();
    for(int v=0;v<int(m.points.size());++v)if(drive[v].weight>0){
      Vec3 proposal=drive[v].d/drive[v].weight;
      Vec3 from_tet=v<int(offsets.size())?offsets[v]:Vec3{};
      auto d=limit_step(proposal+from_tet,.26*shortest[v]);
      if(norm(d)>1.e-9*shortest[v] && move(v,d)){
        ++stats.dual_moves;
        if(norm(from_tet)>0)++stats.from_scaffold;
      }else ++stats.vetoed;
    }
  }
};
} // namespace
void grade_dual(PolyMesh& m,const std::vector<Vec3>& moves,bool layer,GradingStats& stats){
  DualFit(m,layer).run(moves,stats);
  // Re-evaluate the changed cap centres; apply scaffold offsets only once.
  if(layer) DualFit(m,layer,true).run({},stats);
}
void balance_patch_dual(PolyMesh& m,const std::map<std::string,double>& sizes,GradingStats& stats){
  if(sizes.empty() || !m.layer_depths.empty() || !m.transition_cells.empty())return;
  auto goals=clipped_targets(m,sizes);
  for(auto& v:goals)v=std::max(v,1.4*Criteria{}.min_volume);
  for(int pass=0;pass<5;++pass){
    auto saved=stats.dual_moves;
    DualFit(m,false).run({},stats,&goals);
    if(saved==stats.dual_moves)break;
  }
}
} // namespace meshflow
