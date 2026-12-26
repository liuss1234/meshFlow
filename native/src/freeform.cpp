#include "fv_contacts.hpp"
#include "layer_dual.hpp"
#include "backend.hpp"
#include "dual_grading.hpp"
#include "round.hpp"
#include "fv_stencil.hpp"
#include "meshflow/checks.hpp"
#include "meshflow/providers.hpp"
#ifdef MESHFLOW_HAS_GMSH
#include <gmsh.h>
#endif
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <queue>
#include <sstream>

namespace meshflow {
namespace {
using Tri=std::array<int,3>;
using Edge=std::pair<int,int>;
using Loop=std::vector<int>;
using Boundary=std::map<Loop,std::string>;
using Walls=std::set<std::string>;
Vec3 unit(Vec3 v) {
  if (!(norm(v)>0)) throw std::invalid_argument("自由曲面三角形或法向退化");
  return v/norm(v);
}
Loop key(Loop ids) {std::sort(ids.begin(),ids.end());return ids;}
struct Facet {Tri v; std::string name; bool grow;};
struct Node {
  Vec3 dir{};
  std::vector<Vec3> constraints;
  std::vector<int> near;
  bool fixed=false, bisect=false;
  std::string name;
  double pitch=0,limit=0,growth=1,height=0;
  int n=0;
};
struct Front {
  std::vector<Vec3> p,top;
  std::vector<Node> nodes;
  std::vector<Facet> faces;
  std::map<Edge,std::vector<int>> edges;
  PrismStats stats;
  int crease_sites=0,trim_sites=0,shoulder_sites=0;
  double eps=0;
};
Vec3 normal(const std::vector<Vec3>& p,Tri t) {
  return cross(p[t[1]]-p[t[0]],p[t[2]]-p[t[0]]);
}
Vec3 tangent(const Node& a,Vec3 v) {
  for (auto n:a.constraints) v=v-n*dot(v,n);
  return v;
}

// Adopt connectivity, not CAD parameterization: arbitrary smooth triangle
// patches can cross CAD seams. Orient the connected shell by signed volume.
Front make_front(const GeometryModel& model,const TessellatedGeometry& surf,const Walls& walls,bool terminate,bool polygon,
                 const std::set<std::string>& open_panels) {
  if (surf.triangles.empty() || walls.empty() || model.solids.size()!=1)
    throw std::invalid_argument("自由曲面需要一个水密实体和非空生长面");
  Front f;
  std::vector<int> remap(surf.vertices.size(),-1);
  Walls found;
  for (const auto& t:surf.triangles) {
    const auto* face=model.face_by_id(t.face_id);
    if (!face) throw std::invalid_argument("自由曲面未匹配 CAD 分区");
    Facet s{{},face->name,walls.contains(face->name)};
    if (s.grow) found.insert(face->name);
    for (int j=0;j<3;++j) {
      const int v=t.nodes[j]; int& index=remap.at(v);
      if (index<0) {index=static_cast<int>(f.p.size());f.p.push_back(surf.vertices.at(v)*model.length_unit);}
      s.v[j]=index;
    }
    for (int j=0;j<3;++j) f.edges[std::minmax(s.v[j],s.v[(j+1)%3])].push_back(static_cast<int>(f.faces.size()));
    f.faces.push_back(s);
  }
  if (found!=walls) throw std::invalid_argument("部分自由曲面没有三角形");
  f.nodes.resize(f.p.size());
  std::vector<std::vector<std::pair<int,int>>> graph(f.faces.size());
  for (const auto& [edge,ids]:f.edges) {
    if (ids.size()!=2) throw std::invalid_argument("面网格有开放边或非流形边，不能推进棱柱层");
    auto [a,b]=edge;
    auto sign=[&](int id){
      const auto& v=f.faces[id].v;
      for (int k=0;k<3;++k) if (v[k]==a && v[(k+1)%3]==b) return 1;
      return -1;
    };
    const int rel=-sign(ids[0])*sign(ids[1]);
    graph[ids[0]].push_back({ids[1],rel}); graph[ids[1]].push_back({ids[0],rel});
    f.nodes[a].near.push_back(b); f.nodes[b].near.push_back(a);
  }
  std::vector<int> order(f.faces.size()); order[0]=1;
  std::queue<int> todo; todo.push(0);
  while (!todo.empty()) {
    const int i=todo.front();todo.pop();
    for (auto [j,sign]:graph[i]) {
      if (!order[j]) {order[j]=order[i]*sign;todo.push(j);}
      else if (order[j]!=order[i]*sign) throw std::invalid_argument("自由曲面无法一致定向");
    }
  }
  double volume=0;
  for (std::size_t i=0;i<f.faces.size();++i) {
    if (!order[i]) throw std::invalid_argument("自由曲面目前要求单个连通外壳，不支持独立内壳");
    auto& t=f.faces[i].v;
    if (order[i]<0) std::swap(t[1],t[2]);
    volume+=dot(f.p[t[0]]-f.p.front(),normal(f.p,t))/6;
  }
  if (!(std::abs(volume)>0)) throw std::invalid_argument("自由曲面外壳体积为零");
  for (std::size_t i=0;i<f.faces.size();++i) {
    auto& face=f.faces[i]; auto& t=face.v;
    if (volume>0) std::swap(t[1],t[2]); // inward normal
    const auto n=unit(normal(f.p,t));
    const auto* cad=model.face_by_id(surf.triangles[i].face_id);
    for (int id:t) {
      auto& a=f.nodes[id];
      if (face.grow) {a.dir+=n; a.name=face.name;}
      // 平面非生长区（对称面/进出口/远场等）的节点只保留切向约束，
      // 即使开启特征终止也允许 opening 随壁面棱柱顶缘切向移动，
      // 避免壁面与对称面/远场交界处整条边界层被错误截断为 0 层。
      // 只有显式声明为非壁面的平面开口（对称面/进出口/远场等）允许
      // 棱柱顶缘切向带动其节点；真实壁面与未声明面仍固定以保持 CAD 形状。
      else if (cad->surface_type!="plane" ||
               (terminate && !open_panels.contains(face.name))) a.fixed=true;
      else {
        const auto v=tangent(a,n);
        if (norm(v)>1e-6) a.constraints.push_back(unit(v));
      }
    }
  }
  for (std::size_t i=0;i<f.p.size();++i) {
    auto& a=f.nodes[i];
    f.eps=std::max(f.eps,1e-10*norm(f.p[i]-f.p.front()));
    if (a.name.empty()) continue;
    // Opt-in stair termination pins the trim curve instead of moving a
    // curved neighbour off its CAD surface. Interior crease nodes are pinned
    // below as well. They still have a single point shared by every level of the collapsed rim.
    if (terminate && (a.fixed || norm(a.dir)<1e-12)) {a.fixed=true; a.dir={}; continue;}
    if (a.fixed) throw std::invalid_argument("自由曲面边缘须终止在平面分区；相邻的光滑曲壁请一起选择："+a.name);
    const auto v=tangent(a,unit(a.dir));
    if (norm(v)<.7) {
      // 特征终止模式下，若壁面法向与非生长平面的切向约束不相容，
      // 回退为固定节点并终止该处边界层；相容交界（如壁面与对称面
      // 正交相接）继续正常生长，避免整条交界带被截断为 0 层。
      if (terminate) {a.fixed=true; a.dir={}; continue;}
      throw LayerCollision("生长方向与开口约束不兼容："+a.name,{a.name});
    }
    a.dir=unit(v);
    // Gap Factor is relative to the longest incident *base* edge,
    // not an edge of an adjoining non-growing panel.
    for (int j:a.near) {
      const auto& incident=f.edges.at(std::minmax(static_cast<int>(i),j));
      if (f.faces[incident[0]].grow || f.faces[incident[1]].grow)
        a.pitch=std::max(a.pitch,norm(f.p[i]-f.p[j]));
    }
  }
  // At a convex crease use equal *patch* weights: the two patches may
  // have very different triangle counts. Never average across an opening.
  if (polygon && terminate) {
    std::map<int,std::map<std::string,Vec3>> normals;
    for (const auto& [e,adj]:f.edges) {
      const auto& a=f.faces[adj[0]];
      const auto& b=f.faces[adj[1]];
      if (!a.grow || !b.grow || a.name==b.name) continue;
      const auto n=unit(normal(f.p,a.v)),w=unit(normal(f.p,b.v));
      if (dot(n,w)>.7) continue;
      for (int v:b.v) if (v!=e.first && v!=e.second && dot(n,f.p[v]-f.p[e.first])<0)
        for (int id:{e.first,e.second}) if (!f.nodes[id].fixed) normals.try_emplace(id);
    }
    for (const auto& face:f.faces) if (face.grow)
      for (int v:face.v) if (normals.contains(v)) normals[v][face.name]+=unit(normal(f.p,face.v));
    for (const auto& [v,sides]:normals) if (sides.size()==2) {
      const auto d=unit(sides.begin()->second)+unit(sides.rbegin()->second);
      if (norm(d)>.9) {f.nodes[v].dir=unit(d); f.nodes[v].bisect=true;}
    }
  }
  // 同一 patch 内的锐利凸折边（例如被合并到同一 walls 分区的台阶/方腔
  // 直角边）同样需要双面角平分线方向，避免把这些真实几何棱错误地当成
  // 特征固定点而整条截断边界层。
  {
    std::vector<std::vector<Vec3>> incident_normals(f.p.size());
    for (const auto& face:f.faces) if (face.grow) {
      const Vec3 n=unit(normal(f.p,face.v));
      for (int id:face.v) incident_normals[id].push_back(n);
    }
    std::map<int,Vec3> cand;
    for (const auto& [e,adj]:f.edges) {
      const auto& a=f.faces[adj[0]];
      const auto& b=f.faces[adj[1]];
      if (!a.grow || !b.grow) continue;
      const Vec3 n=unit(normal(f.p,a.v)),w=unit(normal(f.p,b.v));
      if (dot(n,w)>=.7) continue;
      auto opp=[&](const Facet& t) {
        for (int id:t.v) if (id!=e.first && id!=e.second) return id;
        return -1;
      };
      const int ob=opp(b);
      (void)ob;
      Vec3 d=n+w;
      const double L=norm(d);
      if (L<1e-12) continue;
      d=unit(d);
      if (dot(n,d)<.42 || dot(w,d)<.42) continue;
      for (int id:{e.first,e.second})
        if (!f.nodes[id].fixed && !f.nodes[id].bisect) cand[id]+=d;
    }
    for (const auto& [id,sum]:cand) {
      if (norm(sum)<1e-12) continue;
      const Vec3 d=unit(sum);
      bool ok=true;
      for (const Vec3& n:incident_normals[id]) if (dot(n,d)<.42) {ok=false; break;}
      if (ok) {f.nodes[id].dir=d; f.nodes[id].bisect=true;}
    }
  }
  for (const auto& face:f.faces) if (face.grow) {
    const auto n=unit(normal(f.p,face.v));
    for (int v:face.v) if (dot(n,f.nodes[v].dir)<(f.nodes[v].bisect?.42:.72)) {
      if (!terminate) throw LayerCollision("曲壁存在锐折或法向突变，请分区或细化："+face.name,{face.name});
      f.nodes[v].fixed=true; f.nodes[v].dir={};
    }
  }
  // 若可动平面开口的边界上存在固定壁面节点（如尖锐后缘/强折角），
  // 该开口整条连通边界随之固定，避免同一壁面三角形出现 0 层与非 0 层
  // 混合的塌缩台阶而破坏过渡带共形。
  if (terminate) {
    std::set<int> forced;
    bool changed = true;
    while (changed) {
      changed = false;
      for (const auto& face:f.faces) {
        if (face.grow || !open_panels.contains(face.name)) continue;
        bool has_fixed = false;
        for (int v:face.v) {
          if (f.nodes[v].name.empty()) continue;
          if (f.nodes[v].fixed || forced.contains(v)) {has_fixed = true; break;}
        }
        if (!has_fixed) continue;
        for (int v:face.v) {
          if (f.nodes[v].name.empty() || f.nodes[v].fixed) continue;
          if (forced.insert(v).second) changed = true;
        }
      }
    }
    for (int v:forced) {f.nodes[v].fixed = true; f.nodes[v].dir = {};}
  }
  return f;
}

double coord(Vec3 v,int k) {return k==0?v.x:k==1?v.y:v.z;}
struct Box {
  Vec3 lo{1e100,1e100,1e100},hi{-1e100,-1e100,-1e100};
  void add(Vec3 p) {
    lo={std::min(lo.x,p.x),std::min(lo.y,p.y),std::min(lo.z,p.z)};
    hi={std::max(hi.x,p.x),std::max(hi.y,p.y),std::max(hi.z,p.z)};
  }
  bool overlaps(const Box& b,double e) const {
    for (int d=0;d<3;++d) if (coord(lo,d)>coord(b.hi,d)+e || coord(b.lo,d)>coord(hi,d)+e) return false;
    return true;
  }
};
struct Tree {
  struct Branch {Box box; int start,end,left=-1,right=-1;};
  std::vector<Box> bounds;
  std::vector<int> ids;
  std::vector<Branch> nodes;
  double eps;
  Tree(const Front& f,bool swept):bounds(f.faces.size()),ids(f.faces.size()),eps(f.eps) {
    std::iota(ids.begin(),ids.end(),0);
    for (std::size_t i=0;i<f.faces.size();++i) for (int n:f.faces[i].v) {
      bounds[i].add(f.p[n]); if (swept) bounds[i].add(f.top[n]);
    }
    build(0,static_cast<int>(ids.size()));
  }
  int build(int start,int end) {
    Box b;
    for (int i=start;i<end;++i) {const auto& t=bounds[ids[i]];b.add(t.lo);b.add(t.hi);}
    const int index=static_cast<int>(nodes.size());nodes.push_back({b,start,end});
    if (end-start<=8) return index;
    const auto d=b.hi-b.lo; const int axis=d.x>d.y?(d.x>d.z?0:2):(d.y>d.z?1:2);
    const int mid=(start+end)/2;
    auto center=[&](int j){return coord(bounds[j].lo+bounds[j].hi,axis);};
    std::nth_element(ids.begin()+start,ids.begin()+mid,ids.begin()+end,[&](int x,int y){return center(x)<center(y);});
    const int a=build(start,mid),c=build(mid,end);
    nodes[index].left=a;nodes[index].right=c;return index;
  }
  template<class Fn> void visit(const Box& b,const Fn& fn,int i=0) const {
    const auto& branch=nodes[i]; if (!b.overlaps(branch.box,eps)) return;
    if (branch.left>=0) {visit(b,fn,branch.left);visit(b,fn,branch.right);return;}
    for (int j=branch.start;j<branch.end;++j) if (b.overlaps(bounds[ids[j]],eps)) fn(ids[j]);
  }
};

double intersect(const Front& f,Vec3 origin,Vec3 dir,Tri t) {
  const auto a=f.p[t[0]],u=f.p[t[1]]-a,v=f.p[t[2]]-a;
  const auto p=cross(dir,v);const double det=dot(u,p);
  if (std::abs(det)<1e-10*norm(u)*norm(v)) return -1;
  const auto s=origin-a,q=cross(s,u);
  const double x=dot(s,p)/det,y=dot(dir,q)/det;
  return x>=-1e-8 && y>=-1e-8 && x+y<=1+1e-8 ? dot(v,q)/det : -1;
}

// Predict the *first two* side contacts of the advancing front. No volume
// mesh, core topology or optional post-processor is involved. The two
// footprints share a bisector rail; their FV centres can see almost none
// of the long span of the rail on an acute dihedral.
struct Ray { Vec3 x,d; };
double fold_skew(const Ray& a,const Ray& b,const Ray& c,const Ray& d,double base,double h) {
  PolyMesh m;
  for (auto r:{a,b,c,d}) for(double t:{base,base+h}) m.points.push_back(r.x+r.d*t);
  auto centre=[&](int z){
    const Vec3 ref=(m.points[0]+m.points[1]+m.points[2]+m.points[3]+m.points[z]+m.points[z+1])/6.;
    Vec3 moment;double weight=0;
    for(auto& loop:cell_local_faces(Cell{"prism",{0,2,z,1,3,z+1},{}})){
      auto g=face_geometry(m.points,loop);
      Vec3 u=fv::area_center(m,loop,g)-ref;
      double v=std::abs(dot(u,g.normal))*g.area;
      moment+=u*v;weight+=v;
    }
    return ref+moment*(.75/weight);
  };
  auto x=centre(4),y=centre(6);Loop face{0,2,3,1};
  auto g=face_geometry(m.points,face);g.centroid=fv::area_center(m,face,g);
  auto u=g.centroid-x,t=y-x;double gap=dot(t,g.normal);
  if(!(std::abs(gap)>0))return 1.e9;
  double w=dot(u,g.normal)/gap;
  if(!(w>Criteria{}.min_face_weight && w<1-Criteria{}.min_face_weight))return 1.e9;
  return fv::relative_skew(m,face,g,u-t*w,.2*norm(t));
}

// Construct a medial rail in the original wall triangle. It becomes a real
// front vertex with its own clearance test, pitch, growth budget and core
// site. It never displaces any CAD edge, even at a material seam.
int seed_creases(Front& f,const PrismStats& spacing) {
  std::map<int,Ray> insert;
  auto ray=[&](int i){return Ray{f.p[i],f.nodes[i].dir};};
  for (auto& [e,adj]:f.edges){
    auto [i,j]=e;
    if(!f.nodes[i].bisect||!f.nodes[j].bisect||f.nodes[i].fixed||f.nodes[j].fixed)continue;
    auto& l=f.faces[adj[0]];auto& r=f.faces[adj[1]];
    if(!l.grow||!r.grow||l.name==r.name)continue;
    auto opposite=[&](Tri t){for(int v:t)if(v!=i&&v!=j)return v;return -1;};
    int k=opposite(l.v),q=opposite(r.v);
    if(f.nodes[k].fixed||f.nodes[q].fixed)continue;
    auto a=ray(i),b=ray(j),c=ray(k),d=ray(q);
    auto predict=[&](const Ray& u,const Ray& v){
      double h=spacing.heights_m[0];
      return std::max(fold_skew(a,b,u,v,0,h),fold_skew(a,b,u,v,h,spacing.heights_m[1]));
    };
    if(predict(c,d)<Criteria{}.skewness_fail-.01)continue;
    int best=-1; Ray site;double score=1.e20;
    for(int side:{0,1}){
      int id=adj[side];if(insert.contains(id))continue;
      auto opp=side?d:c;
      for(double t:{.50,.40,.60,.33})for(double bias:{0.,-.10,.10}){
        double u=(1.-t)*.5+bias,v=1.-t-u;
        Ray p{a.x*u+b.x*v+opp.x*t,unit(a.d*u+b.d*v+opp.d*t)};
        double skew=side?predict(c,p):predict(p,d);
        if(!(skew<3.65))continue;
        double worst=1.;
        for(auto edge:{std::pair{a,b},std::pair{b,opp},std::pair{opp,a}}) {
          for(double h:{0.,spacing.thickness_m}) {
            auto x=edge.first.x+edge.first.d*h,y=edge.second.x+edge.second.d*h,z=p.x+p.d*h;
            auto U=y-x,V=z-x;
            worst=std::min(worst,norm(cross(U,V))/(dot(U,U)+dot(V,V)+dot(y-z,y-z)));
          }
        }
        if(worst<.055)continue;
        double cost=skew+.16/worst;
        if(cost<score){site=p;score=cost;best=id;}
      }
    }
    if(best>=0)insert[best]=site;
  }
  for(auto& [id,p]:insert){
    auto g=f.faces[id];auto [a,b,c]=g.v;int v=int(f.p.size());
    f.p.push_back(p.x);Node n;n.name=g.name;n.dir=p.d;f.nodes.push_back(n);
    f.faces[id].v={a,b,v};f.faces.push_back({{b,c,v},g.name,true});f.faces.push_back({{c,a,v},g.name,true});
  }
  return int(insert.size());
}

// Subdivide a mixed wall triangle along the contour between pinned and moving
// vertices. Both incident facets share the same edge point; no CAD vertex,
// pinned trim, patch boundary or wall area is displaced. A short spoke or a
// blocked ray keeps its original termination instead of forcing a sliver.
void refine_trim(Front& f, const BoundaryLayer& layer, double scale) {
  const double thickness = layer_spacing(layer, scale).thickness_m;
  // A single fixed corner against a moving crease contributes only one
  // vertex to the rim mean, versus two complete rails. Forecast the face
  // weight at both ends of this stack. Terminate the nearer rail if the
  // predicted rim has insufficient clearance. Do not cascade via new pins.
  if (layer.polygon_walls) {
    std::set<int> stop;
    for (const auto& [e,adj]:f.edges) {
      auto [b,c]=e;
      if (!f.nodes[b].bisect || !f.nodes[c].bisect || f.nodes[b].fixed || f.nodes[c].fixed) continue;
      auto opposite=[&](int j) {
        for (int v:f.faces[j].v) if (v!=b && v!=c) return v;
        throw std::invalid_argument("退化的三角形");
      };
      int a=opposite(adj[0]),d=opposite(adj[1]);
      if (!f.nodes[a].fixed) std::swap(a,d);
      if (!f.nodes[a].fixed || f.nodes[d].fixed) continue;
      for (double t:{0.,thickness}) {
        auto pos=[&](int v){return f.p[v]+f.nodes[v].dir*t;};
        const Vec3 n=cross(pos(c)-pos(b),f.nodes[b].dir+f.nodes[c].dir);
        const double h=std::abs(dot(pos(a)-pos(b),n))/(2*layer.layers+3);
        const double w=std::abs(dot(pos(d)-pos(b),n))/3.;
        if (h<Criteria{}.min_face_weight*(h+w))
          stop.insert(norm(f.p[a]-f.p[b])<norm(f.p[a]-f.p[c])?b:c);
      }
    }
    for (int v:stop) {f.nodes[v].fixed=true; f.nodes[v].dir={};}
  }
  if(layer.polygon_walls)f.crease_sites=seed_creases(f,layer_spacing(layer,scale));
  const Tree search(f, false);
  std::map<Edge, int> splits;
  std::vector<std::vector<Vec3>> adjacent(f.nodes.size());
  for(const auto& face:f.faces) if(face.grow)for(int v:face.v) if(f.nodes[v].fixed) adjacent[v].push_back(unit(normal(f.p,face.v)));
  auto split = [&](int a, int b) {
    if (!f.nodes[a].fixed) std::swap(a, b);
    auto [it, added] = splits.try_emplace({a, b}, -1);
    if (!added) return it->second;
    const auto edge=f.p[b]-f.p[a];auto d=f.nodes[b].dir;
    if(f.nodes[b].bisect) {
      // A pinned corner connected to a distant bisector otherwise leaves a
      // long unsplit fan across the entire termination. Only split inside
      // the same smooth patch and advance along its own normal.
      if(!layer.polygon_walls||norm(edge)<6*thickness)return -1;
      const auto& pair=f.edges.at(std::minmax(a,b));
      auto& l=f.faces[pair[0]];auto& r=f.faces[pair[1]];
      if(!l.grow||!r.grow||l.name!=r.name)return -1;
      auto n=unit(normal(f.p,l.v)),m=unit(normal(f.p,r.v));
      if(dot(n,m)<.95)return -1;
      d=unit(n+m);
    }
    const double reserve = std::max(thickness, layer.gap_factor * f.nodes[b].pitch);
    const double reach = 2 * thickness + reserve;
    // Reserve about one stack width for the ramp and at least 40% of
    // the original edge for the new full prism. Recheck actual pitch and
    // swept triangles in plan_layers/validate_front after subdivision.
    // In a narrow curved strip a fixed fraction of the spoke can consume
    // more than one stack width. Use physical thickness for the ramp and
    // retain the original reserve and opposite-wall tests. Never shorten
    // a spoke which itself lies on the two-normal crease.
    const bool shoulder=layer.polygon_walls && !f.nodes[b].bisect &&
        std::any_of(f.nodes[b].near.begin(),f.nodes[b].near.end(),[&](int u){return f.nodes[u].bisect;});
    for (double t = std::max(shoulder?.19:.31, .8 * thickness / norm(edge)); t <= .60; t += .04) {
      const Vec3 x = f.p[a] + edge * t;
      if(layer.polygon_walls && std::any_of(adjacent[a].begin(),adjacent[a].end(),[&](Vec3 n){return dot(n,d)<.8 && dot(n,edge)>.07*norm(edge) && dot(n,edge*t+d*thickness)<1.10*thickness;})) continue;
      Box box;
      box.add(x);
      box.add(x + d * reach);
      bool blocked = false;
      search.visit(box, [&](int j) {
        const auto& g = f.faces[j];
        double gap = intersect(f, x, d, g.v);
        if (gap > f.eps && gap < thickness * (g.grow ? 2 : 1) + reserve) blocked = true;
      });
      if (blocked) continue;
      if(f.nodes[b].bisect)++f.trim_sites;
      if(shoulder && t<.31)++f.shoulder_sites;
      it->second = static_cast<int>(f.p.size());
      f.p.push_back(x);
      Node s;
      s.name = f.nodes[b].name;
      s.dir = d;
      f.nodes.push_back(s);
      break;
    }
    return it->second;
  };
  // Maximise the poorer triangle's mean-ratio quality when a quadrangle
  // admits two diagonals. Cyclic order always follows the source facet.
  auto quality = [&](int a, int b, int c) {
    const auto d = f.p[b] - f.p[a], e = f.p[c] - f.p[a];
    return norm(cross(d, e)) / (dot(d, d) + dot(e, e) + dot(d - e, d - e));
  };
  std::vector<std::vector<Facet>> grow_refined(f.faces.size());
  for (std::size_t fi = 0; fi < f.faces.size(); ++fi) {
    const auto& face = f.faces[fi];
    auto t = face.v;
    auto pin = [&](int i) { return f.nodes[i].fixed; };
    if (!face.grow || (pin(t[0]) == pin(t[1]) && pin(t[0]) == pin(t[2]))) {
      grow_refined[fi].push_back(face);
      continue;
    }
    auto& out = grow_refined[fi];
    while (pin(t[1]) != pin(t[2])) std::rotate(t.begin(), t.begin() + 1, t.end());
    auto [a, b, c] = t;
    int u = split(a, b), v = split(a, c);
    auto tri = [&](int i, int j, int k) { out.push_back({{i, j, k}, face.name, true}); };
    if (u < 0 && v < 0) {
      out.push_back(face);
      continue;
    }
    if (u < 0) {
      tri(a, b, v);
      tri(b, c, v);
      continue;
    }
    if (v < 0) {
      tri(a, u, c);
      tri(u, b, c);
      continue;
    }
    tri(a, u, v);
    if (std::min(quality(u, b, c), quality(u, c, v)) >
        std::min(quality(u, b, v), quality(b, c, v))) {
      tri(u, b, c);
      tri(u, c, v);
    } else {
      tri(u, b, v);
      tri(b, c, v);
    }
  }
  // 非生长开口面与生长面共享被拆分的边时必须同步插入新节点，保持共形；
  // 否则开口面会出现悬挂边，导致过渡带拼合失败。
  std::vector<Facet> refined;
  for (std::size_t fi = 0; fi < f.faces.size(); ++fi) {
    const auto& face = f.faces[fi];
    if (face.grow) {
      refined.insert(refined.end(), grow_refined[fi].begin(), grow_refined[fi].end());
      continue;
    }
    Loop poly;
    bool split_any = false;
    for (int k = 0; k < 3; ++k) {
      const int a = face.v[k], b = face.v[(k + 1) % 3];
      poly.push_back(a);
      for (const Edge& e : {Edge{a, b}, Edge{b, a}}) {
        const auto it = splits.find(e);
        if (it != splits.end() && it->second >= 0) {
          poly.push_back(it->second);
          split_any = true;
          break;
        }
      }
    }
    if (!split_any) {
      refined.push_back(face);
      continue;
    }
    // 凸多边形（边上含共线拆分点）耳切：跳过共线退化耳，避免产生零面积三角形。
    Loop rest = poly;
    bool clipped_any = false;
    while (rest.size() > 3) {
      bool clipped = false;
      const std::size_t n = rest.size();
      for (std::size_t k = 0; k < n; ++k) {
        const int a = rest[(k + n - 1) % n], b = rest[k], c = rest[(k + 1) % n];
        const Vec3 cr = cross(f.p[a] - f.p[b], f.p[c] - f.p[b]);
        const double scale = norm(f.p[a] - f.p[b]) * norm(f.p[c] - f.p[b]);
        if (!(scale > 0.0) || norm(cr) <= 1e-12 * scale) continue;
        refined.push_back({{a, b, c}, face.name, false});
        rest.erase(rest.begin() + static_cast<std::ptrdiff_t>(k));
        clipped = true;
        clipped_any = true;
        break;
      }
      if (!clipped) break;
    }
    if (rest.size() == 3) {
      const Vec3 cr = cross(f.p[rest[1]] - f.p[rest[0]], f.p[rest[2]] - f.p[rest[0]]);
      if (norm(cr) > 0.0) refined.push_back({{rest[0], rest[1], rest[2]}, face.name, false});
    } else if (!clipped_any) {
      refined.push_back(face);
    }
  }
  f.faces = std::move(refined);
  f.edges.clear();
  for (auto& a : f.nodes) {
    a.pitch = 0;
    a.near.clear();
  }
  for (int i = 0; i < int(f.faces.size()); ++i) {
    const auto& face = f.faces[i];
    auto t = face.v;
    for (int k = 0; k < 3; ++k) {
      const int a = t[k], b = t[(k + 1) % 3];
      f.edges[std::minmax(a, b)].push_back(i);
      if (face.grow)
        for (int v : {a, b}) f.nodes[v].pitch = std::max(f.nodes[v].pitch, norm(f.p[a] - f.p[b]));
    }
  }
  for (const auto& [e, ids] : f.edges) {
    if (ids.size() != 2) throw std::runtime_error("特征边加密产生未配对的边");
    auto [a, b] = e;
    f.nodes[a].near.push_back(b);
    f.nodes[b].near.push_back(a);
  }
}

// Broad phase on the original front, then impose clearance from every
// opposed hit. The last test after smoothing is geometric, not a ray test.
void plan_layers(Front& f,const BoundaryLayer& layer,double scale,const Walls& walls) {
  auto& s=f.stats;
  s=layer_spacing(layer,scale); s.freeform=true; s.curved=true;
  const bool stair=layer.collision_mode=="stair";
  if (layer.terminate_at_features && !stair) throw std::invalid_argument("特征终止需要阶梯模式");
  const double first=s.heights_m[0],required=s.thickness_m;
  if (layer.min_layers<1 || layer.min_layers>layer.layers || !(layer.gap_factor>=0 && layer.gap_factor<=5) || first<=f.eps)
    throw std::invalid_argument("请检查最少层数、间隙系数和首层高度");
  s.min_layers=stair?layer.min_layers:layer.layers;s.gap_factor=stair?layer.gap_factor:0;
  s.walls.assign(walls.begin(),walls.end());
  const Tree tree(f,false);
  double budget=std::numeric_limits<double>::infinity();
  for (std::size_t i=0;i<f.nodes.size();++i) {
    auto& a=f.nodes[i]; if (a.name.empty()) continue;
    a.limit=required;
    if (a.fixed) continue;
    const double reach=2.6*required+s.gap_factor*a.pitch;
    Box b; b.add(f.p[i]); b.add(f.p[i]+a.dir*reach);
    tree.visit(b,[&](int j) {
      const auto& g=f.faces[j];
      if (std::find(g.v.begin(),g.v.end(),static_cast<int>(i))!=g.v.end()) return;
      const double gap=intersect(f,f.p[i],a.dir,g.v);
      if (!(gap>f.eps && gap<=reach)) return;
      const int fronts=g.grow?2:1;
      const double reserve=stair?std::max(.20*gap,layer.gap_factor*a.pitch):
          (layer.collision_mode=="compress" && gap<=required*fronts*(1+1e-9)?.2*gap:0.);
      const double cap=(gap-reserve)/fronts;
      if (cap<budget) {
        budget=cap;s.gap_m=gap;s.fronts=fronts;s.limiting_walls={a.name,g.name};
      }
      a.limit=std::min(a.limit,cap);
    });
  }
  if ((layer.collision_mode=="strict" && budget<=required*(1+1e-9)) || budget<first*s.min_layers-f.eps) {
    std::ostringstream msg;
    msg<<"边界层相撞："<<s.limiting_walls.front()<<" ↔ "<<s.limiting_walls.back()<<"，局部射线间隙 "
       <<s.gap_m*1000<<" mm。"<<(stair?"预留核心后无法保留首层和最少层数。":"请减小层厚或选择阶梯减层。");
    throw LayerCollision(msg.str(),s.limiting_walls);
  }
  // Monotone graph relaxation. Never raise a clearance cap. Bound the
  // change of total offset, then the discrete count, then growth rate.
  auto relax=[&](auto update) {
    std::queue<int> q;std::vector<bool> queued(f.nodes.size());
    for (int i=0;i<static_cast<int>(f.nodes.size());++i) if (!f.nodes[i].name.empty()) {q.push(i);queued[i]=true;}
    while (!q.empty()) {
      const int i=q.front();q.pop();queued[i]=false;
      for (int j:f.nodes[i].near) if (!f.nodes[j].name.empty() && update(f.nodes[i],f.nodes[j],norm(f.p[i]-f.p[j])) && !queued[j]) {
        q.push(j);queued[j]=true;
      }
    }
  };
  relax([](const Node& a,Node& b,double d){
    if (b.limit<=a.limit+.32*d) return false;
    b.limit=a.limit+.32*d;return true;
  });
  for (auto& a:f.nodes) if (!a.name.empty()) {
    if (a.fixed) {a.n=0; continue;}
    a.n=layer.layers;
    while (a.n>s.min_layers && first*a.n>a.limit+f.eps) --a.n;
  }
  relax([](const Node& a,Node& b,double){if (a.fixed || b.fixed || b.n<=a.n+1) return false;b.n=a.n+1;return true;});
  for (auto& a:f.nodes) if (a.n) {
    auto local=layer;local.layers=a.n;local.first_layer_height=first/scale;local.total_thickness.reset();
    auto profile=layer_spacing(local,scale);
    limit_spacing(profile,std::max(first*a.n,a.limit)); a.growth=profile.actual_growth;
  }
  relax([](const Node& a,Node& b,double){
    if (!a.n || !b.n || b.growth<=a.growth+.035) return false;
    b.growth=a.growth+.035;return true;
  });
  s.minimum_total_m=required; s.minimum_growth=layer.growth_ratio;
  f.top=f.p;
  for (std::size_t i=0;i<f.nodes.size();++i) {
    auto& a=f.nodes[i];if (!a.n) continue;
    for (int k=0;k<a.n;++k) a.height=a.height*a.growth+first;
    if (a.height>a.limit+f.eps) throw LayerCollision("局部法向推进超出间隙："+a.name,{a.name});
    f.top[i]+=a.dir*a.height;
    s.minimum_total_m=std::min(s.minimum_total_m,a.height);s.max_thickness_m=std::max(s.max_thickness_m,a.height);
    s.minimum_growth=std::min(s.minimum_growth,a.growth);s.max_growth=std::max(s.max_growth,a.growth);
  }
  s.compressed=s.minimum_total_m<required-f.eps;
  Walls covered;
  if (s.fronts) s.remaining_gap_m=s.gap_m-std::min(budget,required)*s.fronts;
  for (const auto& face:f.faces) if (face.grow) {
    int lo=layer.layers,hi=0;bool adjusted=false;
    for (int i:face.v) {
      const auto& a=f.nodes[i];lo=std::min(lo,a.n);hi=std::max(hi,a.n);adjusted|=a.height<required-f.eps;
    }
    // At a fixed trim the stack collapses onto one vertex. Keep complete
    // layers in the adjacent row, rather than placing a thin transition
    // tetrahedron on top of every prism in a wide band of stair steps.
    if (lo && (hi-lo>1 || lo<s.min_layers)) throw std::logic_error("invalid stair profile");
    if (hi-lo>1) ++s.transition_polyhedra;
    else for (int k=lo;k<hi;++k) {
      int more=0; for (int i:face.v) more+=f.nodes[i].n>k;
      s.transition_tets+=more==1;s.transition_pyramids+=more==2;
    }
    if (lo) covered.insert(face.name);
    if (!hi) ++s.bare_facets;
    s.wedge_count+=lo;++s.columns;++s.depth_histogram[lo];s.reduced_columns+=lo<layer.layers;
    if (adjusted) ++s.adjusted_columns[face.name];
  }
  for (const auto& wall:walls) if (!covered.contains(wall))
    throw LayerCollision("特征终止后无完整棱柱，请细化该壁面："+wall,{wall});
  if (s.count()+s.transition_tets+s.transition_pyramids+s.transition_polyhedra>1500000) throw std::invalid_argument("自由曲面棱柱层超过 150 万单元，请调整尺寸");
}

// Non-growing planar neighbours inherit the moving rim. Solve for a
// tangential displacement field; crease points stay on both planes.
void move_openings(Front& f) {
  for (int iter=0;iter<600;++iter) {
    double delta=0;
    for (std::size_t i=0;i<f.nodes.size();++i) {
      const auto& a=f.nodes[i]; if (a.n || a.fixed) continue;
      Vec3 avg;
      for (int j:a.near) avg+=f.top[j]-f.p[j];
      const auto p=f.p[i]+tangent(a,avg/static_cast<double>(a.near.size()));
      delta=std::max(delta,norm(p-f.top[i]));f.top[i]=p;
    }
    if (delta<f.eps) return;
  }
}

// Conservative separating-axis test on swept triangular hulls. A disjoint
// projection proves separation for every intermediate position, including
// oblique contacts missed by vertex rays. Never silently discard a column.
bool separated(const Front& f,Tri a,Tri b,bool movingB) {
  std::array<Vec3,6> x,y;
  for (int k=0;k<3;++k) {
    x[k]=f.p[a[k]];x[k+3]=f.top[a[k]];
    y[k]=movingB?f.p[b[k]]:f.top[b[k]];y[k+3]=f.top[b[k]];
  }
  auto axis=[&](Vec3 n) {
    const double len=norm(n); if (len<=f.eps*f.eps) return false;
    double lo=1e100,hi=-1e100,low=1e100,high=-1e100;
    for (int i=0;i<6;++i) {
      const double u=dot(x[i]-x[0],n),v=dot(y[i]-x[0],n);
      lo=std::min(lo,u);hi=std::max(hi,u);low=std::min(low,v);high=std::max(high,v);
    }
    return lo>high+len*f.eps || low>hi+len*f.eps;
  };
  for (auto* p:{&x,&y}) {
    const auto& v=*p;
    for (int i=0;i<6;++i) for (int j=i+1;j<6;++j) for (int k=j+1;k<6;++k)
      if (axis(cross(v[j]-v[i],v[k]-v[i]))) return true;
  }
  for (int i=0;i<6;++i) for (int j=i+1;j<6;++j)
    for (int k=0;k<6;++k) for (int l=k+1;l<6;++l)
      if (axis(cross(x[j]-x[i],y[l]-y[k]))) return true;
  return false;
}
void validate_front(const Front& f,bool openings=true) {
  const Tree tree(f,true);
  for (int i=0;i<static_cast<int>(f.faces.size());++i) {
    const auto& face=f.faces[i];
    const auto n=normal(f.p,face.v),nn=normal(f.top,face.v);
    if (dot(n,nn)<1e-3*dot(n,n)) throw LayerCollision("前沿局部翻转或开口折叠，请减小层厚："+face.name,{face.name});
    if (!face.grow) continue;
    tree.visit(tree.bounds[i],[&](int j) {
      const auto& other=f.faces[j]; if (other.grow && j<=i) return;
      if (!openings && !other.grow) return;
      for (int a:face.v) for (int b:other.v) if (a==b) return;
      if (!separated(f,face.v,other.v,other.grow))
        throw LayerCollision("非相邻推进区域相交："+face.name+" ↔ "+other.name+"，请细化或减小层厚",{face.name,other.name});
    });
  }
}

// Re-triangulate planar openings in the remaining space. Reuse every wall
// rim segment, but allow new subdivisions along straight panel intersections.
// Curved non-growing panels retain their original, fixed surface mesh.
#ifdef MESHFLOW_HAS_GMSH
void remesh_panels(Front& f,double size) {
  namespace geo=gmsh::model::geo;
  namespace mesh=gmsh::model::mesh;
  // 存在固定特征节点时保留原冻结开口三角面（与原行为一致），
  // 避免尖锐后缘等局部固定特征附近的核心面拓扑被重划改变。
  if (std::any_of(f.nodes.begin(),f.nodes.end(),[](const auto& n){return n.fixed;})) return;
  // 按同 patch 连通分量拆分非生长面，并只重划平面分量；曲面/多平面
  // 分量保留原三角面。这样同一 patch 名含多个平面（如两侧对称面）
  // 或存在固定修形节点时，也不会放弃重划平面开口。
  std::vector<std::vector<int>> adj(f.faces.size());
  for (const auto& [e,pair]:f.edges) {
    const int a=pair[0],b=pair[1];
    if (a!=b && !f.faces[a].grow && !f.faces[b].grow && f.faces[a].name==f.faces[b].name) {
      adj[a].push_back(b);adj[b].push_back(a);
    }
  }
  std::vector<int> comp(f.faces.size(),-1);
  std::vector<std::string> comp_name;
  std::vector<bool> planar;
  for (std::size_t i=0;i<f.faces.size();++i) {
    if (f.faces[i].grow || comp[i]>=0) continue;
    const int cid=static_cast<int>(comp_name.size());
    comp_name.push_back(f.faces[i].name);
    std::vector<int> members;
    std::queue<int> q;q.push(static_cast<int>(i));comp[i]=cid;
    while (!q.empty()) {
      const int u=q.front();q.pop();members.push_back(u);
      for (int v:adj[u]) if (comp[v]<0) {comp[v]=cid;q.push(v);}
    }
    const auto& first=f.faces[members.front()];
    const Vec3 p0=f.p[first.v[0]];
    const Vec3 n0=unit(normal(f.p,first.v));
    const double tol=std::max(1e-9,f.eps*10);
    bool flat=true;
    for (int u:members) {
      const auto& face=f.faces[u];
      const Vec3 cr=cross(f.p[face.v[1]]-f.p[face.v[0]],f.p[face.v[2]]-f.p[face.v[0]]);
      if (!(norm(cr)>0)) continue;
      const Vec3 n=unit(cr);
      if (dot(n,n0)<1.0-1e-6) {flat=false;break;}
      for (int v:face.v) if (std::abs(dot(f.p[v]-p0,n0))>tol) {flat=false;break;}
      if (!flat) break;
    }
    planar.push_back(flat);
  }
  std::map<int,std::map<int,int>> contours;
  std::vector<int> incidence(f.nodes.size());
  std::set<Edge> rim;
  std::set<int> rim_nodes;
  for (const auto& [e,pair]:f.edges) {
    const auto& a=f.faces[pair[0]];const auto& b=f.faces[pair[1]];
    if (a.name==b.name || (a.grow && b.grow)) continue;
    ++incidence[e.first];++incidence[e.second];
    if (a.grow || b.grow) {
      rim.insert(e);
      rim_nodes.insert(e.first);rim_nodes.insert(e.second);
    }
    for (int side=0;side<2;++side) {
      const int fi=pair[side];
      const auto& face=f.faces[fi];
      if (face.grow) continue;
      const int cid=comp[fi];
      if (cid<0 || !planar[cid]) continue;
      const auto& t=face.v;
      for (int k=0;k<3;++k) if (Edge(std::minmax(t[k],t[(k+1)%3]))==e) {
        if (!contours[cid].emplace(t[k],t[(k+1)%3]).second)
          throw std::runtime_error("开口轮廓分叉："+face.name);
        break;
      }
    }
  }
  if (contours.empty()) return;
  gmsh::model::add("meshflow-panels");
  std::map<int,int> vertices; std::map<Edge,int> lines;
  auto point=[&](int i){
    const auto v=f.top[i];
    if (!vertices.contains(i)) vertices[i]=geo::addPoint(v.x,v.y,v.z,size);
    return vertices.at(i);
  };
  std::map<int,std::string> patches;
  for (auto& [cid,edges]:contours) {
    std::vector<std::pair<double,int>> wires;
    while (!edges.empty()) {
      Loop loop;
      int id=edges.begin()->first,first=id;
      do {
        if (!edges.contains(id)) throw std::runtime_error("开口边不闭合："+comp_name[cid]);
        if (f.nodes[id].n || incidence[id]!=2 || f.nodes[id].constraints.size()!=2 || rim_nodes.contains(id))
          loop.push_back(id);
        const int next=edges.at(id); edges.erase(id);id=next;
      } while (id!=first);
      if (loop.size()<3) throw std::runtime_error("开口轮廓退化："+comp_name[cid]);
      Loop tags;Vec3 area;
      for (std::size_t j=0;j<loop.size();++j) {
        const int a=loop[j],b=loop[(j+1)%loop.size()];const Edge e=std::minmax(a,b);
        if (!lines.contains(e)) {
          lines[e]=geo::addLine(point(e.first),point(e.second));
          if (rim.contains(e)) geo::mesh::setTransfiniteCurve(lines[e],2);
        }
        tags.push_back(lines.at(e)*(a<b?1:-1));
        area+=cross(f.top[a]-f.top[first],f.top[b]-f.top[first]);
      }
      wires.emplace_back(norm(area),geo::addCurveLoop(tags));
    }
    std::sort(wires.rbegin(),wires.rend()); Loop ids;
    for (auto w:wires) ids.push_back(w.second);
    patches[geo::addPlaneSurface(ids)]=comp_name[cid];
  }
  geo::synchronize();
  gmsh::option::setNumber("Mesh.MeshSizeMin",0);
  gmsh::option::setNumber("Mesh.MeshSizeMax",size);
  mesh::generate(2);
  Front g;g.eps=f.eps;g.stats=f.stats;
  std::vector<bool> keep(f.nodes.size(),false);
  for (std::size_t i=0;i<f.faces.size();++i) {
    const auto& face=f.faces[i];
    if (face.grow || comp[i]<0 || !planar[comp[i]])
      for (int v:face.v) keep[v]=true;
  }
  std::map<int,int> kept;
  for (int i=0;i<static_cast<int>(f.nodes.size());++i) if (keep[i]) {
    kept[i]=static_cast<int>(g.nodes.size());g.nodes.push_back(f.nodes[i]);
    g.top.push_back(f.top[i]);g.p.push_back(f.p[i]);
  }
  auto add=[&](Facet face){
    for (int j=0;j<3;++j) g.edges[std::minmax(face.v[j],face.v[(j+1)%3])].push_back(static_cast<int>(g.faces.size()));
    g.faces.push_back(face);
  };
  for (std::size_t i=0;i<f.faces.size();++i) {
    auto face=f.faces[i];
    if (!face.grow && comp[i]>=0 && planar[comp[i]]) continue;
    for (int& v:face.v) v=kept.at(v);
    add(face);
  }
  std::vector<std::size_t> tags,tris; std::vector<double> xyz,param;
  std::map<std::size_t,int> index;
  for (const auto& [i,tag]:vertices) if (kept.contains(i)) {
    mesh::getNodes(tags,xyz,param,0,tag,false,false);
    if (tags.size()!=1) throw std::runtime_error("开口节点对应失败");
    index[tags.front()]=kept.at(i);
  }
  mesh::getNodes(tags,xyz,param,-1,-1,false,false);
  for (std::size_t j=0;j<tags.size();++j) if (!index.contains(tags[j])) {
    const Vec3 v{xyz[3*j],xyz[3*j+1],xyz[3*j+2]};
    index[tags[j]]=static_cast<int>(g.nodes.size());g.nodes.emplace_back();g.top.push_back(v);g.p.push_back(v);
  }
  for (const auto& [tag,name]:patches) {
    mesh::getElementsByType(2,tags,tris,tag);
    for (std::size_t k=0;k<tris.size();k+=3) add({{index.at(tris[k]),index.at(tris[k+1]),index.at(tris[k+2])},name,false});
  }
  for (const auto& e:g.edges) if (e.second.size()!=2) throw std::runtime_error("开口重划后存在非共形边");
  f=std::move(g);
}

#endif

// The final triangular front is a discrete, frozen shell. Preserve node
// tags and verify every boundary triangle before joining any wall stacks.
// Refine long interior chords spanning two advancing fronts. Splitting
// the entire edge star (not just the first incident tetrahedron) avoids
// hanging nodes. Neither endpoints nor any frozen boundary faces move.
void bisect_gaps(const Front& f,double size,std::vector<Vec3>& p,std::vector<Cell>& cells) {
  std::map<Edge,Loop> stars;
  for (int i=0;i<int(cells.size());++i) {
    const auto& t=cells[i].nodes;
    for (int a:t) for (int b:t) if (a<b && b<int(f.nodes.size())) {
      if (!f.nodes[a].n || !f.nodes[b].n) continue;
      const auto d=p[b]-p[a];
      const double length=norm(d);
      if (length<size*.9 || dot(d,f.nodes[a].dir)<.45*length ||
          dot(d,f.nodes[b].dir)>-.45*length || f.edges.contains({a,b})) continue;
      stars[{a,b}].push_back(i);
    }
  }
  std::vector<std::pair<double,Edge>> order;
  for (const auto& [e,ids]:stars) order.emplace_back(norm(p[e.first]-p[e.second]),e);
  std::sort(order.rbegin(),order.rend());
  // An element can contain several marked chords. Track both children
  // in the remaining stars, so adjacent triangles get the same diagonal.
  for (const auto& [len,e]:order) {
    auto [a,b]=e;
    Loop ring;
    for (int i:stars.at(e)) {
      const auto& t=cells[i].nodes;
      if (std::find(t.begin(),t.end(),a)!=t.end() && std::find(t.begin(),t.end(),b)!=t.end())
        ring.push_back(i);
    }
    if (ring.size()<3) continue;
    if (cells.size()+ring.size()+f.stats.count()>1500000) break;
    const int mid=static_cast<int>(p.size());
    p.push_back((p[a]+p[b])*.5);
    for (int i:ring) {
      auto other=cells[i];
      for (int& v:cells[i].nodes) if (v==a) v=mid;
      for (int& v:other.nodes) if (v==b) v=mid;
      for (int u:other.nodes) for (int v:other.nodes) if (u<v) {
        auto it=stars.find({u,v});
        if (it!=stars.end()) it->second.push_back(static_cast<int>(cells.size()));
      }
      cells.push_back(std::move(other));
    }
  }
}

PolyMesh fill_core(const Front& f,double size,const PatchTypes& types,bool grade,const GeometryModel& model,
                   const Recipe& recipe,MeshResult& result) {
  auto points=f.top;std::vector<Cell> cells;
  Boundary boundary;
  for(const auto& face:f.faces)boundary.emplace(key({face.v[0],face.v[1],face.v[2]}),face.name);
  backend::record_surface(f.top,boundary,result);
  backend::record(result,{{"dual",recipe.boundary_layer->honeycomb?"meshflow-restricted":"none"}});
  if(recipe.backend.volume=="netgen" || recipe.backend.volume.starts_with("ext-")){
    const auto field=backend::sizes(model,recipe,resolve_selections(model,recipe),result);
    auto body=backend::fill(model,field,model.length_unit,f.top,boundary,result,recipe.backend);
    points=std::move(body.points);cells=std::move(body.cells);
    if(cells.size()+f.stats.count()+f.stats.transition_pyramids+f.stats.transition_tets>1500000)
      throw std::runtime_error("layered provider exceeded 1.5M cell budget");
    backend::record(result,{{"volume",recipe.backend.volume},{"optimizer",recipe.backend.volume=="netgen"?"netgen-native":"external-see-fill"}});
  }else{
#ifdef MESHFLOW_HAS_GMSH
  namespace geo=gmsh::model::geo;
  namespace mesh=gmsh::model::mesh;
  gmsh::model::add("meshflow-frozen-front");
  const int tag=gmsh::model::addDiscreteEntity(2);
  std::vector<std::size_t> ids(f.p.size()),tris;
  std::iota(ids.begin(),ids.end(),1);
  std::vector<double> coords;
  for (auto v:f.top) coords.insert(coords.end(),{v.x,v.y,v.z});
  mesh::addNodes(2,tag,ids,coords);
  for (const auto& face:f.faces) {
    const auto [a,b,c]=face.v;
    for (int i:{a,c,b}) tris.push_back(i+1);
  }
  mesh::addElementsByType(tag,2,{},tris);
  geo::addVolume({geo::addSurfaceLoop({tag})});geo::synchronize();
  gmsh::option::setNumber("Mesh.MeshOnlyEmpty",1);
  gmsh::option::setNumber("Mesh.Renumber",0);
  // 蜂窝边界层依赖母四面体质量：auto 模式下优先用 Frontal-Delaunay，
  // 避免薄后缘等细长区域被 Delaunay 切出低质量四面体并残留到最终网格。
  const bool honeycomb_core = recipe.boundary_layer && recipe.boundary_layer->honeycomb;
  int alg = (recipe.backend.volume == "gmsh-frontal" ||
             (honeycomb_core && recipe.backend.volume == "auto")) ? 4 : 1;
  gmsh::option::setNumber("Mesh.Algorithm3D",alg);
  backend::record(result,{{"volume",alg==4?"gmsh-frontal":"gmsh-delaunay"},{"algorithm3d",alg}});
  gmsh::option::setNumber("Mesh.MeshSizeMin",0);
  gmsh::option::setNumber("Mesh.MeshSizeMax",size);
  gmsh::option::setNumber("Mesh.OptimizeNetgen",0);
  gmsh::option::setNumber("Mesh.OptimizeThreshold",.5);
  mesh::generate(3);
  try { mesh::optimize("Netgen",false,3); backend::record(result,{{"optimizer","gmsh-Netgen"}}); }
  catch (const std::exception& e) {mesh::optimize("",false,4);backend::record(result,{{"optimizer","gmsh-default"},{"optimizer_fallback_reason",e.what()}});}
  std::vector<double> params;
  mesh::getNodes(ids,coords,params,-1,-1,false,false);
  std::map<std::size_t,int> index;
  for (std::size_t i=0;i<ids.size();++i) {
    const auto id=ids[i];const Vec3 p{coords[3*i],coords[3*i+1],coords[3*i+2]};
    if (id && id<=f.p.size()) {
      if (norm(f.top[id-1]-p)>f.eps) throw std::runtime_error("核心填充改变了共形接口节点");
      index[id]=static_cast<int>(id-1);
    } else {index[id]=static_cast<int>(points.size());points.push_back(p);}
  }
  std::vector<std::size_t> tets;
  mesh::getElementsByType(4,ids,tets);
  if (tets.empty() || tets.size()%4 || tets.size()/4+f.stats.count()+f.stats.transition_pyramids+f.stats.transition_tets>1500000)
    throw std::runtime_error("自由曲面核心填充失败或超过 150 万单元");
  for (std::size_t i=0;i<tets.size();i+=4) {
    Loop c; for (int j=0;j<4;++j) c.push_back(index.at(tets[i+j]));
    cells.push_back({"tet",std::move(c),{}});
  }
#else
    throw std::invalid_argument("Gmsh layer fill is not compiled");
#endif
  }
  if (grade) bisect_gaps(f,size,points,cells);
  auto core=from_cells(points,cells,boundary,types);
  std::size_t count=0;
  for (const auto& face:core.faces) if (face.neighbour<0) {
    if (!boundary.contains(key(face.nodes))) throw std::runtime_error("核心网格修改了冻结三角面");
    ++count;
  }
  if (count!=f.faces.size()) throw std::runtime_error("自由曲面与核心之间存在未配对面");
  backend::signature(core,result);
  return core;
}

PolyMesh join(Front& f,std::vector<Vec3> points,std::vector<Cell> cells,const PatchTypes& types) {
  const int core_count=static_cast<int>(cells.size());
  std::vector<Loop> stack(f.nodes.size());
  const auto& s=f.stats;
  for (std::size_t i=0;i<f.nodes.size();++i) {
    const auto& a=f.nodes[i];
    double h=s.heights_m.front(),depth=0;
    for (int k=0;k<a.n;++k) {
      stack[i].push_back(static_cast<int>(points.size()));points.push_back(f.p[i]+a.dir*depth);
      depth+=h;h*=a.growth;
    }
    stack[i].push_back(static_cast<int>(i));
  }
  Boundary boundary; std::map<Loop,int> targets;std::set<int> transitions;
  auto outer=[&](Loop loop,const std::string& name) {
    if (!boundary.emplace(key(loop),name).second) throw std::runtime_error("自由曲面边界重复");
  };
  for (const auto& face:f.faces) {
    const auto [x,y,z]=face.v;
    if (!face.grow) {outer({x,y,z},face.name);continue;}
    const int n=std::min({f.nodes[x].n,f.nodes[y].n,f.nodes[z].n});
    const auto &a=stack[x],&b=stack[y],&c=stack[z];
    outer({a[0],b[0],c[0]},face.name);targets.emplace(key({a[0],b[0],c[0]}),n);
    for (int k=0;k<n;++k) {
      if (!(prism_scaled_jacobian({points[a[k]],points[b[k]],points[c[k]],points[a[k+1]],points[b[k+1]],points[c[k+1]]})>1e-9))
        throw LayerCollision("自由曲面棱柱局部翻转："+face.name+"，第 "+std::to_string(k+1)+" 层",{face.name});
      cells.push_back({"prism",{a[k],b[k],c[k],a[k+1],b[k+1],c[k+1]}, {}});
    }
    // One advancing corner closes as a tetrahedron; two as a pyramid.
    // Its quad base is exactly the side face of the adjacent full wedge.
    // Every cell on a shared edge uses the very same stack, including rims.
    const auto at=[&](int i,int layer){return stack[i][std::min(f.nodes[i].n,layer)];};
    const int hi=std::max({f.nodes[x].n,f.nodes[y].n,f.nodes[z].n});
    const auto start=cells.size();
    if (hi>n) transitions.insert(static_cast<int>(start));
    for (int level=n;level<hi;++level) {
      Tri v=face.v;
      int more=0; for (int i:v) more+=f.nodes[i].n>level;
      if (more==1) {
        int apex=-1; for (int i:v) if (f.nodes[i].n>level) apex=at(i,level+1);
        cells.push_back({"tet",{at(x,level),at(y,level),at(z,level),apex},{}});
      } else {
        while (f.nodes[v[2]].n>level) std::rotate(v.begin(),v.begin()+1,v.end());
        cells.push_back({"pyramid",{at(v[0],level),at(v[0],level+1),at(v[1],level+1),
                                    at(v[1],level),at(v[2],level)}, {}});
      }
      // Test each base corner BEFORE any winding normalization.
      const auto& ids=cells.back().nodes;
      const int base=static_cast<int>(ids.size())-1;
      for (int k=0;k<base;++k) {
        const auto o=points[ids[k]],u=points[ids[(k+1)%base]]-o,w=points[ids[(k+base-1)%base]]-o,
                   h=points[ids.back()]-o;
        if (!(dot(cross(u,w),h)>1e-9*norm(u)*norm(w)*norm(h)))
          throw LayerCollision("阶梯过渡局部翻转："+face.name+"，第 "+std::to_string(level+1)+" 层",{face.name});
      }
    }
    // Agglomerate the validated fan at a fixed trim. The radial cross-sections
    // between thin wedges are very skewed. Remove only those internal caps;
    // every side subface remains identical to its neighbour, including prisms.
    if (cells.size()>start+1) {
      std::map<Loop,Loop> skin;
      for (std::size_t i=start;i<cells.size();++i) for (const auto& loop:cell_local_faces(cells[i])) {
        const auto k=key(loop);
        if (!skin.erase(k)) skin.emplace(k,loop);
      }
      Cell rim;
      for (auto& [ids,loop]:skin) {
        rim.nodes.insert(rim.nodes.end(),ids.begin(),ids.end());
        rim.faces.push_back(std::move(loop));
      }
      std::sort(rim.nodes.begin(),rim.nodes.end());
      rim.nodes.erase(std::unique(rim.nodes.begin(),rim.nodes.end()),rim.nodes.end());
      cells.resize(start);cells.push_back(std::move(rim));
    }
  }
  for (const auto& [edge,ids]:f.edges) {
    const auto& p=f.faces[ids[0]];const auto& q=f.faces[ids[1]];
    if (p.grow==q.grow) continue;
    const auto& name=p.grow?q.name:p.name;
    const auto& a=stack[edge.first];const auto& b=stack[edge.second];
    for (std::size_t k=1;k<std::min(a.size(),b.size());++k) outer({a[k-1],b[k-1],b[k],a[k]},name);
    if (a.size()!=b.size()) {
      const auto& longer=a.size()>b.size()?a:b;
      outer({a.back(),b.back(),longer[longer.size()-2]},name);
    }
  }
  auto mesh=from_cells(points,cells,boundary,types);
  mesh.transition_cells=std::move(transitions);
  mesh.requested_layers=static_cast<int>(s.heights_m.size());
  std::size_t external=0,interfaces=0;
  for (int i=0;i<static_cast<int>(mesh.faces.size());++i) {
    const auto& face=mesh.faces[i];
    if (face.neighbour>=0) {
      if ((face.owner<core_count)!=(face.neighbour<core_count)) ++interfaces;
      continue;
    }
    ++external;
    const auto k=key(face.nodes);
    if (!boundary.contains(k)) throw std::runtime_error("过渡带存在未配对的开口");
    if (auto it=targets.find(k);it!=targets.end()) mesh.layer_depths[i]=it->second;
  }
  if (external!=boundary.size() || interfaces+s.bare_facets!=s.columns || mesh.layer_depths.size()!=s.columns)
    throw std::runtime_error("自由曲面阶梯过渡共形校验失败");
  return mesh;
}
Front prepare_front(const GeometryModel& model,const TessellatedGeometry& surface,const Walls& walls,
                    const BoundaryLayer& layer,const std::set<std::string>& open_panels) {
  auto front=make_front(model,surface,walls,layer.terminate_at_features,layer.polygon_walls,open_panels);
  if (layer.honeycomb) {
    if (!layer.terminate_at_features || layer.collision_mode!="stair" || layer.layers<2)
      throw std::invalid_argument("蜂窝核心需要阶梯减层、特征收口及至少两层棱柱");
    refine_trim(front,layer,model.length_unit);
  }
  plan_layers(front,layer,model.length_unit,walls);
  move_openings(front);validate_front(front);
  return front;
}
} // namespace

PrismStats preview_freeform(const GeometryModel& model,const TessellatedGeometry& surface,const Walls& walls,
                            const BoundaryLayer& layer) {
  return prepare_front(model,surface,walls,layer,{}).stats;
}
void generate_freeform(const GeometryModel& model,const TessellatedGeometry& surface,const Recipe& recipe,
                       const Walls& walls,const PatchTypes& types,MeshResult& result) {
  const bool honey=recipe.boundary_layer->honeycomb;
  if (honey && (!(recipe.algorithm=="polyhedral" || recipe.polyhedral.enabled) || recipe.polyhedral.strategy!="native"))
    throw std::invalid_argument("蜂窝过渡仅适用于原生多面体填充");
  std::set<std::string> open_panels;
  for (const auto& [name, kind] : types)
    if (kind.first != "wall") open_panels.insert(name);
  auto front=prepare_front(model,surface,walls,*recipe.boundary_layer,open_panels);
  backend::record(result,{{"front_rails",{{"crest",front.crease_sites},{"termination",front.trim_sites},{"shoulder",front.shoulder_sites},{"stage","before-clearance-and-fill"}}}});
  if(recipe.backend.surface=="gmsh"){
#ifdef MESHFLOW_HAS_GMSH
    remesh_panels(front,result.global_size*model.length_unit);
#else
    throw std::invalid_argument("Gmsh opening remesh is not compiled");
#endif
  }else{
    // Keep the supplied panel triangulation when the front is already closed.
    validate_front(front);
    backend::record(result,{{"panels","native-validated-frozen"}});
  }
  auto core=fill_core(front,result.global_size*model.length_unit,types,recipe.boundary_layer->polygon_walls,model,recipe,result);
  providers::capture(core,"parent");
  const bool poly=recipe.algorithm=="polyhedral" || recipe.polyhedral.enabled;
  const bool graph=poly && recipe.polyhedral.strategy=="native";
  if (graph) {
    result.agglomeration=AgglomerationStats{core.cells.size(),0,0,recipe.polyhedral.max_faces};
  } else if (poly) {
    // A second core cell across a thin layer cap can drive the interpolation
    // weight below its limit. Protect just this first row on terminated walls.
    std::set<int> protected_cells;
    if (recipe.boundary_layer->terminate_at_features) for (const auto& patch:core.patches)
      if (walls.contains(patch.name)) for (int i=patch.start;i<patch.start+patch.count;++i)
        protected_cells.insert(core.faces[i].owner);
    result.agglomeration=agglomerate_cells(core,recipe.polyhedral.max_faces,true,protected_cells);
  }
  std::vector<Vec3> offsets;
  if (honey) {
    auto& stats=result.grading.emplace();
    std::vector<double> heights;
    for(const auto& v:front.nodes)
      heights.push_back(v.n ? front.stats.heights_m.front()*std::pow(v.growth,v.n-1) : 0.);
    // Keep the original packing and trim admissibility proof. Transport a
    // second, locally graded scaffold to the shared points, then project only
    // after we know the actual polygonal cap and both of its neighbours.
    auto dual=restricted_dual(core,front.p.size(),fit_tetra_sites(core,recipe.sizing.growth ? *recipe.sizing.growth-1. : .30,heights,stats));
    offsets=std::move(dual.offsets);
    result.dual_seeds=dual.seeds;result.rejected_seeds=dual.rejected;
    if (!dual.seeds) result.warnings.push_back("没有可安全对偶的内部点，核心只使用局部聚合");
    core={};
    result.mesh=join(front,std::move(dual.points),std::move(dual.cells),types);
  } else {
    result.mesh=join(front,std::move(core.points),std::move(core.cells),types);
  }
  if (!honey && recipe.boundary_layer->terminate_at_features && result.agglomeration) {
    result.quality_merges=repair_pairs(result.mesh,recipe.polyhedral.max_faces);
    result.moved_interior_points=improve_interior(result.mesh);
  }
  if (graph) {
    if (honey) {
      // Seat first-row sites before choosing agglomeration partners. Keep
      // the unseated joined topology observable even for repair-off runs.
      providers::capture(result.mesh,"attached");
      const int steps=place_first_row(result.mesh,recipe.polyhedral.max_faces);
      backend::record(result,{{"first_row_spacing_steps",steps}});
    }
    // Match only after joining: the thin outer prism, not a fictitious
    // boundary centroid, determines the actual interpolation weight.
    const auto before=result.mesh.cells.size();
    pack_layer_core(result.mesh,recipe.polyhedral.max_faces,!recipe.boundary_layer->terminate_at_features,honey,
                    result.grading ? &result.grading->fv_guard : nullptr);
    result.agglomeration->merged_pairs=before-result.mesh.cells.size();
    if (recipe.boundary_layer->polygon_walls)
      front.stats.collar_exchanges=balance_residuals(result.mesh,recipe.polyhedral.max_faces);
    const auto unmatched=std::count_if(result.mesh.cells.begin(),result.mesh.cells.end(),
      [](const Cell& c){return c.type=="tet";}) - static_cast<std::ptrdiff_t>(front.stats.transition_tets);
    if (unmatched>0) result.warnings.push_back("核心保留了 "+std::to_string(unmatched)+" 个无法安全聚合的四面体，见网格质量报告");
  }
  if(honey)providers::capture(result.mesh,"before-rim");
  if (honey) result.quality_merges=repair_layer_rim(result.mesh,recipe.polyhedral.max_faces);
  if(honey)backend::record(result,{{"rim_required_merges",result.quality_merges}});
  if (recipe.boundary_layer->polygon_walls) {
    pack_wall_columns(result.mesh,recipe.polyhedral.max_faces,honey?&offsets:nullptr);
    front.stats.wedge_count=std::count_if(result.mesh.cells.begin(),result.mesh.cells.end(),
        [](const auto& c){return c.type=="prism";});
    front.stats.polygon_columns=result.mesh.polygon_stacks.size();
    front.stats.polygon_cells=result.mesh.polygon_layer_cells.size();
  }
  providers::capture(result.mesh,"generated");
  if(honey && !providers::options().skip_joint){
    grade_dual(result.mesh,offsets,true,*result.grading);
    if(recipe.boundary_layer->polygon_walls){
      auto& stats=*result.grading;
      const auto before=result.mesh.cells.size();
      stats.refitted_caps=rebuild_layer_caps(result.mesh,recipe.polyhedral.max_faces);
      stats.cap_inserts=result.mesh.cells.size()-before;
      improve_joint_core(result.mesh,recipe.polyhedral.max_faces,stats);
      // A split replaces one original triangular column by three. It does
      // not change layer depth or the area of the CAD triangle.
      if(stats.crest_splits){
        const int extra=int(2*stats.crest_splits);
        front.stats.columns+=extra;
        front.stats.depth_histogram[result.mesh.requested_layers]+=extra;
        front.stats.wedge_count+=extra*result.mesh.requested_layers;
      }
    }
  }
  // A cap may have a different partner after core packing. The optional
  // path is never invoked in OFF; retain the exact pre-placement stencil.
  if (honey) {
    providers::capture(result.mesh,"contact-input");
    fv::place_contacts(result.mesh,result.grading->fv_guard,offsets);
  }
  if (recipe.boundary_layer->terminate_at_features && result.agglomeration) {
    auto& stats=front.stats;
    stats.transition_tets=stats.transition_pyramids=stats.transition_polyhedra=0;
    for (int id:result.mesh.transition_cells) {
      const auto& type=result.mesh.cells.at(id).type;
      if (type=="tet") ++stats.transition_tets;
      else if (type=="pyramid") ++stats.transition_pyramids;
      else ++stats.transition_polyhedra;
    }
  }
  result.prisms=front.stats; result.boundary_layer=true; result.sweep_strategy=honey?"freeform-dual":graph?"freeform-graph":"freeform-front";
}
} // namespace meshflow
