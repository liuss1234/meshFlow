#include "dual_topology.hpp"
#include "boundary_ring.hpp"
#include "fv_site.hpp"
#include "meshflow/checks.hpp"
#include "meshflow/polyhedral.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <numbers>
#include <stdexcept>
#include <set>
#include <utility>

namespace meshflow {
namespace {
using namespace dual_topology;
struct Star {
  Links links;
  std::vector<int> boundary;
};

// 四面体外心重心坐标：外心位于各边的中垂面上，使相邻对偶面天然共面。
// 外心落在四面体外时，沿质心→外心收拢到内部（最小重心坐标 eps），
// 兼顾平面度与单元质量；完全使用外心会在钝四面体处产生退化/超大单元。
std::array<double,4> circum_barycentric(const Vec3& a,const Vec3& b,const Vec3& c,const Vec3& d){
  const Vec3 e1=b-a,e2=c-a,e3=d-a;
  const double m11=dot(e1,e1),m12=dot(e1,e2),m13=dot(e1,e3);
  const double m22=dot(e2,e2),m23=dot(e2,e3),m33=dot(e3,e3);
  const double r1=.5*m11,r2=.5*m22,r3=.5*m33;
  const double det=m11*(m22*m33-m23*m23)-m12*(m12*m33-m23*m13)+m13*(m12*m23-m22*m13);
  if(!(std::abs(det)>1e-30)) return {.25,.25,.25,.25};
  const double l1=(r1*(m22*m33-m23*m23)-m12*(r2*m33-m23*r3)+m13*(r2*m23-m22*r3))/det;
  const double l2=(m11*(r2*m33-m23*r3)-r1*(m12*m33-m23*m13)+m13*(m12*r3-r2*m13))/det;
  const double l3=(m11*(m22*r3-r2*m23)-m12*(m12*r3-r2*m13)+r1*(m12*m23-m22*m13))/det;
  std::array<double,4> w{1.-l1-l2-l3,l1,l2,l3};
  constexpr double eps=.06;
  double t=1.;
  for(double x:w) if(x<eps) t=std::min(t,(.25-eps)/(.25-x));
  t=std::clamp(t,0.,1.);
  for(double& x:w) x=.25+t*(x-.25);
  return w;
}

// Protected vertices keep a piece of the original tetrahedron instead of
// wrapping a single dual cell around a re-entrant corner. Edge and face cuts
// are shared by every incident tet, including on the original CAD patches.
PolyMesh dual_pass(const PolyMesh& primal,const std::vector<bool>& protected_node,
                   const std::vector<Vec3>& moves={},std::vector<Vec3>* offsets=nullptr,
                   const std::set<int>& median_sites={},
                   std::vector<bool>* fallback=nullptr,bool* changed=nullptr) {
  std::vector<Vec3> points;
  // A clipped star allocates extra edge and face points interleaved with
  // the body centres. Use the same weights and permutation for both fields.
  if(offsets) offsets->clear();
  auto shift=[&](int n){return offsets ? moves.at(n) : Vec3{};};
  auto point = [&](Vec3 x,Vec3 dx=Vec3{}) {
    if(offsets) offsets->push_back(dx);
    points.push_back(x); return static_cast<int>(points.size()-1);
  };
  const auto& xyz=primal.points;
  // Barycentric distances on an edge, face and tetrahedron respectively.
  // Progressively wider sections leave finite space for both the residual
  // and its neighbours while staying on the original boundary triangles.
  constexpr double edge=.56,side=.72,body=.80;
  std::vector<Cell> cells(xyz.size());
  std::map<Edge,Star> stars;
  std::map<Edge,int> cuts;
  std::map<std::array<int,3>,int> splits;
  std::vector<int> center(primal.cells.size(),-1), rest(primal.cells.size(),-1);
  std::map<int,int> center_tet;  // 对偶中心点 -> 自由四面体（扭转回退用）
  std::size_t extra=0;
  auto join=[&](int a,int b,const std::vector<int>& loop) {
    add_face(cells.at(a),loop); add_face(cells.at(b),loop); ++extra;
  };
  auto cut=[&](int b,int w) {
    auto [it,fresh]=cuts.try_emplace({b,w},-1);
    if (fresh) it->second=point(xyz[b]*(1-edge)+xyz[w]*edge,shift(b)*(1-edge)+shift(w)*edge);
    return it->second;
  };
  auto split=[&](int b,int u,int v) {
    auto [it,fresh]=splits.try_emplace({b,std::min(u,v),std::max(u,v)},-1);
    if (fresh) it->second=point(xyz[b]*(1-side)+(xyz[u]+xyz[v])*(.5*side),
                                  shift(b)*(1-side)+(shift(u)+shift(v))*(.5*side));
    return it->second;
  };
  for (int t=0;t<int(primal.cells.size());++t) {
    const auto& tet=primal.cells[t];
    if (tet.type!="tet" || tet.nodes.size()!=4)
      throw std::invalid_argument("对偶转换仅支持纯四面体输入，混合网格请使用聚合");
    int b[4],w[4],nb=0,nw=0;
    for (int n:tet.nodes) {
      if (protected_node.at(n)) b[nb++]=n;
      else w[nw++]=n;
    }
    if (!nb) {
      Vec3 x,dx;
      std::array<double,4> w{.25,.25,.25,.25};
      if (!fallback || !(t<int(fallback->size()) && (*fallback)[t]))
        w=circum_barycentric(xyz[tet.nodes[0]],xyz[tet.nodes[1]],xyz[tet.nodes[2]],xyz[tet.nodes[3]]);
      for (int i=0;i<4;++i) {const int n=tet.nodes[i]; x+=xyz[n]*w[i]; dx+=shift(n)*w[i];}
      center[t]=point(x,dx);
      if (fallback) center_tet[center[t]]=t;
      continue;
    }
    const int r=rest[t]=static_cast<int>(cells.size());
    cells.emplace_back();
    if (nw==3) {
      center[t]=point(xyz[b[0]]*(1-body)+(xyz[w[0]]+xyz[w[1]]+xyz[w[2]])*(body/3.),
                      shift(b[0])*(1-body)+(shift(w[0])+shift(w[1])+shift(w[2]))*(body/3.));
      for (int j=0;j<3;++j) {
        const int u=w[j];
        join(r,u,{cut(b[0],u),split(b[0],u,w[(j+1)%3]),center[t],split(b[0],u,w[(j+2)%3])});
      }
    } else if (nw==2) {
      const int a=split(b[0],w[0],w[1]),z=split(b[1],w[0],w[1]);
      stars[std::minmax(w[0],w[1])].links.emplace_back(a,z);
      for (int u:{w[0],w[1]}) join(r,u,{cut(b[0],u),cut(b[1],u),z,a});
    } else if (nw==1) {
      const int tip=point(xyz[w[0]]*.59+(xyz[b[0]]+xyz[b[1]]+xyz[b[2]])*(.41/3.),
                          shift(w[0])*.59+(shift(b[0])+shift(b[1])+shift(b[2]))*(.41/3.));
      for (int j=0;j<3;++j) join(r,w[0],{cut(b[j],w[0]),cut(b[(j+1)%3],w[0]),tip});
    }
  }
  std::vector<int> patch(primal.faces.size(),-1), boundary_point(primal.faces.size(),-1);
  for (std::size_t i=0; i<primal.patches.size(); ++i) {
    const auto& p = primal.patches[i];
    for (int j=0; j<p.count; ++j) patch.at(p.start+j) = static_cast<int>(i);
  }
  std::map<Edge,Links> caps;  // (original vertex, patch) -> boundary polygon(s)
  // Negative endpoint ids keep two fans on the same curved patch separate
  // during traversal. Restore their shared midpoint after the walk.
  std::vector<int> endpoints;
  auto end_id = [&](int mid) {
    endpoints.push_back(mid);
    return -static_cast<int>(endpoints.size());
  };
  std::map<std::vector<int>,std::string> lookup;
  std::map<int,int> corners;
  auto corner=[&](int b) {
    if (!corners.contains(b)) corners[b]=point(xyz[b]);
    return corners[b];
  };
  // 共面边界边：两侧壁面属于同一 patch 且法向一致。只有这种边在保护区
  // 附近才能安全共享 cut 点，使相邻三角形的盖面首尾相接成完整多边形；
  // 曲面折面仍按三角形分片闭合，避免跨折面合并出非平面盖面。
  std::map<Edge,std::vector<int>> wall_edge;
  std::vector<Vec3> wall_normal(primal.faces.size());
  for (int i=0;i<int(primal.faces.size());++i) {
    const Face& f=primal.faces[i];
    if (f.neighbour>=0 || f.nodes.size()!=3) continue;
    wall_normal[i]=face_geometry(xyz,f.nodes).normal;
    for (int j=0;j<3;++j) {
      const int u=f.nodes[j],v=f.nodes[(j+1)%3];
      wall_edge[{std::min(u,v),std::max(u,v)}].push_back(i);
    }
  }
  auto flat_edge=[&](int a,int b) {
    const auto it=wall_edge.find({std::min(a,b),std::max(a,b)});
    if (it==wall_edge.end() || it->second.size()!=2) return false;
    const int f=it->second[0],g=it->second[1];
    return patch[f]==patch[g] && norm(wall_normal[f]-wall_normal[g])<1e-8;
  };
  for (int i=0;i<int(primal.faces.size());++i) {
    const Face& f=primal.faces[i];
    if (f.nodes.size()!=3 || f.owner<0) throw std::invalid_argument("原网格包含无效三角面");
    const bool wall=f.neighbour<0;
    if (wall && patch[i]<0) throw std::invalid_argument("对偶转换需要完整边界分组");
    int w[3],b[3],nw=0,nb=0;
    for (int n:f.nodes) {
      if (protected_node.at(n)) b[nb++]=n;
      else w[nw++]=n;
    }
    auto residual=[&](std::vector<int> loop) {
      if (!wall) join(rest.at(f.owner),rest.at(f.neighbour),loop);
      else {
        add_face(cells.at(rest.at(f.owner)),loop);
        std::sort(loop.begin(),loop.end());
        lookup.emplace(loop,primal.patches[patch[i]].name);
      }
    };
    if (!nb) {
      const int other=wall?(boundary_point[i]=point(face_geometry(xyz,f.nodes).centroid)):center.at(f.neighbour);
      for (int j=0;j<3;++j) {
        auto& star=stars[std::minmax(w[j],w[(j+1)%3])];
        star.links.emplace_back(center.at(f.owner),other);
        if (wall) star.boundary.push_back(i);
      }
    } else if (nw==2) {
      const int mid=split(b[0],w[0],w[1]);
      auto& star=stars[std::minmax(w[0],w[1])];
      for (int c:{f.owner,f.neighbour}) if (c>=0 && center.at(c)>=0) star.links.emplace_back(center[c],mid);
      if (wall) { boundary_point[i]=mid; star.boundary.push_back(i); }
      for (int u:{w[0],w[1]}) {
        const int p=cut(b[0],u);
        residual({corner(b[0]),p,mid});
        if (wall) {
          const int pid=flat_edge(b[0],u)?p:end_id(p);
          caps[{u,patch[i]}].emplace_back(mid,pid);
        }
      }
    } else if (nw==1) {
      const int p=cut(b[0],w[0]),q=cut(b[1],w[0]);
      residual({corner(b[0]),corner(b[1]),q,p});
      if (wall) {
        const int pid=flat_edge(b[0],w[0])?p:end_id(p);
        const int qid=flat_edge(b[1],w[0])?q:end_id(q);
        caps[{w[0],patch[i]}].emplace_back(pid,qid);
      }
    } else residual({corner(b[0]),corner(b[1]),corner(b[2])});
  }
  // 扭转保护：若对偶面扇形三角法向与整体法向背离（对应检查器 face_twist
  // 告警），把环上涉及的四面体中心回退到质心后重建，避免薄区域折面。
  auto guard_twist=[&](const std::vector<int>& loop) {
    if(!fallback || loop.size()<4) return;
    const auto g=face_geometry(points,loop);
    double worst=1.0, edge_d=0.0;
    const double nl=norm(g.normal);
    const Vec3 unit=nl>0.0?g.normal/nl:g.normal;
    const std::size_t count=loop.size();
    for (std::size_t i=0;i<count;++i) {
      const Vec3& p=points[static_cast<std::size_t>(loop[i])];
      const Vec3& q=points[static_cast<std::size_t>(loop[(i+1)%count])];
      const Vec3 cv=cross(p-g.centroid,q-g.centroid);
      const double area=0.5*norm(cv);
      if(area>0.0) worst=std::min(worst,dot(cv/(2.0*area),g.normal));
      edge_d=std::max(edge_d,std::abs(dot(p-q,unit)));
    }
    // STAR-CCM+ 翘曲：2 atan(d/sqrt(Area))，>50° 判为坏单元，触发回退。
    const double warp=nl>0.0 && g.area>0.0
        ? 2.0*std::atan(edge_d/std::sqrt(g.area))*57.2957795130823208768 : 0.0;
    if(worst>=0.05 && warp<=50.0) return;
    for (int pid:loop) {
      const auto it=center_tet.find(pid);
      if(it==center_tet.end() || !changed) continue;
      if(!(*fallback)[it->second]) {(*fallback)[it->second]=true; *changed=true;}
    }
  };
  for (auto& [edge, star] : stars) {
    const auto [a,b] = edge;
    if (!star.boundary.empty()) {
      if (star.boundary.size()!=2) throw std::invalid_argument("无法对非流形边界边构造对偶网格");
      const int f=star.boundary[0], g=star.boundary[1];
      const int u=boundary_point[f], v=boundary_point[g];
      const auto nf=face_geometry(primal.points,primal.faces[f].nodes).normal;
      const auto ng=face_geometry(primal.points,primal.faces[g].nodes).normal;
      // Collapse the midpoint only inside one planar patch. Retain all creases,
      // curved facets and zone interfaces exactly on the input triangulation.
      if (patch[f]==patch[g] && norm(nf-ng)<1e-8) {
        // On an obtuse wall fan the chord between face centres may
        // leave its two primal triangles. A median dual goes through the
        // shared edge midpoint. Retain that point on all three incident
        // faces, with no new cell, residual tet, CAD seam or hanging node.
        if(median_sites.contains(a)||median_sites.contains(b)){
          const int mid=point((xyz[a]+xyz[b])*.5,(shift(a)+shift(b))*.5);
          star.links.emplace_back(u,mid);star.links.emplace_back(mid,v);
          for(int n:{a,b}){
            auto& links=caps[{n,patch[f]}];
            links.emplace_back(u,mid);links.emplace_back(mid,v);
          }
        }else{
          star.links.emplace_back(u,v);
          for(int n:{a,b})caps[{n,patch[f]}].emplace_back(u,v);
        }
      } else {
        const int mid = point((primal.points[a]+primal.points[b])/2.0);
        star.links.emplace_back(u,mid);
        star.links.emplace_back(v,mid);
        for (int n : {a,b}) {
          caps[{n,patch[f]}].emplace_back(u,end_id(mid));
          caps[{n,patch[g]}].emplace_back(v,end_id(mid));
        }
      }
    }
    auto loop=take_chain(star.links);
    if (!star.links.empty() || loop.front()!=loop.back())
      throw std::invalid_argument("四面体边邻域不闭合，无法构造对偶面");
    loop.pop_back();
    guard_twist(loop);
    add_face(cells[a],loop); add_face(cells[b],loop);
  }
  for (auto& [key, links] : caps) {
    const auto [node, zone]=key;
    while (!links.empty()) {
      auto loop=take_chain(links);
      for (auto& n : loop) if (n<0) n=endpoints.at(-n-1);
      if (loop.front()==loop.back()) loop.pop_back();
      else {
        if (!corners.contains(node)) corners[node]=point(primal.points[node]);
        loop.push_back(corners[node]);
      }
      guard_twist(loop);
      add_face(cells[node],loop);
      std::sort(loop.begin(),loop.end());
      lookup.emplace(loop,primal.patches[zone].name);
    }
  }
  std::erase_if(cells, [](const Cell& cell) {return cell.faces.empty();});
  for (auto& cell : cells) {
    std::sort(cell.nodes.begin(),cell.nodes.end());
    cell.nodes.erase(std::unique(cell.nodes.begin(),cell.nodes.end()),cell.nodes.end());
    std::vector<int> sizes;
    for (const auto& face : cell.faces) sizes.push_back(static_cast<int>(face.size()));
    cell.type=infer_cell_type(sizes);
  }
  auto dual=from_cells(points,cells,lookup,primal.patch_types);
  if (dual.faces.size()!=stars.size()+extra+lookup.size() || dual.patches.size()!=primal.patches.size())
    throw std::runtime_error("对偶网格边界或内部面数量异常");
  return dual;
}

// 对凹多边形面（如凹壁面角点盖面、凹棱处对偶面）做扇形三角化。
// 仅处理 face_twist<0.05 的面：挑选一个锚点，使从该点出发的扇形三角形
// 全部与多边形整体法向同向且非退化；这样既保持几何覆盖不变，又消除
// 质量检查中的负扭转（三角形面天然平面）。
std::vector<std::vector<int>> split_twisted_loop(const std::vector<Vec3>& points,
                                                 const std::vector<int>& loop) {
  if (loop.size()<4) return {};
  const auto g=face_geometry(points,loop);
  const double nl=norm(g.normal);
  if (!(nl>0.0) || !(g.area>0.0)) return {};
  const Vec3 unit=g.normal/nl;
  double worst=1.0, edge_d=0.0;
  for (std::size_t i=0;i<loop.size();++i) {
    const Vec3& p=points[static_cast<std::size_t>(loop[i])];
    const Vec3& q=points[static_cast<std::size_t>(loop[(i+1)%loop.size()])];
    const Vec3 cv=cross(p-g.centroid,q-g.centroid);
    const double ar=0.5*norm(cv);
    if (ar>0.0) worst=std::min(worst,dot(cv/(2.0*ar),unit));
    edge_d=std::max(edge_d,std::abs(dot(p-q,unit)));
  }
  if (worst>=0.05) return {};
  // 仅拆分弱翘曲面：强翘曲面三角化会改变各片法向，可能抬高非正交/偏斜。
  const double warp=std::atan(edge_d/std::sqrt(g.area))*114.5915590261646417536;
  if (warp>25.0) return {};
  const std::size_t m=loop.size();
  auto fan=[&](std::size_t a,double& min_dot,double& min_area) {
    min_dot=1.0; min_area=std::numeric_limits<double>::infinity();
    const Vec3& o=points[static_cast<std::size_t>(loop[a])];
    for (std::size_t j=1;j+1<m;++j) {
      const Vec3& p=points[static_cast<std::size_t>(loop[(a+j)%m])];
      const Vec3& q=points[static_cast<std::size_t>(loop[(a+j+1)%m])];
      const Vec3 cv=cross(p-o,q-o);
      const double ar=0.5*norm(cv);
      min_area=std::min(min_area,ar);
      if (!(ar>0.0)) {min_dot=-2.0; return;}
      min_dot=std::min(min_dot,dot(cv/(2.0*ar),unit));
    }
  };
  std::size_t best_a=m; double best_worst=-2.0;
  for (std::size_t a=0;a<m;++a) {
    double md,ma; fan(a,md,ma);
    // 过滤退化三角形（相对面积过小），避免生成零面积面。
    if (ma>=1e-6*g.area && md>best_worst) {best_worst=md; best_a=a;}
  }
  if (best_a==m || best_worst<0.2) return {};
  std::vector<std::vector<int>> parts;
  for (std::size_t j=1;j+1<m;++j)
    parts.push_back({loop[best_a],loop[(best_a+j)%m],loop[(best_a+j+1)%m]});
  return parts;
}

// 在 guarded_dual 收敛后处理残余凹扭转面，避免影响保护点集合的迭代决策。
PolyMesh split_twisted_faces(PolyMesh mesh,const fv::Stencil& support) {
  struct Split {
    std::vector<int> original;
    std::vector<std::vector<int>> parts;
    bool boundary=false;
    std::string patch;
  };
  std::map<std::vector<int>,Split> splits;
  auto patch_of=[&](std::size_t fi) -> std::string {
    for (const auto& p:mesh.patches)
      if (fi>=static_cast<std::size_t>(p.start) &&
          fi<static_cast<std::size_t>(p.start+p.count)) return p.name;
    return "default";
  };
  for (std::size_t fi=0; fi<mesh.faces.size(); ++fi) {
    const Face& f=mesh.faces[fi];
    auto parts=split_twisted_loop(mesh.points,f.nodes);
    if (parts.empty()) continue;
    // A diagonal is not safe just because both subloops wind correctly:
    // a new plane can cut through one of the two volume centres.
    const Criteria limits;
    bool legal=true;
    for (const auto& part:parts) {
      const auto g=fv::geometry(mesh,part);
      const auto x=fv::measure(mesh,part,g,support.centres[f.owner],
                                f.neighbour<0?nullptr:&support.centres[f.neighbour]);
      if (!x.valid() || x.weight<limits.min_face_weight || x.skew>=limits.skewness_fail) {
        legal=false;break;
      }
    }
    if (!legal) continue;
    std::vector<int> key=f.nodes;
    std::sort(key.begin(),key.end());
    Split info;
    info.original=f.nodes;
    info.parts=std::move(parts);
    info.boundary=f.neighbour<0;
    if (info.boundary) info.patch=patch_of(fi);
    splits.emplace(std::move(key),std::move(info));
  }
  if (splits.empty()) return mesh;
  auto cells=mesh.cells;
  for (auto& cell:cells) {
    std::vector<std::vector<int>> rebuilt;
    bool changed=false;
    for (const auto& loop:cell.faces) {
      std::vector<int> key=loop;
      std::sort(key.begin(),key.end());
      const auto it=splits.find(key);
      if (it==splits.end()) {rebuilt.push_back(loop); continue;}
      const Split& s=it->second;
      bool same=(loop==s.original);
      if (!same) {
        std::vector<int> rev=s.original;
        std::reverse(rev.begin(),rev.end());
        if (loop!=rev)
          throw std::runtime_error("拆分扭转面时无法匹配单元面绕向");
      }
      for (const auto& part:s.parts) {
        if (same) rebuilt.push_back(part);
        else rebuilt.push_back({part.rbegin(),part.rend()});
      }
      changed=true;
    }
    if (!changed) continue;
    cell.faces=std::move(rebuilt);
    std::vector<int> sizes;
    for (const auto& face:cell.faces) sizes.push_back(static_cast<int>(face.size()));
    cell.type=infer_cell_type(sizes);
  }
  auto lookup=mesh.boundary_lookup;
  for (const auto& [key, s]:splits) {
    if (!s.boundary) continue;
    lookup.erase(key);
    for (const auto& part:s.parts) {
      std::vector<int> pkey=part;
      std::sort(pkey.begin(),pkey.end());
      lookup[pkey]=s.patch;
    }
  }
  return from_cells(mesh.points,cells,lookup,mesh.patch_types);
}

// 迭代外心对偶：遇到 face_twist 扭转面时把相关四面体回退为质心后重建，
// 其余区域保留外心点以降低面翘曲。
PolyMesh voronoi_dual_consistent(const PolyMesh& primal,const std::vector<bool>& protected_node,
                                 const std::vector<Vec3>& moves={},std::vector<Vec3>* offsets=nullptr,
                                 const std::set<int>& median_sites={}) {
  std::vector<bool> fallback(primal.cells.size(),false);
  for (int pass=0;pass<24;++pass) {
    bool changed=false;
    auto m=dual_pass(primal,protected_node,moves,offsets,median_sites,&fallback,&changed);
    if(!changed) return m;
  }
  std::fill(fallback.begin(),fallback.end(),true);
  return dual_pass(primal,protected_node,moves,offsets,median_sites,&fallback,nullptr);
}
// Select a different barycentric rule only for a rejected dual contact.
// An uncut tet site touches exactly four active seed stars. A boundary point,
// clipped edge or residual does not have that stencil and must not move.
void select_sites(const PolyMesh& primal,const std::vector<int>& seeds,PolyMesh& m,
                  fv::Stencil& st,const std::vector<Vec3>& moves,std::vector<Vec3>* offsets,
                  FvGuardStats& stats) {
  const Criteria q;
  std::vector<int> weak;
  std::map<int,std::vector<int>> incident;
  for (int i=0;i<int(m.faces.size());++i) {
    const auto& f=m.faces[i];
    if (f.neighbour<0 || std::max(f.owner,f.neighbour)>=int(seeds.size())) continue;
    const auto x=st.contact(m,i);
    if (x.valid() && x.weight>=q.min_face_weight) continue;
    if (stats.first_face<0) {
      stats.first_face=i;stats.first_owner=x.owner;stats.first_neighbour=x.neighbour;
    }
    weak.push_back(i);
    for (int v:f.nodes) incident.try_emplace(v);
  }
  if (weak.empty()) return;
  stats.weak_contacts+=weak.size();
  for (int i=0;i<int(m.faces.size());++i) for (int v:m.faces[i].nodes)
    if (auto it=incident.find(v);it!=incident.end()) it->second.push_back(i);
  for (int i:weak) {
    const auto& f=m.faces[i];
    const auto old=st.contact(m,i);
    if (old.valid() && old.weight>=q.min_face_weight) continue;
    bool accepted=false;
    for (int v:f.nodes) {
      fv::SiteTrial site(m,st,v,incident.at(v));
      if (site.cells.size()!=4 || site.cells.back()>=int(seeds.size())) continue;
      const auto start=m.points[v];
      // Convex interpolation toward a primal vertex stays inside its own
      // parent. Transport the exact same interpolation on the grading field.
      for (double a:{.03125,.0625,.125,.25,.375}) {
        for (int c:site.cells) {
          const int id=seeds[c];
          if (const char* why=site.propose(start+(primal.points[id]-start)*a,q)) {
            ++stats.rollbacks[why];continue;
          }
          if (offsets) (*offsets)[v]=(*offsets)[v]*(1.-a)+moves.at(id)*a;
          ++stats.alternate_sites;accepted=true;break;
        }
        if (accepted) break;
      }
      if (accepted) break;
    }
    if (!accepted) ++stats.unresolved;
  }
}
}  // namespace

PolyMesh vertex_dual(const PolyMesh& primal) {
  return voronoi_dual_consistent(primal,std::vector<bool>(primal.points.size()));
}

PolyMesh guarded_dual(const PolyMesh& primal,std::size_t& blocked,
                      const std::vector<Vec3>& moves,std::vector<Vec3>* offsets,FvGuardStats* guard_stats) {
  FvGuardStats scratch;
  if(offsets && moves.size()!=primal.points.size())throw std::invalid_argument("invalid scaffold offsets");
  std::vector<bool> guard(primal.points.size());
  const Criteria limits;
  std::vector<bool> used(guard.size());
  for (const auto& cell:primal.cells) for (int n:cell.nodes) used.at(n)=true;
  blocked=0;
  // Only boundary defects start a repair. Subsequent passes enlarge the
  // protected set monotonically where a clipped star causes an abrupt
  // volume ratio, a low weight, or another unsupported face. Bound the cost.
  std::set<int> median_sites;
  constexpr int max_rebuilds=9;
  const double severe=std::cos(80.*std::numbers::pi/180.);
  for (int pass=0;;++pass) {
    auto m=voronoi_dual_consistent(primal,guard,moves,offsets,median_sites);
    // A positive area vector and healthy skew can hide a crossed cap.
    // Fall back to clipped stars only at failed primal sites; never reorder
    // a boundary loop in isolation (that would detach its interior faces).
    bool crossed=false;
    const auto previous=guard;
    // dual_pass compacts empty cells in primal index order, then appends
    // one residual per cut tetrahedron. Never assume all CAD nodes are used.
    std::vector<int> seeds;
    for (int n=0;n<int(guard.size());++n) if (used[n] && !guard[n]) seeds.push_back(n);
    const int active=static_cast<int>(seeds.size());
    // Reject the shortcut locally *before* promoting a seed to a clipped
    // star. Retry the same protected set at most once per expansion pass.
    bool restore=false;
    for(const auto& f:m.faces)if(f.neighbour<0 && f.owner<active && f.nodes.size()>=4){
      auto g=face_geometry(m.points,f.nodes);
      if(crossed_planar_ring(m.points,f.nodes,g.normal))
        restore|=median_sites.insert(seeds[f.owner]).second;
    }
    if(restore){m={};m=voronoi_dual_consistent(primal,guard,moves,offsets,median_sites);}
    fv::Stencil t(m);
    auto finish=[&] {
      select_sites(primal,seeds,m,t,moves,offsets,guard_stats?*guard_stats:scratch);
      return split_twisted_faces(std::move(m),t);
    };
    auto protect=[&](int c) {if (c>=0 && c<active) guard[seeds[c]]=true;};
    for (int i=0;i<int(m.faces.size());++i) {
      const auto& f=m.faces[i];
      if(f.neighbour<0 && crossed_planar_ring(m.points,f.nodes,t.faces[i].normal)){
        crossed=true;protect(f.owner);
      }
      // Do not clip two otherwise active stars just because the primal
      // vertex mean is a poor centre. On thin curved bodies this seeds a
      // cascade of residual cells. Use the measured face support below.
      if ((pass || f.neighbour<0) && t.skew(m,i)>limits.skewness_fail-.05) {
        protect(f.owner); protect(f.neighbour);
      }
    }
    if(pass==max_rebuilds){
      if(crossed)throw std::runtime_error("dual leaves a crossed planar boundary ring after rebuild");
      return finish();
    }
    if (pass) {
      std::vector<int> residual;
      for (int c=0;c<int(primal.cells.size());++c) {
        for (int v:primal.cells[c].nodes) if (previous[v]) {residual.push_back(c);break;}
      }
      const auto& vol=t.volumes;
      for (int i=0;i<int(m.faces.size());++i) {
        const auto& f=m.faces[i];
        const int a=f.owner,b=f.neighbour;
        if (b<0) continue;
        if (std::min(vol[a],vol[b])<=1.06*limits.min_volume_ratio*std::max(vol[a],vol[b]))
          protect(vol[a]>vol[b]?a:b);
        if (b<active) continue;
        const auto x=t.contact(m,i);
        // A newly clipped star can expose a severely oblique side even
        // with a good weight. Extend protection to the opposite active
        // seed, not to an entire connected set of residual tetrahedra.
        if (a<active && x.cosine<severe && !guard[seeds[a]]) {
          protect(a);
          if (guard_stats) ++guard_stats->rollbacks["clipped_angle"];
        }
        if (!x.valid() || x.weight<limits.min_face_weight+.002) {
          if (a<active) protect(a);
          else for (int id:{a,b}) for (int n:primal.cells.at(residual.at(id-active)).nodes) guard[n]=true;
        }
      }
    }
    const auto count=std::size_t(std::count(guard.begin(),guard.end(),true));
    if(count==blocked){
      if(crossed)throw std::runtime_error("unable to protect crossed planar boundary ring");
      return finish();
    }
    blocked=count;
  }
}
}  // namespace meshflow
