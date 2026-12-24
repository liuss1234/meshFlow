#include "round.hpp"
#include "meshflow/checks.hpp"
#include <sstream>

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace meshflow {
namespace {
using Edge = std::pair<int,int>;
using Loop = std::vector<int>;
struct Plane {
  Vec3 point, normal;
  bool wall;
  std::string name;
  double distance(Vec3 p) const { return dot(normal, point - p); }
};
struct Corner {
  int a, b, c;
  double determinant;
  Vec3 offset;
};
struct Column { int a,b,c; std::string patch; };

} // namespace

PrismStats layer_spacing(const BoundaryLayer& layer, double unit) {
  if (layer.layers < 1 || layer.layers > 100 || !std::isfinite(layer.growth_ratio) ||
      layer.growth_ratio < 1 || !(unit > 0))
    throw std::invalid_argument("棱柱层数须在 1–100，增长率须 ≥ 1");
  if (layer.first_layer_height.has_value() == layer.total_thickness.has_value())
    throw std::invalid_argument("首层高度与总厚度必须且只能指定一项");
  double sum = 0;
  for (int i=0; i<layer.layers; ++i) sum = sum*layer.growth_ratio + 1;
  double h = unit * (layer.first_layer_height ? *layer.first_layer_height : *layer.total_thickness/sum);
  PrismStats stats;
  for (int i=0; i<layer.layers; ++i) {
    stats.heights_m.push_back(h);
    stats.thickness_m += h;
    h *= layer.growth_ratio;
  }
  if (!(stats.heights_m.front()>0) || !std::isfinite(stats.thickness_m))
    throw std::invalid_argument("棱柱层高度必须为有限正数");
  if (layer.collision_mode!="strict" && layer.collision_mode!="compress" && layer.collision_mode!="stair")
    throw std::invalid_argument("无效的边界层碰撞模式");
  stats.requested_thickness_m=stats.thickness_m;
  stats.actual_growth=stats.requested_growth=layer.growth_ratio;
  return stats;
}

void limit_spacing(PrismStats& s,double target) {
  if (target>=s.requested_thickness_m) return;
  const double first=s.heights_m.front();
  if (target+first*1e-9<first*s.heights_m.size())
    throw LayerCollision("局部空隙不足以保留首层和层数",s.limiting_walls);
  double lo=1, hi=s.requested_growth;
  for (int i=0;i<80;++i) {
    const double mid=lo+(hi-lo)*.5;
    double t=0;
    for (std::size_t k=0;k<s.heights_m.size();++k) t=t*mid+first;
    if (t>target) hi=mid; else lo=mid;
  }
  s.compressed=true; s.actual_growth=lo; s.thickness_m=0;
  double h=first;
  for (auto& dh:s.heights_m) { dh=h; s.thickness_m+=h; h*=lo; }
}

// Only reduce the common growth rate; never erase columns, shrink the first
// layer or let a truncated stack masquerade as the requested number of layers.
void check_gap(PrismStats& s,const BoundaryLayer& layer,double gap,int fronts,
            const std::vector<std::string>& names) {
  if (fronts==0 || (s.fronts && s.gap_m/s.fronts<=gap/fronts)) return;
  s.fronts=fronts; s.gap_m=gap; s.limiting_walls=names;
  if (s.requested_thickness_m*fronts>=gap*(1-1e-9)) {
    const double first=s.heights_m.front(), target=0.80*gap/fronts;
    const bool feasible=first*layer.layers<=target+1e-10*first;
    if (layer.collision_mode!="compress" || !feasible) {
      std::ostringstream msg;
      msg<<"边界层相撞："<<names.front()<<" ↔ "<<names.back()<<"，净间隙 "<<gap*1000
         <<" mm，要求 "<<s.requested_thickness_m*fronts*1000<<" mm。";
      if (!feasible) msg<<"保首层并预留 20% 核心空间不可行。";
      msg<<"请减小层数或层厚。";
      throw LayerCollision(msg.str(),names);
    }
    limit_spacing(s,target);
  }
  s.remaining_gap_m=gap-s.thickness_m*fronts;
}

namespace {
void planar_budget(PrismStats& s,const BoundaryLayer& layer,const std::vector<Plane>& planes) {
  for (std::size_t i=0;i<planes.size();++i) for (std::size_t j=0;j<i;++j) {
    const auto& a=planes[i]; const auto& b=planes[j];
    if (norm(a.normal+b.normal)>1e-8) continue;
    const double d=a.distance(b.point);
    if (d>0) check_gap(s,layer,d,a.wall+b.wall,{a.name,b.name});
  }
}



// Intersect the offset planes at each CAD corner. Interpolate these motions by
// Wachspress coordinates: linear precision, exact restriction to each plane,
// and no dependence on the coordinate axes. Openings move only tangentially.
std::vector<Vec3> offsets(const std::vector<Vec3>& points, const std::vector<Plane>& planes,
                          double thickness, double eps) {
  std::vector<Loop> incident(points.size());
  std::vector<Corner> corners;
  for (std::size_t i=0; i<points.size(); ++i) {
    auto& ids = incident[i];
    for (int j=0; j<static_cast<int>(planes.size()); ++j) {
      const double d = planes[j].distance(points[i]);
      if (d < -eps) throw std::invalid_argument("棱柱层目前只支持凸的平面多面体流体域");
      if (d <= eps) ids.push_back(j);
    }
    if (ids.size()>3) throw std::invalid_argument("棱柱层暂不支持四个以上平面共顶点");
    if (ids.size()!=3) continue;
    const auto& a = planes[ids[0]];
    const auto& b = planes[ids[1]];
    const auto& c = planes[ids[2]];
    const Vec3 ab=cross(a.normal,b.normal), bc=cross(b.normal,c.normal), ca=cross(c.normal,a.normal);
    const double det=dot(a.normal,bc);
    if (std::abs(det)<1e-9) throw std::invalid_argument("边界层角点的相交平面退化");
    const Vec3 move = (bc*a.wall + ca*b.wall + ab*c.wall) * (-1.0/det);
    const Vec3 top = points[i] + move*thickness;
    for (int j=0; j<static_cast<int>(planes.size()); ++j) {
      if (std::find(ids.begin(),ids.end(),j)!=ids.end()) continue;
      if (planes[j].distance(top) <= thickness*planes[j].wall + eps)
        throw LayerCollision("角点与非相邻面相撞："+a.name+" / "+b.name+" / "+c.name+" ↔ "+planes[j].name,
                             {a.name,b.name,c.name,planes[j].name});
    }
    corners.push_back({ids[0],ids[1],ids[2],std::abs(det),move});
  }
  if (corners.size()<4) throw std::invalid_argument("棱柱层未找到完整的封闭角点");
  std::vector<Vec3> motion(points.size());
  std::vector<double> distance(planes.size());
  for (std::size_t i=0; i<points.size(); ++i) {
    for (std::size_t j=0; j<planes.size(); ++j) {
      const double d=planes[j].distance(points[i]);
      distance[j] = d<=eps ? 1.0 : d;
    }
    double sum=0;
    for (const auto& corner : corners) {
      const auto [a,b,c,det,v]=corner;
      // On a boundary, cancel the common zero factors before dividing.
      if (std::any_of(incident[i].begin(),incident[i].end(),[&](int j){return j!=a && j!=b && j!=c;})) continue;
      const double w=det/(distance[a]*distance[b]*distance[c]);
      motion[i] += v*w;
      sum += w;
    }
    if (!(sum>0) || !std::isfinite(sum)) throw std::invalid_argument("棱柱层平面约束不完整");
    motion[i] = motion[i]/sum;
  }
  return motion;
}

// A column has parallel triangular caps. Its oriented cross-sectional area
// is quadratic in height. Check the interior minimum too, not only both caps.
void check_column(const std::vector<Vec3>& base, const std::vector<Vec3>& motion,
                  const Column& col, double h) {
  const Vec3 u=base[col.b]-base[col.a], v=base[col.c]-base[col.a];
  const Vec3 du=(motion[col.b]-motion[col.a])*h, dv=(motion[col.c]-motion[col.a])*h;
  const Vec3 n=motion[col.a];
  const double a=dot(cross(du,dv),n), b=dot(cross(du,v)+cross(u,dv),n), c=dot(cross(u,v),n);
  double minimum=std::min(c,a+b+c);
  if (a>0 && b<0 && -b<2*a) minimum=std::min(minimum,c-b*b/(4*a));
  if (!(minimum>1e-10*norm(u)*norm(v)))
    throw std::invalid_argument("边界层三角形退化或翻转，请调整表面尺寸或层厚");
}
}  // namespace

PrismStats preflight_planar(const GeometryModel& model,const std::set<std::string>& walls,const BoundaryLayer& layer) {
  auto stats=layer_spacing(layer,model.length_unit);
  Vec3 center;
  for (const auto& f:model.faces) center+=f.centroid;
  center=center/static_cast<double>(model.faces.size());
  std::vector<Plane> planes;
  for (const auto& f:model.faces) {
    Vec3 n=f.direction;
    if (dot(n,f.centroid-center)<0) n=n*(-1.);
    planes.push_back({f.centroid*model.length_unit,n,walls.contains(f.name),f.name});
  }
  planar_budget(stats,layer,planes);
  return stats;
}

PrismStats radial_spacing(const RadialDomain& d,const std::set<std::string>& walls,
                          const BoundaryLayer& layer,double unit) {
  auto s=layer_spacing(layer,unit); s.curved=true;
  if (d.inner>0) check_gap(s,layer,d.outer-d.inner,walls.contains(d.inside)+walls.contains(d.outside),{d.inside,d.outside});
  else check_gap(s,layer,2*d.outer,2,{d.outside,d.outside});
  return s;
}

static PrismStats extrude(PolyMesh& core,const std::set<std::string>& walls,const BoundaryLayer& layer,
                          PrismStats stats,const RadialDomain* radial,const LayerProfiles* profiles=nullptr) {
  const bool planar=!radial && !profiles;
  if (walls.empty() || core.points.empty()) throw std::invalid_argument("请选择生长棱柱层的壁面");
  double scale=0;
  for (Vec3 p : core.points) scale=std::max(scale,norm(p-core.points.front()));
  const double eps=scale*1e-9;
  if (!(stats.heights_m.front()>eps)) throw std::invalid_argument("首层高度相对模型过小");
  std::vector<Plane> planes;
  std::vector<const Patch*> patches(core.faces.size());
  std::map<Edge,Loop> edges;
  for (const auto& patch : core.patches) {
    const bool wall=walls.contains(patch.name);
    if (wall) {
      if (patch.type!="wall" || (patch.bc!="wall" && patch.bc!="generic"))
        throw std::invalid_argument("仅壁面可生长棱柱层："+patch.name);
      stats.walls.push_back(patch.name);
    }
    if (patch.count==0) throw std::invalid_argument("存在空面区域");
    const auto first=face_geometry(core.points,core.faces.at(patch.start).nodes);
    const Plane plane{first.centroid,first.normal,wall,patch.name};
    for (int i=patch.start; i<patch.start+patch.count; ++i) {
      patches.at(i)=&patch;
      const auto& face=core.faces.at(i);
      const auto& loop=face.nodes;
      if (face.neighbour>=0 || (planar && dot(face_geometry(core.points,loop).normal,plane.normal)<1-1e-8))
        throw std::invalid_argument("棱柱层目前仅支持平面边界："+patch.name);
      for (std::size_t j=0; j<loop.size(); ++j) {
        if (planar && std::abs(plane.distance(core.points[loop[j]]))>eps)
          throw std::invalid_argument("棱柱层目前仅支持平面边界："+patch.name);
        edges[std::minmax(loop[j],loop[(j+1)%loop.size()])].push_back(i);
      }
    }
    if (!planar) continue;
    const auto same=std::find_if(planes.begin(),planes.end(),[&](const Plane& p){
      return norm(p.normal-plane.normal)<1e-8 && std::abs(p.distance(plane.point))<eps;
    });
    if (same==planes.end()) planes.push_back(plane);
    else if (wall!=same->wall) throw std::invalid_argument("共面分区须同时生长或同时跳过边界层");
  }
  if (stats.walls.size()!=walls.size()) throw std::invalid_argument("部分壁面未在体网格中找到");
  if (planar) planar_budget(stats,layer,planes);
  const double h=stats.thickness_m;
  std::vector<Vec3> motion;
  if (planar) motion=offsets(core.points,planes,h,eps);
  else if (radial) {
    // Radial coordinates remain strictly ordered in every sector. Both
    // fronts use the same angular grid and have a positive residual gap.
    const auto& d=*radial;
    const double inside=walls.contains(d.inside)?1.:0., outside=walls.contains(d.outside)?-1.:0.;
    if (!(d.outer+h*outside>d.inner+h*inside+eps))
      throw LayerCollision("径向核心空间不足",stats.limiting_walls);
    for (auto p:core.points) {
      const Vec3 v=p-d.origin, ray=v-d.axis*dot(v,d.axis);
      const double radius=norm(ray), t=(radius-d.inner)/(d.outer-d.inner);
      motion.push_back(radius>eps ? ray*((inside+(outside-inside)*t)/radius) : Vec3{});
    }
  }
  auto base=core.points;
  std::vector<Cell> cells(core.cells.size());
  std::map<Loop,std::string> lookup;
  auto boundary=[&](Loop nodes,const std::string& patch){
    std::sort(nodes.begin(),nodes.end());
    if (!lookup.emplace(nodes,patch).second) throw std::runtime_error("棱柱层出现重叠边界");
  };
  std::vector<Column> columns;
  // Keep polygonal core-to-core faces. Only wall caps are partitioned into
  // triangles. Each is shared directly with the last wedge, not a duplicate.
  for (std::size_t i=0; i<core.faces.size(); ++i) {
    const auto& face=core.faces[i];
    const auto& loop=face.nodes;
    const auto* patch=patches[i];
    auto& owner=cells.at(face.owner);
    if (face.neighbour>=0) {
      owner.faces.push_back(loop);
      cells.at(face.neighbour).faces.push_back(loop);
    } else if (!patch) throw std::runtime_error("边界面缺少分区");
    else if (!walls.contains(patch->name)) {
      owner.faces.push_back(loop); boundary(loop,patch->name);
    } else {
      auto cap=[&](int a,int b,int c) {
        owner.faces.push_back({a,b,c});
        columns.push_back({a,c,b,patch->name}); // positive wedge Jacobian towards core
      };
      if (loop.size()==3) cap(loop[0],loop[1],loop[2]);
      else if (!planar && loop.size()==4) {
        cap(loop[0],loop[1],loop[2]); cap(loop[0],loop[2],loop[3]);
      } else {
        if (!planar) throw std::runtime_error("曲面生长前沿需要三角形或四边形面");
        const int mid=static_cast<int>(base.size());
        base.push_back(face_geometry(core.points,loop).centroid);
        Vec3 m;
        for (int n : loop) m+=motion[n];
        motion.push_back(m/static_cast<double>(loop.size()));
        for (std::size_t j=0; j<loop.size(); ++j) cap(loop[j],loop[(j+1)%loop.size()],mid);
      }
    }
  }
  for (auto& cell : cells) {
    Loop sizes;
    for (const auto& face : cell.faces) {
      sizes.push_back(static_cast<int>(face.size()));
      cell.nodes.insert(cell.nodes.end(),face.begin(),face.end());
    }
    auto& ids=cell.nodes;
    std::sort(ids.begin(),ids.end()); ids.erase(std::unique(ids.begin(),ids.end()),ids.end());
    cell.type=infer_cell_type(sizes);
  }
  stats.columns=columns.size();
  std::vector<Vec3> points;
  points.reserve(base.size());
  for (std::size_t i=0; i<base.size(); ++i) points.push_back(profiles?base[i]:base[i]+motion[i]*h);
  std::map<int,Loop> stack;
  for (const auto& col : columns) {
    if (planar) check_column(base,motion,col,h);
    bool adjusted=false;
    for (int n : {col.a,col.b,col.c}) {
      const auto* profile=profiles ? &profiles->at(n) : nullptr;
      if (profile) {
        if (profile->size()!=stats.heights_m.size()+1 || norm(profile->back()-base[n])>eps)
          throw std::runtime_error("局部棱柱列与多面体接口不一致："+col.patch);
        if (norm(base[n]-profile->front())<stats.requested_thickness_m-eps) adjusted=true;
      }
      auto [it,fresh]=stack.try_emplace(n);
      if (!fresh) continue;
      double depth=0;
      for (double dh : stats.heights_m) {
        it->second.push_back(static_cast<int>(points.size()));
        points.push_back(profile ? (*profile)[it->second.size()-1] : base[n]+motion[n]*depth);
        depth+=dh;
      }
      it->second.push_back(n);
    }
    if (adjusted) ++stats.adjusted_columns[col.patch];
    const auto &a=stack.at(col.a), &b=stack.at(col.b), &c=stack.at(col.c);
    boundary({a[0],b[0],c[0]},col.patch);
    for (int k=0; k<layer.layers; ++k) {
      if (!(prism_scaled_jacobian({points[a[k]],points[b[k]],points[c[k]],
            points[a[k+1]],points[b[k+1]],points[c[k+1]]})>1e-10))
        throw LayerCollision("棱柱层局部翻转："+col.patch+"，第 "+std::to_string(k+1)+" 层",{col.patch});
      cells.push_back({"prism",{a[k],b[k],c[k],a[k+1],b[k+1],c[k+1]}, {}});
    }
  }
  // At an opening, the strip between old and new contours belongs to the
  // opening. At a wall-wall crease both sides already use identical node ids.
  for (const auto& [edge,ids] : edges) {
    if (ids.size()!=2) throw std::invalid_argument("棱柱层需要封闭、流形的壁面网格");
    const auto &p=patches[ids[0]]->name, &q=patches[ids[1]]->name;
    if (walls.contains(p)==walls.contains(q)) continue;
    const auto &a=stack.at(edge.first), &b=stack.at(edge.second);
    for (int k=0; k<layer.layers; ++k)
      boundary({a[k],b[k],b[k+1],a[k+1]},walls.contains(p)?q:p);
  }
  auto mesh=from_cells(points,cells,lookup,core.patch_types);
  std::size_t outer=0, interfaces=0;
  std::vector<Vec3> centers;
  for (const auto& cell : mesh.cells) {
    Vec3 center;
    for (int n : cell.nodes) center+=points[n];
    centers.push_back(center/static_cast<double>(cell.nodes.size()));
  }
  for (const auto& f : mesh.faces) {
    const auto g=face_geometry(points,f.nodes);
    if (!(dot(g.normal,g.centroid-centers[f.owner])>0) ||
        (f.neighbour>=0 && !(dot(g.normal,centers[f.neighbour]-g.centroid)>0)))
      throw std::runtime_error("棱柱或核心单元发生折叠，请减小厚度或调整面网格");
    if (f.neighbour<0) {
      auto key=f.nodes;
      std::sort(key.begin(),key.end());
      if (!lookup.contains(key)) throw std::runtime_error("边界层存在未配对的开口面");
      ++outer;
    } else if (static_cast<std::size_t>(f.owner)<core.cells.size() &&
               static_cast<std::size_t>(f.neighbour)>=core.cells.size()) ++interfaces;
  }
  if (outer!=lookup.size() || interfaces!=stats.columns || mesh.patches.size()!=core.patches.size())
    throw std::runtime_error("棱柱层与核心网格的共形接口校验失败");
  core=std::move(mesh);
  return stats;
}

PrismStats insert_profiles(PolyMesh& core,const std::set<std::string>& walls,const BoundaryLayer& layer,
                           PrismStats stats,const LayerProfiles& profiles) {
  return extrude(core,walls,layer,std::move(stats),nullptr,&profiles);
}
PrismStats insert_prisms(PolyMesh& core,const std::set<std::string>& walls,
                         const BoundaryLayer& layer,double unit_m) {
  return extrude(core,walls,layer,layer_spacing(layer,unit_m),nullptr);
}
PrismStats insert_radial(PolyMesh& core,const std::set<std::string>& walls,const BoundaryLayer& layer,
                         const RadialDomain& domain,PrismStats stats) {
  return extrude(core,walls,layer,std::move(stats),&domain);
}
}  // namespace meshflow
