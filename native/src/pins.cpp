#include "round.hpp"
#include <gmsh.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <limits>

namespace meshflow {
namespace {
constexpr double pi=std::numbers::pi;
using Edge=std::pair<int,int>;
using Loop=std::vector<int>;
struct Stop { Vec3 toward; double gap; int fronts; std::string other; };
struct Pin {
  Vec3 center; // planar x,y relative to the low corner; all distances in m
  double radius;
  std::string label;
  bool grow;
  std::vector<Stop> stops;
};
struct Bank {
  Vec3 origin,x,y,z;
  double width,height,depth;
  std::array<std::string,6> face; // low/high for each coordinate
  std::vector<Pin> pins;
  PrismStats plan;
};

// No bounding-box replacement of arbitrary CAD: require a single rectangular
// extrusion with complete through-bores, including cap area and first moment.
Bank identify_bank(const GeometryModel& model,const std::set<std::string>& walls,const BoundaryLayer& layer) {
  auto check=[](bool ok) {
    if (!ok) throw std::invalid_argument("针柱须为矩形流道内相互平行、贯穿两板的完整圆柱；仅勾选需要加层的针柱侧壁");
  };
  std::vector<const FaceRecord*> cylinders,planes;
  std::set<std::string> labels;
  for (const auto& f:model.faces) {
    check(labels.insert(f.name).second);
    if (f.surface_type=="cylinder") cylinders.push_back(&f);
    else if (f.surface_type=="plane" && !walls.contains(f.name)) planes.push_back(&f);
    else check(false);
  }
  check(model.solids.size()==1 && !cylinders.empty() && planes.size()==6 && !walls.empty());
  for (const auto& wall:walls) check(labels.contains(wall));
  Bank b{};
  b.z=cylinders.front()->direction;
  for (auto f:planes) if (std::abs(dot(f->direction,b.z))<1e-8) { b.x=f->direction; break; }
  b.y=cross(b.z,b.x); check(norm(b.y)>1-1e-8);
  const std::array<Vec3,3> axes{b.x,b.y,b.z};
  const double unit=model.length_unit;
  std::array<const FaceRecord*,6> faces{};
  std::array<double,6> pos{};
  for (int k=0;k<3;++k) {
    std::vector<const FaceRecord*> pair;
    for (auto f:planes) if (norm(cross(axes[k],f->direction))<1e-7) pair.push_back(f);
    check(pair.size()==2);
    if (dot(pair[1]->centroid-pair[0]->centroid,axes[k])<0) std::swap(pair[0],pair[1]);
    for (int j=0;j<2;++j) {
      const int i=2*k+j;
      faces[i]=pair[j]; b.face[i]=pair[j]->name; pos[i]=dot(pair[j]->centroid,axes[k])*unit;
    }
    b.origin+=axes[k]*pos[2*k];
  }
  b.width=pos[1]-pos[0]; b.height=pos[3]-pos[2]; b.depth=pos[5]-pos[4];
  const double w=b.width,h=b.height,d=b.depth,eps=1e-6*std::min({w,h,d});
  check(eps>0);
  double area=w*h;
  Vec3 moment=Vec3{w/2,h/2,0}*area;
  for (auto f:cylinders) {
    const Vec3 p=f->centroid*unit-b.origin;
    const Vec3 center{dot(p,b.x),dot(p,b.y),0};
    const double r=f->radius*unit;
    check(r>0 && norm(cross(b.z,f->direction))<1e-7 && std::abs(dot(p,b.z)-d/2)<eps);
    check(norm(cross(f->centroid-f->axis_origin,b.z))*unit<eps && std::abs(f->area*unit*unit-2*pi*r*d)<1e-6*r*d);
    area-=pi*r*r; moment=moment-center*(pi*r*r);
    b.pins.push_back({center,r,f->name,walls.contains(f->name),{}});
  }
  check(area>0 && std::abs(model.solids.front().volume*unit*unit*unit-area*d)<area*d*1e-6);
  for (int i=0;i<6;++i) {
    const double target=i<2?h*d:i<4?w*d:area;
    check(std::abs(faces[i]->area*unit*unit-target)<target*1e-6);
    const Vec3 c=i<4?Vec3{w/2,h/2,d/2}:moment/area;
    const Vec3 offset=faces[i]->centroid*unit-(b.origin+b.x*c.x+b.y*c.y+b.z*c.z);
    check(norm(cross(offset,axes[i/2]))<eps);
  }
  b.plan=layer_spacing(layer,unit); b.plan.curved=true; b.plan.local_profile=true;
  double tight=std::numeric_limits<double>::infinity();
  Stop limiting{}; std::string source;
  for (auto& a:b.pins) {
    auto stop=[&](Vec3 ray,double gap,int fronts,const std::string& label) {
      if (!(gap>eps)) throw LayerCollision("针柱与非相邻面接触或重叠："+a.label+" ↔ "+label,{a.label,label});
      if (!a.grow) return;
      a.stops.push_back({ray,gap,fronts,label});
      if (gap/fronts<tight) { tight=gap/fronts; limiting=a.stops.back(); source=a.label; }
    };
    const auto c=a.center;
    stop({-1,0,0},c.x-a.radius,1,b.face[0]); stop({1,0,0},w-c.x-a.radius,1,b.face[1]);
    stop({0,-1,0},c.y-a.radius,1,b.face[2]); stop({0,1,0},h-c.y-a.radius,1,b.face[3]);
    for (const auto& other:b.pins) if (&a!=&other) {
      const auto v=other.center-c; const double length=norm(v); check(length>eps);
      stop(v/length,length-a.radius-other.radius,other.grow?2:1,other.label);
    }
  }
  check_gap(b.plan,layer,limiting.gap,limiting.fronts,{source,limiting.other});
  return b;
}

struct Rim {
  std::vector<Vec3> points;
  std::vector<std::vector<Vec3>> profiles;
};

// For each opposing cylinder or duct edge, constrain the entire growing
// front to one side of a separating line. A chord joining two admissible
// vertices also lies in that half-plane, including between sampled rays.
Rim make_rim(const Pin& pin,int n,const PrismStats& requested,PrismStats& plan) {
  Rim rim;
  const double step=2*pi/n, chord=2*pin.radius*std::sin(pi/n);
  double phase=0, tight=requested.thickness_m;
  for (const auto& s:pin.stops) if (s.gap/s.fronts<tight) {
    tight=s.gap/s.fronts; phase=std::atan2(s.toward.y,s.toward.x);
  }
  std::vector<double> cap(n,pin.grow?requested.thickness_m:0);
  auto ray=[&](double i) { return Vec3{std::cos(phase+step*i),std::sin(phase+step*i),0}; };
  auto bound=[&](Vec3 dir,double value) {
    for (const auto& s:pin.stops) {
      const double cosine=dot(dir,s.toward);
      if (cosine<=0 || requested.thickness_m*s.fronts<s.gap*(1-1e-9)) continue;
      const double limit=pin.radius+.8*s.gap/s.fronts;
      value=std::min(value,limit/cosine-pin.radius);
    }
    return value;
  };
  for (int i=0;i<n;++i) cap[i]=bound(ray(i),cap[i]);
  // Cyclic slope limiter. Propagate reductions only, never grow through the
  // clearance envelope. At most 0.16 mm change per mm of wall chord.
  for (int dir:{1,-1}) for (int j=0;j<2*n;++j) {
    const int i=dir>0?j%n:n-1-j%n;
    cap[i]=std::min(cap[i],cap[(i-dir+n)%n]+.16*chord);
  }
  for (int i=0;i<n;++i) {
    std::vector<Vec3> line;
    double depth=0;
    if (pin.grow) {
      auto local=requested;
      limit_spacing(local,cap[i]);
      for (auto h:local.heights_m) {
        line.push_back(pin.center+ray(i)*(pin.radius+depth)); depth+=h;
      }
      plan.max_thickness_m=std::max(plan.max_thickness_m,depth);
      plan.max_growth=std::max(plan.max_growth,local.actual_growth);
      plan.max_thickness_slope=std::max(plan.max_thickness_slope,std::abs(cap[i]-cap[(i+1)%n])/chord);
      for (const auto& s:pin.stops) {
        const double fraction=requested.thickness_m*s.fronts>=s.gap*(1-1e-9)?.8:1.;
        if (dot(ray(i),s.toward)*(pin.radius+depth)>pin.radius+fraction*s.gap/s.fronts+1e-12)
          throw LayerCollision("针柱前沿越过局部间隙预算："+pin.label+" ↔ "+s.other,{pin.label,s.other});
      }
    }
    line.push_back(pin.center+ray(i)*(pin.radius+depth));
    rim.profiles.push_back(std::move(line));
    // The dual terminates halfway between adjacent primal boundary sites.
    const auto middle=ray(i+.5);
    rim.points.push_back(pin.center+middle*(pin.radius+bound(middle,.5*(cap[i]+cap[(i+1)%n]))));
  }
  return rim;
}

struct Section {
  CrossSection core;
  LayerProfiles layers;
};

// Mesh the perforated 2-D section only. One dual polygon per primal site;
// connect neighbouring triangle centres and close each boundary fan on
// its prescribed rim. The edge/point tags, not coordinate tolerances,
// identify every shared interface and the four outer corners.
Section make_section(Bank& bank,const PrismStats& requested,double size,int nz) {
  namespace geo=gmsh::model::geo;
  namespace mesh=gmsh::model::mesh;
  gmsh::model::add("pin-section");
  gmsh::option::setNumber("Mesh.MeshSizeMin",0);
  gmsh::option::setNumber("Mesh.MeshSizeMax",size);
  gmsh::option::setNumber("Mesh.MeshSizeExtendFromBoundary",1);
  Section s;
  auto vertex=[&](Vec3 p) {
    s.core.xy.push_back(p); return static_cast<int>(s.core.xy.size()-1);
  };
  struct Side { int a,b,mid; std::string label; };
  std::vector<Side> sides;
  Loop loops;
  auto contour=[&](const std::vector<Vec3>& pts,const std::vector<std::string>& labels,const Rim* rim) {
    Loop points,edges;
    const int n=static_cast<int>(pts.size());
    for (int i=0;i<n;++i) {
      const auto p=pts[i];
      points.push_back(geo::addPoint(p.x,p.y,0,std::min(size,norm(p-pts[(i+1)%n]))));
    }
    for (int i=0;i<n;++i) {
      const int j=(i+1)%n,a=points[i],b=points[j];
      const int edge=geo::addLine(a,b);
      edges.push_back(edge); geo::mesh::setTransfiniteCurve(edge,2);
      const int mid=vertex(rim?rim->profiles[j].back():(pts[i]+pts[j])*.5);
      if (rim && rim->profiles[j].size()>1) s.layers[mid]=rim->profiles[j];
      sides.push_back({a,b,mid,labels[i]});
    }
    loops.push_back(geo::addCurveLoop(edges));
  };
  const double w=bank.width,h=bank.height;
  std::vector<Vec3> border;
  std::vector<std::string> labels;
  const Vec3 corners[]={{0,0,0},{w,0,0},{w,h,0},{0,h,0},{0,0,0}};
  const int ids[]={2,1,3,0};
  for (int k=0;k<4;++k) {
    const auto v=corners[k+1]-corners[k];
    const int n=static_cast<int>(std::ceil(norm(v)/size));
    for (int j=0;j<n;++j) {
      border.push_back(corners[k]+v*(static_cast<double>(j)/n)); labels.push_back(bank.face[ids[k]]);
    }
  }
  contour(border,labels,nullptr);
  double estimate=2*w*h/(size*size);
  for (const auto& pin:bank.pins) {
    const double radius=pin.radius+(pin.grow?requested.thickness_m:0.);
    const double pitch=std::min(size,2.7*requested.heights_m.back());
    const double count=4*std::ceil(std::max(8.,pi*radius/(2*pitch)));
    estimate+=count*(2*requested.heights_m.size()+3);
    if (!(estimate*nz<1500000)) throw std::invalid_argument("针柱网格过密，请调整网格尺寸或分层参数");
    const int n=static_cast<int>(count);
    const auto rim=make_rim(pin,n,requested,bank.plan);
    contour(rim.points,std::vector<std::string>(n,pin.label),&rim);
  }
  geo::addPlaneSurface(loops);
  geo::synchronize();
  mesh::generate(2);
  std::vector<std::size_t> tags,triangles;
  std::vector<double> coords,params;
  mesh::getNodes(tags,coords,params,-1,-1,false,false);
  std::map<std::size_t,Vec3> sites;
  for (std::size_t i=0;i<tags.size();++i) sites[tags[i]]={coords[3*i],coords[3*i+1],0};
  if (!(nz*(sites.size()+2.*s.layers.size()*requested.heights_m.size())<1500000))
    throw std::invalid_argument("针柱截面扫掠预计超过 150 万单元，请增大目标尺寸");
  using Link=std::pair<std::size_t,std::size_t>;
  std::map<Link,Loop> incident;
  std::map<std::size_t,std::map<int,std::string>> ends;
  std::map<int,std::size_t> nodes;
  for (const auto& edge:sides) {
    for (int pt:{edge.a,edge.b}) if (!nodes.contains(pt)) {
      mesh::getNodes(tags,coords,params,0,pt,false,false);
      if (tags.size()!=1) throw std::runtime_error("针柱截面边界节点不唯一");
      nodes[pt]=tags.front();
    }
    const auto a=nodes.at(edge.a), b=nodes.at(edge.b);
    incident[std::minmax(a,b)].push_back(edge.mid);
    ends[a][edge.mid]=ends[b][edge.mid]=edge.label;
  }
  mesh::getElementsByType(2,tags,triangles);
  for (std::size_t i=0;i<triangles.size();i+=3) {
    const auto* t=&triangles[i];
    const int center=vertex((sites.at(t[0])+sites.at(t[1])+sites.at(t[2]))/3.);
    for (int j=0;j<3;++j) incident[std::minmax(t[j],t[(j+1)%3])].push_back(center);
  }
  std::map<std::size_t,std::map<int,Loop>> fans;
  for (const auto& [edge,pair]:incident) {
    if (pair.size()!=2) throw std::runtime_error("针柱核心截面存在未配对的边");
    for (auto pt:{edge.first,edge.second}) {
      fans[pt][pair[0]].push_back(pair[1]); fans[pt][pair[1]].push_back(pair[0]);
    }
  }
  for (const auto& [site,fan]:fans) {
    const auto& tips=ends[site];
    if (!tips.empty() && tips.size()!=2) throw std::runtime_error("针柱轮廓非流形");
    Loop polygon{tips.empty()?fan.begin()->first:tips.begin()->first};
    int prev=-1;
    while (polygon.size()<fan.size()) {
      const int id=polygon.back(); const auto& adj=fan.at(id);
      int next=adj.front();
      if (next==prev && adj.size()==2) next=adj.back();
      if (next==prev || next==polygon.front()) throw std::runtime_error("针柱截面单元扇不连通");
      polygon.push_back(next); prev=id;
    }
    if (!tips.empty()) {
      const int a=polygon.front(),b=polygon.back();
      if (tips.at(a)==tips.at(b)) s.core.sides[std::minmax(a,b)]=tips.at(a);
      else {
        const int corner=vertex(sites.at(site)); polygon.push_back(corner);
        s.core.sides[std::minmax(a,corner)]=tips.at(a);
        s.core.sides[std::minmax(b,corner)]=tips.at(b);
      }
    }
    s.core.polygons.push_back(std::move(polygon));
  }
  return s;
}
} // namespace

PrismStats preview_pins(const GeometryModel& model,const std::set<std::string>& walls,const BoundaryLayer& layer) {
  return identify_bank(model,walls,layer).plan;
}

void generate_pins(const GeometryModel& model,const Recipe& recipe,const std::set<std::string>& walls,
                   const PatchTypes& types,MeshResult& result,double size) {
  const auto& layer=*recipe.boundary_layer;
  auto bank=identify_bank(model,walls,layer);
  const auto requested=layer_spacing(layer,model.length_unit);
  const double axial=std::ceil(bank.depth/std::min(size,2.4*requested.heights_m.back()));
  if (!(axial>=1 && axial*bank.width*bank.height/(size*size)<1500000 &&
        std::max(bank.width,bank.height)/size<100000 && axial<1500000))
    throw std::invalid_argument("针柱扫掠网格过密");
  const int nz=static_cast<int>(axial);
  auto section=make_section(bank,requested,size,nz);
  auto offset=[&](Vec3 p) {return bank.x*p.x+bank.y*p.y;};
  for (auto& p:section.core.xy) p=offset(p);
  const Vec3 delta=bank.z*bank.depth;
  auto mesh=sweep_section(section.core,bank.origin,delta,nz,bank.face[4],bank.face[5],types);
  LayerProfiles profiles;
  for (int k=0;k<=nz;++k) {
    const Vec3 base=bank.origin+delta*(static_cast<double>(k)/nz);
    for (const auto& [id,line]:section.layers) {
      auto& stack=profiles[id+k*static_cast<int>(section.core.xy.size())];
      for (auto v:line) stack.push_back(base+offset(v));
    }
  }
  result.prisms=insert_profiles(mesh,walls,layer,bank.plan,profiles);
  result.mesh=std::move(mesh); result.boundary_layer=true; result.sweep_strategy="pin-dual-sweep";
}
} // namespace meshflow
