#include "round.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace meshflow {
namespace {
using Loop=std::vector<int>;
constexpr double pi=std::numbers::pi;

// Intentionally narrow CAD contract. In particular, a cylinder's centroid
// alone cannot distinguish a concentric hole from the outer surface.
struct Tube {
  RadialDomain radial;
  double length;
  std::string start,end;
};
Tube identify(const GeometryModel& model,const std::set<std::string>& walls) {
  auto check=[](bool ok) {
    if (!ok) throw std::invalid_argument("曲面棱柱层仅支持两个平端面、完整圆柱壁的直圆管或同轴环隙；不支持偏心、分割或变截面");
  };
  std::vector<const FaceRecord*> caps,cyl;
  std::set<std::string> labels;
  for (const auto& f:model.faces) {
    check(labels.insert(f.name).second);
    if (f.surface_type=="plane") caps.push_back(&f);
    else if (f.surface_type=="cylinder") cyl.push_back(&f);
    else check(false);
  }
  check(caps.size()==2 && (cyl.size()==1 || cyl.size()==2) && model.solids.size()==1);
  for (auto f:caps) if (walls.contains(f->name))
    throw std::invalid_argument("圆管端面不参与径向生长，请仅勾选圆柱壁："+f->name);
  std::sort(cyl.begin(),cyl.end(),[](auto a,auto b){return a->radius<b->radius;});
  const double ro=cyl.back()->radius, ri=cyl.size()==2 ? cyl.front()->radius : 0;
  const Vec3 origin=caps[0]->centroid, delta=caps[1]->centroid-origin;
  const double length=norm(delta), unit=model.length_unit;
  check(ro>ri && length>0);
  const Vec3 axis=delta/length;
  const double section=pi*(ro-ri)*(ro+ri), tol=1e-7*std::min(ro-ri,length);
  check(std::abs(model.solids.front().volume-section*length)<1e-6*section*length);
  for (const auto* cap:caps)
    check(norm(cross(axis,cap->direction))<1e-7 && std::abs(cap->area-section)<1e-6*section);
  for (const auto* f:cyl) {
    check(norm(cross(axis,f->direction))<1e-7 && norm(cross(f->axis_origin-origin,axis))<tol);
    check(std::abs(f->area-2*pi*f->radius*length)<1e-6*f->area);
    check(norm(f->centroid-(origin+delta*.5))<tol);
  }
  return {{origin*unit,axis,ri*unit,ro*unit,ri>0?cyl.front()->name:"",cyl.back()->name},
          length*unit,caps[0]->name,caps[1]->name};
}

struct Bend {
  Tube unrolled;
  Vec3 center, radial, tangent, normal;
  double radius;
  // (arc length, radial coordinate, binormal coordinate). The sign of z
  // preserves the handedness of the original straight sweep.
  Vec3 map(Vec3 p) const {
    const double a=p.x/radius;
    return center+(radial*std::cos(a)+tangent*std::sin(a))*(radius+p.y)-normal*p.z;
  }
};

Bend identify_bend(const GeometryModel& model,const std::set<std::string>& walls) {
  auto check=[](bool ok) {
    if (!ok) throw std::invalid_argument("弯管须为圆截面、单一环面、两个正交于中心线的平端面，圆心角不超过 180°；只选管壁加层");
  };
  const FaceRecord* wall=nullptr;
  std::vector<const FaceRecord*> caps;
  std::set<std::string> labels;
  for (const auto& f:model.faces) {
    check(labels.insert(f.name).second);
    if (f.surface_type=="plane") caps.push_back(&f);
    else if (!wall && f.surface_type=="torus") wall=&f;
    else check(false);
  }
  check(wall && caps.size()==2 && model.solids.size()==1 && walls.size()==1 && walls.contains(wall->name));
  const double R=wall->major_radius, r=wall->radius, u=model.length_unit;
  check(R>r && r>0);
  const double angle=wall->area/(2*pi*r*R), area=pi*r*r, length=angle*R;
  check(angle>1e-7 && angle<=pi+1e-8 && std::abs(model.solids.front().volume-area*length)<1e-6*area*length);
  Vec3 n=wall->direction;
  const Vec3 origin=wall->axis_origin, a=caps[0]->centroid-origin, b=caps[1]->centroid-origin;
  check(std::abs(dot(n,a))<r*1e-6 && std::abs(norm(a)-R)<r*1e-6);
  // End radii alone are ambiguous at 180 degrees. The toroidal surface
  // centroid lies on the bisector of the actual (not mirrored) arc.
  if (dot(n,cross(a,wall->centroid-origin))<0) n=n*(-1.);
  const Vec3 e=a/norm(a), t=cross(n,e);
  check(norm(b-(e*std::cos(angle)+t*std::sin(angle))*R)<r*1e-6);
  for (auto cap:caps) {
    const auto v=cap->centroid-origin;
    check(std::abs(cap->area-area)<area*1e-6 && norm(cross(cap->direction,cross(n,v)))<R*1e-6);
  }
  return {{{{}, {1,0,0},0,r*u,"",wall->name},length*u,caps[0]->name,caps[1]->name},origin*u,e,t,n,R*u};
}

bool has_bend(const GeometryModel& model) {
  return std::any_of(model.faces.begin(),model.faces.end(),[](const auto& f){return f.surface_type=="torus";});
}
bool has_pins(const GeometryModel& model) {
  return std::count_if(model.faces.begin(),model.faces.end(),[](const auto& f){return f.surface_type=="plane";})==6;
}

// Disk: 1 + 6 + 12 + ... + 6m sites. The circumcentre of a site pair on
// ring j and the nearest site on the next ring lies on the pair bisector.
// Build these shared Voronoi vertices directly, not by welding clipped cells.
// Decreasing angular counts towards the axis avoids a fan of skinny cells.
CrossSection circular_core(int m,const RadialDomain& d,Vec3 x,Vec3 y) {
  CrossSection s;
  const double step=d.outer/(m+.5);
  auto site=[](int j,int k) {return j ? 1+3*j*(j-1)+(k%(6*j)) : 0;};
  auto ray=[&](double a) {return x*std::cos(a)+y*std::sin(a);};
  std::vector<Vec3> centers(1);
  for (int j=1;j<=m;++j) for (int k=0;k<6*j;++k)
    centers.push_back(ray(2*pi*k/(6*j))*(step*j));
  s.polygons.resize(centers.size());
  Loop rim;
  for (int j=1;j<=m;++j) for (int k=0;k<6*j;++k) {
    const double half=pi/(6*j), angle=(2*k+1)*half;
    for (int other:{j-1,j+1}) {
      double radius=d.outer;
      const int l=static_cast<int>(std::round((k+.5)*other/j));
      const int id=static_cast<int>(s.xy.size());
      if (other<=m) {
        const double delta=other?angle-2*pi*l/(6*other):0;
        radius=step*(other*other-j*j)/(2*(other*std::cos(delta)-j*std::cos(half)));
        s.polygons[site(other,l)].push_back(id);
      } else rim.push_back(id);
      s.xy.push_back(ray(angle)*radius);
      s.polygons[site(j,k)].push_back(id);
      s.polygons[site(j,k+1)].push_back(id);
    }
  }
  for (std::size_t i=0;i<rim.size();++i) s.sides[std::minmax(rim[i],rim[(i+1)%rim.size()])]=d.outside;
  for (std::size_t i=0;i<s.polygons.size();++i) {
    auto angle=[&](int id) {const auto v=s.xy[id]-centers[i];return std::atan2(dot(y,v),dot(x,v));};
    auto& p=s.polygons[i];
    std::sort(p.begin(),p.end(),[&](int a,int b){return angle(a)<angle(b);});
  }
  return s;
}

// Swept, staggered polygonal bands. Every interior sawtooth is shared by
// two bands; at each cylindrical interface it terminates on regular chords.
// No face or node is reconstructed by coordinate matching at the seam.
CrossSection annular_core(int n,int m,const RadialDomain& d,Vec3 x,Vec3 y) {
  CrossSection s;
  auto& [xy,sections,sides]=s;
  const double dr=(d.outer-d.inner)/m;
  std::vector<Loop> rings(m+1,Loop(2*n,-1));
  for (int j=0;j<=m;++j) {
    const double radius=d.inner+dr*j;
    for (int k=0;k<2*n;++k) {
      if ((j==0 && k%2) || (j==m && k%2!=(m-1)%2)) continue;
      const double angle=pi*k/n;
      const double zig=(j==0 || j==m)?0:std::min(.125*dr,.12*radius*2*pi/n);
      const double r=radius+((j+k)%2?-zig:zig);
      rings[j][k]=static_cast<int>(xy.size());
      xy.push_back((x*std::cos(angle)+y*std::sin(angle))*r);
    }
  }
  for (int j=0;j<m;++j) for (int i=0;i<n;++i) {
    const int a=2*i+j%2,b=(a+1)%(2*n),c=(a+2)%(2*n);
    const auto& low=rings[j]; const auto& high=rings[j+1];
    Loop p{low[a]};
    if (j) p.push_back(low[b]);
    else sides[std::minmax(low[a],low[c])]=d.inside;
    p.insert(p.end(),{low[c],high[c]});
    if (j+1<m) p.push_back(high[b]);
    else sides[std::minmax(high[a],high[c])]=d.outside;
    p.push_back(high[a]); sections.push_back(std::move(p));
  }
  return s;
}

PolyMesh sweep(const Tube& tube,const PrismStats& plan,double size,const PatchTypes& types) {
  const auto& d=tube.radial;
  const bool disk=d.inner==0;
  double bands=std::max(3.,std::round(plan.remaining_gap_m/size));
  // Same phase on both annulus walls and polygon sagitta < 1/4 band.
  if (std::fmod(bands,2.)==0) ++bands;
  double sectors=std::ceil(std::max({48.,2*pi*d.outer/size,
      pi*std::sqrt(2*d.outer*(bands+1)/plan.remaining_gap_m)}));
  if (disk) { sectors=6*std::ceil(sectors/6); bands=sectors/6; }
  // Balance the diagonal wall triangles on the small and large cylinder.
  const double axialSize=disk?size:std::min(size,2*pi*std::sqrt(d.inner*d.outer)/sectors);
  const double axial=std::max(1.,std::ceil(tube.length/axialSize));
  if (!(sectors*axial*(bands+2*plan.fronts*plan.heights_m.size())<1500000))
    throw std::invalid_argument("径向扫掠预计超过 150 万单元，请增大全局尺寸");
  const int n=static_cast<int>(sectors), nz=static_cast<int>(axial), m=static_cast<int>(bands);
  const auto ref=std::abs(d.axis.z)<.9 ? Vec3{0,0,1} : Vec3{0,1,0};
  const auto x=cross(ref,d.axis)/norm(cross(ref,d.axis)), y=cross(d.axis,x);
  const auto section=disk ? circular_core(n/6,d,x,y) : annular_core(n,m,d,x,y);
  return sweep_section(section,d.origin,d.axis*tube.length,nz,tube.start,tube.end,types);
}

// R>r keeps all streamwise slices ordered. Bound the turn per chord and
// match the wall triangle pitch to the last prism thickness. The core and
// all profiles are mapped before validating Jacobians and shared faces.
void generate_bend(const Bend& b,const BoundaryLayer& layer,const std::set<std::string>& walls,
                   const PatchTypes& types,MeshResult& result,double size,double unit) {
  const auto& tube=b.unrolled;
  const double r=tube.radial.outer;
  const auto plan=radial_spacing(tube.radial,walls,layer,unit);
  const double pitch=std::min({size,3*plan.heights_m.back(),2*pi*r/48,0.10*b.radius,
                               std::sqrt(b.radius*plan.heights_m.front())});
  auto core=sweep(tube,plan,pitch,types);
  // Grade the core without changing connectivity. F(t)=t+a*t*(1-t)
  // fixes the centreline and rim. Its derivative stays >= 0.55, so no
  // bands can cross. Aim for a rim pitch near 1.3 final layer heights.
  const double coreR=r-plan.thickness_m;
  const double bands=std::ceil(2*pi*r/(6*pitch));
  const double grade=std::clamp(1-1.3*plan.heights_m.back()*(bands+.5)/coreR,0.,.45);
  LayerProfiles profiles;
  for (std::size_t i=0;i<core.points.size();++i) {
    auto& p=core.points[i];
    const Vec3 center{p.x,0,0}, v=p-center;
    if (std::abs(norm(v)-r)<r*1e-8) {
      auto& line=profiles[static_cast<int>(i)];
      double depth=0;
      for (auto h:plan.heights_m) {
        line.push_back(b.map(center+v*(1-depth/r))); depth+=h;
      }
    }
    p=b.map(center+v*((coreR/r)*(1+grade*(1-norm(v)/r))));
    if (auto it=profiles.find(static_cast<int>(i));it!=profiles.end()) it->second.push_back(p);
  }
  result.prisms=insert_profiles(core,walls,layer,plan,profiles);
  result.boundary_layer=true; result.sweep_strategy="bend-sweep"; result.mesh=std::move(core);
}
} // namespace

PolyMesh sweep_section(const CrossSection& section,Vec3 start,Vec3 delta,int nz,
                       const std::string& bottom,const std::string& top,const PatchTypes& types) {
  const auto& [xy,sections,sides]=section;
  const int stride=static_cast<int>(xy.size());
  std::vector<Vec3> points;
  std::vector<Cell> cells;
  std::map<Loop,std::string> lookup;
  auto boundary=[&](Loop loop,const std::string& label) {
    std::sort(loop.begin(),loop.end()); lookup.emplace(std::move(loop),label);
  };
  for (int z=0;z<=nz;++z) {
    const Vec3 center=start+delta*(static_cast<double>(z)/nz);
    for (const auto& v:xy) points.push_back(center+v);
  }
  for (int z=0;z<nz;++z) for (const auto& p:sections) {
    Cell cell; cell.type="polyhedron";
    Loop low,high;
    for (int id:p) {low.push_back(id+z*stride); high.push_back(id+(z+1)*stride);}
    if (!z) boundary(low,bottom);
    if (z+1==nz) boundary(high,top);
    cell.nodes=low; cell.nodes.insert(cell.nodes.end(),high.begin(),high.end());
    cell.faces={low,high};
    for (std::size_t i=0;i<p.size();++i) {
      const auto j=(i+1)%p.size();
      Loop q{low[i],low[j],high[j],high[i]};
      const auto found=sides.find(std::minmax(p[i],p[j]));
      if (found!=sides.end()) boundary(q,found->second);
      cell.faces.push_back(std::move(q));
    }
    cells.push_back(std::move(cell));
  }
  auto core=from_cells(points,cells,lookup,types);
  std::size_t count=0;
  for (const auto& patch:core.patches) count+=patch.count;
  if (count!=lookup.size()) throw std::runtime_error("截面扫掠出现未配对的面");
  return core;
}

bool use_freeform(const GeometryModel& model,const BoundaryLayer& layer) {
  // Explicit stair stepping is also available on otherwise analytic cases.
  if (layer.collision_mode=="stair") return true;
  const auto planes=std::count_if(model.faces.begin(),model.faces.end(),[](const auto& f){return f.surface_type=="plane";});
  if (planes==static_cast<int>(model.faces.size())) return false;
  if (has_bend(model) && model.faces.size()==3 && planes==2) return false;
  if ((planes==2 || planes==6) && std::all_of(model.faces.begin(),model.faces.end(),[](const auto& f){
    return f.surface_type=="plane" || f.surface_type=="cylinder";
  })) return false;
  return true;
}

PrismStats preview_layers(const GeometryModel& model,const std::set<std::string>& walls,const BoundaryLayer& layer,
                          const TessellatedGeometry* surface) {
  if (walls.empty() || model.faces.empty()) throw std::invalid_argument("请选择生长棱柱层的壁面");
  if (use_freeform(model,layer)) {
    if (surface) return preview_freeform(model,*surface,walls,layer);
    if (!model.shape) throw std::invalid_argument("请先生成面网格，再预检自由曲面边界层");
    return preview_freeform(model,tessellate_geometry(model),walls,layer);
  }
  if (std::all_of(model.faces.begin(),model.faces.end(),[](const auto& f){return f.surface_type=="plane";}))
    return preflight_planar(model,walls,layer);
  if (has_bend(model)) return radial_spacing(identify_bend(model,walls).unrolled.radial,walls,layer,model.length_unit);
  if (has_pins(model)) return preview_pins(model,walls,layer);
  return radial_spacing(identify(model,walls).radial,walls,layer,model.length_unit);
}

void generate_round(const GeometryModel& model,const Recipe& recipe,const std::set<std::string>& walls,
                    const PatchTypes& types,MeshResult& result) {
  const auto& layer=*recipe.boundary_layer;
  double size=result.global_size;
  for (const auto& local:recipe.sizing.local) size=std::min(size,std::max(local.size,result.min_size));
  if (size<result.global_size) result.warnings.push_back("径向扫掠使用最小局部尺寸作为全域目标尺寸");
  if (has_bend(model)) return generate_bend(identify_bend(model,walls),layer,walls,types,result,size*model.length_unit,model.length_unit);
  if (has_pins(model)) return generate_pins(model,recipe,walls,types,result,size*model.length_unit);
  const auto tube=identify(model,walls);
  const auto plan=radial_spacing(tube.radial,walls,layer,model.length_unit);
  auto mesh=sweep(tube,plan,size*model.length_unit,types);
  result.prisms=insert_radial(mesh,walls,layer,tube.radial,plan);
  result.boundary_layer=true; result.sweep_strategy="radial-sweep";
  result.mesh=std::move(mesh);
}
} // namespace meshflow
