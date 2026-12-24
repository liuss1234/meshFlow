#include "meshflow/meshing.hpp"
#include "meshflow/checks.hpp"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <numbers>
#include <stdexcept>

namespace {
using namespace meshflow;
void require(bool ok,const char* message) { if (!ok) throw std::runtime_error(message); }
void close(double a,double b) { require(std::abs(a-b)<1e-9*b,"unexpected geometry"); }

void run(const std::filesystem::path& path,bool annulus) {
  auto recipe=load_recipe(path);
  auto model=load_geometry(path.parent_path()/recipe.geometry->path,recipe.units);
  auto groups=resolve_selections(model,recipe);
  // Equal centroid, different area: must be addressable independently.
  const auto surface=generate_surface_mesh(model,recipe);
  std::set<int> tags;
  for (auto t:surface.triangles) tags.insert(t.face_id);
  require(tags.size()==model.faces.size(),"surface association lost a cylinder");
  const auto result=generate_mesh(model,recipe,groups);
  require(result.boundary_layer && result.prisms && result.prisms->curved && !result.dual_input_cells,
          "round path ignored");
  const auto& layers=*result.prisms;
  const auto& mesh=result.mesh;
  const auto q=check_mesh(mesh,{},5,layers.walls);
  require(q.pass && !q.metrics.negative_volumes && !q.topology.orientation_errors &&
          q.topology.disconnected_regions==1 && q.metrics.min_scaled_jacobian>.5,"invalid tube mesh");
  const auto& poly=q.cell_quality.at("polyhedron");
  require(poly.cell_count>0 && !poly.count && !poly.sj_sample_count,"polyhedron is not an SJ sample");
  require(q.cell_quality.at("prism").sj_sample_count==static_cast<long long>(layers.count()),"prism sample count");
  close(layers.thickness_m,.000595328);
  close(layers.remaining_gap_m,(annulus?.0035:.012)-2*layers.thickness_m);
  const double ri=annulus?.0025:0., ro=.006, pi=std::numbers::pi;
  std::set<double> axial;
  for (const auto& p:mesh.points) axial.insert(std::round(p.x*1e10));
  const auto sectors=layers.columns/(2*layers.walls.size()*(axial.size()-1));
  const double factor=.5*sectors*std::sin(2*pi/sectors);
  close(q.metrics.total_volume,.012*factor*(ro*ro-ri*ri));
  require(q.wall_layers.size()==(annulus?2:1),"wall report missing");
  std::set<int> seen;
  for (const auto& p:mesh.patches) {
    if (p.type!="wall") {
      require(p.bc=="inflow" || p.bc=="outflow","incorrect cap label");
      for (int f=p.start;f<p.start+p.count;++f) for(int n:mesh.faces[f].nodes)
        require(std::abs(mesh.points[n].x-(p.bc=="inflow"?0.:.012))<1e-12,"strip assigned to wrong opening");
      continue;
    }
    const auto& s=q.wall_layers.at(p.name);
    require(s.target_known && s.layers==5 && s.complete_columns==p.count && s.missing_faces.empty(),"incomplete layer");
    close(s.complete_area_m2,s.area_m2); close(s.first_height_m[1],.00008*std::cos(pi/sectors));
    require(s.center_distance_m[1]>.000039 && s.center_distance_m[1]<.000041,"first cell volume centre");
    for (int f=p.start;f<p.start+p.count;++f) {
      int cap=f,id=mesh.faces[f].owner;
      auto radius=[&](int n) {const auto& a=mesh.points[n]; return std::hypot(a.y,a.z);};
      const bool inner=radius(mesh.faces[f].nodes[0])<.004;
      double r=inner?ri:ro;
      for (double h:layers.heights_m) {
        require(id>=0 && mesh.cells.at(id).type=="prism" && seen.insert(id).second,"shared or broken column");
        for (int n:mesh.faces[cap].nodes) close(radius(n),r);
        int next=-1;
        for (int g:mesh.cell_faces[id]) if (g!=cap && mesh.faces[g].nodes.size()==3) next=g;
        require(next>=0,"no opposite cap");
        r+=inner?h:-h; cap=next;
        const auto& t=mesh.faces[cap]; id=t.owner==id?t.neighbour:t.owner;
      }
      require(id>=0 && mesh.cells.at(id).type=="polyhedron","missing core");
      for (int n:mesh.faces[cap].nodes) close(radius(n),r);
    }
  }
  require(seen.size()==layers.count(),"orphan prism");
  if (!annulus) return;
  auto cfg=*recipe.boundary_layer; cfg.first_layer_height=.25;
  const std::set<std::string> both(layers.walls.begin(),layers.walls.end());
  bool caught=false;
  try {preview_layers(model,both,cfg);} catch(const LayerCollision& e){caught=e.walls.size()==2;}
  require(caught,"opposing cylindrical fronts not blocked");
  cfg.collision_mode="compress";
  const auto plan=preview_layers(model,both,cfg);
  require(plan.compressed && plan.actual_growth<cfg.growth_ratio,"annulus compression");
  close(plan.heights_m.front(),.00025); close(plan.remaining_gap_m,.0007);
  // One-sided growth must not silently grow on the opposite cylinder.
  groups.at("walls").resize(1); recipe.boundary_layer->layers=2;
  const auto one=generate_mesh(model,recipe,groups);
  require(one.prisms->fronts==1 && one.prisms->walls.size()==1 && check_mesh(one.mesh).pass,"single-sided annulus");
  for (auto& f:model.faces) if (f.radius>0 && f.radius<4) f.axis_origin.y+=.1;
  try {preview_layers(model,both,cfg);} catch(const std::invalid_argument&) {return;}
  throw std::runtime_error("eccentric annulus must not be silently replaced by coaxial geometry");
}
} // namespace
int main(int argc,char** argv) {
  try {
    require(argc==3,"expected pipe and annulus recipes"); run(argv[1],false); run(argv[2],true);
    std::cout<<"tube topology, coverage, radii, gap, volume and boundary types passed\n";
  } catch(const std::exception& e) {std::cerr<<e.what()<<'\n'; return 1;}
}
