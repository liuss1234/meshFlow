#include "meshflow/meshing.hpp"
#include "meshflow/checks.hpp"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <numbers>

namespace {
using namespace meshflow;
namespace fs=std::filesystem;
void require(bool ok,const char* what) {if (!ok) throw std::runtime_error(what);}
void close(double x,double y) {require(std::abs(x-y)<1e-11,"unexpected clearance or layer height");}

void run(const fs::path& path,bool pins) {
  auto recipe=load_recipe(path);
  auto model=load_geometry(path.parent_path()/recipe.geometry->path,recipe.units);
  auto groups=resolve_selections(model,recipe);
  std::set<std::string> walls;
  for (auto id:groups.at("walls")) walls.insert(model.face_by_id(id)->name);
  auto cfg=*recipe.boundary_layer;
  const auto preview=preview_layers(model,walls,cfg);
  require(preview.compressed==pins && preview.local_profile==pins,"wrong preflight method");
  const auto result=generate_mesh(model,recipe,groups);
  const auto& mesh=result.mesh;
  const auto& stats=result.prisms.value();
  const auto q=check_mesh(mesh,{},cfg.layers,stats.walls);
  require(result.sweep_strategy==(pins?"pin-dual-sweep":"bend-sweep"),"wrong sweep path");
  require(q.status=="ok" && !q.metrics.negative_volumes && !q.topology.orientation_errors &&
          !q.topology.non_closed_cells && q.topology.disconnected_regions==1 && q.metrics.min_scaled_jacobian>.45 &&
          q.metrics.max_non_orthogonality<65 && q.metrics.max_skewness<1,"mesh quality regression");
  require(q.topology.cell_types.at("polyhedron")>0 && q.cell_quality.at("prism").cell_count==
          static_cast<long long>(stats.count()),"lost prisms or polyhedra");
  require(q.wall_layers.size()==walls.size() && mesh.patches.size()==model.faces.size(),"zone assignment");
  const double exact=model.solids.front().volume*std::pow(model.length_unit,3);
  require(std::abs(q.metrics.total_volume/exact-1)<.005,"unexpected volume error");
  std::set<int> seen;
  for (const auto& patch:mesh.patches) if (walls.contains(patch.name)) {
    const auto& wall=q.wall_layers.at(patch.name);
    require(wall.layers==5 && wall.complete_columns==patch.count && wall.transition_samples==patch.count &&
            wall.transition_ratio[0]>0 && wall.max_transition_ratio<5 && wall.worst_transition_face>=0,"layer transition");
    const FaceRecord* face=nullptr;
    for (const auto& f:model.faces) if (f.name==patch.name) face=&f;
    require(face!=nullptr,"unmatched patch");
    auto offset=[&](int node) {
      const auto p=mesh.points[node]-face->axis_origin*model.length_unit;
      const double radius=norm(cross(p,face->direction));
      if (pins) return radius-.001;
      return .003-std::hypot(radius-.010,dot(p,face->direction));
    };
    std::size_t adjusted=0;
    for (int f=patch.start;f<patch.start+patch.count;++f) {
      int cap=f,cell=mesh.faces[f].owner;
      for (int k=0;k<5;++k) {
        require(cell>=0 && mesh.cells[cell].type=="prism" && seen.insert(cell).second,"branched prism stack");
        for (int node:mesh.faces[cap].nodes) {
          const double h=offset(node);
          if (!k) close(h,0);
          if (k==1) close(h,pins?.00004:.00006);
        }
        int next=-1;
        for (int id:mesh.cell_faces[cell]) if (id!=cap && mesh.faces[id].nodes.size()==3) next=id;
        require(next>=0,"missing cap"); cap=next;
        const auto& g=mesh.faces[cap]; cell=g.owner==cell?g.neighbour:g.owner;
      }
      require(cell>=0 && mesh.cells[cell].type=="polyhedron","orphan interface");
      bool compressed=false;
      for (int node:mesh.faces[cap].nodes) {
        const double t=offset(node);
        require(t>=stats.thickness_m-1e-11 && t<=stats.requested_thickness_m+1e-11,"transition overshoot");
        compressed|=t<stats.requested_thickness_m-1e-11;
      }
      adjusted+=compressed;
    }
    const bool limited=pins && std::abs(face->centroid.y-7)<1e-6;
    if (limited) require(adjusted>0 && adjusted<static_cast<std::size_t>(patch.count) &&
                         stats.adjusted_columns.at(patch.name)==adjusted,"compression not localized");
    else require(!adjusted,"unaffected wall compressed");
  }
  require(seen.size()==stats.count(),"prism count");
  if (!pins) {
    close(stats.thickness_m,.0004643749536);
    auto bad=model;
    for (auto& f:bad.faces) if (f.surface_type=="torus") f.major_radius=2;
    bool rejected=false;
    try {preview_layers(bad,walls,cfg);} catch(const std::invalid_argument&){rejected=true;}
    require(rejected,"folded torus accepted");
    cfg.first_layer_height=.5;
    try {preview_layers(model,walls,cfg);} catch(const LayerCollision&){return;}
    throw std::runtime_error("elbow collapse not detected");
  }
  close(stats.gap_m,.0006); close(stats.remaining_gap_m,.00012); close(stats.thickness_m,.00024);
  close(stats.max_thickness_m,.000361724); close(stats.max_growth,1.3);
  require(stats.max_thickness_slope>0 && stats.max_thickness_slope<=.1600001,"unsmoothed front");
  require(stats.adjusted_columns.size()==2,"wrong pin count");
  cfg.collision_mode="strict";
  bool caught=false;
  try {preview_layers(model,walls,cfg);} catch(const LayerCollision& e) {caught=e.walls==stats.limiting_walls;}
  require(caught,"opposing pin pair not located");
  cfg.collision_mode="compress"; cfg.first_layer_height=.05; caught=false;
  try {preview_layers(model,walls,cfg);} catch(const LayerCollision&) {caught=true;}
  require(caught,"infeasible first height silently reduced");
  const auto one=preview_layers(model,{stats.limiting_walls.front()},*recipe.boundary_layer);
  require(!one.compressed && one.fronts==1,"unselected pin must not advance");
  close(one.remaining_gap_m,.0006-.000361724);
  // Only one outlying pin active: the nearest obstacle is a planar duct side.
  auto& ids=groups.at("walls");
  for (int id:ids) if (model.face_by_id(id)->centroid.z<2.5) {
    cfg.collision_mode="strict"; cfg.first_layer_height=.16; caught=false;
    try {preview_layers(model,{model.face_by_id(id)->name},cfg);} catch(const LayerCollision& e) {
      caught=e.walls.size()==2 && !walls.contains(e.walls[1]);
    }
    require(caught,"pin-to-side collision ignored"); break;
  }
}
} // namespace
int main(int argc,char** argv) {
  try {
    require(argc==3,"expected elbow and pin bank recipes"); run(argv[1],false); run(argv[2],true);
    std::cout<<"curved profiles, signed quality, transitions and local collision checks passed\n";
  } catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
