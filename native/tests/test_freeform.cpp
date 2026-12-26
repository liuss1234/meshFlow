#include "meshflow/meshing.hpp"
#include "meshflow/checks.hpp"
#include "../src/layer_dual.hpp"
#include "../src/dual_grading.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>

namespace {
using namespace meshflow;
namespace fs=std::filesystem;
void require(bool ok,const char* msg) { if (!ok) throw std::runtime_error(msg); }
struct Temp {
  fs::path path=fs::temp_directory_path()/("meshflow-plan-"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
  Temp() {require(fs::create_directory(path),"temp directory");}
  ~Temp() {std::error_code ec;fs::remove_all(path,ec);}
};
// Two clipped cells share a complete disk of two triangles. Deleting only
// one would leave a self-neighbour. An undersized face budget must veto it.
void test_clipped_pair(){
  std::vector<Vec3> p;
  for(int i=0;i<3;++i)for(auto yz:{std::pair{0,0},{1,0},{1,1},{0,1}})
    p.push_back(Vec3{double(i),double(yz.first),double(yz.second)}*4.e-5);
  std::vector<Cell> cells;
  for(int i:{0,4}){
    Cell c;c.faces={{4,5,6},{4,6,7}};
    int a=i==0?0:8;c.faces.push_back({a,a+1,a+2,a+3});
    for(int j=0;j<4;++j){
      int u=i+j,v=i+(j+1)%4;
      c.faces.push_back({u,v,v+4,u+4});
      c.nodes.push_back(u);c.nodes.push_back(u+4);
    }
    cells.push_back(c);
  }
  // Same cut-cell pair at normal scale. One owner has two *different*
  // opposite-side contacts, not two independent merge requests.
  auto larger=p;for(auto& v:larger)v=v*100.;
  auto fit=from_cells(larger,cells);
  int wall=fit.patches.front().start;
  const std::vector<SizeContact> good={{wall,.008,8.e-6},{wall,.007,8.e-6}};
  require(!match_boundary_sizes(fit,9,good) && fit.cells.size()==2,"interface exceeded face budget");
  require(!match_boundary_sizes(fit,10,{{wall,.008,1.e-8},{wall,.004,1.e-5}}),"tiny overlap dominated size control");
  bool rejected=false;
  try{match_boundary_sizes(fit,10,{{0,.01,1.}});}catch(const std::invalid_argument&){rejected=true;}
  require(rejected && fit.cells.size()==2,"internal face accepted as an interface");
  require(match_boundary_sizes(fit,10,good)==1 && fit.faces.size()==10 && fit.patches.front().start==0,
          "joint fit did not eliminate the small owner");
  require(std::abs(check_mesh(fit).metrics.total_volume/1.28e-7-1.)<1.e-10,"fit changed the frozen envelope");
  auto m=from_cells(p,cells);
  require(m.patches.front().start==2 && repair_clipped_dual(m,9,{})==0 && m.cells.size()==2,
          "failed merge left a partial seam");
  require(repair_clipped_dual(m,10,{})==1 && m.cells.size()==1 && m.faces.size()==10 && m.patches.front().start==0,
          "did not cancel both internal triangles");
  auto q=check_mesh(m);
  require(!q.metrics.negative_volumes && !q.topology.non_closed_cells && !q.topology.orientation_errors &&
          std::abs(q.metrics.total_volume/1.28e-13-1)<1e-10,"clipped merge lost volume or winding");
}

// The three donors are real polyhedra, not three wedge layers.
// No detached artificial cap or row of transition cells is allowed.
void test_joint_caps(bool fine_lid) {
  std::vector<Vec3> p;
  for (int j=0;j<4;++j) for (int i=0;i<5;++i) {
    double t=2*std::acos(-1.)*i/5;
    p.push_back({std::cos(t),std::sin(t),j*.15});
  }
  std::vector<Cell> cells;
  auto prism=[&](std::vector<int> ring, bool split) {
    Cell c; c.type="polyhedron"; c.faces.push_back(ring);
    std::vector<int> lid;
    int last=ring.back();
    for (int v:ring) {
      if (!fine_lid && ring.size()==3 && (std::abs(last-v)==1 || std::abs(last-v)==4)) {
        c.faces.push_back({last,v,v+5});c.faces.push_back({last,v+5,last+5});
      } else c.faces.push_back({last,v,v+5,last+5});
      lid.push_back(v+5);c.nodes.push_back(v);c.nodes.push_back(v+5);last=v;
    }
    if (!split || (!fine_lid && ring.size()==3)) c.faces.push_back(lid);
    else if (ring.size()==5) {
      for (int k=1;k<=3;++k) c.faces.push_back({lid[0],lid[k],lid[k+1]});
    } else {
      int a=int(p.size());p.push_back((p[lid[0]]+p[lid[1]]+p[lid[2]])/3.);
      c.nodes.push_back(a);last=lid.back();
      for (int v:lid) {c.faces.push_back({a,last,v});last=v;}
    }
    cells.push_back(c);
  };
  prism({0,1,2,3,4},false);prism({5,6,7,8,9},true);
  for (int k=1;k<=3;++k) prism({10,10+k,11+k},true);
  auto m=from_cells(p,cells,{{{0,1,2,3,4},"base"}},{{"base",{"wall","wall"}}});
  m.requested_layers=2;
  for (auto& patch:m.patches) if (patch.name=="base") m.layer_depths.emplace(patch.start,2);
  build_cells(m);
  auto before=check_mesh(m);GradingStats stats;
  require(m.polygon_stacks.begin()->second.caps.size()==3,"test disk was not split");
  auto trial=m;
  improve_joint_core(trial,6,stats);
  require(!stats.joined_columns && trial.faces.size()==m.faces.size() && trial.cells.size()==5,
          "failed joint cavity did not roll back");
  improve_joint_core(m,32,stats);
  auto after=check_mesh(m);
  if (fine_lid) {
    // The outer lid's small triangles would see FV skewness 0.60 -> 3.25.
    // A perfect cap normal does not justify damaging the opposite face.
    // A partial union of two donors must not sneak through after the
    // whole disk is rejected: on this fixture it gives boundary skew 2.27.
    require(after.metrics.max_skewness<=before.metrics.max_skewness+1.e-10,
            "partial donor merge damaged the opposite boundary");
    require(!stats.joined_columns && !stats.core_cancellations && m.cells.size()==5 &&
            m.polygon_stacks.begin()->second.caps.size()==3,"accepted a bad back face");
    return;
  }
  require(stats.joined_columns==1 && stats.core_cancellations==2 && m.cells.size()==3 &&
          m.polygon_layer_cells.size()==2 && m.polygon_stacks.size()==1 &&
          m.polygon_stacks.begin()->second.caps.size()==1 && m.points.size()==p.size(),
          "three donors did not become one shared pentagon");
  require(after.pass && !after.topology.orientation_errors && !after.topology.non_closed_cells &&
          std::abs(after.metrics.total_volume/before.metrics.total_volume-1)<1e-12,
          "joint cavity lost volume or broke the shell");
  for (int i=0;i<int(p.size());++i) require(norm(p[i]-m.points[i])==0,"joint repair moved a wall point");
}

void test_oblique_pair() {
  auto m=from_cells({{0,0,0},{1,0,0},{0,1,0},{.88,.06,.04},{.06,.88,-.04}},
                    {{"tet",{0,1,2,3},{}},{"tet",{0,2,1,4},{}}});
  auto before=check_mesh(m);GradingStats stats;
  improve_joint_core(m,5,stats);
  require(m.cells.size()==2 && !stats.angular_moves,"budget or pinned points violated");
  improve_joint_core(m,6,stats);
  auto after=check_mesh(m);
  require(stats.core_cancellations==1 && m.cells.size()==1 && m.faces.size()==6 &&
          m.patches.front().start==0 && !after.topology.orientation_errors &&
          std::abs(after.metrics.total_volume/before.metrics.total_volume-1)<1e-12,
          "oblique core union lost its boundary");
}

void test_tet_grading() {
  std::vector<Vec3> p={{0,0,0},{1,0,0},{0,1,0},{0,0,1},{.18,.22,.25}};
  auto m=from_cells(p,{{"tet",{4,1,2,3},{}},{"tet",{0,4,2,3},{}},
                       {"tet",{0,1,4,3},{}},{"tet",{0,1,2,4},{}}});
  GradingStats stats;
  auto d=fit_tetra_sites(m,.16,{.015,.02,.02,.015},stats);
  require(d.size()==p.size() && stats.slope==.16 && stats.trial_sites==1 && norm(d.back())>0,
          "missing graded tetrahedral trial site");
  for(int i=0;i<4;++i)require(norm(d[i])==0,"surface seed moved");
  auto det=[](const auto& x,const auto& v){return dot(x[v[1]]-x[v[0]],cross(x[v[2]]-x[v[0]],x[v[3]]-x[v[0]]));};
  p[4]+=d[4];
  for(const auto& t:m.cells)require(det(p,t.nodes)/det(m.points,t.nodes)>.72,"signed tet determinant lost");
  bool invalid=false;
  try { (void)fit_tetra_sites(m,-.1,{},stats); }catch(const std::invalid_argument&){invalid=true;}
  require(invalid,"negative local-h slope accepted");
}
// The same two adjacent tetrahedra may only merge if the real prism cap
// passes the face-weight test. A fictitious boundary would miss this case.
void test_prism_cap_weight() {
  // Asymmetric pair: vertex-mean z=0.36, volume-centroid z=0.373077.
  // At h=.0389 only the latter detects the low cap weight (.04955).
  for(double h:{.1,.0389,.032}) {
    const std::vector<Vec3> pts={{0,0,-h},{1,0,-h},{0,1,-h},{0,0,0},{1,0,0},{0,1,0},
                                 {0,0,1},{.9,.9,.8}};
    auto mesh=from_cells(pts,{{"tet",{3,4,5,6},{}},{"tet",{4,5,6,7},{}},{"prism",{0,1,2,3,4,5},{}}},
                         {{{0,1,2},"blade"}},{{"blade",{"wall","wall"}}});
    mesh.requested_layers=1;
    for(const auto& p:mesh.patches)if(p.name=="blade")mesh.layer_depths.emplace(p.start,1);
    const auto before=check_mesh(mesh);
    pack_layer_core(mesh,16,false);
    const auto after=check_mesh(mesh);
    require(after.pass && after.metrics.min_face_weight>=.05 &&
            std::abs(before.metrics.total_volume-after.metrics.total_volume)<1e-14 &&
            after.topology.cell_types.at("prism")==1 && mesh.layer_depths.size()==1,
            "packing changed volume, wall, or prism addressing");
    if(h>.05)require(mesh.cells.size()==2 && after.topology.cell_types.at("polyhedron")==1,
                     "safe pair did not join across the shared triangle");
    else require(mesh.cells.size()==3 && after.topology.cell_types.at("tet")==2,
                 "unsafe merge squeezed the real outer prism weight");
  }
}
void test_collar_exchange() {
  const std::vector<Vec3> pts={{0,0,0},{1,0,0},{0,1,0},{0,0,1},{0,0,-2}};
  auto m=from_cells(pts,{{"tet",{0,1,2,3},{}},{"tet",{0,2,1,4},{}}});
  const auto before=check_mesh(m);
  require(!balance_residuals(m,5) && m.points.size()==5,"violated the face budget");
  require(balance_residuals(m,6)==1 && m.points.size()==6,"missing collar repartition");
  const auto after=check_mesh(m);
  require(after.pass && !after.topology.orientation_errors && !after.topology.non_closed_cells &&
          after.topology.cell_types.at("polyhedron")==2 &&
          std::abs(before.metrics.total_volume-after.metrics.total_volume)<1e-14 &&
          after.metrics.min_cell_volume>before.metrics.min_cell_volume &&
          std::abs(m.points.back().z)>1.e-3,"exchange did not transfer volume or lost the exterior");
}
void test_feature_termination(const fs::path& path) {
  const auto model=load_geometry(path.parent_path()/"box.step","mm");
  auto recipe=parse_recipe(R"({"geometry":{"path":"box.step"},"algorithm":"polyhedral",
    "polyhedral":{"enabled":true,"strategy":"native","max_faces":32},
    "selections":[{"name":"base","selector":{"kind":"cad_face","face_id":1},"patch_type":"wall","bc_type":"wall"}],
    "boundary_layer":{"selection":"base","first_layer_height":0.1,"growth_ratio":1.2,"layers":3,
      "collision_mode":"stair","min_layers":2,"terminate_at_features":true}})");
  const auto box=model.bbox();
  const double span=std::min({box[3]-box[0],box[4]-box[1],box[5]-box[2]});
  recipe.sizing.global_size=span/8;
  recipe.boundary_layer->first_layer_height=span/100;
  auto r=generate_mesh(model,recipe,resolve_selections(model,recipe));
  const auto& m=r.mesh;
  const auto& stats=r.prisms.value();
  require(r.sweep_strategy=="freeform-graph" && r.agglomeration && r.agglomeration->merged_pairs>0 &&
          stats.transition_polyhedra>0 && stats.depth_histogram.contains(0) && stats.depth_histogram.contains(3),
          "feature trim must produce a rim and full prism stacks");
  Temp temp;write_polymesh(m,temp.path);
  auto read=read_polymesh(temp.path);build_cells(read);
  const auto report=check_mesh(read);
  const auto& wall=report.wall_layers.at(model.faces.front().name);
  require(!report.metrics.negative_volumes && !report.topology.winding_conflict_cells &&
          !report.topology.non_closed_cells && report.metrics.max_cell_openness<1e-10 &&
          wall.missing_faces.empty() && wall.terminated_facets>0 && wall.terminated_area_m2>0 &&
          wall.complete_area_m2<wall.area_m2 && wall.complete_columns>0 &&
          m.layer_depths==read.layer_depths && m.transition_cells==read.transition_cells,
          "zero-depth closure must stay distinct from coverage and missing layers");
  auto honey=recipe;
  honey.boundary_layer->honeycomb=true;
  auto resolved=resolve_selections(model,honey);
  auto surface=generate_surface_mesh(model,honey);
  auto preview=preview_layers(model,{model.faces.front().name},*honey.boundary_layer,&surface);
  auto dual=generate_mesh(model,honey,resolved);
  const auto& d=dual.mesh;
  require(dual.sweep_strategy=="freeform-dual" && dual.dual_seeds>0 &&
          dual.prisms->depth_histogram==preview.depth_histogram &&
          dual.prisms->wedge_count==preview.wedge_count,"dual preview or seeds lost");
  require(std::any_of(d.faces.begin(),d.faces.end(),[](const Face& f){return f.neighbour>=0 && f.nodes.size()>=5;}),
          "dual did not create polygonal interior faces");
  Temp dual_temp;write_polymesh(d,dual_temp.path);
  auto check=read_polymesh(dual_temp.path);build_cells(check);const auto q=check_mesh(check);
  const auto& graded=q.wall_layers.at(model.faces.front().name);
  require(q.pass && !q.topology.orientation_errors && !q.topology.non_closed_cells &&
          !q.topology.winding_conflict_cells && q.metrics.min_face_weight>=.05 &&
          std::abs(q.metrics.total_volume/report.metrics.total_volume-1)<1e-10 &&
          std::abs(graded.area_m2/wall.area_m2-1)<1e-10 && graded.complete_area_m2>wall.complete_area_m2 &&
          graded.missing_faces.empty() && graded.transition_samples==graded.complete_columns &&
          d.layer_depths==check.layer_depths && d.transition_cells==check.transition_cells,
          "dual core closure, layer coverage, prism interface, or addressing regression");
  honey.boundary_layer->polygon_walls=true;
  auto packed=generate_mesh(model,honey,resolved);
  Temp packed_temp;write_polymesh(packed.mesh,packed_temp.path);
  auto poly=read_polymesh(packed_temp.path);build_cells(poly);
  const auto metrics=check_mesh(poly);
  const auto& folded=metrics.wall_layers.at(model.faces.front().name);
  require(!poly.polygon_stacks.empty() && poly.polygon_stacks.size()==packed.prisms->polygon_columns &&
          poly.polygon_layer_cells.size()==poly.polygon_stacks.size()*poly.requested_layers &&
          poly.polygon_layer_cells==packed.mesh.polygon_layer_cells &&
          poly.layer_depths==packed.mesh.layer_depths && poly.transition_cells==packed.mesh.transition_cells &&
          metrics.pass && !metrics.topology.orientation_errors && !metrics.topology.winding_conflict_cells &&
          std::abs(metrics.metrics.total_volume/report.metrics.total_volume-1)<1e-10 &&
          std::abs(folded.complete_area_m2/graded.complete_area_m2-1)<1e-10 &&
          folded.missing_faces.empty() && folded.transition_samples<=graded.transition_samples,
          "packed columns lost coverage, caps or orientation");
  require(packed.grading && packed.grading->trial_sites>0 && packed.grading->dual_moves>0,
          "inactive tetrahedral or polygon grading");
  auto repro=poly;
  GradingStats extra;
  grade_dual(repro,{},true,extra);
  auto fixed=[&](int v){require(norm(repro.points[v]-poly.points[v])==0,"protected point moved");};
  for(const auto& f:poly.faces)if(f.neighbour<0)for(int v:f.nodes)fixed(v);
  for(int c=0;c<int(poly.cells.size());++c)if(poly.is_layer(c) || poly.transition_cells.contains(c))
    for(int v:poly.cells[c].nodes)fixed(v);
  auto after=check_mesh(repro);
  require(after.pass && !after.topology.orientation_errors && !after.metrics.negative_volumes &&
          std::abs(after.metrics.total_volume/metrics.metrics.total_volume-1)<1e-10 &&
          after.metrics.max_non_orthogonality<=metrics.metrics.max_non_orthogonality+1e-8 &&
          after.metrics.min_volume_ratio+1.e-9>=metrics.metrics.min_volume_ratio,
          "dual adjustment invalidated face, volume or incidence guard");
  int expected=folded.complete_columns,aligned=-1;
  for (const auto& [id,stack]:poly.polygon_stacks) {
    const auto sides=poly.faces[id].nodes.size();
    require(sides>=5 && stack.bases.front()==id,"polygon walls must be real loops");
    expected+=int(stack.caps.size())-1;
    if(stack.caps.size()==1) {
      aligned=stack.caps.front();
      auto& cap=poly.faces[aligned];
      int far=cap.owner==stack.cells.back()?cap.neighbour:cap.owner;
      require(cap.nodes.size()==sides && far>=0 && !poly.is_layer(far) &&
              poly.cells[far].type=="polyhedron", "fitted top lost its core neighbour");
    } else require(stack.caps.size()==sides || stack.caps.size()+2==sides,"invalid split disk");
  }
  require(folded.transition_samples==expected,"fitted column contact count mismatch");
  auto count=poly.faces.size();pack_wall_columns(poly);
  require(poly.faces.size()==count,"packed a wall twice");
  require(aligned>=0,"no fitted polygon contact on the flat test wall");
  // No polygonal roof fits a five-face budget. All attempts must roll
  // back, leaving the original core and every former cap contact intact.
  auto fallback=d;pack_wall_columns(fallback,5);
  const auto np=fallback.points.size(),nf=fallback.faces.size();
  require(rebuild_layer_caps(fallback,5)==0 && fallback.points.size()==np && fallback.faces.size()==nf,
          "rejected cap cavity changed addressing");
  // Deliberately triangulate one real fitted disk while keeping its one
  // core neighbour. Reconstruct it using only the incidence after readback.
  auto torn=poly;
  int offset=-1;
  for(auto& [i,stack]:torn.polygon_stacks)if(stack.caps.front()==aligned)offset=i-torn.patches.front().start;
  require(offset>=0,"missing fitted stack");
  const auto f=torn.faces[aligned];
  std::vector<Face> pieces;
  for(int k=2;k<int(f.nodes.size());++k)
    pieces.push_back({{f.nodes[0],f.nodes[k-1],f.nodes[k]},f.owner,f.neighbour});
  torn.faces.erase(torn.faces.begin()+aligned);
  torn.faces.insert(torn.faces.begin()+aligned,pieces.begin(),pieces.end());
  int delta=int(pieces.size())-1;
  for(auto& patch:torn.patches)patch.start+=delta;
  torn.layer_depths.clear();
  for(auto [i,d]:poly.layer_depths)torn.layer_depths[i+delta]=d;
  build_cells(torn);
  require(rebuild_layer_caps(torn,32)>0,"failed to refit a split disk");
  const auto& joined=torn.polygon_stacks.at(torn.patches.front().start+offset);
  require(joined.caps.size()==1 && torn.faces[joined.caps.front()].nodes.size()==f.nodes.size(),
          "common polygon lost after readdressing");
  for(int i=0;i<int(poly.points.size());++i)require(norm(poly.points[i]-torn.points[i])==0,"refit moved old point");
  const auto restored=check_mesh(torn);
  require(restored.pass && !restored.topology.orientation_errors && !restored.topology.non_closed_cells &&
          std::abs(restored.metrics.total_volume/metrics.metrics.total_volume-1)<1e-10,"cap refit lost volume");
  const auto without_roofs=check_mesh(fallback);
  require(!fallback.polygon_stacks.empty() && without_roofs.pass &&
          without_roofs.wall_layers.at(model.faces.front().name).transition_samples==graded.transition_samples &&
          std::abs(without_roofs.metrics.total_volume/q.metrics.total_volume-1)<1e-10,
          "failed fit left points or holes in the fallback core");
  {
    auto& loop=poly.faces[aligned].nodes; std::swap(loop[1],loop[2]);
    bool caught=false;
    try {build_cells(poly);} catch(const std::runtime_error&){caught=true;}
    require(caught,"a scrambled cap should not match the side perimeter");
  }
  bool refused=false;
  try {parse_recipe(R"({"geometry":{"path":"box.step"},"boundary_layer":{"selection":"base","honeycomb":true}})");}
  catch(const std::invalid_argument&){refused=true;}
  require(refused,"honeycomb without a pinned stair front was accepted");
  for (auto& [face,n]:read.layer_depths) if (n==0) {n=1;break;}
  require(!check_mesh(read).wall_layers.at(model.faces.front().name).missing_faces.empty(),"false positive stack plan");
}
void run(const fs::path& path) {
  auto recipe=load_recipe(path);
  const auto model=load_geometry(path.parent_path()/recipe.geometry->path,recipe.units);
  const auto groups=resolve_selections(model,recipe);
  std::set<std::string> walls;
  for (auto id:groups.at("walls")) walls.insert(model.face_by_id(id)->name);
  require(walls.size()==2,"missing B-spline boundaries");
  auto surface=generate_surface_mesh(model,recipe);
  auto cfg=*recipe.boundary_layer;
  auto preview=[&]{return preview_layers(model,walls,cfg,&surface);};
  auto blocked=[&]{
    try {preview();} catch (const LayerCollision& e) {
      return std::set<std::string>(e.walls.begin(),e.walls.end())==walls;
    }
    return false;
  };
  cfg.collision_mode="strict";require(blocked(),"strict mode did not locate opposed walls");
  cfg.collision_mode="compress";require(blocked(),"impossible six-layer compression accepted");
  cfg.first_layer_height=.045;
  const auto squeezed=preview();
  require(squeezed.compressed && !squeezed.reduced_columns && !squeezed.transition_tets && !squeezed.transition_pyramids,
          "compression changed the requested number of layers");
  cfg.first_layer_height=.02;cfg.collision_mode="strict";
  require(!preview().compressed,"clear wall should be unchanged");
  cfg=*recipe.boundary_layer;cfg.min_layers=5;require(blocked(),"minimum layer count ignored");
  cfg=*recipe.boundary_layer;cfg.gap_factor=5;require(blocked(),"gap factor ignored");
  cfg=*recipe.boundary_layer;
  auto plan=preview();
  require(plan.freeform && plan.compressed && plan.reduced_columns>0 && plan.reduced_columns<plan.columns &&
          plan.transition_pyramids && plan.transition_tets && plan.depth_histogram.begin()->first==cfg.min_layers &&
          plan.depth_histogram.rbegin()->first==cfg.layers,"expected variable counts and both transitions");
  for (std::size_t i=0;i<surface.triangles.size();i+=3) std::swap(surface.triangles[i].nodes[0],surface.triangles[i].nodes[2]);
  require(preview().depth_histogram==plan.depth_histogram,"input triangle winding changed budget");
  surface.triangles.pop_back(); bool open=false;
  try {preview();} catch(const std::invalid_argument&) {open=true;}
  require(open,"open input accepted");
  auto result=generate_mesh(model,recipe,groups);
  const auto& s=result.prisms.value();auto& mesh=result.mesh;
  require(s.depth_histogram==plan.depth_histogram && s.columns==mesh.layer_depths.size(),"preview/generation mismatch");
  const auto q=check_mesh(mesh,{},cfg.layers,s.walls);
  require(q.pass && q.status=="ok" && !q.topology.orientation_errors && !q.topology.non_closed_cells &&
          !q.metrics.negative_volumes && q.topology.disconnected_regions==1 && !q.topology.duplicate_points &&
          !q.topology.boundary_edges && q.topology.cell_types.at("polyhedron")>0 && q.wall_layers.size()==2 &&
          q.cell_quality.at("prism").min>.2 && q.cell_quality.at("pyramid").min>.2,"mesh quality or connectivity regression");
  require(std::abs(q.metrics.total_volume/(model.solids[0].volume*std::pow(model.length_unit,3))-1)<.001,"CAD volume error");
  for (const auto& [name,w]:q.wall_layers)
    require(w.variable && w.missing_faces.empty() && w.planned_columns==w.columns && w.planned_area_m2==w.area_m2 &&
            w.complete_area_m2<w.area_m2 && w.reduced_columns>0 && w.transition_samples==w.columns,"coverage mismatch");
  std::map<std::pair<int,int>,int> depths;
  std::set<int> prisms,transitions;
  std::size_t pyramids=0,tets=0;
  for (auto [base,n]:mesh.layer_depths) {
    const auto& nodes=mesh.faces[base].nodes;
    for (int k=0;k<3;++k) {
      auto [it,fresh]=depths.emplace(std::minmax(nodes[k],nodes[(k+1)%3]),n);
      require(fresh || std::abs(it->second-n)<=1,"adjacent stacks skip a layer");
    }
    int cap=base,c=mesh.faces[base].owner;
    for (int k=0;k<n;++k) {
      require(c>=0 && mesh.cells[c].type=="prism" && prisms.insert(c).second,"missing or branched column");
      const auto& ids=mesh.cells[c].nodes;
      if (!k) for (int j=0;j<3;++j)
        require(std::abs(norm(mesh.points[ids[j]]-mesh.points[ids[j+3]])-*cfg.first_layer_height*model.length_unit)<1e-12,
                "first edge was compressed");
      int top=-1;
      for (int f:mesh.cell_faces[c]) if (f!=cap && mesh.faces[f].nodes.size()==3) top=f;
      require(top>=0,"no opposite cap");cap=top;
      const auto& f=mesh.faces[cap];c=f.owner==c?f.neighbour:f.owner;
    }
    require(c>=0 && mesh.cells[c].type!="prism","open or unexpected layer");
    if (mesh.transition_cells.contains(c)) {
      require(transitions.insert(c).second,"duplicate transition cap");
      pyramids+=mesh.cells[c].type=="pyramid";tets+=mesh.cells[c].type=="tet";
    }
  }
  require(prisms.size()==s.count() && transitions==mesh.transition_cells && pyramids==s.transition_pyramids &&
          tets==s.transition_tets,"transition registry mismatch");
  Temp temp;write_polymesh(mesh,temp.path);
  auto reread=read_polymesh(temp.path);build_cells(reread);
  require(reread.layer_depths==mesh.layer_depths && reread.transition_cells==mesh.transition_cells &&
          check_mesh(reread).status=="ok","plan readback");
  auto& n=reread.layer_depths.begin()->second;n=n==cfg.layers?n-1:n+1;
  require(!check_mesh(reread).pass,"stack mismatch hidden by local plan");
  std::ofstream(temp.path/"meshflowLayers",std::ios::app)<<"invalid\n";
  bool rejected=false;try {read_polymesh(temp.path);} catch(const std::exception&){rejected=true;}
  require(rejected,"corrupt plan accepted");
  std::cout<<s.columns<<" stacks, "<<prisms.size()<<" wedges, "<<pyramids<<" pyramids, "<<tets<<" transition tetrahedra verified\n";
}
}
int main(int argc,char** argv) {
  try {require(argc==2,"expected STEP recipe");test_tet_grading();test_clipped_pair();test_joint_caps(true);test_joint_caps(false);test_oblique_pair();test_prism_cap_weight();test_collar_exchange();run(argv[1]);test_feature_termination(argv[1]);}
  catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
