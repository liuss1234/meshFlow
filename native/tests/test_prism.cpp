#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>

#include "meshflow/checks.hpp"
#include "meshflow/meshing.hpp"

namespace {
using namespace meshflow;
void require(bool ok, const char* why) {
  if (!ok) throw std::runtime_error(why);
}
void close_to(double value, double expected) {
  require(std::abs(value-expected)<1e-10*std::abs(expected)+1e-18,"unexpected geometry or units");
}

PolyMesh rotated_box() {
  std::vector<Vec3> points{{0,0,0},{1,0,0},{1,1,0},{0,1,0},{0,0,1},{1,0,1},{1,1,1},{0,1,1}};
  for (auto& p : points) p={.6*p.x+.8*p.z+2, p.y-3, -.8*p.x+.6*p.z+4};
  const Cell hex{"hex",{0,1,2,3,4,5,6,7},{}};
  std::map<std::vector<int>,std::string> lookup;
  std::map<std::string,std::pair<std::string,std::string>> types;
  int i=0;
  for (auto face : cell_local_faces(hex)) {
    const auto name=std::to_string(i++);
    std::sort(face.begin(),face.end()); lookup[face]=name;
    types[name]={"wall","wall"};
  }
  return from_cells(points,{hex},lookup,types);
}

// Traverse every column independently from each boundary triangle. A single
// shared face, not proximity, must connect it to the next prism and the core.
void verify(const PolyMesh& mesh, const PrismStats& stats, double volume) {
  std::set<int> visited;
  std::size_t columns=0;
  for (const auto& patch : mesh.patches) {
    if (std::find(stats.walls.begin(),stats.walls.end(),patch.name)==stats.walls.end()) continue;
    require(patch.type=="wall","wrong wall label");
    for (int face=patch.start; face<patch.start+patch.count; ++face) {
      ++columns;
      const auto wall=face_geometry(mesh.points,mesh.faces[face].nodes);
      int cell=mesh.faces[face].owner, cap=face;
      double depth=0;
      for (double dh : stats.heights_m) {
        require(cell>=0 && mesh.cells[cell].type=="prism" && visited.insert(cell).second,"missing or repeated prism");
        require(mesh.cells[cell].nodes.size()==6 && mesh.cell_faces[cell].size()==5,"not a wedge");
        int other=-1;
        for (int f : mesh.cell_faces[cell]) if (f!=cap && mesh.faces[f].nodes.size()==3) other=f;
        require(other>=0,"missing upper triangle");
        depth+=dh;
        const auto& top=mesh.faces[other];
        for (int n : top.nodes) close_to(dot(wall.centroid-mesh.points[n],wall.normal),depth);
        cap=other; cell=top.owner==cell ? top.neighbour : top.owner;
      }
      require(cell>=0 && mesh.cells[cell].type!="prism","open or incomplete layer/core interface");
    }
  }
  require(columns==stats.columns && visited.size()==stats.count(),"wrong column count");
  const auto report=check_mesh(mesh);
  require(report.metrics.negative_volumes==0 && report.topology.orientation_errors==0 &&
          report.topology.non_closed_cells==0 && report.topology.duplicate_points==0 &&
          report.topology.disconnected_regions==1 && report.topology.boundary_edges==0 &&
          report.topology.degenerate_faces==0,"invalid mesh topology");
  close_to(report.metrics.total_volume,volume);
}

void test_gap() {
  auto slit=[] { auto m=rotated_box(); for (auto& p:m.points) p=p*.001; return m; };
  BoundaryLayer cfg{"walls",.04,5,1.25,{}};
  auto m=slit(); auto stats=insert_prisms(m,{"0","1"},cfg,.001);
  close_to(stats.gap_m,.001); close_to(stats.remaining_gap_m,.0003434375);
  require(!stats.compressed && stats.fronts==2,"unnecessary compression");
  verify(m,stats,1e-9);
  const auto wrong=check_mesh(m,{},6,stats.walls);
  require(!wrong.pass && wrong.wall_layers.at("0").complete_area_m2==0 &&
          !wrong.wall_layers.at("0").missing_faces.empty(),"missing layer not located");
  m=slit(); cfg.layers=7; bool caught=false;
  try { insert_prisms(m,{"0","1"},cfg,.001); }
  catch(const LayerCollision& e) { caught=std::set<std::string>(e.walls.begin(),e.walls.end())==std::set<std::string>{"0","1"}; }
  require(caught && m.cells.size()==1,"strict gap preflight must identify both walls");
  cfg.collision_mode="compress";
  stats=insert_prisms(m,{"0","1"},cfg,.001);
  require(stats.compressed && stats.actual_growth>=1 && stats.actual_growth<1.25,"growth reduction missing");
  close_to(stats.heights_m.front(),.00004); close_to(stats.remaining_gap_m,.0002);
  close_to(stats.requested_thickness_m,.000602939453125);
  verify(m,stats,1e-9);
  m=slit(); cfg.layers=14;
  try { insert_prisms(m,{"0","1"},cfg,.001); } catch(const LayerCollision&) { return; }
  throw std::runtime_error("compression silently sacrificed first height");
}

void test_spacing() {
  auto box=rotated_box();
  BoundaryLayer config{"walls",std::nullopt,3,2.,175.};
  auto stats=insert_prisms(box,{"0"},config,.001);
  require(stats.columns==4 && stats.count()==12,"wrong number of prisms on one square");
  close_to(stats.heights_m[0],.025); close_to(stats.heights_m[2],.1);
  verify(box,stats,1.);
  auto closed=rotated_box();
  config.growth_ratio=1.;
  stats=insert_prisms(closed,{"0","1","2","3","4","5"},config,.001);
  close_to(stats.heights_m[1],.175/3);
  require(stats.count()==72,"six-wall prism count");
  verify(closed,stats,1.);
  auto invalid=rotated_box();
  auto reject=[&](BoundaryLayer cfg) {
    try { insert_prisms(invalid,{"0","1"},cfg,1.); }
    catch (const std::invalid_argument&) {
      require(invalid.cells.size()==1 && invalid.points.size()==8,"failed operation modified input"); return;
    }
    throw std::runtime_error("accepted invalid layers");
  };
  reject({"walls",.25,2,1.,{}}); // touching fronts
  reject({"walls",.1,0,1.,{}});
  reject({"walls",.1,1,.9,{}});
  reject({"walls",.1,1,1.,.1});
  reject({"walls",std::nullopt,2,1.,{}});
  invalid.patches[0].type="patch";
  reject({"walls",.1,1,1.,{}});
}

void test_plate(const std::filesystem::path& path) {
  auto recipe=load_recipe(path);
  auto model=load_geometry(path.parent_path()/recipe.geometry->path,recipe.units);
  const auto groups=resolve_selections(model,recipe);
  auto& cfg=*recipe.boundary_layer;
  cfg.collision_mode="strict";
  bool rejected=false;
  try {generate_mesh(model,recipe,groups);} catch(const LayerCollision& e){rejected=e.walls.size()==2;}
  require(rejected,"7-layer STEP plate preflight");
  for (int n:{5,7}) {
    cfg.layers=n; cfg.collision_mode=n==5?"strict":"compress";
    const auto m=generate_mesh(model,recipe,groups);
    require(m.sweep_strategy=="plate-sweep" && m.prisms && m.prisms->compressed==(n==7),"plate strategy");
    close_to(m.prisms->heights_m.front(),.00004);
    close_to(m.prisms->remaining_gap_m,n==5?.0003434375:.0002);
    verify(m.mesh,*m.prisms,1.2e-8);
    const auto q=check_mesh(m.mesh,{},n,m.prisms->walls);
    require(q.pass && q.metrics.max_non_orthogonality<65 && q.wall_layers.size()==2,"squeezed plate core");
  }
}

void test_channel(const std::filesystem::path& path) {
  auto recipe=load_recipe(path);
  auto model=load_geometry(path.parent_path()/recipe.geometry->path,recipe.units);
  const auto groups=resolve_selections(model,recipe);
  const auto result=generate_mesh(model,recipe,groups);
  require(result.boundary_layer && result.prisms && result.dual_input_cells,"hybrid request ignored");
  const auto& stats=*result.prisms;
  require(stats.columns==2346,"square-channel reference changed");
  require(stats.walls.size()==4 && stats.heights_m.size()==5,"wrong wall coverage");
  close_to(stats.thickness_m,.001041824);
  verify(result.mesh,stats,1e-6);
  const auto report=check_mesh(result.mesh);
  require(report.pass && report.topology.cell_types.at("polyhedron")>0,"poor hybrid mesh");
  require(result.mesh.patches[0].bc=="inflow" && result.mesh.patches[1].bc=="outflow","inlet/outlet lost");
  for (const auto& patch : result.mesh.patches) {
    double area=0;
    for (int f=patch.start; f<patch.start+patch.count; ++f)
      area+=face_geometry(result.mesh.points,result.mesh.faces[f].nodes).area;
    close_to(area,1e-4);
  }
  Criteria criteria;
  criteria.non_orthogonal_warn=55;
  const auto warning=check_mesh(result.mesh,criteria);
  const auto it=std::find_if(warning.violations.begin(),warning.violations.end(),
                              [](const auto& v){return v.check=="non_orthogonality";});
  require(it!=warning.violations.end() && it->count>0 && warning.metrics.non_orthogonality_faces_over_limit==0,
          "warning and failure counts must use separate thresholds");
  recipe.algorithm="netgen"; recipe.polyhedral.enabled=false;
  recipe.boundary_layer->layers=2;
  const auto tet=generate_mesh(model,recipe,groups);
  require(tet.prisms && !tet.dual_input_cells && tet.mesh.cells.front().type=="tet","tetrahedral core lost");
  verify(tet.mesh,*tet.prisms,1e-6);
}
}  // namespace

int main(int argc, char** argv) {
  try {
    require(argc==2,"expected channel recipe path");
    test_gap(); test_spacing(); test_channel(argv[1]);
    test_plate(std::filesystem::path(argv[1]).parent_path()/"slit.recipe.json");
    std::cout << "prism layers: thickness, sharing, volume and topology passed\n";
  } catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
