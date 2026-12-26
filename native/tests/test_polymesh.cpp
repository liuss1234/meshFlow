#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <string>
#include <vector>

#include "meshflow/mesh.hpp"
#include "meshflow/polymesh.hpp"
#include "meshflow/polyhedral.hpp"
#include "../src/fv_site.hpp"
#include "../src/fv_contacts.hpp"
#include <numeric>
#include "../src/boundary_ring.hpp"
#include <numbers>

namespace {

int failures = 0;

void expect(bool condition, const std::string& message) {
  if (!condition) {
    std::cerr << "FAIL: " << message << '\n';
    ++failures;
  }
}

meshflow::PolyMesh make_cube(bool inverted) {
  meshflow::PolyMesh mesh;
  mesh.points = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0},
                 {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}};
  const std::vector<std::vector<int>> nodes = {
      {0, 4, 7, 3}, {1, 2, 6, 5}, {0, 1, 5, 4},
      {3, 7, 6, 2}, {0, 3, 2, 1}, {4, 5, 6, 7},
  };
  std::vector<int> cell_faces;
  for (std::size_t index = 0; index < nodes.size(); ++index) {
    meshflow::Face face;
    face.nodes = nodes[index];
    if (inverted) {
      face.nodes.assign(nodes[index].rbegin(), nodes[index].rend());
    }
    face.owner = 0;
    mesh.faces.push_back(face);
    cell_faces.push_back(static_cast<int>(index));
  }
  mesh.cells.push_back({"hex", {0, 1, 2, 3, 4, 5, 6, 7}, {}});
  mesh.cell_faces.push_back(cell_faces);
  mesh.patches.push_back({"walls", "wall", "wall", 0, static_cast<int>(mesh.faces.size())});
  return mesh;
}

void test_site_rollback() {
  using namespace meshflow;
  auto m=vertex_dual(from_cells({{1,1,1},{1,-1,-1},{-1,1,-1},{-1,-1,1}},{{"tet",{0,1,2,3},{}}}));
  fv::Stencil st(m);
  int centre=-1;
  for (int v=0;v<int(m.points.size());++v) if (norm(m.points[v])<1.e-12) centre=v;
  expect(centre>=0,"regular tet has a free interior dual centre");
  if (centre<0) return;
  std::vector<int> faces;
  for (int i=0;i<int(m.faces.size());++i) {
    const auto& loop=m.faces[i].nodes;
    if (std::find(loop.begin(),loop.end(),centre)!=loop.end()) faces.push_back(i);
  }
  const auto original=st;
  const auto point=m.points[centre];
  fv::SiteTrial site(m,st,centre,faces);
  expect(site.propose({3.,3.,3.},{})!=nullptr,"a collapsed or inverted star is vetoed");
  expect(norm(m.points[centre]-point)==0 && st.volumes==original.volumes,"rollback restores point and volumes");
  for (int c:site.cells) expect(norm(st.centres[c]-original.centres[c])==0,"restored cell moment");
  for (int i:faces) expect(norm(st.faces[i].centroid-original.faces[i].centroid)==0 &&
      st.faces[i].area==original.faces[i].area,"restored support planes");
  expect(site.propose({.01,.01,.01},{})==nullptr,"valid alternative accepted after rejected trial");
  const fv::Stencil fresh(m);
  expect(fresh.volumes==st.volumes,"accepted cached moments match full rebuild");
  fv::SiteTrial wall(m,st,m.faces.back().nodes.front(),{int(m.faces.size())-1});
  expect(wall.propose({0.,0.,0.},{})!=nullptr,"wall site is immutable");
}

void test_frozen_cap_contact() {
  using namespace meshflow;
  // A regular core tetrahedron, its three reflected neighbours and one
  // thin prism. All four parent vertices occur on boundary faces.
  auto fixture=[](double thickness) {
    const double r=1./std::sqrt(3.), h=std::sqrt(8./3.);
    std::vector<Vec3> p{{-1,-r,0},{1,-r,0},{0,2*r,0},{0,0,h}};
    std::vector<Cell> cells{{"tet",{0,1,2,3},{}}};
    for (int i=0;i<3;++i) {
      const int a=(i+1)%3, b=(i+2)%3;
      p.push_back((p[a]+p[b]+p[3])*(2./3.)-p[i]);
      cells.push_back({"tet",{a,b,3,4+i},{}});
    }
    for (int i=0;i<3;++i) p.push_back(p[i]-Vec3{0,0,thickness*h});
    cells.push_back({"prism",{7,8,9,0,1,2},{}});
    auto mesh=from_cells(p,cells,{{{7,8,9},"base"}},{{"base",{"wall","wall"}}});
    mesh.requested_layers=1;
    for (auto& patch:mesh.patches) if (patch.name=="base") mesh.layer_depths.emplace(patch.start,1);
    return mesh;
  };
  for (double thickness:{.02,.00001}) {
    auto m=fixture(thickness);
    const auto initial=m;
    const fv::Stencil s(m);
    const int first=m.layer_depths.begin()->first;
    expect(s.contact(m,0).weight<.05,"weak fixed cap in test");
    FvGuardStats stats;
    std::vector<Vec3> offsets(m.points.size());
    fv::place_contacts(m,stats,offsets);
    const fv::Stencil t(m);
    const auto sum=[](const auto& x){return std::accumulate(x.begin(),x.end(),0.);};
    expect(std::abs(sum(s.volumes)-sum(t.volumes))<1.e-12,"star conserves volume");
    expect(m.points.size()==offsets.size(),"offset field follows Steiner site");
    for (int i=0;i<int(initial.points.size());++i)
      expect(norm(m.points[i]-initial.points[i])==0,"boundary/column vertices fixed");
    if (thickness<.001) {
      expect(!stats.star_splits && stats.unplaced_contacts==1,"unattainable support is reported");
      expect(m.faces.size()==initial.faces.size() && m.points.size()==initial.points.size() &&
             m.layer_depths==initial.layer_depths && t.volumes==s.volumes,"rejected star leaves no edits");
    } else {
      expect(stats.star_splits==1 && !stats.unplaced_contacts && m.cells.size()==8,"one feasible star");
      expect(m.layer_depths.contains(first+6) && m.faces[first+6].nodes==initial.faces[first].nodes,
             "layer addressing follows extra internal faces");
      expect(m.is_layer(4) && t.volumes[4]==s.volumes[4],"first height and prism preserved");
      for (int i=0;i<int(m.faces.size());++i) {
        auto x=t.contact(m,i);
        expect(x.valid() && x.weight>=.05 && x.skew<=4,"all star supports and backside weights checked");
      }
      order_internal_faces(m);
      build_cells(m);
      expect(m.is_layer(4) && m.cells.size()==8,"ordered star and layer remain readable");
    }
  }
}

void test_protected_corner() {
  using namespace meshflow;
  // Five unequal tetrahedra around a 270-degree re-entrant edge. The
  // unsplit dual centre lies on the wrong side of a boundary plane.
  std::vector<Vec3> points{{0,0,-.6},{0,0,.6}};
  std::vector<Cell> cells;
  for (int i=0;i<=5;++i) {
    const double x=i*1.5*std::numbers::pi/5,r=i<3?.4:1.;
    points.push_back({r*std::cos(x),r*std::sin(x),0});
    if (i) cells.push_back({"tet",{0,1,i+1,i+2},{}});
  }
  points.push_back({2,2,2}); // unused CAD point
  const auto primal=from_cells(points,cells);
  auto quality=[](const PolyMesh& m) {
    const fv::Stencil q(m);
    double vol=0,max_skew=0;
    for (double v:q.volumes) {expect(v>0,"positive finite-volume cells");vol+=v;}
    for (int i=0;i<int(m.faces.size());++i) max_skew=std::max(max_skew,q.skew(m,i));
    return std::pair{vol,max_skew};
  };
  expect(!std::isfinite(quality(vertex_dual(primal)).second),"initial unsupported corner detected");
  std::size_t blocked=0;
  auto mesh=guarded_dual(primal,blocked);
  expect(blocked>0 && blocked<points.size()-1,"local guard, not a full fallback");
  order_internal_faces(mesh);
  const auto [vol,skew]=quality(mesh);
  expect(std::abs(quality(primal).first-vol)<1e-12 && skew<4,"corner repaired with volume preserved");
  expect(mesh.patches.size()==1 && mesh.patches[0].name==primal.patches[0].name,"boundary retained");
  const auto simple=from_cells(points,{cells.front()});
  const auto ordinary=guarded_dual(simple,blocked);
  expect(blocked==0 && ordinary.cells.size()==4,"clean star unchanged");
}

void test_face_order() {
  meshflow::PolyMesh m;
  m.faces={{{1,2,3},1,2},{{3,4,5},0,2},{{5,6,7},0,1},{{7,8,9},0,2},{{9,1,2},0,-1}};
  m.cell_faces={{1,2,3,4},{0,2},{0,1,3}};
  m.polygon_stacks[4]={{0,1},{4,2},{0,3}};
  m.layer_depths[4]=2;
  m.patches={{"wall","wall","wall",4,1}};
  for (int repeat=0;repeat<2;++repeat) {
    meshflow::order_internal_faces(m);
    expect(m.faces[0].nodes[0]==5 && m.faces[1].nodes[0]==3 && m.faces[2].nodes[0]==7 &&
           m.faces[3].nodes[0]==1,"stable owner/neighbour order");
    expect(m.cell_faces[1]==std::vector<int>{3,0} && m.cell_faces[0]==std::vector<int>{1,0,2,4},"incident face ids");
    expect(m.polygon_stacks.at(4).bases==std::vector<int>{4,0} &&
           m.polygon_stacks.at(4).caps==std::vector<int>{3,2},"stack contacts remapped");
    expect(m.patches[0].start==4 && m.layer_depths.at(4)==2 && m.faces[4].nodes[0]==9,"wall ids unchanged");
  }
  m.faces[0].owner=2;
  bool rejected=false;
  try { meshflow::order_internal_faces(m); } catch (const std::invalid_argument&) { rejected=true; }
  expect(rejected,"inverted owner rejected");
}

void test_roundtrip() {
  const std::filesystem::path directory =
      std::filesystem::temp_directory_path() / "meshflow_native_roundtrip";
  std::filesystem::remove_all(directory);

  meshflow::write_polymesh(make_cube(false), directory);
  const meshflow::PolyMesh loaded = meshflow::read_polymesh(directory);

  expect(loaded.points.size() == 8, "point count roundtrip");
  expect(loaded.faces.size() == 6, "face count roundtrip");
  expect(loaded.faces[0].nodes == std::vector<int>({0, 4, 7, 3}), "face nodes roundtrip");
  expect(loaded.faces[0].owner == 0, "face owner roundtrip");
  expect(loaded.faces[0].neighbour == -1, "face neighbour roundtrip");
  expect(loaded.patches.size() == 1, "patch count roundtrip");
  expect(loaded.patches[0].bc == "wall", "physical type roundtrip");
  expect(loaded.patches[0].name == "walls", "patch name roundtrip");
  expect(loaded.patches[0].count == 6, "patch face count roundtrip");

  const double volume = meshflow::signed_cell_volume(loaded.points, loaded.faces, {0, 1, 2, 3, 4, 5});
  expect(std::abs(volume - 1.0) < 1e-12, "volume preserved after roundtrip");

  std::filesystem::remove_all(directory);
}

}  // namespace

int main() {
  {
    using namespace meshflow;
    std::vector<Vec3> p{{0,1,0},{2,1,0},{2,1,2},{0,1,2},{1,1,.3},{1,1,0}};
    expect(crossed_planar_ring(p,{0,2,1,3},{}),"cancelled-area crossing");
    expect(crossed_planar_ring(p,{0,2,3,1,4},{0,1,0}),"crossing oblique edges");
    expect(crossed_planar_ring(p,{0,1,2,5,3},{0,-1,0}),"self-contact");
    expect(!crossed_planar_ring(p,{0,5,1,2,4,3},{0,-1,0}),"valid nonconvex cap with split edge");
    p[1].y+=.01;
    expect(!crossed_planar_ring(p,{0,2,1,3},{0,1,0}),"noncoplanar edges do not cross");
  }
  test_site_rollback();
  test_frozen_cap_contact();
  test_protected_corner();
  test_face_order();
  test_roundtrip();
  if (failures != 0) {
    std::cerr << failures << " check(s) failed\n";
    return EXIT_FAILURE;
  }
  std::cout << "polymesh checks passed\n";
  return EXIT_SUCCESS;
}
