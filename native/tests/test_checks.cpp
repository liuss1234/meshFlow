#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#include "meshflow/checks.hpp"
#include "../src/fv_stencil.hpp"
#include "meshflow/polyhedral.hpp"
#include "meshflow/polymesh.hpp"
#include "meshflow/surface_check.hpp"

namespace {

int failures = 0;

void expect(bool condition, const std::string& message) {
  if (!condition) {
    std::cerr << "FAIL: " << message << '\n';
    ++failures;
  }
}

template <typename Callable>
void expect_throws(Callable&& callable, const std::string& needle, const std::string& label) {
  try {
    callable();
    std::cerr << "FAIL: " << label << " (no exception)\n";
    ++failures;
  } catch (const std::exception& error) {
    if (std::string(error.what()).find(needle) == std::string::npos) {
      std::cerr << "FAIL: " << label << " (unexpected message: " << error.what() << ")\n";
      ++failures;
    }
  }
}

meshflow::PolyMesh unit_cube(bool inverted) {
  std::vector<meshflow::Vec3> points = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0},
                                        {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}};
  std::vector<meshflow::Cell> cells;
  meshflow::Cell cell;
  cell.type = "hex";
  cell.nodes = {0, 1, 2, 3, 4, 5, 6, 7};
  cells.push_back(cell);

  const std::vector<std::vector<int>> outward = {
      {0, 3, 2, 1}, {4, 5, 6, 7}, {0, 1, 5, 4},
      {1, 2, 6, 5}, {2, 3, 7, 6}, {3, 0, 4, 7},
  };
  meshflow::PolyMesh mesh;
  mesh.points = points;
  mesh.cells = cells;
  for (std::size_t index = 0; index < outward.size(); ++index) {
    meshflow::Face face;
    face.nodes = inverted ? std::vector<int>(outward[index].rbegin(), outward[index].rend())
                          : outward[index];
    face.owner = 0;
    mesh.faces.push_back(face);
  }
  mesh.cell_faces.push_back({0, 1, 2, 3, 4, 5});
  mesh.patches.push_back({"walls", "wall", "wall", 0, 6});
  return mesh;
}

void test_fv_contact() {
  using namespace meshflow;
  auto m=unit_cube(false);
  // The larger bottom edge pulls the area centre away from the vertex mean.
  m.points[2].x=.5;
  const auto& loop=m.faces.front().nodes;
  const auto g=fv::geometry(m,loop);
  expect(std::abs(g.centroid.y-4./9.)<1.e-13,"signed area centroid on a trapezoid");
  Vec3 right{0,0,-19};
  const auto good=fv::measure(m,loop,g,{0,0,1},&right);
  expect(good.valid() && std::abs(good.weight-.05)<1.e-14,"1:19 is the weight limit");
  const auto invalid=fv::measure(m,loop,g,{0,0,-1},&right);
  expect(!invalid.valid() && invalid.weight<0 && invalid.cosine>0,
         "positive centre separation cannot hide negative support");
  // Vertex mean passes at this height, true signed volume moment does not.
  const double h=.0389;
  auto pair=from_cells({{0,0,-h},{1,0,-h},{0,1,-h},{0,0,0},{1,0,0},{0,1,0},{0,0,1},{.9,.9,.8}},
    {{"polyhedron",{3,4,5,6,7},{{3,4,5},{3,4,6},{3,5,6},{4,5,7},{4,6,7},{5,6,7}}},
     {"prism",{0,1,2,3,4,5},{}}});
  const auto q=check_mesh(pair);
  const auto x=fv::Stencil(pair).contact(pair,0);
  expect(x.valid() && x.weight<.05 && q.metrics.low_weight_faces==1 && !q.pass &&
         std::abs(q.metrics.min_face_weight-x.weight)<1.e-14,"one FV weight in proposal and final QA");
}

void test_winding() {
  using namespace meshflow;
  // The vertex mean is outside this L-shaped shell. Both reentrant panels
  // were reversed by a centre-based orientation heuristic.
  std::vector<Vec3> p;
  for (double z:{0.,1.}) for (auto xy:std::vector<Vec3>{{0,0,0},{4,0,0},{4,1,0},{1,1,0},{1,4,0},{0,4,0}})
    p.push_back({xy.x+10000,xy.y+20000,z+50000});
  Cell c{"polyhedron",{0,1,2,3,4,5,6,7,8,9,10,11},{{0,1,2,3,4,5},{6,7,8,9,10,11}}};
  for (int i=0;i<6;++i) {
    int j=(i+1)%6;
    auto& loop=c.faces.emplace_back(std::vector<int>{i,j,j+6,i+6});
    if (i%2) std::reverse(loop.begin(),loop.end());
  }
  const auto m=from_cells(p,{c});
  const auto r=check_mesh(m);
  expect(!r.topology.winding_conflict_cells && r.metrics.max_cell_openness<1e-12 &&
         std::abs(r.metrics.total_volume-7)<1e-10,"concave shell: consistent winding and volume");
  c.faces.pop_back();expect_throws([&]{from_cells(p,{c});},"open cell edge","open shell rejected");
  auto cube=unit_cube(false);
  auto& loop=cube.faces[0].nodes;
  std::reverse(loop.begin(),loop.end());
  const auto bad=check_mesh(cube);
  expect(!bad.pass && bad.topology.winding_conflict_cells==1 && !bad.metrics.negative_volumes &&
         bad.metrics.boundary_openness>0 && bad.metrics.max_cell_openness>0,"flip in plane through origin");
  auto pair=from_cells({{0,0,0},{1,0,0},{0,1,0},{0,0,1},{0,0,-1}},
                       {{"tet",{0,1,2,3},{}},{"tet",{0,2,1,4},{}}});
  auto& shared=pair.faces.front().nodes;
  std::reverse(shared.begin(),shared.end());build_cells(pair);
  auto broken=check_mesh(pair);
  expect(!broken.pass && broken.topology.winding_conflict_cells==2 && broken.topology.orientation_errors==1 &&
         broken.metrics.max_non_orthogonality>90,"stored shared face left handed on both sides");
  expect(!check_mesh({}).pass,"empty mesh is not a pass");
}

void test_volume_jump_repair() {
  using namespace meshflow;
  const auto dual=from_cells({{0,0,0},{1,0,0},{0,1,0},{1./3,1./3,1},{1./3,1./3,-.005}},
                             {{"tet",{0,1,2,3},{}},{"tet",{0,2,1,4},{}}});
  auto m=dual;
  expect(repair_volume_jumps(m,5)==0 && m.cells.size()==2,"respect face budget");
  m.transition_cells.insert(1);
  expect(repair_volume_jumps(m,16)==0,"do not absorb a layer transition");
  m=dual;
  expect(repair_volume_jumps(m,16)==1,"repair 200:1 volume jump");
  const auto report=check_mesh(m);
  expect(report.pass && report.topology.cells==1 && report.topology.boundary_faces==6 &&
         std::abs(report.metrics.total_volume-1.005/6)<1e-12,"conserve boundary and signed volume");
  for (std::size_t i=0;i<m.faces.size() && i+1<dual.faces.size();++i)
    expect(m.faces[i].nodes==dual.faces[i+1].nodes,"retain CAD loops and winding");
  expect(repair_volume_jumps(m,16)==0,"no more jumps");
}

void test_clean_hex() {
  const meshflow::CheckReport report = meshflow::check_mesh(unit_cube(false));
  expect(report.pass, "clean hex: passes");
  expect(report.status == "ok", "clean hex: status ok");
  expect(report.topology.points == 8, "clean hex: point count");
  expect(report.topology.cells == 1, "clean hex: cell count");
  expect(report.topology.internal_faces == 0, "clean hex: no internal faces");
  expect(report.topology.cell_types.at("hex") == 1, "clean hex: type hex");
  expect(report.metrics.max_non_orthogonality < 1e-9, "clean hex: orthogonal");
  expect(std::abs(report.metrics.min_orthogonal_quality - 1.0) < 1e-12 &&
         std::abs(report.metrics.avg_orthogonal_quality - 1.0) < 1e-12,
         "clean hex: orthogonal quality is one");
  expect(report.metrics.max_skewness < 1e-9, "clean hex: zero skewness");
  expect(std::abs(report.metrics.min_cell_volume - 1.0) < 1e-12, "clean hex: unit volume");
  expect(std::abs(report.metrics.min_scaled_jacobian - 1.0) < 1e-12, "clean hex: jacobian 1");
  expect(report.metrics.boundary_openness < 1e-12, "clean hex: closed boundary");
  expect(report.violations.empty(), "clean hex: no violations");
  const std::string json = report.to_json();
  expect(json.find("\"status\": \"ok\"") != std::string::npos, "clean hex: json status");
  expect(json.find("\"min_orthogonal_quality\"") != std::string::npos,
         "clean hex: orthogonal quality serialized");
}

void test_inverted_cell_fails() {
  const meshflow::CheckReport report = meshflow::check_mesh(unit_cube(true));
  expect(!report.pass, "inverted: fails");
  expect(report.status == "failed", "inverted: status failed");
  expect(report.metrics.negative_volumes == 1, "inverted: negative volume counted");
  expect(report.metrics.min_orthogonal_quality < 0.0,
         "inverted: negative orthogonal quality");
  bool found = false;
  for (const meshflow::Violation& violation : report.violations) {
    if (violation.check == "non_positive_volume") {
      found = true;
    }
  }
  expect(found, "inverted: non_positive_volume violation");
}

void test_wedge_sign() {
  using namespace meshflow;
  auto m=from_cells({{0,0,0},{1,0,0},{0,1,0},{0,0,1},{1,0,1},{0,1,1}},
                    {{"prism",{0,1,2,3,4,5},{}}},{},{});
  expect(check_mesh(m).metrics.min_scaled_jacobian>0,"positive reference wedge");
  m.points[5].z=-0.1;
  const auto bad=check_mesh(m);
  bool found=false;
  for (const auto& v:bad.violations) if(v.check=="non_positive_jacobian" && v.sample==std::vector<int>{0}) found=true;
  expect(bad.metrics.min_cell_volume>0 && bad.metrics.min_scaled_jacobian<0 && !bad.pass && found,
         "positive volume with a locally inverted generator");
  // Both triangular caps have positive orientation; at 1/3 the wedge collapses.
  m.points[4]={-2,0,1}; m.points[5]={0,-2,1};
  expect(check_mesh(m).metrics.min_scaled_jacobian<=0,"singularity between caps");
}

void test_angle_limit() {
  using namespace meshflow;
  auto m = from_cells({{0,0,0},{1,0,0},{0,1,0},{5,0,1},{-5,0,-1}},
                      {{"tet",{0,1,2,3},{}},{"tet",{0,2,1,4},{}}},{},{});
  const auto q = check_mesh(m);
  expect(q.pass && q.metrics.max_non_orthogonality > 78. && q.metrics.max_non_orthogonality < 79. &&
         !q.metrics.non_orthogonality_faces_over_limit, "78.69 degrees: advisory only");
  expect(q.metrics.min_orthogonal_quality > 0.0 &&
         q.metrics.min_orthogonal_quality <=
             std::cos(q.metrics.max_non_orthogonality * 3.14159265358979323846 / 180.0) + 1e-12,
         "orthogonal quality is bounded by the worst non-orthogonality");
  Criteria strict;
  strict.non_orthogonal_fail = 70.;
  expect(!check_mesh(m, strict).pass, "custom angle limit remains effective");
  strict.non_orthogonal_fail = q.metrics.max_non_orthogonality;
  expect(check_mesh(m, strict).pass, "angle equal to the limit is acceptable");
  std::reverse(m.faces[0].nodes.begin(), m.faces[0].nodes.end());
  const auto bad = check_mesh(m);
  expect(!bad.pass && bad.metrics.non_orthogonality_faces_over_limit == 1 &&
         bad.topology.orientation_errors == 1, "over 90 and wrong winding must fail");
  // Move the second apex onto the wrong side to force exactly tangential
  // centre separation. The angle alone must not reject the mesh, even
  // though the singular face interpolation and inverted tet must fail.
  std::reverse(m.faces[0].nodes.begin(), m.faces[0].nodes.end());
  m.points[4].z = 1.;
  const auto right = check_mesh(m);
  expect(right.metrics.max_non_orthogonality == 90. && !right.metrics.non_orthogonality_faces_over_limit &&
         right.topology.orientation_errors == 0, "90 degrees is not over the limit");
  expect(!right.pass && std::any_of(right.violations.begin(), right.violations.end(), [](const auto& v) {
    return v.check == "undefined_face_projection";
  }), "singular interpolation is diagnosed independently");
}

void test_quality_aware_agglomeration() {
  using namespace meshflow;
  // 中心四棱锥（0..4）+ 小面外侧四面体（5）+ 大面外侧四面体（6）。
  // 小共享面 {0,1,4} 在内部面排序中靠前，但大共享面 {0,2,4} 面积更大；
  // 质量感知聚合应按共享面/体积优先级先合并四棱锥与大面四面体。
  std::vector<Vec3> points = {
      {0, 0, 0}, {0, 1, 0}, {2, 0, 0}, {2, 1, 0}, {1, 0.5, 2},
      {-1, 0.5, 0.5}, {1, -1, 0.5}};
  Cell pyramid{"polyhedron", {0, 1, 2, 3, 4},
               {{0, 2, 3, 1}, {0, 2, 4}, {2, 3, 4}, {3, 1, 4}, {1, 0, 4}}};
  Cell small_tet{"tet", {0, 1, 4, 5}, {{0, 1, 4}, {0, 1, 5}, {1, 4, 5}, {4, 0, 5}}};
  Cell large_tet{"tet", {0, 2, 4, 6}, {{0, 2, 4}, {0, 2, 6}, {2, 4, 6}, {4, 0, 6}}};
  PolyMesh mesh = from_cells(points, {pyramid, small_tet, large_tet});
  const auto stats = agglomerate_cells(mesh, 8);
  expect(stats.merged_pairs == 1 && mesh.cells.size() == 2,
         "quality-aware agglomeration merges one pair");
  const Cell* merged = nullptr;
  for (const auto& cell : mesh.cells) {
    if (cell.nodes.size() == 6) merged = &cell;
  }
  expect(merged != nullptr, "quality-aware agglomeration creates a six-node polyhedron");
  if (merged != nullptr) {
    const bool has_large_apex =
        std::find(merged->nodes.begin(), merged->nodes.end(), 6) != merged->nodes.end();
    const bool has_small_apex =
        std::find(merged->nodes.begin(), merged->nodes.end(), 5) != merged->nodes.end();
    expect(has_large_apex && !has_small_apex,
           "quality-aware agglomeration prefers the larger shared face");
  }
  expect(check_mesh(mesh).pass, "agglomerated mesh remains valid");
}

void test_surface_diagnostics() {
  using namespace meshflow;
  auto triangle = [](int a, int b, int c) {
    TessellatedGeometry::Triangle result;
    result.nodes[0] = a;
    result.nodes[1] = b;
    result.nodes[2] = c;
    return result;
  };
  TessellatedGeometry closed;
  closed.vertices = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
  closed.triangles = {triangle(0, 2, 1), triangle(0, 1, 3), triangle(1, 2, 3),
                      triangle(0, 3, 2)};
  const auto watertight = diagnose_surface(closed);
  expect(watertight.watertight && watertight.free_edges == 0 && watertight.multi_edges == 0 &&
         watertight.degenerate_triangles == 0 && watertight.duplicate_triangles == 0,
         "surface diagnostics: closed tetrahedron is watertight");

  auto open = closed;
  open.triangles.pop_back();
  const auto open_diag = diagnose_surface(open);
  expect(!open_diag.watertight && open_diag.free_edges == 3 && open_diag.multi_edges == 0,
         "surface diagnostics: missing face yields three free edges");

  auto duplicated = closed;
  duplicated.triangles.push_back(duplicated.triangles.front());
  const auto duplicate_diag = diagnose_surface(duplicated);
  expect(!duplicate_diag.watertight && duplicate_diag.duplicate_triangles == 1 &&
         duplicate_diag.multi_edges == 3,
         "surface diagnostics: duplicate triangle detected and turns its edges into multi-edges");

  auto degenerate = closed;
  degenerate.triangles.push_back(triangle(0, 0, 1));
  const auto degenerate_diag = diagnose_surface(degenerate);
  expect(degenerate_diag.degenerate_triangles == 1 && !degenerate_diag.watertight,
         "surface diagnostics: repeated-vertex triangle is degenerate");
}

void test_duplicate_points() {
  using namespace meshflow;
  Criteria criteria;
  // 单位立方体对角线 sqrt(3)，设容差 0.2；两个近重合点跨越量化桶边界（0.09/0.2 与 0.11/0.2）。
  criteria.duplicate_tolerance = 0.2 / std::sqrt(3.0);
  // 点放在单位立方体内部，保持包围盒对角线为 sqrt(3)、容差为 0.2。
  auto mesh = unit_cube(false);
  mesh.points.push_back({0.09, 0.5, 0.5});
  mesh.points.push_back({0.11, 0.5, 0.5});
  expect(check_mesh(mesh, criteria).topology.duplicate_points == 1,
         "duplicate points across spatial bucket boundary are detected");

  auto spaced = unit_cube(false);
  spaced.points.push_back({0.09, 0.5, 0.5});
  spaced.points.push_back({0.11, 0.8, 0.5});
  expect(check_mesh(spaced, criteria).topology.duplicate_points == 0,
         "points farther than tolerance are not duplicates");

  auto chain = unit_cube(false);
  chain.points.push_back({0.0, 0.5, 0.5});
  chain.points.push_back({0.15, 0.5, 0.5});
  chain.points.push_back({0.30, 0.5, 0.5});
  expect(check_mesh(chain, criteria).topology.duplicate_points == 2,
         "transitive duplicate cluster counts redundant points");
}

void test_criteria_json() {
  const meshflow::Criteria defaults = meshflow::load_criteria("{}");
  expect(std::abs(defaults.non_orthogonal_fail - 90.0) < 1e-12, "criteria: default fail angle");

  const meshflow::Criteria custom =
      meshflow::load_criteria(R"json({"non_orthogonal_fail": 30.0, "worst_count": 2})json");
  expect(std::abs(custom.non_orthogonal_fail - 30.0) < 1e-12, "criteria: override angle");
  expect(custom.worst_count == 2, "criteria: override worst count");

  expect_throws(
      [] { meshflow::load_criteria(R"json({"unknown_key": 1})json"); }, "unknown criteria keys",
      "criteria: unknown key");
}

}  // namespace

int main() {
  test_fv_contact();
  test_winding();
  test_wedge_sign();
  test_clean_hex();
  test_volume_jump_repair();
  test_inverted_cell_fails();
  test_angle_limit();
  test_quality_aware_agglomeration();
  test_surface_diagnostics();
  test_duplicate_points();
  test_criteria_json();
  if (failures != 0) {
    std::cerr << failures << " check(s) failed\n";
    return EXIT_FAILURE;
  }
  std::cout << "checks passed\n";
  return EXIT_SUCCESS;
}
