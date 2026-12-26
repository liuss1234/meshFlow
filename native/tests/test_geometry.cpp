#include <TopExp_Explorer.hxx>
#include <algorithm>
#include <fstream>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <string>

#include <nlohmann/json.hpp>

#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Compound.hxx>
#include <gp_Pnt.hxx>

#include "meshflow/geometry.hpp"
#include "meshflow/geometry_cache.hpp"
#include "meshflow/checks.hpp"
#include "meshflow/meshing.hpp"
#include "meshflow/multi_region.hpp"
#include "meshflow/polymesh.hpp"
#include "meshflow/recipe.hpp"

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

std::filesystem::path make_box_brep(const std::filesystem::path& directory) {
  std::filesystem::create_directories(directory);
  const std::filesystem::path path = directory / "box.brep";
  const TopoDS_Shape box = BRepPrimAPI_MakeBox(10.0, 10.0, 10.0).Shape();
  if (!BRepTools::Write(box, path.string().c_str())) {
    throw std::runtime_error("cannot write test box");
  }
  return path;
}

meshflow::Selection make_selection(const std::string& name, const std::string& patch_type,
                                   const std::string& bc_type) {
  meshflow::Selection selection;
  selection.name = name;
  selection.selector.kind = "predicate";
  selection.selector.surface_type = "plane";
  selection.patch_type = patch_type;
  selection.bc_type = bc_type;
  return selection;
}

void test_geometry_import() {
  const std::filesystem::path directory =
      std::filesystem::temp_directory_path() / "meshflow_native_geometry";
  const std::filesystem::path path = make_box_brep(directory);

  const meshflow::GeometryModel model = meshflow::load_geometry(path, "m");
  expect(model.faces.size() == 6, "geometry: six faces");
  expect(model.solids.size() == 1, "geometry: one solid");
  expect(model.unit_name == "M", "geometry: unit name");
  expect(std::abs(model.length_unit - 1.0) < 1e-15, "geometry: length unit meters");
  expect(std::abs(model.solids[0].volume - 1000.0) < 1e-9, "geometry: solid volume");
  const std::array<double, 6> box = model.bbox();
  expect(std::abs(box[0]) < 1e-12 && std::abs(box[3] - 10.0) < 1e-12, "geometry: bbox x");
  double total_area = 0.0;
  for (const meshflow::FaceRecord& face : model.faces) {
    expect(face.surface_type == "plane", "geometry: all faces planar");
    expect(face.name == "face_" + std::to_string(face.id), "geometry: default face name");
    expect(face.digest.size() == 16, "geometry: digest length");
    total_area += face.area;
  }
  expect(std::abs(total_area - 600.0) < 1e-9, "geometry: total area");

  const auto file=directory/u8"闭壳 测试.brep";
  const auto test_solid=BRepPrimAPI_MakeBox(2.,3.,4.).Shape();
  TopExp_Explorer shells(test_solid,TopAbs_SHELL);
  {std::ofstream out(file,std::ios::binary);BRepTools::Write(shells.Current(),out);}
  auto promoted=meshflow::load_geometry(file,"mm",1);
  expect(promoted.promoted_shells==1 && promoted.solids.size()==1 &&
         std::abs(promoted.solids[0].volume-24.)<1e-9,"verified closed shell and UTF-8 path");
  expect_throws([&]{meshflow::load_geometry(file,"mm",2);},"solid_id","bad region");
  expect_throws([&]{meshflow::load_geometry(file,"mm",1,{1});},"bounded_faces","not periodic");
  TopExp_Explorer faces(test_solid,TopAbs_FACE);
  {std::ofstream out(file,std::ios::binary);BRepTools::Write(faces.Current(),out);}
  expect(meshflow::load_geometry(file).solids.empty(),"unclosed face not promoted");
  const meshflow::GeometryModel millimetres = meshflow::load_geometry(path, "mm");
  expect(std::abs(millimetres.length_unit - 0.001) < 1e-15, "geometry: mm length unit");

  std::filesystem::remove_all(directory);
}

void test_selection_resolution() {
  const std::filesystem::path directory =
      std::filesystem::temp_directory_path() / "meshflow_native_selection";
  const std::filesystem::path path = make_box_brep(directory);
  const meshflow::GeometryModel model = meshflow::load_geometry(path, "m");

  meshflow::Selection single;
  single.name = "single";
  single.selector.kind = "cad_face";
  single.selector.face_id = 2;
  const std::vector<int> ids = meshflow::resolve_selection(model, single);
  expect(ids == std::vector<int>({2}), "selection: single cad face");

  const std::vector<int> planar =
      meshflow::resolve_selection(model, make_selection("planar", "wall", "wall"));
  expect(planar.size() == 6, "selection: predicate matches all planes");

  expect_throws(
      [&model] {
        meshflow::Selection selection = make_selection("small", "wall", "wall");
        selection.selector.min_area = 1000.0;
        meshflow::resolve_selection(model, selection);
      },
      "matched no faces", "selection: empty predicate");

  expect_throws(
      [&model] {
        meshflow::Selection selection;
        selection.name = "missing";
        selection.selector.kind = "cad_face";
        selection.selector.face_id = 42;
        meshflow::resolve_selection(model, selection);
      },
      "not found", "selection: unknown cad face");

  std::filesystem::remove_all(directory);
}

void test_generate_mesh() {
  const std::filesystem::path directory =
      std::filesystem::temp_directory_path() / "meshflow_native_mesh";
  const std::filesystem::path path = make_box_brep(directory);
  const meshflow::GeometryModel model = meshflow::load_geometry(path, "m");

  meshflow::Recipe recipe;
  recipe.units = "m";
  recipe.algorithm = "netgen";
  recipe.sizing.global_size = 2.0;
  recipe.sizing.min_size = 0.5;
  recipe.selections.push_back(make_selection("walls", "wall", "wall"));
  recipe.export_specs.push_back({"polymesh", "constant/polyMesh"});

  auto unsupported=recipe;
  unsupported.algorithm="cartesian";
  expect_throws([&]{meshflow::generate_mesh(model,unsupported,{});},"cartesian","no silent fallback");
  const auto surface=meshflow::generate_surface_mesh(model,recipe);
  auto fine=recipe;
  fine.selections.front().selector.kind="cad_face";
  fine.selections.front().selector.face_id=1;
  fine.sizing.local.push_back({"walls",0.8});
  const auto refined=meshflow::generate_surface_mesh(model,fine);
  expect(!surface.triangles.empty() && refined.triangles.size()>surface.triangles.size(),
         "local sizing refines a real surface mesh");
  // The field must affect interior nodes too, not just refine the base face.
  auto ramp=recipe;
  ramp.sizing.disks.push_back({{5,0,5},{0,-2,0},3.,.6});
  ramp.sizing.growth=1.10;
  const auto graded=meshflow::generate_mesh(model,ramp,meshflow::resolve_selections(model,ramp));
  int near_count=0,far_count=0;
  for (auto v : graded.mesh.points) if (v.x>2 && v.x<8 && v.z>2 && v.z<8) {
    near_count+=v.y>.1 && v.y<3.; far_count+=v.y>7 && v.y<9.9;
  }
  expect(near_count>2*far_count && near_count>20, "growth field grades interior mesh from finite disk");
  ramp.sizing.growth=1.40;
  const auto fast=meshflow::generate_mesh(model,ramp,meshflow::resolve_selections(model,ramp));
  expect(fast.mesh.cells.size()<graded.mesh.cells.size(), "lower growth retains refinement longer");
  ramp.sizing.disks[0].size=.1;
  expect_throws([&]{meshflow::generate_surface_mesh(model,ramp);},"disk","out of range disk");
  fine.sizing.growth=1.10;
  const auto face_grade=meshflow::generate_mesh(model,fine,meshflow::resolve_selections(model,fine));
  const auto resolved = meshflow::resolve_selections(model, recipe);
  const meshflow::MeshResult result = meshflow::generate_mesh(model, recipe, resolved);

  expect(face_grade.mesh.cells.size()>result.mesh.cells.size(),"local face ramp reaches the interior");
  expect(!result.mesh.cells.empty(), "mesh: volume cells generated");
  expect(result.mesh.faces.size() > result.mesh.cells.size(), "mesh: face count plausible");
  expect(result.mesh.points.size() > 0, "mesh: nodes generated");
  auto coarse = recipe;
  coarse.sizing.global_size = 4.0;
  const auto coarse_result =
      meshflow::generate_mesh(model, coarse, meshflow::resolve_selections(model, coarse));
  expect(coarse_result.mesh.cells.size() < result.mesh.cells.size() / 2,
         "mesh: global size cap is honored under gmsh 5");

  double volume = 0.0;
  int negative = 0;
  for (const meshflow::Cell& cell : result.mesh.cells) {
    const double cell_measure = meshflow::cell_volume(result.mesh.points, cell);
    volume += cell_measure;
    if (cell_measure <= 0.0) {
      ++negative;
    }
  }
  expect(negative == 0, "mesh: all cells have positive volume");
  expect(std::abs(volume - 1000.0) / 1000.0 < 0.02, "mesh: total volume within 2%");

  // 每个边界单元面都归属到一个 patch，且 patch 段连续覆盖所有边界。
  int boundary_count = 0;
  for (const meshflow::Face& face : result.mesh.faces) {
    if (face.neighbour < 0) {
      ++boundary_count;
    }
  }
  int patch_total = 0;
  for (const meshflow::Patch& patch : result.mesh.patches) {
    expect(patch.count > 0, "patch: non-empty");
    expect(patch.type == "wall" && patch.bc == "wall", "patch: type from selection");
    patch_total += patch.count;
  }
  expect(patch_total == boundary_count, "patch: covers every boundary face");
  expect(result.mesh.patches.size() == 6, "patch: one per box face");

  double min_x = 1e9;
  double max_x = -1e9;
  for (const meshflow::Vec3& point : result.mesh.points) {
    min_x = std::min(min_x, point.x);
    max_x = std::max(max_x, point.x);
  }
  expect(std::abs(min_x) < 1e-9 && std::abs(max_x - 10.0) < 1e-9, "mesh: coordinates in meters");

  const std::filesystem::path output = directory / "polyMesh";
  meshflow::write_polymesh(result.mesh, output);
  meshflow::PolyMesh loaded = meshflow::read_polymesh(output);
  meshflow::build_cells(loaded);
  expect(loaded.cells.size() == result.mesh.cells.size(), "mesh: polyMesh roundtrip cell count");
  expect(loaded.faces.size() == result.mesh.faces.size(), "mesh: polyMesh roundtrip face count");
  const auto original=loaded.cells.size();
  auto dual=meshflow::vertex_dual(loaded);
  expect(dual.cells.size()==loaded.points.size(),"dual: one cell per original vertex");
  expect(dual.patches.size()==6,"dual: preserve six patch zones");
  int polygons=0;
  for (const auto& face:dual.faces) if (face.neighbour<0 && face.nodes.size()>=5) ++polygons;
  expect(polygons>0,"dual: real polygonal exterior");
  for (const auto& patch:dual.patches) {
    double area=0;
    for (int i=0; i<patch.count; ++i)
      area+=meshflow::face_geometry(dual.points,dual.faces[patch.start+i].nodes).area;
    expect(std::abs(area-100.0)<1e-8,"dual: planar patch area preserved");
  }
  for (const auto* mesh:{&dual,&loaded}) {
    const auto report=meshflow::check_mesh(*mesh);
    expect(report.pass && !report.topology.non_closed_cells && !report.metrics.negative_volumes,
           "dual or primal: closed and valid");
    expect(std::abs(report.metrics.total_volume-1000.0)<1e-8,"dual or primal: volume conserved");
    expect(report.worst.at("non_orthogonality").front().first==report.metrics.max_non_orthogonality,
           "quality: worst non-orthogonal face comes first");
  }
  expect(!meshflow::agglomerate_cells(loaded,5).merged_pairs,"agglomeration respects face limit");
  const auto merged=meshflow::agglomerate_cells(loaded,6);
  expect(merged.merged_pairs && loaded.cells.size()+merged.merged_pairs==original,
         "agglomeration: cell count matches merge count");
  expect(loaded.boundary_lookup==result.mesh.boundary_lookup,"agglomeration: preserve triangles");
  expect(std::abs(meshflow::check_mesh(loaded).metrics.total_volume-1000)<1e-8,
         "agglomeration: preserve volume");

  std::filesystem::remove_all(directory);
}

void test_gmsh_dual_engine() {
  const std::filesystem::path directory =
      std::filesystem::temp_directory_path() / "meshflow_native_gmsh_dual";
  std::filesystem::remove_all(directory);
  const std::filesystem::path path = make_box_brep(directory);
  const meshflow::GeometryModel model = meshflow::load_geometry(path, "m");
  meshflow::Recipe recipe;
  recipe.units = "m";
  recipe.algorithm = "polyhedral";
  recipe.polyhedral.enabled = true;
  recipe.polyhedral.strategy = "native";
  recipe.backend = meshflow::Backend{"gmsh", "gmsh-dual", "native", {}};
  recipe.sizing.global_size = 2.0;
  recipe.sizing.min_size = 0.5;
  recipe.selections.push_back(make_selection("walls", "wall", "wall"));
  const auto resolved = meshflow::resolve_selections(model, recipe);
  const meshflow::MeshResult result = meshflow::generate_mesh(model, recipe, resolved);
  expect(!result.mesh.cells.empty(), "gmsh-dual: cells generated");
  expect(std::all_of(result.mesh.cells.begin(), result.mesh.cells.end(),
                     [](const meshflow::Cell& cell) { return cell.type == "polyhedron"; }),
         "gmsh-dual: every cell is a polyhedron");
  expect(result.mesh.patches.size() == 6, "gmsh-dual: six patches");
  int boundary_faces = 0;
  for (const auto& face : result.mesh.faces) {
    if (face.neighbour < 0) ++boundary_faces;
  }
  int patch_faces = 0;
  for (const auto& patch : result.mesh.patches) {
    expect(patch.type == "wall" && patch.bc == "wall", "gmsh-dual: patch type from selection");
    expect(patch.name.rfind("face_", 0) == 0, "gmsh-dual: CAD face patch name");
    patch_faces += patch.count;
  }
  expect(patch_faces == boundary_faces, "gmsh-dual: patches cover every boundary face");
  double volume = 0.0;
  for (const auto& cell : result.mesh.cells) {
    const double cell_measure = meshflow::cell_volume(result.mesh.points, cell);
    volume += cell_measure;
    expect(cell_measure > 0.0, "gmsh-dual: positive cell volume");
  }
  expect(std::abs(volume - 1000.0) / 1000.0 < 1e-9, "gmsh-dual: exact total volume");
  const auto report = meshflow::check_mesh(result.mesh);
  expect(report.pass && !report.topology.non_closed_cells &&
         !report.topology.orientation_errors && !report.topology.winding_conflict_cells,
         "gmsh-dual: quality passes");
  const auto trace = nlohmann::json::parse(result.backend_json);
  expect(trace["volume"] == "gmsh-dual" && trace["dual"] == "gmsh-dualmesh-voronoi" &&
         trace["plugin"] == "DualMesh" && trace["voronoi"] == false &&
         trace["parent_tets"].get<double>() > 0 &&
         trace["polyhedra"].get<long long>() == static_cast<long long>(result.mesh.cells.size()),
         "gmsh-dual: backend trace");
  expect(trace["gmsh_version"].get<std::string>().rfind("5.", 0) == 0,
         "gmsh-dual: uses gmsh 5 dll");

  auto voronoi = recipe;
  voronoi.backend.parameters["voronoi"] = 1.0;
  const auto voronoi_result = meshflow::generate_mesh(model, voronoi, resolved);
  expect(!voronoi_result.mesh.cells.empty() &&
         std::all_of(voronoi_result.mesh.cells.begin(), voronoi_result.mesh.cells.end(),
                     [](const meshflow::Cell& cell) { return cell.type == "polyhedron"; }),
         "gmsh-dual: voronoi parameter switches dual mesh");
  expect(nlohmann::json::parse(voronoi_result.backend_json)["voronoi"] == true,
         "gmsh-dual: voronoi trace");

  auto plain = recipe;
  plain.algorithm = "netgen";
  plain.polyhedral.enabled = false;
  plain.polyhedral.strategy = "none";
  expect_throws([&] { meshflow::generate_mesh(model, plain, meshflow::resolve_selections(model, plain)); },
                "gmsh-dual", "gmsh-dual: requires polyhedral request");
  auto agglomerate = recipe;
  agglomerate.polyhedral.strategy = "agglomerate";
  expect_throws([&] { meshflow::generate_mesh(model, agglomerate, resolved); },
                "agglomerate", "gmsh-dual: rejects agglomerate strategy");
  auto layered = recipe;
  layered.boundary_layer = meshflow::BoundaryLayer{};
  layered.boundary_layer->selection = "walls";
  layered.boundary_layer->layers = 2;
  expect_throws([&] { meshflow::generate_mesh(model, layered, resolved); },
                "layers", "gmsh-dual: rejects boundary layers");
  std::filesystem::remove_all(directory);
}

void test_gmsh_dual_boundary_layer() {
  const std::filesystem::path directory =
      std::filesystem::temp_directory_path() / "meshflow_native_gmsh_dual_layers";
  std::filesystem::remove_all(directory);
  const std::filesystem::path path = make_box_brep(directory);
  const meshflow::GeometryModel model = meshflow::load_geometry(path, "m");
  meshflow::Recipe recipe;
  recipe.units = "m";
  recipe.algorithm = "polyhedral";
  recipe.polyhedral.enabled = true;
  recipe.polyhedral.strategy = "native";
  recipe.backend = meshflow::Backend{"gmsh", "gmsh-dual", "native", {{"boundary_layer", 1.0}}};
  recipe.sizing.global_size = 2.0;
  recipe.sizing.min_size = 0.5;
  recipe.selections.push_back(make_selection("walls", "wall", "wall"));
  meshflow::BoundaryLayer layer;
  layer.selection = "walls";
  layer.first_layer_height = 0.1;
  layer.layers = 5;
  layer.growth_ratio = 1.2;
  recipe.boundary_layer = layer;
  const auto resolved = meshflow::resolve_selections(model, recipe);
  const auto criteria = meshflow::dualized_layer_criteria();
  expect(criteria.aspect_ratio_fail > 1000.0 && criteria.min_twist < 0.0 &&
         criteria.non_orthogonal_fail == 90.0 &&
         criteria.non_orthogonal_warn == meshflow::kGenerationAngleTarget,
         "gmsh-dual layers: independent quality criteria");

  const meshflow::MeshResult result = meshflow::generate_mesh(model, recipe, resolved);
  expect(result.boundary_layer && result.layer_mode == "dualized-polyhedra" &&
         !result.prisms.has_value(),
         "gmsh-dual layers: dualized-polyhedra mode");
  expect(!result.mesh.cells.empty() &&
         std::all_of(result.mesh.cells.begin(), result.mesh.cells.end(),
                     [](const meshflow::Cell& cell) { return cell.type == "polyhedron"; }),
         "gmsh-dual layers: every cell is a polyhedron");
  expect(result.mesh.patches.size() == 6, "gmsh-dual layers: six patches");
  int boundary_faces = 0;
  for (const auto& face : result.mesh.faces) {
    if (face.neighbour < 0) ++boundary_faces;
  }
  int patch_faces = 0;
  for (const auto& patch : result.mesh.patches) {
    expect(patch.type == "wall" && patch.bc == "wall", "gmsh-dual layers: patch type from selection");
    patch_faces += patch.count;
  }
  expect(patch_faces == boundary_faces, "gmsh-dual layers: patches cover every boundary face");
  double volume = 0.0;
  for (const auto& cell : result.mesh.cells) {
    const double cell_measure = meshflow::cell_volume(result.mesh.points, cell);
    volume += cell_measure;
    expect(cell_measure > 0.0, "gmsh-dual layers: positive cell volume");
  }
  expect(std::abs(volume - 1000.0) / 1000.0 < 1e-9, "gmsh-dual layers: exact total volume");
  const auto report = meshflow::check_mesh(result.mesh, criteria);
  expect(report.pass && report.status == "ok" && !report.topology.non_closed_cells &&
         !report.topology.orientation_errors && !report.topology.winding_conflict_cells &&
         std::abs(report.metrics.total_volume - 1000.0) / 1000.0 < 1e-9,
         "gmsh-dual layers: experimental quality passes");
  const auto trace = nlohmann::json::parse(result.backend_json);
  expect(trace["volume"] == "gmsh-dual" &&
         trace["layer_mode"] == "dualized-polyhedra" &&
         trace["boundary_layer_sequence"] == "BoundaryLayer->DualMesh" &&
         trace["boundary_layer_plugin"] == "BoundaryLayer" &&
         trace["plugin"] == "DualMesh" && trace["voronoi"] == false &&
         trace["parent_prisms"].get<double>() > 0 &&
         trace["parent_tets"].get<double>() > 0 &&
         trace["parent_cells"].get<double>() ==
             trace["parent_tets"].get<double>() + trace["parent_prisms"].get<double>() +
                 trace["parent_hexes"].get<double>() + trace["parent_pyramids"].get<double>() &&
         trace["polyhedra"].get<long long>() == static_cast<long long>(result.mesh.cells.size()) &&
         std::abs(trace["bl_size"].get<double>() - 0.1) < 1e-12 &&
         std::abs(trace["bl_ratio"].get<double>() - 1.2) < 1e-12 &&
         std::abs(trace["bl_thickness"].get<double>() - 0.74416) < 1e-9 &&
         trace["bl_layers"] == 5 && trace["bl_surfaces"].size() == 6 &&
         result.dual_input_cells == static_cast<std::size_t>(trace["parent_cells"].get<double>()),
         "gmsh-dual layers: backend trace");
  expect(trace["gmsh_version"].get<std::string>().rfind("5.", 0) == 0,
         "gmsh-dual layers: uses gmsh 5 dll");

  auto total = recipe;
  total.boundary_layer->first_layer_height.reset();
  total.boundary_layer->total_thickness = 0.75;
  const auto total_result = meshflow::generate_mesh(model, total, resolved);
  const auto total_trace = nlohmann::json::parse(total_result.backend_json);
  expect(total_result.layer_mode == "dualized-polyhedra" &&
         total_trace["parent_prisms"].get<double>() > 0 &&
         std::abs(total_trace["bl_thickness"].get<double>() - 0.75) < 1e-9 &&
         total_trace["bl_surfaces"].size() == 6,
         "gmsh-dual layers: total_thickness maps to plugin thickness");
  expect(meshflow::check_mesh(total_result.mesh, criteria).pass,
         "gmsh-dual layers: total_thickness quality passes");

  auto voronoi = recipe;
  voronoi.backend.parameters["voronoi"] = 1.0;
  const auto voronoi_result = meshflow::generate_mesh(model, voronoi, resolved);
  const auto voronoi_trace = nlohmann::json::parse(voronoi_result.backend_json);
  expect(voronoi_result.layer_mode == "dualized-polyhedra" && voronoi_trace["voronoi"] == true &&
         meshflow::check_mesh(voronoi_result.mesh, criteria).pass,
         "gmsh-dual layers: voronoi dual passes experimental criteria");

  auto missing = recipe;
  missing.boundary_layer.reset();
  expect_throws([&] { meshflow::generate_mesh(model, missing, resolved); },
                "boundary_layer", "gmsh-dual layers: switch requires recipe section");
  auto honeycomb = recipe;
  honeycomb.boundary_layer->honeycomb = true;
  honeycomb.boundary_layer->layers = 2;
  expect_throws([&] { meshflow::generate_mesh(model, honeycomb, resolved); },
                "honeycomb", "gmsh-dual layers: rejects honeycomb");
  auto terminate = recipe;
  terminate.boundary_layer->terminate_at_features = true;
  expect_throws([&] { meshflow::generate_mesh(model, terminate, resolved); },
                "terminate_at_features", "gmsh-dual layers: rejects feature termination");
  auto compress = recipe;
  compress.boundary_layer->collision_mode = "compress";
  expect_throws([&] { meshflow::generate_mesh(model, compress, resolved); },
                "collision_mode", "gmsh-dual layers: rejects collision compression");
  std::filesystem::remove_all(directory);
}

void test_gmsh_hex_meshes() {
  const std::filesystem::path directory =
      std::filesystem::temp_directory_path() / "meshflow_native_gmsh_hex";
  std::filesystem::remove_all(directory);
  const std::filesystem::path path = make_box_brep(directory);
  const meshflow::GeometryModel model = meshflow::load_geometry(path, "m");
  meshflow::Recipe base;
  base.units = "m";
  base.algorithm = "netgen";
  base.polyhedral.enabled = false;
  base.polyhedral.strategy = "none";
  base.sizing.global_size = 2.0;
  base.sizing.min_size = 0.5;
  base.selections.push_back(make_selection("walls", "wall", "wall"));

  auto hybrid = base;
  hybrid.backend = meshflow::Backend{"gmsh", "gmsh-hybrid", "native", {}};
  const auto hybrid_resolved = meshflow::resolve_selections(model, hybrid);
  const meshflow::MeshResult hybrid_result =
      meshflow::generate_mesh(model, hybrid, hybrid_resolved);
  std::map<std::string, std::size_t> hybrid_types;
  for (const auto& cell : hybrid_result.mesh.cells) ++hybrid_types[cell.type];
  expect(!hybrid_result.mesh.cells.empty() && hybrid_types["hex"] > 0 &&
         hybrid_types["hex"] > hybrid_types["tet"] &&
         hybrid_types["hex"] > hybrid_types["prism"] &&
         hybrid_types["hex"] > hybrid_types["pyramid"] &&
         hybrid_result.mesh.patches.size() == 6,
         "gmsh-hybrid: hex-dominant mixed cells and six patches");
  double hybrid_volume = 0.0;
  for (const auto& cell : hybrid_result.mesh.cells)
    hybrid_volume += meshflow::cell_volume(hybrid_result.mesh.points, cell);
  expect(std::abs(hybrid_volume - 1000.0) / 1000.0 < 1e-8,
         "gmsh-hybrid: mixed cells conserve volume");
  const auto hybrid_report = meshflow::check_mesh(hybrid_result.mesh);
  expect(hybrid_report.pass && !hybrid_report.topology.non_closed_cells &&
         !hybrid_report.topology.orientation_errors &&
         !hybrid_report.topology.winding_conflict_cells,
         "gmsh-hybrid: conformal mixed topology passes");
  const auto hybrid_trace = nlohmann::json::parse(hybrid_result.backend_json);
  expect(hybrid_trace["volume"] == "gmsh-hybrid" && hybrid_trace["algorithm3d"] == 9.0 &&
         hybrid_trace["surface"] == "gmsh-pack-recombine" &&
         hybrid_trace["trihedra"].get<long long>() > 0 &&
         hybrid_trace["split_quad_faces"] == hybrid_trace["trihedra"] &&
         hybrid_trace["gmsh_version"].get<std::string>().rfind("5.", 0) == 0,
         "gmsh-hybrid: gmsh 5 recombined backend trace");

  auto hex = base;
  hex.backend = meshflow::Backend{"gmsh", "gmsh-hex", "native", {}};
  const auto hex_resolved = meshflow::resolve_selections(model, hex);
  const meshflow::MeshResult hex_result = meshflow::generate_mesh(model, hex, hex_resolved);
  expect(!hex_result.mesh.cells.empty() &&
         std::all_of(hex_result.mesh.cells.begin(), hex_result.mesh.cells.end(),
                     [](const meshflow::Cell& cell) { return cell.type == "hex"; }) &&
         hex_result.mesh.patches.size() == 6,
         "gmsh-hex: purely hexahedral cells and six patches");
  double hex_volume = 0.0;
  for (const auto& cell : hex_result.mesh.cells)
    hex_volume += meshflow::cell_volume(hex_result.mesh.points, cell);
  expect(std::abs(hex_volume - 1000.0) / 1000.0 < 1e-8,
         "gmsh-hex: hexahedra conserve volume");
  const auto hex_report = meshflow::check_mesh(hex_result.mesh);
  expect(hex_report.pass && !hex_report.topology.non_closed_cells &&
         !hex_report.topology.orientation_errors &&
         !hex_report.topology.winding_conflict_cells,
         "gmsh-hex: all-hex topology passes");
  const auto hex_trace = nlohmann::json::parse(hex_result.backend_json);
  expect(hex_trace["volume"] == "gmsh-hex" &&
         hex_trace["gmsh_version"].get<std::string>().rfind("5.", 0) == 0,
         "gmsh-hex: gmsh 5 subdivision backend trace");

  auto poly = hybrid;
  poly.algorithm = "polyhedral";
  poly.polyhedral.enabled = true;
  poly.polyhedral.strategy = "native";
  expect_throws([&] { meshflow::generate_mesh(model, poly, hybrid_resolved); },
                "gmsh hex/hybrid", "gmsh-hex/hybrid: rejects polyhedral request");
  auto graded = hex;
  graded.sizing.growth = 1.2;
  expect_throws([&] { meshflow::generate_mesh(model, graded, hex_resolved); },
                "体尺寸渐变", "gmsh-hex: rejects graded sizing");
  auto layered = hex;
  layered.boundary_layer = meshflow::BoundaryLayer{};
  layered.boundary_layer->selection = "walls";
  layered.boundary_layer->layers = 2;
  expect_throws([&] { meshflow::generate_mesh(model, layered, hex_resolved); },
                "layers", "gmsh-hex: rejects boundary layers");
  std::filesystem::remove_all(directory);
}

void test_geometry_cache() {
  const std::filesystem::path directory =
      std::filesystem::temp_directory_path() / "meshflow_native_geometry_cache";
  std::filesystem::remove_all(directory);
  std::filesystem::create_directories(directory);
  const std::filesystem::path brep = directory / "box.brep";
  BRepTools::Write(BRepPrimAPI_MakeBox(10, 10, 10).Shape(), brep.string().c_str());
  const auto model = meshflow::load_geometry(brep, "mm");
  const auto tessellation = meshflow::tessellate_geometry(model);
  const std::filesystem::path cache = directory / "box.mfc";
  expect(meshflow::write_geometry_cache(cache, model, tessellation),
         "geometry cache: write metadata+tessellation");
  meshflow::GeometryModel cached_model;
  meshflow::TessellatedGeometry cached_tessellation;
  expect(meshflow::read_geometry_cache(cache, &cached_model, &cached_tessellation),
         "geometry cache: read metadata+tessellation");
  expect(cached_model.faces.size() == model.faces.size() &&
             cached_model.solids.size() == model.solids.size() &&
             cached_tessellation.triangles.size() == tessellation.triangles.size() &&
             cached_tessellation.vertices.size() == tessellation.vertices.size() &&
             cached_model.shape == nullptr,
         "geometry cache: metadata and tessellation counts restored");
  expect(!cached_model.faces.empty() && cached_model.faces[0].name == model.faces[0].name &&
             cached_model.faces[0].digest == model.faces[0].digest &&
             cached_model.unit_name == model.unit_name,
         "geometry cache: face fields restored");
  expect(cached_model.attach_brep_shape(brep) && cached_model.shape != nullptr &&
             meshflow::tessellate_geometry(cached_model).triangles.size() ==
                 tessellation.triangles.size(),
         "geometry cache: lazy BREP shape attach restores meshing input");
  {
    std::ofstream bad(cache, std::ios::binary | std::ios::trunc);
    bad << "broken";
  }
  expect(!meshflow::read_geometry_cache(cache, &cached_model, &cached_tessellation),
         "geometry cache: corrupt cache rejected");
  std::filesystem::remove_all(directory);
}

void test_multi_region_plan() {
  const std::filesystem::path directory =
      std::filesystem::temp_directory_path() / "meshflow_native_multi_region";
  std::filesystem::remove_all(directory);
  std::filesystem::create_directories(directory);
  const std::filesystem::path path = directory / "two_boxes.brep";
  BRep_Builder builder;
  TopoDS_Compound compound;
  builder.MakeCompound(compound);
  builder.Add(compound, BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), gp_Pnt(10, 10, 10)).Shape());
  builder.Add(compound, BRepPrimAPI_MakeBox(gp_Pnt(10, 0, 0), gp_Pnt(20, 10, 10)).Shape());
  expect(BRepTools::Write(compound, path.string().c_str()), "multi-region: write compound");
  const meshflow::GeometryModel model = meshflow::load_geometry(path, "mm");
  expect(model.solids.size() == 2, "multi-region: two solids loaded");
  const auto regions = meshflow::split_solid_models(model);
  expect(regions.size() == 2 && regions[0].faces.size() == 6 && regions[1].faces.size() == 6,
         "multi-region: split into two six-face solids");
  const auto plan =
      meshflow::plan_multi_region(regions, {"left", "right"}, path.string(), "mm");
  expect(plan.region_names == std::vector<std::string>({"left", "right"}),
         "multi-region: names preserved");
  expect(plan.interfaces.size() == 1, "multi-region: one interface paired");
  if (plan.interfaces.size() == 1) {
    const auto& pair = plan.interfaces.front();
    expect(pair.region_a == "left" && pair.region_b == "right" && pair.name == "interface_1" &&
           pair.faces_a.size() == 1 && pair.faces_b.size() == 1 &&
           std::abs(pair.area - 100.0) < 1e-6,
           "multi-region: shared face pairing and area");
    const auto* face_a = regions[0].face_by_id(pair.faces_a.front());
    const auto* face_b = regions[1].face_by_id(pair.faces_b.front());
    expect(face_a && face_b && std::abs(face_a->centroid.x - 10.0) < 1e-6 &&
           std::abs(face_b->centroid.x - 10.0) < 1e-6 &&
           face_a->surface_type == "plane" && face_b->surface_type == "plane",
           "multi-region: paired faces are the touching planes x=10");
  }
  const nlohmann::json recipe = nlohmann::json::parse(plan.recipe_json);
  expect(recipe["regions"].size() == 2 && recipe["interfaces"].size() == 1 &&
         recipe["interfaces"][0]["motion"] == "fixed" &&
         recipe["interfaces"][0]["conformity"] == "auto",
         "multi-region: recipe contains fixed+auto interface");
  int walls_count = 0;
  for (const auto& region : recipe["regions"]) {
    for (const auto& selection : region["selections"]) {
      if (selection["name"] == "walls") {
        walls_count = static_cast<int>(selection["selector"]["face_ids"].size());
      }
    }
  }
  expect(walls_count == 5, "multi-region: walls selection excludes interface face");
  // 生成的配方应能被正式 parser 接受（验证接口与选择引用完整）。
  const auto parsed = meshflow::parse_recipe(plan.recipe_json);
  expect(parsed.regions.size() == 2 && parsed.interfaces.size() == 1,
         "multi-region: recipe parses with two regions and one interface");

  // 三实体链式接触：中间实体两侧各有一个交界面，验证多对配对与 walls 排除。
  const std::filesystem::path chain_path = directory / "three_boxes.brep";
  BRep_Builder chain_builder;
  TopoDS_Compound chain;
  chain_builder.MakeCompound(chain);
  chain_builder.Add(chain, BRepPrimAPI_MakeBox(gp_Pnt(-10, 0, 0), gp_Pnt(0, 10, 10)).Shape());
  chain_builder.Add(chain, BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), gp_Pnt(10, 10, 10)).Shape());
  chain_builder.Add(chain, BRepPrimAPI_MakeBox(gp_Pnt(10, 0, 0), gp_Pnt(20, 10, 10)).Shape());
  expect(BRepTools::Write(chain, chain_path.string().c_str()), "multi-region: write chain");
  const auto chain_model = meshflow::load_geometry(chain_path, "mm");
  const auto chain_regions = meshflow::split_solid_models(chain_model);
  // A partial interface and a second disjoint port on the same original face.
  TopoDS_Compound partial;
  builder.MakeCompound(partial);
  builder.Add(partial, BRepPrimAPI_MakeBox(gp_Pnt(0,0,0),gp_Pnt(10,10,10)).Shape());
  builder.Add(partial, BRepPrimAPI_MakeBox(gp_Pnt(10,0,0),gp_Pnt(20,5,10)).Shape());
  builder.Add(partial, BRepPrimAPI_MakeBox(gp_Pnt(10,7,0),gp_Pnt(20,10,10)).Shape());
  auto ports=directory/"ports.brep";
  expect(BRepTools::Write(partial,ports.string().c_str()),"write one-to-many port model");
  auto split=meshflow::prepare_multi_region(meshflow::load_geometry(ports,"mm"),directory/"plan","mm");
  expect(split.connected && split.interfaces.size()==2,"partial contact is not an all-wall mesh");
  double overlap=0;
  for (const auto& x:split.interfaces) overlap+=x.area;
  expect(std::abs(overlap-80)<1e-8,"50 + 30 mm2 ports; remaining 20 mm2 is wall");
  auto ordered=meshflow::split_solid_models(meshflow::load_geometry(directory/"plan"/"partition.brep","mm"));
  expect(ordered.size()==3 && ordered[0].faces.size()==8,"residual wall remains a separate face");
  const auto chain_plan = meshflow::plan_multi_region(
      chain_regions, {"left", "middle", "right"}, chain_path.string(), "mm");
  expect(chain_plan.interfaces.size() == 2, "multi-region: chain has two interfaces");
  if (chain_plan.interfaces.size() == 2) {
    expect(std::abs(chain_plan.interfaces[0].area - 100.0) < 1e-6 &&
           std::abs(chain_plan.interfaces[1].area - 100.0) < 1e-6 &&
           chain_plan.interfaces[0].region_a == "left" &&
           chain_plan.interfaces[0].region_b == "middle" &&
           chain_plan.interfaces[1].region_a == "middle" &&
           chain_plan.interfaces[1].region_b == "right",
           "multi-region: chain interfaces connect left-middle and middle-right");
  }
  std::filesystem::remove_all(directory);
}

}  // namespace

int main() {
  test_geometry_import();
  test_selection_resolution();
  test_generate_mesh();
  test_gmsh_dual_engine();
  test_gmsh_dual_boundary_layer();
  test_gmsh_hex_meshes();
  test_geometry_cache();
  test_multi_region_plan();
  if (failures != 0) {
    std::cerr << failures << " check(s) failed\n";
    return EXIT_FAILURE;
  }
  std::cout << "geometry checks passed\n";
  return EXIT_SUCCESS;
}

