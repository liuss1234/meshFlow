#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>

#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepTools.hxx>
#include <TopoDS_Shape.hxx>
#include <gp_Pnt.hxx>
#include <nlohmann/json.hpp>

#include "meshflow/runner.hpp"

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

std::filesystem::path prepare_case() {
  const std::filesystem::path directory =
      std::filesystem::temp_directory_path() / "meshflow_native_runner";
  std::filesystem::remove_all(directory);
  std::filesystem::create_directories(directory);

  const TopoDS_Shape box = BRepPrimAPI_MakeBox(10.0, 10.0, 10.0).Shape();
  BRepTools::Write(box, (directory / "box.brep").string().c_str());

  const std::string recipe = R"json({
  "schema_version": "1.0",
  "units": "m",
  "geometry": {"path": "box.brep", "format": "brep"},
  "algorithm": "netgen",
  "selections": [
    {"name": "walls", "selector": {"kind": "predicate", "surface_type": "plane"},
     "patch_type": "wall", "bc_type": "wall"}
  ],
  "sizing": {"global_size": 2.0, "min_size": 0.5},
  "export": [
    {"format": "polymesh", "path": "constant/polyMesh"},
    {"format": "cgns", "path": "mesh.cgns"}
  ]
})json";
  std::ofstream stream(directory / "recipe.json", std::ios::binary);
  stream << recipe;
  return directory;
}

void test_single_region_run() {
  const std::filesystem::path directory = prepare_case();
  const std::filesystem::path output = directory / "case";
  const meshflow::RunResult result = meshflow::run_recipe(directory / "recipe.json", output);

  expect(result.ok, "run: ok");
  expect(result.cells > 0, "run: cells generated");
  expect(result.quality.pass, "run: quality passes");
  expect(std::filesystem::exists(output / "constant" / "polyMesh" / "points"),
         "run: polyMesh written");
  expect(std::filesystem::exists(output / "constant" / "polyMesh" / "boundary"),
         "run: boundary written");
  expect(std::filesystem::exists(output / "mesh.cgns"), "run: cgns written");
  expect(std::filesystem::exists(output / "names.json"), "run: names written");
  expect(std::filesystem::exists(output / "recipe.json"), "run: recipe copied");
  expect(std::filesystem::exists(output / "manifest.json"), "run: manifest written");
  expect(std::filesystem::exists(output / "quality.json"), "run: quality written");
  expect(std::filesystem::exists(output / "quality_checks.json"), "run: quality checks written");

  nlohmann::json manifest;
  {
    std::ifstream manifest_stream(output / "manifest.json");
    manifest = nlohmann::json::parse(manifest_stream);
  }
  expect(manifest["status"] == "ok", "run: manifest status");
  expect(manifest["quality"]["avg_skewness"]==result.quality.metrics.avg_skewness &&
         result.quality.metrics.avg_skewness>0,"run: measured mean skewness");
  expect(manifest["quality"]["min_volume"]==result.quality.metrics.min_cell_volume,
         "run: signed volume differs between reports");
  expect(manifest["units"] == "m", "run: manifest units");
  expect(manifest["stats"]["cells"].get<long long>() == result.cells, "run: manifest cells");
  expect(!manifest["artifacts"].empty(), "run: manifest artifacts");
  expect(manifest["patches"].size() == 6, "run: six patches");
  const std::string gmsh_version = manifest["versions"]["gmsh"].get<std::string>();
  expect(gmsh_version.rfind("5.", 0) == 0, "run: gmsh 5 provider version in manifest");
  const auto& backend = manifest["stats"]["meshing"]["backend"];
  expect(backend["gmsh_version"] == gmsh_version && backend["volume"] == "gmsh-frontal",
         "run: gmsh backend recorded in stats");

  nlohmann::json names;
  {
    std::ifstream names_stream(output / "names.json");
    names = nlohmann::json::parse(names_stream);
  }
  expect(names["selections"].size() == 1, "run: names selection count");
  expect(names["selections"][0]["face_ids"].size() == 6, "run: names face ids");
  expect(names["selections"][0]["export_name"] == "walls", "run: names export name");

  auto recipe=nlohmann::json::parse(std::ifstream(directory / "recipe.json"));
  recipe["polyhedral"]={{"enabled",true},{"strategy","native"}};
  recipe["export"].push_back({{"format","vtk"},{"path","mesh.vtk"}});
  recipe["export"].push_back({{"format","solver"},{"path","solver"}});
  std::ofstream(directory / "dual.json") << recipe.dump();
  const auto dual_dir=directory / "dual";
  const auto dual=meshflow::run_recipe(directory / "dual.json",dual_dir);
  expect(dual.quality.pass && dual.quality.topology.cell_types.at("polyhedron")>0,
         "run: dual polyhedral quality");
  const auto doc=nlohmann::json::parse(std::ifstream(dual_dir/"manifest.json"));
  expect(doc["stats"]["polyhedral"]["cells_after"]==dual.cells,"run: dual stats");
  const auto solver=nlohmann::json::parse(std::ifstream(dual_dir/"solver"/"case.json"));
  expect(std::filesystem::exists(dual_dir/"solver"/solver["regions"][0]["polymesh"].get<std::string>()/"faces"),
         "run: single-region solver reference");
  expect(solver["exchange"]["weights_owner"] == "solver",
         "run: solver owns exchange weights");
  const auto solver_interfaces =
      nlohmann::json::parse(std::ifstream(dual_dir / "solver" / "interfaces.json"));
  expect(solver_interfaces["exchange"] == solver["exchange"] &&
         solver_interfaces["exchange"]["weights_owner"] == "solver",
         "run: solver interface document keeps exchange contract");
  std::ifstream vtk(dual_dir/"mesh.vtk");
  std::string text((std::istreambuf_iterator<char>(vtk)),{});
  vtk.close();  // Windows cannot remove an open fixture during cleanup.
  expect(text.find("CELL_TYPES "+std::to_string(dual.cells))!=std::string::npos &&
         text.find("\n42\n")!=std::string::npos,"run: VTK contains polyhedral cells");

  std::filesystem::remove_all(directory);
}

void test_multi_region_run() {
  const std::filesystem::path directory =
      std::filesystem::temp_directory_path() / "meshflow_native_runner_multi";
  std::filesystem::remove_all(directory);
  std::filesystem::create_directories(directory);

  // 两个 10 m 立方体沿 x=10 面贴合。
  const TopoDS_Shape left = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), 10.0, 10.0, 10.0).Shape();
  const TopoDS_Shape right = BRepPrimAPI_MakeBox(gp_Pnt(10, 0, 0), 10.0, 10.0, 10.0).Shape();
  BRepTools::Write(left, (directory / "left.brep").string().c_str());
  BRepTools::Write(right, (directory / "right.brep").string().c_str());

  const std::string recipe = R"json({
  "units": "m",
  "regions": [
    {"name": "left", "geometry": {"path": "left.brep", "format": "brep"},
     "selections": [
       {"name": "shared", "selector": {"kind": "predicate", "centroid": [10, 5, 5]},
        "patch_type": "patch", "bc_type": "interface"}
     ],
     "sizing": {"global_size": 2.0}},
    {"name": "right", "geometry": {"path": "right.brep", "format": "brep"},
     "selections": [
       {"name": "shared", "selector": {"kind": "predicate", "centroid": [10, 5, 5]},
        "patch_type": "patch", "bc_type": "interface"}
     ],
     "sizing": {"global_size": 2.0}}
  ],
  "interfaces": [
    {"name": "shared", "side_a": {"region": "left", "selection": "shared"},
     "side_b": {"region": "right", "selection": "shared"},
     "motion": "fixed", "conformity": "auto"}
  ],
  "export": [{"format": "cgns", "path": "mesh.cgns"},
             {"format": "cgns_qflux", "path": "all.cgns"},
             {"format": "solver", "path": "solver"}]
})json";
  {
    std::ofstream stream(directory / "recipe.json", std::ios::binary);
    stream << recipe;
  }

  const std::filesystem::path output = directory / "case";
  const meshflow::RunResult result = meshflow::run_recipe(directory / "recipe.json", output);
  expect(result.ok, "multi run: ok");
  expect(result.cells > 0, "multi run: cells generated");
  expect(std::filesystem::exists(output / "interfaces.json"), "multi run: interfaces written");
  expect(std::filesystem::exists(output / "regions" / "left" / "constant" / "polyMesh" / "points"),
         "multi run: left polyMesh");
  expect(std::filesystem::exists(output / "regions" / "right" / "constant" / "polyMesh" / "points"),
         "multi run: right polyMesh");
  expect(std::filesystem::exists(output / "mesh_left.cgns"), "multi run: left cgns");
  expect(std::filesystem::exists(output / "mesh_right.cgns"), "multi run: right cgns");
  expect(std::filesystem::is_regular_file(output / "all.cgns"), "multi run: combined QFlux file");
  std::ifstream zone_file(output / "regions" / "meshflow-zones.json");
  const auto zones = nlohmann::json::parse(zone_file).at("zones");
  zone_file.close();
  expect(zones.size()==2 && zones[0]["name"]=="left" && zones[1]["folder"]=="right",
         "GUI zone index follows the recipe");

  nlohmann::json interfaces;
  {
    std::ifstream stream(output / "interfaces.json");
    interfaces = nlohmann::json::parse(stream);
  }
  expect(interfaces["interfaces"].size() == 1, "multi run: one interface");
  expect(interfaces["exchange"]["weights_owner"] == "solver",
         "multi run: solver owns exchange weights");
  const auto& entry = interfaces["interfaces"][0];
  expect(entry["side_a"]["patch"] == "shared_a", "multi run: side a patch renamed");
  expect(entry["side_b"]["patch"] == "shared_b", "multi run: side b patch renamed");
  expect(entry["requested_conformity"] == "auto" &&
         entry["resolved_conformity"] == "conformal",
         "multi run: matching fixed+auto resolves conformal");
  const auto& diagnostics = entry["diagnostics"];
  expect(diagnostics["coverage_a"].get<double>() > 0.999999 &&
         diagnostics["coverage_b"].get<double>() > 0.999999 &&
         diagnostics["max_gap_a"].get<double>() <= diagnostics["tolerance"].get<double>() &&
         diagnostics["max_gap_b"].get<double>() <= diagnostics["tolerance"].get<double>() &&
         diagnostics["area_ratio"].get<double>() < 1.000001 &&
         diagnostics["size_ratio"].get<double>() < 1.000001,
         "multi run: matching interface diagnostics");
  expect(interfaces.contains("assembly") &&
         std::filesystem::exists(output / "assembly" / "constant" / "polyMesh" / "points") &&
         std::filesystem::exists(output / "assembly" / "mesh.cgns") &&
         std::filesystem::exists(output / "assembly" / "cell_regions.json"),
         "multi run: conformal assembly artifacts");

  const auto solver_case =
      nlohmann::json::parse(std::ifstream(output / "solver" / "case.json"));
  expect(solver_case["exchange"]["weights_owner"] == "solver",
         "multi run: solver case owns exchange weights");
  expect(solver_case["regions"].size() == 2 && solver_case["assembly"].contains("polymesh") &&
         solver_case["assembly"].contains("cgns") &&
         solver_case["assembly"].contains("cell_regions"),
         "multi run: solver case references regions and assembly");
  expect(nlohmann::json::parse(std::ifstream(output / "solver" / "interfaces.json")) == interfaces,
         "multi run: solver interfaces match top-level document");

  const auto manifest = nlohmann::json::parse(std::ifstream(output / "manifest.json"));
  expect(manifest["status"] == "ok" && manifest["stats"]["mode"] == "multiregion",
         "multi run: manifest status and mode");
  expect(manifest["versions"]["gmsh"].get<std::string>().rfind("5.", 0) == 0,
         "multi run: manifest reports the gmsh 5 provider");

  nlohmann::json quality;
  {
    std::ifstream stream(output / "quality.json");
    quality = nlohmann::json::parse(stream);
  }
  expect(quality["regions"].size() == 2, "multi run: region quality");

  std::filesystem::remove_all(directory);
}

nlohmann::json two_box_recipe(const std::string& motion, const std::string& conformity,
                              double left_size, double right_size) {
  auto region = [](const std::string& name, double size) {
    nlohmann::json selection;
    selection["name"] = "shared";
    selection["selector"] = {{"kind", "predicate"}, {"centroid", {10, 5, 5}}};
    selection["patch_type"] = "patch";
    selection["bc_type"] = "interface";
    nlohmann::json entry;
    entry["name"] = name;
    entry["geometry"] = {{"path", name + ".brep"}, {"format", "brep"}};
    entry["selections"] = nlohmann::json::array({selection});
    entry["sizing"] = {{"global_size", size}};
    return entry;
  };
  nlohmann::json interface;
  interface["name"] = "shared_interface";
  interface["side_a"] = {{"region", "left"}, {"selection", "shared"}};
  interface["side_b"] = {{"region", "right"}, {"selection", "shared"}};
  interface["motion"] = motion;
  interface["conformity"] = conformity;
  interface["axis"] = {0.0, 0.0, 1.0};
  interface["origin"] = {10.0, 5.0, 5.0};
  interface["angular_velocity"] = 10.0;
  nlohmann::json solver_export;
  solver_export["format"] = "solver";
  solver_export["path"] = "solver";
  nlohmann::json recipe;
  recipe["units"] = "m";
  recipe["regions"] =
      nlohmann::json::array({region("left", left_size), region("right", right_size)});
  recipe["interfaces"] = nlohmann::json::array({interface});
  recipe["export"] = nlohmann::json::array({solver_export});
  return recipe;
}

void test_interface_modes() {
  const std::filesystem::path directory =
      std::filesystem::temp_directory_path() / "meshflow_native_runner_modes";
  std::filesystem::remove_all(directory);
  std::filesystem::create_directories(directory);
  const TopoDS_Shape left = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), 10.0, 10.0, 10.0).Shape();
  const TopoDS_Shape right = BRepPrimAPI_MakeBox(gp_Pnt(10, 0, 0), 10.0, 10.0, 10.0).Shape();
  BRepTools::Write(left, (directory / "left.brep").string().c_str());
  BRepTools::Write(right, (directory / "right.brep").string().c_str());

  auto write_recipe = [&](const std::string& name, const nlohmann::json& recipe) {
    std::ofstream stream(directory / name, std::ios::binary);
    stream << recipe.dump(2);
    return directory / name;
  };
  auto parse_file = [](const std::filesystem::path& path) {
    return nlohmann::json::parse(std::ifstream(path));
  };

  // sliding + auto 必须非共形，即使两侧尺寸一致、拓扑自然匹配。
  const auto sliding_recipe =
      write_recipe("sliding.json", two_box_recipe("sliding", "auto", 2.5, 2.5));
  const auto sliding_dir = directory / "sliding_case";
  const auto sliding = meshflow::run_recipe(sliding_recipe, sliding_dir);
  expect(sliding.ok && sliding.cells > 0, "sliding: run succeeds");
  const auto sliding_interfaces = parse_file(sliding_dir / "interfaces.json");
  const auto& sliding_entry = sliding_interfaces["interfaces"][0];
  expect(sliding_entry["motion"] == "sliding" &&
         sliding_entry["requested_conformity"] == "auto" &&
         sliding_entry["resolved_conformity"] == "nonconformal",
         "sliding+auto: resolved nonconformal even with matching topology");
  expect(sliding_interfaces["exchange"]["weights_owner"] == "solver",
         "sliding: solver owns exchange weights");
  expect(!sliding_interfaces.contains("assembly") &&
         !std::filesystem::exists(sliding_dir / "assembly"),
         "sliding+auto: no conformal assembly");
  expect(sliding_entry["diagnostics"]["coverage"].get<double>() > 0.0 &&
         sliding_entry["diagnostics"]["size_ratio"].get<double>() >= 1.0,
         "sliding: interface diagnostics");

  // fixed + auto 且两侧拓扑不匹配：自动退为非共形。
  const auto mismatch_auto =
      write_recipe("mismatch_auto.json", two_box_recipe("fixed", "auto", 4.0, 2.0));
  const auto mismatch_auto_dir = directory / "mismatch_auto_case";
  const auto automatic = meshflow::run_recipe(mismatch_auto, mismatch_auto_dir);
  const auto auto_interfaces = parse_file(mismatch_auto_dir / "interfaces.json");
  expect(automatic.ok &&
         auto_interfaces["interfaces"][0]["resolved_conformity"] == "nonconformal",
         "fixed+auto mismatched topology: resolves nonconformal");
  expect(!auto_interfaces.contains("assembly"), "fixed+auto mismatch: no assembly");
  const auto& mismatch_diagnostics = auto_interfaces["interfaces"][0]["diagnostics"];
  expect(mismatch_diagnostics["size_ratio"].get<double>() > 1.2 &&
         mismatch_diagnostics["area_ratio"].get<double>() < 1.000001 &&
         mismatch_diagnostics["coverage"].get<double>() > 0.999999 &&
         mismatch_diagnostics["max_gap_a"].get<double>() <=
             mismatch_diagnostics["tolerance"].get<double>(),
         "fixed+auto mismatch: diagnostics reflect different interface sizing");

  // 强制 conformal 但拓扑不支持：必须明确失败，禁止静默降级。
  const auto forced_conformal =
      write_recipe("forced_conformal.json", two_box_recipe("fixed", "conformal", 4.0, 2.0));
  expect_throws(
      [&] { meshflow::run_recipe(forced_conformal, directory / "forced_case"); },
      "forces conformal mode", "forced conformal: explicit failure");

  std::filesystem::remove_all(directory);
}

void test_gmsh_dual_run() {
  const std::filesystem::path directory =
      std::filesystem::temp_directory_path() / "meshflow_native_runner_gmsh_dual";
  std::filesystem::remove_all(directory);
  std::filesystem::create_directories(directory);
  const TopoDS_Shape box = BRepPrimAPI_MakeBox(10.0, 10.0, 10.0).Shape();
  BRepTools::Write(box, (directory / "box.brep").string().c_str());
  const std::string recipe = R"json({
  "schema_version": "1.0",
  "units": "m",
  "geometry": {"path": "box.brep", "format": "brep"},
  "algorithm": "polyhedral",
  "polyhedral": {"enabled": true, "strategy": "native", "max_faces": 16},
  "backend": {"surface": "gmsh", "volume": "gmsh-dual", "dual": "native"},
  "sizing": {"global_size": 2.5, "min_size": 0.5},
  "selections": [
    {"name": "walls", "selector": {"kind": "predicate", "surface_type": "plane"},
     "patch_type": "wall", "bc_type": "wall"}
  ],
  "export": [
    {"format": "polymesh", "path": "constant/polyMesh"},
    {"format": "cgns", "path": "mesh.cgns"},
    {"format": "solver", "path": "solver"}
  ]
})json";
  {
    std::ofstream stream(directory / "recipe.json", std::ios::binary);
    stream << recipe;
  }
  const auto output = directory / "case";
  const auto result = meshflow::run_recipe(directory / "recipe.json", output);
  expect(result.ok && result.quality.pass, "gmsh-dual run: ok and quality passes");
  expect(result.cells > 0, "gmsh-dual run: cells generated");
  expect(std::filesystem::exists(output / "constant" / "polyMesh" / "points") &&
         std::filesystem::exists(output / "mesh.cgns") &&
         std::filesystem::exists(output / "solver" / "case.json"),
         "gmsh-dual run: exports written");
  const auto manifest = nlohmann::json::parse(std::ifstream(output / "manifest.json"));
  expect(manifest["status"] == "ok", "gmsh-dual run: manifest ok");
  expect(manifest["stats"]["cell_types"]["polyhedron"].get<long long>() == result.cells,
         "gmsh-dual run: every cell is a polyhedron");
  expect(manifest["stats"]["polyhedral"]["strategy"] == "gmsh-dual" &&
         manifest["stats"]["polyhedral"]["polyhedra"].get<long long>() == result.cells,
         "gmsh-dual run: polyhedral stats");
  const auto& backend = manifest["stats"]["meshing"]["backend"];
  expect(backend["volume"] == "gmsh-dual" &&
         backend["dual"] == "gmsh-dualmesh-voronoi" &&
         backend["plugin"] == "DualMesh" && backend["voronoi"] == false &&
         backend["polyhedra"].get<long long>() == result.cells,
         "gmsh-dual run: backend trace");
  expect(manifest["versions"]["gmsh"].get<std::string>().rfind("5.", 0) == 0,
         "gmsh-dual run: manifest records gmsh 5");
  const auto solver = nlohmann::json::parse(std::ifstream(output / "solver" / "case.json"));
  expect(solver["exchange"]["weights_owner"] == "solver",
         "gmsh-dual run: solver exchange contract");
  std::filesystem::remove_all(directory);
}

void test_gmsh_dual_boundary_layer_run() {
  const std::filesystem::path directory =
      std::filesystem::temp_directory_path() / "meshflow_native_runner_gmsh_dual_layers";
  std::filesystem::remove_all(directory);
  std::filesystem::create_directories(directory);
  const TopoDS_Shape box = BRepPrimAPI_MakeBox(10.0, 10.0, 10.0).Shape();
  BRepTools::Write(box, (directory / "box.brep").string().c_str());
  const std::string recipe = R"json({
  "schema_version": "1.0",
  "units": "m",
  "geometry": {"path": "box.brep", "format": "brep"},
  "algorithm": "polyhedral",
  "polyhedral": {"enabled": true, "strategy": "native", "max_faces": 16},
  "backend": {"surface": "gmsh", "volume": "gmsh-dual", "dual": "native",
              "parameters": {"boundary_layer": 1}},
  "sizing": {"global_size": 2.0, "min_size": 0.5},
  "selections": [
    {"name": "walls", "selector": {"kind": "predicate", "surface_type": "plane"},
     "patch_type": "wall", "bc_type": "wall"}
  ],
  "boundary_layer": {"selection": "walls", "first_layer_height": 0.1,
                     "layers": 5, "growth_ratio": 1.2, "collision_mode": "strict"},
  "export": [
    {"format": "polymesh", "path": "constant/polyMesh"},
    {"format": "cgns", "path": "mesh.cgns"},
    {"format": "solver", "path": "solver"}
  ]
})json";
  {
    std::ofstream stream(directory / "recipe.json", std::ios::binary);
    stream << recipe;
  }
  const auto output = directory / "case";
  const auto result = meshflow::run_recipe(directory / "recipe.json", output);
  expect(result.ok && result.quality.pass && result.quality.status == "ok",
         "gmsh-dual layers run: ok and quality passes");
  expect(result.cells > 0, "gmsh-dual layers run: cells generated");
  expect(std::filesystem::exists(output / "constant" / "polyMesh" / "points") &&
         std::filesystem::exists(output / "mesh.cgns") &&
         std::filesystem::exists(output / "solver" / "case.json"),
         "gmsh-dual layers run: exports written");
  const auto manifest = nlohmann::json::parse(std::ifstream(output / "manifest.json"));
  expect(manifest["status"] == "ok" && manifest["quality_status"] == "ok",
         "gmsh-dual layers run: manifest ok");
  expect(manifest["stats"]["cell_types"]["polyhedron"].get<long long>() == result.cells,
         "gmsh-dual layers run: every cell is a polyhedron");
  const auto& meshing = manifest["stats"]["meshing"];
  expect(meshing["boundary_layer"] == true &&
         meshing["layer_mode"] == "dualized-polyhedra" &&
         !meshing.contains("prism_layers"),
         "gmsh-dual layers run: meshing layer mode");
  expect(manifest["stats"]["polyhedral"]["strategy"] == "gmsh-dual" &&
         manifest["stats"]["polyhedral"]["layer_mode"] == "dualized-polyhedra" &&
         manifest["stats"]["polyhedral"]["polyhedra"].get<long long>() == result.cells &&
         manifest["stats"]["polyhedral"]["cells_before"].get<long long>() > result.cells,
         "gmsh-dual layers run: polyhedral stats");
  const auto& backend = meshing["backend"];
  expect(backend["volume"] == "gmsh-dual" &&
         backend["layer_mode"] == "dualized-polyhedra" &&
         backend["boundary_layer_sequence"] == "BoundaryLayer->DualMesh" &&
         backend["boundary_layer_plugin"] == "BoundaryLayer" &&
         backend["plugin"] == "DualMesh" &&
         backend["parent_prisms"].get<double>() > 0 &&
         backend["polyhedra"].get<long long>() == result.cells &&
         std::abs(backend["bl_size"].get<double>() - 0.1) < 1e-12 &&
         std::abs(backend["bl_ratio"].get<double>() - 1.2) < 1e-12 &&
         std::abs(backend["bl_thickness"].get<double>() - 0.74416) < 1e-9 &&
         backend["bl_surfaces"].size() == 6,
         "gmsh-dual layers run: backend trace");
  expect(manifest["quality"]["layer_mode"] == "dualized-polyhedra" &&
         manifest["quality"]["pass"] == true,
         "gmsh-dual layers run: manifest quality layer mode");
  const auto checks = nlohmann::json::parse(std::ifstream(output / "quality_checks.json"));
  expect(checks["layer_mode"] == "dualized-polyhedra" &&
         checks["criteria"]["min_twist"].get<double>() == -1.0 &&
         checks["criteria"]["non_orthogonal_warn"].get<double>() == 70.0 &&
         checks["wall_layers"].empty(),
         "gmsh-dual layers run: experimental criteria and no wall layer coverage");
  const auto quality = nlohmann::json::parse(std::ifstream(output / "quality.json"));
  expect(quality["layer_mode"] == "dualized-polyhedra",
         "gmsh-dual layers run: quality json marks layer mode");
  expect(manifest["versions"]["gmsh"].get<std::string>().rfind("5.", 0) == 0,
         "gmsh-dual layers run: manifest records gmsh 5");
  const auto solver = nlohmann::json::parse(std::ifstream(output / "solver" / "case.json"));
  expect(solver["exchange"]["weights_owner"] == "solver",
         "gmsh-dual layers run: solver exchange contract");
  std::filesystem::remove_all(directory);
}

}  // namespace

int main() {
  test_single_region_run();
  test_multi_region_run();
  test_interface_modes();
  test_gmsh_dual_run();
  test_gmsh_dual_boundary_layer_run();
  if (failures != 0) {
    std::cerr << failures << " check(s) failed\n";
    return EXIT_FAILURE;
  }
  std::cout << "runner checks passed\n";
  return EXIT_SUCCESS;
}
