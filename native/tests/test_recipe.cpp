#include <cmath>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>

#include "meshflow/providers.hpp"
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

const char* kSingleRegion = R"json({
  "schema_version": "1.0",
  "units": "mm",
  "geometry": {"path": "part.step", "format": "step"},
  "algorithm": "netgen",
  "selections": [
    {"name": "inlet", "selector": {"kind": "cad_face", "face_id": 3},
     "patch_type": "patch", "bc_type": "inflow"}
  ],
  "sizing": {"global_size": 2.5, "min_size": 0.5, "growth": 1.2,
             "local": [{"selection": "inlet", "size": 0.4}]},
  "polyhedral": {"enabled": true, "strategy": "native", "max_faces": 12},
  "export": [{"format": "polymesh", "path": "constant/polyMesh"}]
})json";

const char* kMultiRegion = R"json({
  "schema_version": "1.0",
  "units": "m",
  "regions": [
    {
      "name": "rotor",
      "geometry": {"path": "rotor.brep", "format": "brep"},
      "selections": [
        {"name": "rotor_walls"},
        {"name": "rotor_interface", "selector": {"kind": "cad_face", "face_id": 1},
         "patch_type": "patch", "bc_type": "interface"}
      ],
      "sizing": {"global_size": 0.22, "min_size": 0.04},
      "boundary_layer": {"selection": "rotor_walls", "first_layer_height": 0.01,
                         "layers": 2, "growth_ratio": 1.3}
    },
    {
      "name": "stator",
      "geometry": {"path": "stator.brep", "format": "brep"},
      "selections": [
        {"name": "stator_walls"},
        {"name": "stator_interface", "selector": {"kind": "cad_face", "face_id": 4},
         "patch_type": "patch", "bc_type": "interface"}
      ],
      "sizing": {"global_size": 0.36}
    }
  ],
  "interfaces": [
    {
      "name": "fan_interface",
      "side_a": {"region": "rotor", "selection": "rotor_interface"},
      "side_b": {"region": "stator", "selection": "stator_interface"},
      "motion": "sliding",
      "conformity": "auto",
      "axis": [1.0, 0.0, 0.0],
      "origin": [0.0, 0.0, 0.0],
      "angular_velocity": 20.0
    }
  ],
  "export": [{"format": "solver", "path": "solver"}]
})json";

void test_parallel_threads() {
  // 合法并行核心数：写入 Recipe.threads。
  const meshflow::Recipe recipe = meshflow::parse_recipe(
      R"json({"schema_version":"1.0","geometry":{"path":"box.step"},"parallel":{"threads":8}})json");
  expect(recipe.threads == 8, "parallel: threads parsed");
  const meshflow::Recipe inherited = meshflow::parse_recipe(
      R"json({"schema_version":"1.0","geometry":{"path":"box.step"}})json");
  expect(inherited.threads == 0, "parallel: threads defaults to inherit");
  expect_throws([] { meshflow::parse_recipe(R"({"parallel":{"threads":4294967297},"geometry":{"path":"box.step"}})"); },
      "parallel.threads", "parallel: reject before narrowing");
  // 非整数、越界与未知字段必须拒绝。
  expect_throws([] { meshflow::parse_recipe(
      R"json({"schema_version":"1.0","geometry":{"path":"box.step"},"parallel":{"threads":0}})json"); },
      "parallel.threads", "parallel: zero rejected");
  expect_throws([] { meshflow::parse_recipe(
      R"json({"schema_version":"1.0","geometry":{"path":"box.step"},"parallel":{"threads":1.5}})json"); },
      "parallel.threads", "parallel: fractional rejected");
  expect_throws([] { meshflow::parse_recipe(
      R"json({"schema_version":"1.0","geometry":{"path":"box.step"},"parallel":{"threads":1025}})json"); },
      "parallel.threads", "parallel: too large rejected");
  expect_throws([] { meshflow::parse_recipe(
      R"json({"schema_version":"1.0","geometry":{"path":"box.step"},"parallel":{"extra":2}})json"); },
      "unknown parallel field", "parallel: unknown key rejected");
}

void test_single_region_defaults() {
  const meshflow::Recipe recipe = meshflow::parse_recipe(kSingleRegion);
  expect(recipe.units == "mm", "single: units parsed");
  expect(recipe.geometry.has_value(), "single: geometry present");
  expect(recipe.geometry->path == "part.step", "single: geometry path");
  expect(recipe.geometry->format == std::optional<std::string>("step"), "single: geometry format");
  expect(recipe.selections.size() == 1, "single: selection count");
  expect(recipe.selections[0].bc_type == "inflow", "single: bc type");
  expect(recipe.selections[0].selector.face_id == std::optional<int>(3), "single: selector face id");
  expect(recipe.sizing.global_size == std::optional<double>(2.5), "single: global size");
  expect(recipe.sizing.local.size() == 1, "single: local sizing count");
  const auto graded = meshflow::parse_recipe(R"json({"geometry":{"path":"box.step"},
    "sizing":{"growth":1.1,"disks":[{"center":[1,2,3],"normal":[0,-2,0],"size":0.7,"radius":4}]}})json");
  expect(graded.sizing.growth == 1.1 && graded.sizing.disks.size()==1 &&
         graded.sizing.disks.front().normal.y==-2, "finite disk sizing");
  expect_throws([] { meshflow::parse_recipe(R"({"geometry":{"path":"x.step"},"sizing":{"growth":0.9}})"); },
                "growth", "invalid growth");
  expect_throws([] { meshflow::parse_recipe(R"({"geometry":{"path":"x.step"},"sizing":{"growth":1.12,
    "disks":[{"center":[0,0,0],"normal":[0,0,0],"size":0.8,"radius":5}]}})"); },"normal", "zero disk axis");
  expect(recipe.sizing.local[0].size == 0.4, "single: local sizing size");
  expect(recipe.polyhedral.enabled, "single: polyhedral enabled");
  expect(recipe.polyhedral.strategy == "native", "single: polyhedral strategy");
  expect(recipe.polyhedral.max_faces == 12, "single: polyhedral max faces");
  expect(recipe.export_specs.size() == 1, "single: export count");
  expect(!recipe.boundary_layer.has_value(), "single: boundary layer default empty");
  expect(recipe.interfaces.empty(), "single: interfaces default empty");
}

void test_multi_region_contract() {
  const meshflow::Recipe recipe = meshflow::parse_recipe(kMultiRegion);
  expect(recipe.geometry == std::nullopt, "multi: no global geometry");
  expect(recipe.regions.size() == 2, "multi: region count");
  expect(recipe.regions[0].name == "rotor", "multi: first region name");
  expect(recipe.regions[1].selections.size() == 2, "multi: selection count");
  expect(recipe.regions[0].boundary_layer.has_value(), "multi: boundary layer present");
  expect(recipe.regions[0].boundary_layer->layers == 2, "multi: boundary layer count");
  expect(std::abs(recipe.regions[0].boundary_layer->growth_ratio - 1.3) < 1e-12,
         "multi: boundary layer growth");
  expect(recipe.regions[1].polyhedral.max_faces == 16, "multi: polyhedral default max faces");
  expect(!recipe.regions[1].polyhedral.enabled, "multi: polyhedral default disabled");
  expect(recipe.selections.empty(), "multi: global selections default empty");

  expect(recipe.interfaces.size() == 1, "multi: interface count");
  const meshflow::Interface& interface = recipe.interfaces[0];
  expect(interface.name == "fan_interface", "multi: interface name");
  expect(interface.motion == "sliding", "multi: interface motion");
  expect(interface.axis.has_value() && interface.axis->x == 1.0, "multi: interface axis");
  expect(std::abs(interface.angular_velocity - 20.0) < 1e-12, "multi: angular velocity");
  expect(interface.side_b.region == "stator", "multi: side b region");

  // 默认值必须落在固定/自动上，才能驱动 mrf/fixed + auto → 共形 的判定。
  meshflow::Recipe defaults = meshflow::parse_recipe(kMultiRegion);
  defaults.interfaces[0].motion = "fixed";
  defaults.interfaces[0].axis.reset();
  defaults.interfaces[0].origin.reset();
  meshflow::validate_recipe(defaults);
}

void test_validation_failures() {
  expect_throws(
      [] {
        meshflow::parse_recipe(R"json({"schema_version": "1.0"})json");
      },
      "either geometry or at least one region", "validate: empty recipe");

  expect_throws(
      [] {
        meshflow::parse_recipe(R"json({
          "geometry": {"path": "a.step"},
          "regions": [{"name": "r", "geometry": {"path": "b.step"}}]
        })json");
      },
      "either geometry or at least one region", "validate: geometry and regions");

  expect_throws(
      [] {
        meshflow::parse_recipe(R"json({
          "geometry": {"path": "a.step"},
          "interfaces": [{
            "name": "i",
            "side_a": {"region": "a", "selection": "x"},
            "side_b": {"region": "b", "selection": "y"}
          }]
        })json");
      },
      "single-region recipes cannot define interfaces", "validate: single region interface");

  expect_throws(
      [] {
        meshflow::parse_recipe(R"json({
          "regions": [
            {"name": "r", "geometry": {"path": "a.step"}},
            {"name": "r", "geometry": {"path": "b.step"}}
          ]
        })json");
      },
      "region names must be unique", "validate: duplicate region");

  expect_throws(
      [] {
        meshflow::parse_recipe(R"json({
          "regions": [
            {"name": "a", "geometry": {"path": "a.step"},
             "selections": [{"name": "s"}, {"name": "s"}]},
            {"name": "b", "geometry": {"path": "b.step"}}
          ]
        })json");
      },
      "selection names in region 'a' must be unique", "validate: duplicate selection");

  expect_throws(
      [] {
        meshflow::parse_recipe(R"json({
          "regions": [
            {"name": "a", "geometry": {"path": "a.step"},
             "selections": [{"name": "wall"}]},
            {"name": "b", "geometry": {"path": "b.step"},
             "selections": [{"name": "wall"}]}
          ],
          "interfaces": [{
            "name": "i",
            "side_a": {"region": "a", "selection": "wall"},
            "side_b": {"region": "missing", "selection": "wall"}
          }]
        })json");
      },
      "references unknown region 'missing'", "validate: unknown interface region");

  expect_throws(
      [] {
        meshflow::parse_recipe(R"json({
          "regions": [
            {"name": "a", "geometry": {"path": "a.step"},
             "selections": [{"name": "wall"}]},
            {"name": "b", "geometry": {"path": "b.step"},
             "selections": [{"name": "wall"}]}
          ],
          "interfaces": [{
            "name": "i",
            "side_a": {"region": "a", "selection": "wall"},
            "side_b": {"region": "b", "selection": "wall"},
            "motion": "sliding",
            "conformity": "conformal",
            "axis": [0, 0, 1],
            "origin": [0, 0, 0]
          }]
        })json");
      },
      "sliding interfaces do not support forced conformal mode",
      "validate: sliding conformal");

  expect_throws(
      [] {
        meshflow::parse_recipe(R"json({
          "regions": [
            {"name": "a", "geometry": {"path": "a.step"},
             "selections": [{"name": "wall"}]},
            {"name": "b", "geometry": {"path": "b.step"},
             "selections": [{"name": "wall"}]}
          ],
          "interfaces": [{
            "name": "i",
            "side_a": {"region": "a", "selection": "wall"},
            "side_b": {"region": "b", "selection": "wall"},
            "motion": "mrf"
          }]
        })json");
      },
      "requires a three-component axis", "validate: mrf requires axis");

  expect_throws(
      [] {
        meshflow::parse_recipe(R"json({
          "regions": [
            {"name": "a", "geometry": {"path": "a.step"},
             "selections": [{"name": "wall"}]},
            {"name": "b", "geometry": {"path": "b.step"},
             "selections": [{"name": "wall"}]}
          ],
          "interfaces": [{
            "name": "i",
            "side_a": {"region": "a", "selection": "wall"},
            "side_b": {"region": "b", "selection": "wall"},
            "conformity": "strict"
          }]
        })json");
      },
      "invalid value 'strict'", "validate: bad enum");

  expect_throws(
      [] {
        meshflow::parse_recipe("{not json");
      },
      "invalid recipe JSON", "validate: broken json");
}

void test_load_recipe_missing_file() {
  expect_throws(
      [] {
        meshflow::load_recipe("does_not_exist_recipe.json");
      },
      "cannot read recipe", "load: missing file");
}

}  // namespace

int main() {
  test_parallel_threads();
  test_single_region_defaults();
  expect(meshflow::parse_recipe(kSingleRegion).backend.volume=="auto","legacy recipe stays auto");
  auto independent=meshflow::parse_recipe(R"({"geometry":{"path":"box.step","format":"step"},"backend":{"surface":"gmsh","volume":"netgen","dual":"foam14"}})");
  expect(independent.backend.volume=="netgen" && independent.backend.dual=="foam14","backend selector lost");
  expect_throws([] {meshflow::parse_recipe(R"({"geometry":{"path":"box.step","format":"step"},"backend":{"volume":"typo"}})");},"backend.volume","unknown engine");
  expect_throws([] {meshflow::parse_recipe(R"({"geometry":{"path":"box.step","format":"step"},"backend":{"surface":"netgen"}})");},"volume=netgen","incompatible surface");
  expect_throws([] {meshflow::parse_recipe(R"({"geometry":{"path":"box.step","format":"step"},"backend":{"command":"path"}})");},"unknown backend","no executable in recipe");
  const auto gmsh_dual = meshflow::parse_recipe(R"({"geometry":{"path":"box.step"},"algorithm":"polyhedral","polyhedral":{"enabled":true,"strategy":"native"},"backend":{"surface":"gmsh","volume":"gmsh-dual","dual":"native","parameters":{"voronoi":1}}})");
  expect(gmsh_dual.backend.volume=="gmsh-dual" && gmsh_dual.backend.parameters.at("voronoi")==1.0,
         "backend: gmsh-dual parsed with parameters");
  meshflow::providers::validate({meshflow::Backend{"gmsh","gmsh-dual","native",{}}}, false, false);
  expect_throws([] { meshflow::providers::validate({meshflow::Backend{"gmsh","gmsh-dual","native",{}}}, true, false); },
                "layers", "gmsh-dual rejects boundary layers");
  expect_throws([] { meshflow::providers::validate({meshflow::Backend{"gmsh","gmsh-dual","native",{{"voronoi",2.0}}}}, false, false); },
                "voronoi", "gmsh-dual validates parameters");
  const auto gmsh_dual_layers = meshflow::parse_recipe(R"({"geometry":{"path":"box.step"},"algorithm":"polyhedral","polyhedral":{"enabled":true,"strategy":"native"},"backend":{"surface":"gmsh","volume":"gmsh-dual","dual":"native","parameters":{"boundary_layer":1}},"boundary_layer":{"selection":"walls","first_layer_height":0.1,"layers":5,"growth_ratio":1.2}})");
  expect(gmsh_dual_layers.backend.parameters.at("boundary_layer") == 1.0 &&
         gmsh_dual_layers.boundary_layer.has_value() &&
         meshflow::providers::gmsh_dual_boundary_layer(gmsh_dual_layers.backend),
         "backend: gmsh-dual boundary layer experiment parsed");
  const meshflow::Backend dual_layers{"gmsh", "gmsh-dual", "native", {{"boundary_layer", 1.0}}};
  meshflow::providers::validate(dual_layers, true, false);
  expect_throws([&] { meshflow::providers::validate(dual_layers, false, false); },
                "boundary_layer", "gmsh-dual experimental switch requires boundary_layer recipe");
  expect_throws([] { meshflow::providers::validate(
                         {meshflow::Backend{"gmsh", "gmsh-dual", "native", {{"boundary_layer", 2.0}}}}, true, false); },
                "boundary_layer", "gmsh-dual experimental switch must be 0 or 1");
  expect_throws([] { meshflow::providers::validate(
                         {meshflow::Backend{"gmsh", "gmsh-dual", "native", {{"boundary_layer", 0.0}}}}, true, false); },
                "layers", "gmsh-dual boundary_layer=0 rejects layers");
  expect_throws([] { meshflow::providers::validate(
                         {meshflow::Backend{"gmsh", "auto", "native", {{"boundary_layer", 1.0}}}}, false, false); },
                "parameters", "boundary_layer switch is gmsh-dual only");
  expect_throws([] { meshflow::parse_recipe(R"({"geometry":{"path":"box.step"},"algorithm":"polyhedral","backend":{"volume":"gmsh-dual","parameters":{"boundary_layer":"gmsh-plugin"}}})"); },
                "parameter", "boundary_layer switch must be numeric");
  const auto gmsh_hybrid = meshflow::parse_recipe(R"({"geometry":{"path":"box.step"},"algorithm":"netgen","backend":{"surface":"gmsh","volume":"gmsh-hybrid","dual":"native"}})");
  const auto gmsh_hex = meshflow::parse_recipe(R"({"geometry":{"path":"box.step"},"algorithm":"netgen","backend":{"surface":"gmsh","volume":"gmsh-hex","dual":"native"}})");
  expect(gmsh_hybrid.backend.volume=="gmsh-hybrid" && gmsh_hex.backend.volume=="gmsh-hex" &&
         meshflow::providers::gmsh_hex_mesh(gmsh_hybrid.backend) &&
         meshflow::providers::gmsh_hex_mesh(gmsh_hex.backend),
         "backend: gmsh hybrid and all-hex volumes parsed");
  meshflow::providers::validate(gmsh_hybrid.backend, false, false);
  meshflow::providers::validate(gmsh_hex.backend, false, false);
  expect_throws([&] { meshflow::providers::validate(gmsh_hybrid.backend, true, false); },
                "layers", "gmsh-hybrid rejects boundary layers");
  expect_throws([&] { meshflow::providers::validate(
                         {meshflow::Backend{"gmsh", "gmsh-hex", "native", {{"voronoi", 1.0}}}}, false, false); },
                "parameters", "gmsh-hex rejects provider parameters");
  test_multi_region_contract();
  test_validation_failures();
  test_load_recipe_missing_file();
  if (failures != 0) {
    std::cerr << failures << " check(s) failed\n";
    return EXIT_FAILURE;
  }
  std::cout << "recipe checks passed\n";
  return EXIT_SUCCESS;
}
