#include "meshflow/paths.hpp"
#include "meshflow/recipe.hpp"

#include <algorithm>
#include <fstream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

#include <nlohmann/json.hpp>

namespace meshflow {
namespace {

using json = nlohmann::json;

[[noreturn]] void fail(const std::string& message) { throw std::invalid_argument(message); }

std::string context(const std::string& where, const std::string& message) {
  return where.empty() ? message : where + ": " + message;
}

const json& field(const json& object, const char* key) { return object.at(key); }

bool has_value(const json& object, const char* key) {
  const auto iterator = object.find(key);
  return iterator != object.end() && !iterator->is_null();
}

std::string as_string(const json& value, const std::string& where) {
  if (!value.is_string()) {
    throw std::runtime_error(context(where, "expected a string"));
  }
  return value.get<std::string>();
}

double as_number(const json& value, const std::string& where) {
  if (!value.is_number()) {
    throw std::runtime_error(context(where, "expected a number"));
  }
  return value.get<double>();
}

int as_integer(const json& value, const std::string& where) {
  if (!value.is_number_integer()) {
    throw std::runtime_error(context(where, "expected an integer"));
  }
  return value.get<int>();
}

Vec3 as_vec3(const json& value, const std::string& where) {
  if (!value.is_array() || value.size() != 3) {
    throw std::runtime_error(context(where, "expected three components"));
  }
  Vec3 vector;
  vector.x = as_number(value[0], where);
  vector.y = as_number(value[1], where);
  vector.z = as_number(value[2], where);
  return vector;
}

void check_choice(const std::string& value, std::initializer_list<const char*> allowed,
                  const std::string& where) {
  for (const char* option : allowed) {
    if (value == option) {
      return;
    }
  }
  std::string joined;
  for (const char* option : allowed) {
    if (!joined.empty()) {
      joined += ", ";
    }
    joined += option;
  }
  throw std::runtime_error(context(where, "invalid value '" + value + "' (allowed: " + joined + ")"));
}

Selector parse_selector(const json& object, const std::string& where) {
  Selector selector;
  if (has_value(object, "kind")) {
    selector.kind = as_string(field(object, "kind"), where + ".kind");
    check_choice(selector.kind, {"cad_face", "predicate", "region"}, where + ".kind");
  }
  if (has_value(object, "face_id")) {
    selector.face_id = as_integer(field(object, "face_id"), where + ".face_id");
  }
  if (has_value(object, "face_ids")) {
    for (const json& item : field(object, "face_ids")) {
      selector.face_ids.push_back(as_integer(item, where + ".face_ids"));
    }
  }
  if (has_value(object, "surface_type")) {
    selector.surface_type = as_string(field(object, "surface_type"), where + ".surface_type");
  }
  if (has_value(object, "min_area")) {
    selector.min_area = as_number(field(object, "min_area"), where + ".min_area");
  }
  if (has_value(object, "max_area")) {
    selector.max_area = as_number(field(object, "max_area"), where + ".max_area");
  }
  if (has_value(object, "centroid")) {
    selector.centroid = as_vec3(field(object, "centroid"), where + ".centroid");
  }
  if (has_value(object, "centroid_tol")) {
    selector.centroid_tol = as_number(field(object, "centroid_tol"), where + ".centroid_tol");
  }
  if (has_value(object, "bbox")) {
    const json& bbox = field(object, "bbox");
    if (!bbox.is_array() || bbox.size() != 6) {
      throw std::runtime_error(context(where + ".bbox", "expected six components"));
    }
    for (const json& item : bbox) {
      selector.bbox.push_back(as_number(item, where + ".bbox"));
    }
  }
  return selector;
}

Selection parse_selection(const json& object, const std::string& where) {
  Selection selection;
  if (!has_value(object, "name")) {
    throw std::runtime_error(context(where, "missing selection name"));
  }
  selection.name = as_string(field(object, "name"), where + ".name");
  if (has_value(object, "patch_name")) {
    selection.patch_name = as_string(field(object, "patch_name"), where + ".patch_name");
    const auto& s = selection.patch_name;
    if (s.empty() || s.size()>32 || s.find_first_not_of("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_.-")!=std::string::npos ||
        std::string("0123456789.-").find(s.front())!=std::string::npos)
      throw std::invalid_argument(where+".patch_name: use a portable CGNS name [A-Za-z_][A-Za-z0-9_.-]{0,31}");
  }
  if (has_value(object, "selector")) {
    selection.selector = parse_selector(field(object, "selector"), where + ".selector");
  }
  if (has_value(object, "patch_type")) {
    selection.patch_type = as_string(field(object, "patch_type"), where + ".patch_type");
    check_choice(selection.patch_type, {"wall", "patch", "symmetry", "empty", "cyclic"},
                 where + ".patch_type");
  }
  if (has_value(object, "bc_type")) {
    selection.bc_type = as_string(field(object, "bc_type"), where + ".bc_type");
    check_choice(selection.bc_type,
                 {"wall", "inflow", "outflow", "symmetry", "farfield", "interface", "generic"},
                 where + ".bc_type");
  }
  return selection;
}

Sizing parse_sizing(const json& object, const std::string& where) {
  Sizing sizing;
  if (has_value(object, "global_size")) {
    sizing.global_size = as_number(field(object, "global_size"), where + ".global_size");
  }
  if (has_value(object, "min_size")) {
    sizing.min_size = as_number(field(object, "min_size"), where + ".min_size");
  }
  if (has_value(object, "growth")) {
    sizing.growth = as_number(field(object, "growth"), where + ".growth");
    if (!(*sizing.growth >= 1.0)) fail(context(where, "growth must be >= 1"));
  }
  if (has_value(object, "disks")) {
    const auto& disks = field(object,"disks");
    if (!disks.is_array()) fail(context(where, "disks must be an array"));
    for (const auto& item : disks) {
      SizingDisk disk{as_vec3(field(item,"center"), where + ".disks.center"),
                      as_vec3(field(item,"normal"), where + ".disks.normal"),
                      as_number(field(item,"radius"), where + ".disks.radius"),
                      as_number(field(item,"size"), where + ".disks.size")};
      if (!(disk.radius > 0 && disk.size > 0 && norm(disk.normal) > 0))
        fail(context(where, "disk requires positive radius and size and a nonzero normal"));
      sizing.disks.push_back(disk);
    }
    if (!sizing.disks.empty() && !sizing.growth) fail(context(where, "disks require growth"));
  }
  if (has_value(object, "local")) {
    for (const json& item : field(object, "local")) {
      LocalSizing local;
      local.selection = as_string(field(item, "selection"), where + ".local.selection");
      local.size = as_number(field(item, "size"), where + ".local.size");
      sizing.local.push_back(local);
    }
  }
  return sizing;
}

BoundaryLayer parse_boundary_layer(const json& object, const std::string& where) {
  BoundaryLayer layer;
  if (!has_value(object, "selection")) {
    throw std::runtime_error(context(where, "missing boundary layer selection"));
  }
  layer.selection = as_string(field(object, "selection"), where + ".selection");
  if (has_value(object, "first_layer_height")) {
    layer.first_layer_height =
        as_number(field(object, "first_layer_height"), where + ".first_layer_height");
  }
  if (has_value(object, "layers")) {
    layer.layers = as_integer(field(object, "layers"), where + ".layers");
  }
  if (has_value(object, "growth_ratio")) {
    layer.growth_ratio = as_number(field(object, "growth_ratio"), where + ".growth_ratio");
  }
  if (has_value(object, "total_thickness")) {
    layer.total_thickness =
        as_number(field(object, "total_thickness"), where + ".total_thickness");
  }
  if (has_value(object,"collision_mode")) {
    layer.collision_mode=as_string(field(object,"collision_mode"),where+".collision_mode");
    if (layer.collision_mode!="strict" && layer.collision_mode!="compress" && layer.collision_mode!="stair")
      throw std::invalid_argument(context(where,"collision_mode must be strict, compress or stair"));
  }
  if (has_value(object,"min_layers")) layer.min_layers=as_integer(field(object,"min_layers"),where+".min_layers");
  if (has_value(object,"gap_factor")) layer.gap_factor=as_number(field(object,"gap_factor"),where+".gap_factor");
  if (layer.min_layers<1 || layer.min_layers>layer.layers || !(layer.gap_factor>=0 && layer.gap_factor<=5))
    throw std::runtime_error(context(where,"require 1 <= min_layers <= layers and 0 <= gap_factor <= 5"));
  if (has_value(object,"terminate_at_features")) {
    layer.terminate_at_features=field(object,"terminate_at_features").get<bool>();
    if (layer.terminate_at_features && layer.collision_mode!="stair")
      throw std::invalid_argument("terminate_at_features requires stair mode");
  }
  if (has_value(object,"honeycomb")) layer.honeycomb=field(object,"honeycomb").get<bool>();
  if (has_value(object,"polygon_walls")) layer.polygon_walls=field(object,"polygon_walls").get<bool>();
  if (layer.polygon_walls && !layer.honeycomb) throw std::invalid_argument("polygon_walls requires honeycomb");
  if (layer.honeycomb && (!layer.terminate_at_features || layer.layers<2))
    throw std::invalid_argument("honeycomb requires stair mode, feature termination and at least two layers");
  return layer;
}

Polyhedral parse_polyhedral(const json& object, const std::string& where) {
  Polyhedral polyhedral;
  if (has_value(object, "enabled")) {
    polyhedral.enabled = field(object, "enabled").get<bool>();
  }
  if (has_value(object, "strategy")) {
    polyhedral.strategy = as_string(field(object, "strategy"), where + ".strategy");
    check_choice(polyhedral.strategy, {"agglomerate", "native", "none"}, where + ".strategy");
  }
  if (has_value(object, "max_faces")) {
    polyhedral.max_faces = as_integer(field(object, "max_faces"), where + ".max_faces");
  }
  return polyhedral;
}

ExportSpec parse_export(const json& object, const std::string& where) {
  ExportSpec spec;
  spec.format = as_string(field(object, "format"), where + ".format");
  check_choice(spec.format, {"polymesh", "cgns", "cgns_qflux", "cgns_compat", "solver", "vtk"},
               where + ".format");
  spec.path = as_string(field(object, "path"), where + ".path");
  return spec;
}

GeometrySpec parse_geometry(const json& object, const std::string& where) {
  GeometrySpec geometry;
  if (!has_value(object, "path")) {
    throw std::runtime_error(context(where, "missing geometry path"));
  }
  geometry.path = as_string(field(object, "path"), where + ".path");
  if (has_value(object, "format")) {
    geometry.format = as_string(field(object, "format"), where + ".format");
    check_choice(*geometry.format, {"step", "brep", "iges"}, where + ".format");
  }
  if (has_value(object,"solid_id")) {
    geometry.solid_id=as_integer(field(object,"solid_id"),where+".solid_id");
    if (geometry.solid_id<=0) throw std::invalid_argument("solid_id must be positive");
  }
  if (has_value(object,"bounded_faces")) {
    const auto& ids=field(object,"bounded_faces");
    if (!ids.is_array()) throw std::invalid_argument("bounded_faces must be an array of local face IDs");
    for (const auto& item:ids) geometry.bounded_faces.push_back(as_integer(item,where+".bounded_faces"));
  }
  return geometry;
}

Backend parse_backend(const json& data) {
  Backend b;
  if(!data.is_object())fail("backend must be an object");
  for(auto it=data.begin();it!=data.end();++it){
    const auto& k=it.key();
    if(k=="parameters"){
      if(!it->is_object())fail("backend.parameters must be numeric fields");
      for(auto& [n,v]:it->items()){
        if(!v.is_number() || !std::isfinite(v.get<double>()))fail("invalid backend parameter");
        b.parameters.emplace(n,v.get<double>());
      }
      continue;
    }
    auto x=as_string(it.value(),"backend."+k);
    if(k=="surface"){if(!x.starts_with("ext-"))check_choice(x,{"gmsh","netgen"},"backend.surface");b.surface=x;}
    else if(k=="volume"){if(!x.starts_with("ext-"))check_choice(x,{"auto","gmsh-delaunay","gmsh-frontal","gmsh-dual","gmsh-hybrid","gmsh-hex","netgen"},"backend.volume");b.volume=x;}
    else if(k=="dual"){check_choice(x,{"native","foam14"},"backend.dual");b.dual=x;}
    else fail("unknown backend field: "+k);
  }
  if(b.surface=="netgen" && b.volume!="netgen")fail("Netgen OCC requires explicit volume=netgen");
  return b;
}

Region parse_region(const json& object, const std::string& where) {
  Region region;
  if(has_value(object,"backend"))region.backend=parse_backend(object.at("backend"));
  if (!has_value(object, "name")) {
    throw std::runtime_error(context(where, "missing region name"));
  }
  region.name = as_string(field(object, "name"), where + ".name");
  if (!has_value(object, "geometry")) {
    throw std::runtime_error(context(where, "missing region geometry"));
  }
  region.geometry = parse_geometry(field(object, "geometry"), where + ".geometry");
  if (has_value(object, "algorithm")) {
    region.algorithm = as_string(field(object, "algorithm"), where + ".algorithm");
    check_choice(region.algorithm, {"netgen", "cartesian", "polyhedral"}, where + ".algorithm");
  }
  if (has_value(object, "selections")) {
    for (const json& item : field(object, "selections")) {
      region.selections.push_back(parse_selection(item, where + ".selections"));
    }
  }
  if (has_value(object, "sizing")) {
    region.sizing = parse_sizing(field(object, "sizing"), where + ".sizing");
  }
  if (has_value(object, "boundary_layer")) {
    region.boundary_layer =
        parse_boundary_layer(field(object, "boundary_layer"), where + ".boundary_layer");
  }
  if (has_value(object, "polyhedral")) {
    region.polyhedral = parse_polyhedral(field(object, "polyhedral"), where + ".polyhedral");
  }
  return region;
}

InterfaceSide parse_side(const json& object, const std::string& where) {
  InterfaceSide side;
  side.region = as_string(field(object, "region"), where + ".region");
  side.selection = as_string(field(object, "selection"), where + ".selection");
  return side;
}

Interface parse_interface(const json& object, const std::string& where) {
  Interface interface;
  if (!has_value(object, "name")) {
    throw std::runtime_error(context(where, "missing interface name"));
  }
  interface.name = as_string(field(object, "name"), where + ".name");
  interface.side_a = parse_side(field(object, "side_a"), where + ".side_a");
  interface.side_b = parse_side(field(object, "side_b"), where + ".side_b");
  if (has_value(object, "motion")) {
    interface.motion = as_string(field(object, "motion"), where + ".motion");
    check_choice(interface.motion, {"fixed", "mrf", "sliding"}, where + ".motion");
  }
  if (has_value(object, "conformity")) {
    interface.conformity = as_string(field(object, "conformity"), where + ".conformity");
    check_choice(interface.conformity, {"auto", "conformal", "nonconformal"},
                 where + ".conformity");
  }
  if (has_value(object, "axis")) {
    interface.axis = as_vec3(field(object, "axis"), where + ".axis");
  }
  if (has_value(object, "origin")) {
    interface.origin = as_vec3(field(object, "origin"), where + ".origin");
  }
  if (has_value(object, "angular_velocity")) {
    interface.angular_velocity =
        as_number(field(object, "angular_velocity"), where + ".angular_velocity");
  }
  return interface;
}

}  // namespace

Recipe parse_recipe(const std::string& json_text) {
  json root;
  try {
    root = json::parse(json_text);
  } catch (const json::parse_error& error) {
    throw std::runtime_error(std::string("invalid recipe JSON: ") + error.what());
  }
  if (!root.is_object()) {
    throw std::runtime_error("invalid recipe JSON: root must be an object");
  }

  Recipe recipe;
  if (has_value(root, "schema_version")) {
    recipe.schema_version = as_string(field(root, "schema_version"), "schema_version");
  }
  if (has_value(root, "parallel")) {
    const json& parallel = field(root, "parallel");
    if (!parallel.is_object()) fail("parallel must be an object");
    for (auto it = parallel.begin(); it != parallel.end(); ++it) {
      if (it.key() != "threads") fail("unknown parallel field: " + it.key());
    }
    if (has_value(parallel, "threads")) {
      const json& threads = field(parallel, "threads");
      if (!threads.is_number_integer()) fail("parallel.threads must be an integer");
      if (threads < 1 || threads > 1024) fail("parallel.threads must be between 1 and 1024");
      recipe.threads = threads.get<int>();
    }
  }
  if (has_value(root, "units")) {
    recipe.units = as_string(field(root, "units"), "units");
    check_choice(recipe.units, {"mm", "cm", "m", "in"}, "units");
  }
  if (has_value(root, "geometry")) {
    recipe.geometry = parse_geometry(field(root, "geometry"), "geometry");
  }
  if(has_value(root,"backend")){
    if(has_value(root,"regions") && !root.at("regions").empty())fail("set backend per region, not on the multi-region root");
    recipe.backend=parse_backend(root.at("backend"));
  }
  if (has_value(root, "algorithm")) {
    recipe.algorithm = as_string(field(root, "algorithm"), "algorithm");
    check_choice(recipe.algorithm, {"netgen", "cartesian", "polyhedral"}, "algorithm");
  }
  if (has_value(root, "selections")) {
    for (const json& item : field(root, "selections")) {
      recipe.selections.push_back(parse_selection(item, "selections"));
    }
  }
  if (has_value(root, "sizing")) {
    recipe.sizing = parse_sizing(field(root, "sizing"), "sizing");
  }
  if (has_value(root, "boundary_layer")) {
    recipe.boundary_layer = parse_boundary_layer(field(root, "boundary_layer"), "boundary_layer");
  }
  if (has_value(root, "polyhedral")) {
    recipe.polyhedral = parse_polyhedral(field(root, "polyhedral"), "polyhedral");
  }
  if (has_value(root, "regions")) {
    for (const json& item : field(root, "regions")) {
      recipe.regions.push_back(parse_region(item, "regions"));
    }
  }
  if (has_value(root, "interfaces")) {
    for (const json& item : field(root, "interfaces")) {
      recipe.interfaces.push_back(parse_interface(item, "interfaces"));
    }
  }
  if (has_value(root, "export")) {
    for (const json& item : field(root, "export")) {
      recipe.export_specs.push_back(parse_export(item, "export"));
    }
  }
  validate_recipe(recipe);
  return recipe;
}

Recipe load_recipe(const std::filesystem::path& path) {
  std::ifstream stream(path, std::ios::binary);
  if (!stream) {
    throw std::runtime_error("cannot read recipe " + utf8(path));
  }
  std::ostringstream buffer;
  buffer << stream.rdbuf();
  return parse_recipe(buffer.str());
}

void validate_recipe(const Recipe& recipe) {
  // 与 Python 端 Recipe.validate_topology 的约束一一对应。
  if (recipe.geometry.has_value() != recipe.regions.empty()) {
    fail("recipe must define either geometry or at least one region");
  }
  if (recipe.geometry.has_value() && !recipe.interfaces.empty()) {
    fail("single-region recipes cannot define interfaces");
  }

  std::set<std::string> region_names;
  for (const Region& region : recipe.regions) {
    if (!region_names.insert(region.name).second) {
      fail("region names must be unique");
    }
  }

  std::unordered_map<std::string, std::set<std::string>> selection_names;
  for (const Region& region : recipe.regions) {
    std::set<std::string>& names = selection_names[region.name];
    for (const Selection& selection : region.selections) {
      if (!names.insert(selection.name).second) {
        fail("selection names in region '" + region.name + "' must be unique");
      }
    }
  }

  std::set<std::string> interface_names;
  for (const Interface& interface : recipe.interfaces) {
    if (!interface_names.insert(interface.name).second) {
      fail("interface names must be unique");
    }
    if (interface.side_a == interface.side_b) {
      fail("interface '" + interface.name + "' sides must be different");
    }
    for (const InterfaceSide* side : {&interface.side_a, &interface.side_b}) {
      if (region_names.find(side->region) == region_names.end()) {
        fail("interface '" + interface.name + "' references unknown region '" + side->region +
             "'");
      }
      const std::set<std::string>& names = selection_names.at(side->region);
      if (names.find(side->selection) == names.end()) {
        fail("interface '" + interface.name + "' references unknown selection '" + side->region +
             "/" + side->selection + "'");
      }
    }
    if (interface.motion == "sliding" && interface.conformity == "conformal") {
      fail("sliding interfaces do not support forced conformal mode");
    }
    if (interface.motion == "mrf" || interface.motion == "sliding") {
      if (!interface.axis.has_value()) {
        fail("interface '" + interface.name + "' requires a three-component axis");
      }
      if (!interface.origin.has_value()) {
        fail("interface '" + interface.name + "' requires a three-component origin");
      }
    }
  }
}

}  // namespace meshflow
