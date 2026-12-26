#include "meshflow/paths.hpp"
#include "meshflow/parallel.hpp"
#include "meshflow/providers.hpp"
#include <nlohmann/json.hpp>
#include <Standard_Failure.hxx>
#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "meshflow/checks.hpp"
#include "meshflow/export.hpp"
#include "meshflow/geometry.hpp"
#include "meshflow/multi_region.hpp"
#include "meshflow/mesh.hpp"
#include "meshflow/meshing.hpp"
#include "meshflow/polymesh.hpp"
#include "meshflow/recipe.hpp"
#include "meshflow/runner.hpp"

namespace {

void usage(std::ostream& out = std::cerr) {
  out << "meshflow native\n"
               "  meshflow providers\n"
               "  meshflow plan-regions <STEP/BREP> <new-directory> [mm|m]\n"
               "  meshflow inspect <polyMesh 目录 | STEP/BREP 文件>\n"
               "  meshflow check   <polyMesh 目录> [--product]\n"
               "  meshflow quality <polyMesh 目录> [--criteria 阈值.json] [--json 报告.json] [--product] [--threads N]\n"
               "  meshflow export  <polyMesh 目录> <输出.cgns> [--mode qflux|poly|compat]\n"
               "  meshflow export-zones <输出.cgns> <区名> <polyMesh 目录> [<区名> <polyMesh 目录> ...]\n"
               "  meshflow match-size <polyMesh> <contacts.tsv> <new-polyMesh> <max-faces>\n"
               "  meshflow vtk     <polyMesh 目录> <输出.vtk>\n"
               "  meshflow run     <recipe.json> <输出目录> [--port-front FILE] [--trace-stages DIR] [--no-optional-repair] [--product] [--threads N]\n"
               "  meshflow mesh    <STEP/BREP> <输出目录> [网格尺寸] [单位] [--threads N]\n";
}

bool is_geometry_file(const std::filesystem::path& path) {
  if (!std::filesystem::is_regular_file(path)) {
    return false;
  }
  std::string suffix = path.extension().string();
  std::transform(suffix.begin(), suffix.end(), suffix.begin(),
                 [](unsigned char character) { return static_cast<char>(std::tolower(character)); });
  return suffix == ".step" || suffix == ".stp" || suffix == ".brep";
}

int command_inspect_geometry(const std::filesystem::path& path) {
  const meshflow::GeometryModel model = meshflow::load_geometry(path, "mm");
  const std::array<double, 6> box = model.bbox();
  std::cout << "source " << model.source << '\n';
  std::cout << "unit " << model.unit_name << " length_unit_m " << model.length_unit << '\n';
  std::cout << "faces " << model.faces.size() << '\n';
  std::cout << "promoted_shells " << model.promoted_shells << '\n';
  std::cout << "solids " << model.solids.size() << '\n';
  std::cout << "bbox [" << box[0] << ' ' << box[1] << ' ' << box[2] << "] [" << box[3] << ' '
            << box[4] << ' ' << box[5] << "]\n";
  for (const meshflow::FaceRecord& face : model.faces) {
    std::cout << "  face " << face.id << ' ' << face.name << ' ' << face.surface_type
              << " area=" << face.area << " centroid=[" << face.centroid.x << ' '
              << face.centroid.y << ' ' << face.centroid.z << "]\n";
  }
  for (const meshflow::SolidRecord& solid : model.solids) {
    std::cout << "  solid " << solid.id << " volume=" << solid.volume << '\n';
  }
  return EXIT_SUCCESS;
}

int command_inspect(const std::filesystem::path& path) {
  if (!std::filesystem::exists(path))
    throw std::invalid_argument("input does not exist: " + meshflow::utf8(path));
  if (std::filesystem::is_regular_file(path) && is_geometry_file(path)) {
    return command_inspect_geometry(path);
  }
  if (!std::filesystem::is_directory(path))
    throw std::invalid_argument("expected a STEP/BREP file or polyMesh directory: " + meshflow::utf8(path));
  const meshflow::PolyMesh mesh = meshflow::read_polymesh(path);
  std::cout << "points " << mesh.points.size() << '\n';
  std::cout << "faces " << mesh.faces.size() << '\n';
  std::cout << "patches " << mesh.patches.size() << '\n';
  for (const meshflow::Patch& patch : mesh.patches) {
    std::cout << "  patch " << patch.name << " type=" << patch.type << " nFaces=" << patch.count
              << " startFace=" << patch.start << '\n';
  }
  if (!mesh.points.empty()) {
    meshflow::Vec3 lower = mesh.points.front();
    meshflow::Vec3 upper = mesh.points.front();
    for (const meshflow::Vec3& point : mesh.points) {
      lower.x = std::min(lower.x, point.x);
      lower.y = std::min(lower.y, point.y);
      lower.z = std::min(lower.z, point.z);
      upper.x = std::max(upper.x, point.x);
      upper.y = std::max(upper.y, point.y);
      upper.z = std::max(upper.z, point.z);
    }
    std::cout << "bbox [" << lower.x << ' ' << lower.y << ' ' << lower.z << "] ["
              << upper.x << ' ' << upper.y << ' ' << upper.z << "]\n";
  }
  return EXIT_SUCCESS;
}

int command_check(const std::filesystem::path& directory, bool product) {
  meshflow::PolyMesh mesh = meshflow::read_polymesh(directory);
  meshflow::build_cells(mesh);
  const auto base=meshflow::check_mesh(mesh);
  const auto strict=meshflow::product_report(mesh,base);
  const auto& r=product?strict:base;
  std::cout << "product_status " << strict.status << '\n';
  std::cout << "cells " << mesh.cells.size() << '\n'
            << "volume " << r.metrics.total_volume << '\n'
            << "min_cell_volume " << r.metrics.min_cell_volume << '\n'
            << "non_positive_volumes " << r.metrics.negative_volumes << '\n'
            << "winding_conflict_cells " << r.topology.winding_conflict_cells << '\n'
            << "status " << r.status << '\n';
  return r.pass ? EXIT_SUCCESS : EXIT_FAILURE;
}

int command_quality(const std::filesystem::path& directory,
                    const std::filesystem::path& criteria_path,
                    const std::filesystem::path& report_path, bool product) {
  meshflow::PolyMesh mesh = meshflow::read_polymesh(directory);
  meshflow::build_cells(mesh);

  meshflow::Criteria criteria;
  if (!criteria_path.empty()) {
    std::ifstream stream(criteria_path, std::ios::binary);
    if (!stream) {
      std::cerr << "cannot read criteria " << criteria_path << '\n';
      return EXIT_FAILURE;
    }
    std::ostringstream buffer;
    buffer << stream.rdbuf();
    try {
      criteria = meshflow::load_criteria(buffer.str());
    } catch (const std::exception& error) {
      std::cerr << error.what() << '\n';
      return EXIT_FAILURE;
    }
  }

  const auto native=meshflow::check_mesh(mesh,criteria);
  const auto strict=meshflow::product_report(mesh,native);
  const auto& report=product?strict:native;
  std::cout << report.format_text() << "product_status " << strict.status << '\n';
  const auto extra=nlohmann::json::parse(strict.fv_diagnostics);
  for (const char* label:{"internal","boundary"}) {
    const auto& item=extra.at("fv_skew").at(label);
    std::cout<<"fv_"<<label<<"_skew_over_limit "<<item.at("over_limit")<<" undefined "<<item.at("invalid")<<'\n';
  }
  if (!report_path.empty()) {
    std::ofstream stream(report_path, std::ios::binary);
    if (!stream) {
      std::cerr << "cannot write report " << report_path << '\n';
      return EXIT_FAILURE;
    }
    auto payload=nlohmann::json::parse(report.to_json());
    payload.update(extra);
    payload["native_status"]=native.status;
    payload["product_status"]=strict.status;
    stream << payload.dump(2) << '\n';
  }
  return report.pass ? EXIT_SUCCESS : EXIT_FAILURE;
}

int command_export(const std::filesystem::path& directory, const std::filesystem::path& output,
                   const std::string& mode) {
  meshflow::PolyMesh mesh = meshflow::read_polymesh(directory);
  if (mesh.cells.empty()) {
    meshflow::build_cells(mesh);
  }
  const meshflow::CgnsMode cgns_mode =
      mode == "qflux" ? meshflow::CgnsMode::qflux :
      mode == "compat" ? meshflow::CgnsMode::compat : meshflow::CgnsMode::poly;
  meshflow::write_cgns(mesh, output, cgns_mode);
  std::cout << "cgns " << meshflow::utf8(output) << " mode=" << mode << " cells=" << mesh.cells.size()
            << " faces=" << mesh.faces.size() << '\n';
  return EXIT_SUCCESS;
}

int thread_argument(const std::vector<std::string>& args, int& index, int previous) {
  if (previous || ++index >= static_cast<int>(args.size()))
    throw std::invalid_argument("--threads expects one value, supplied once");
  const auto& text = args[index];
  int count = 0;
  auto [end, error] = std::from_chars(text.data(), text.data()+text.size(), count);
  if (error != std::errc{} || end != text.data()+text.size() || count < 1 || count > 1024)
    throw std::invalid_argument("--threads must be an integer between 1 and 1024");
  return count;
}

int command_run(const std::filesystem::path& recipe_path, const std::filesystem::path& output, int threads, bool product) {
  try {
    const meshflow::RunResult result = meshflow::run_recipe(recipe_path, output, threads);
    std::cout << "job " << result.job_id << '\n';
    std::cout << "cells " << result.cells << '\n';
    std::cout << "faces " << result.faces << '\n';
    std::cout << "points " << result.points << '\n';
    std::cout << "quality " << result.quality.status << '\n';
    for (const std::string& warning : result.warnings) {
      std::cout << "warning " << warning << '\n';
    }
    std::cout << "output " << meshflow::utf8(output) << '\n';
    std::cout << "product_status " << result.product_status << "\nexports_complete " << result.exports_complete << '\n';
    return result.ok && (!product || result.product_status=="ok" || result.product_status=="warning") ? EXIT_SUCCESS : EXIT_FAILURE;
  } catch (const std::exception& error) {
    std::cerr << "run failed: " << error.what() << '\n';
    return EXIT_FAILURE;
  }
}

int command_mesh(const std::filesystem::path& geometry_path, const std::filesystem::path& output,
                 double size, const std::string& units, int threads = 0) {
  const meshflow::GeometryModel model = meshflow::load_geometry(geometry_path, units);
  meshflow::Recipe recipe;
  meshflow::ScopedParallelThreads job(threads);
  recipe.threads = threads;
  recipe.units = units;
  recipe.algorithm = "netgen";
  if (size > 0.0) {
    recipe.sizing.global_size = size;
  }
  meshflow::Selection walls;
  walls.name = "walls";
  walls.selector.kind = "predicate";
  walls.patch_type = "wall";
  walls.bc_type = "wall";
  recipe.selections.push_back(walls);

  const auto resolved = meshflow::resolve_selections(model, recipe);
  const meshflow::MeshResult result = meshflow::generate_mesh(model, recipe, resolved);
  meshflow::write_polymesh(result.mesh, output);

  std::cout << "cells " << result.mesh.cells.size() << '\n';
  std::cout << "faces " << result.mesh.faces.size() << '\n';
  std::cout << "points " << result.mesh.points.size() << '\n';
  std::cout << "patches " << result.mesh.patches.size() << '\n';
  for (const std::string& warning : result.warnings) {
    std::cout << "warning " << warning << '\n';
  }
  std::cout << "output " << meshflow::utf8(output) << '\n';
  const auto quality=meshflow::check_mesh(result.mesh);
  std::cout << "quality " << quality.status << '\n';
  return quality.pass ? EXIT_SUCCESS : EXIT_FAILURE;
}

}  // namespace

#ifdef _WIN32
int wmain(int argc, wchar_t** args) try {
#else
int main(int argc, char** args) try {
#endif
  std::vector<std::string> argv;
  for (int i=0;i<argc;++i) argv.push_back(meshflow::utf8(std::filesystem::path(args[i])));
  if (argc == 2 && (argv[1] == "--help" || argv[1] == "-h")) {
    usage(std::cout);
    return EXIT_SUCCESS;
  }
  if (argc > 1 && argv[1].starts_with('-')) {
    std::cerr << "unknown option: " << argv[1] << '\n';
    usage();
    return EXIT_FAILURE;
  }
  if(argc==2 && argv[1]=="providers"){std::cout<<meshflow::providers::describe()<<"\n";return 0;}
  if (argc < 3) {
    usage();
    return EXIT_FAILURE;
  }
  const std::string command = argv[1];
  const std::filesystem::path path(args[2]);
  if (command=="plan-regions") {
    if (argc!=4 && argc!=5) throw std::invalid_argument("plan-regions requires STEP/BREP and output directory");
    const std::filesystem::path out(args[3]);
    if (std::filesystem::exists(out)) throw std::invalid_argument("use a new output directory");
    const std::string units=argc==5?argv[4]:"mm";
    const auto plan=meshflow::prepare_multi_region(meshflow::load_geometry(path,units),out,units);
    std::cout<<plan.contacts_json<<'\n';
    const auto recipe=out/(plan.connected?"workflow.json":"disconnected.draft.json");
    if (!(std::ofstream(recipe,std::ios::binary)<<plan.recipe_json)) throw std::runtime_error("cannot write region recipe");
    if (!plan.connected) std::cerr<<"Unconnected volumes: inspect unmatched walls before meshing.\n";
    return plan.connected?EXIT_SUCCESS:EXIT_FAILURE;
  }
  if (command == "inspect") {
    if (argc != 3) throw std::invalid_argument("unexpected inspect argument: " + argv[3]);
    return command_inspect(path);
  }
  if (command == "check") {
    if (argc>4 || (argc==4 && argv[3]!="--product")) throw std::invalid_argument("check accepts only --product");
    return command_check(path,argc==4);
  }
  if (command == "quality") {
    std::filesystem::path criteria_path;
    std::filesystem::path report_path;
    bool product=false;
    int threads = 0;
    for (int index = 3; index < argc; ++index) {
      const std::string argument = argv[index];
      if(argument=="--threads"){threads=thread_argument(argv,index,threads);continue;}
      if(argument=="--product"){product=true;continue;}
      if (argument == "--criteria" && index + 1 < argc) {
        criteria_path = std::filesystem::path(args[++index]);
      } else if (argument == "--json" && index + 1 < argc) {
        report_path = std::filesystem::path(args[++index]);
      } else {
        usage();
        return EXIT_FAILURE;
      }
    }
    meshflow::ScopedParallelThreads job(threads);
    return command_quality(path, criteria_path, report_path,product);
  }
  if (command == "mesh") {
    if (argc < 4) {
      usage();
      return EXIT_FAILURE;
    }
    int threads = 0;
    std::vector<std::string> positional;
    for (int i = 4; i < argc; ++i) {
      if (argv[i] == "--threads") threads = thread_argument(argv, i, threads);
      else if (argv[i].starts_with("--") || positional.size() == 2)
        throw std::invalid_argument("unexpected mesh argument: " + argv[i]);
      else positional.push_back(argv[i]);
    }
    double size = 0;
    if (!positional.empty()) {
      const auto& text = positional.front();
      auto [end, error] = std::from_chars(text.data(), text.data()+text.size(), size);
      if (error != std::errc{} || end != text.data()+text.size() || !std::isfinite(size) || size < 0)
        throw std::invalid_argument("invalid mesh size: " + text);
    }
    const std::string units = positional.size() == 2 ? positional[1] : "mm";
    return command_mesh(path, args[3], size, units, threads);
  }
  if (command == "run") {
    if (argc < 4) {
      usage();
      return EXIT_FAILURE;
    }
    int threads = 0;
    bool product=false;
    meshflow::providers::Options opts;
    for(int i=4;i<argc;++i){
      if(argv[i]=="--port-front" && i+1<argc)opts.sites=args[++i];
      else if(argv[i]=="--trace-stages" && i+1<argc)opts.trace=args[++i];
      else if(argv[i]=="--product")product=true;
      else if(argv[i]=="--no-optional-repair")opts.skip_joint=true;
      else if(argv[i]=="--threads") threads = thread_argument(argv, i, threads);
      else throw std::invalid_argument("unknown or incomplete run flag: "+argv[i]);
    }
    meshflow::providers::configure(std::move(opts));
    return command_run(path, args[3], threads, product);
  }
  if (command == "vtk" && argc == 4) {
    try {
      auto mesh = meshflow::read_polymesh(path);
      meshflow::build_cells(mesh);
      meshflow::export_vtk(mesh, args[3]);
      std::cout << "vtk " << argv[3] << " cells=" << mesh.cells.size() << '\n';
      return EXIT_SUCCESS;
    } catch (const std::exception& error) {
      std::cerr << "VTK export failed: " << error.what() << '\n';
      return EXIT_FAILURE;
    }
  }
  if (command == "match-size" && argc == 6) {
    const std::filesystem::path out(args[4]);
    if (std::filesystem::exists(out)) throw std::invalid_argument("Output polyMesh must be new");
    std::ifstream in{std::filesystem::path(args[3])};
    if (!in) throw std::runtime_error("Cannot open contact table");
    std::vector<meshflow::SizeContact> links;
    for (std::string line; std::getline(in,line);) {
      std::istringstream row(line); meshflow::SizeContact x; std::string rest;
      if (!(row >> x.face >> x.length >> x.area) || row >> rest) throw std::invalid_argument("Expected: face length_m overlap_m2");
      links.push_back(x);
    }
    auto m=meshflow::read_polymesh(path); meshflow::build_cells(m);
    const auto count=meshflow::match_boundary_sizes(m,std::stoi(argv[5]),links);
    meshflow::write_polymesh(m,out);
    std::cout<<"contacts="<<links.size()<<" absorbed="<<count<<" cells="<<m.cells.size()<<'\n';
    return EXIT_SUCCESS;
  }
  if (command == "export-zones") {
    if (argc < 5 || argc % 2 == 0) { usage(); return EXIT_FAILURE; }
    std::map<std::string, meshflow::PolyMesh> zones;
    for (int i = 3; i < argc; i += 2) {
      auto [it, added] = zones.try_emplace(argv[i]);
      if (!added) throw std::invalid_argument("duplicate zone: " + argv[i]);
      auto& mesh = it->second;
      mesh = meshflow::read_polymesh(args[i+1]);
      meshflow::build_cells(mesh);
      std::cout << it->first << " cells=" << mesh.cells.size() << " patches=" << mesh.patches.size() << '\n';
    }
    meshflow::write_cgns(zones, path, meshflow::CgnsMode::qflux);
    return EXIT_SUCCESS;
  }
  if (command == "export") {
    if (argc < 4) {
      usage();
      return EXIT_FAILURE;
    }
    std::string mode = "qflux";
    for (int index = 4; index < argc; ++index) {
      const std::string argument = argv[index];
      if (argument == "--mode" && index + 1 < argc) {
        mode = argv[++index];
      } else {
        usage();
        return EXIT_FAILURE;
      }
    }
    try {
      if (mode != "poly" && mode != "compat" && mode != "qflux") throw std::invalid_argument("expected poly, compat or qflux");
      return command_export(path, args[3], mode);
    } catch (const std::exception& error) {
      std::cerr << "CGNS export failed: " << error.what() << '\n';
      return EXIT_FAILURE;
    }
  }
  std::cerr << "unknown command or arguments: " << command << '\n';
  usage(std::cout); // retain the legacy command-usage stream for scripts
  return EXIT_FAILURE;
}
catch (const Standard_Failure& e) { std::cerr << "CAD error: " << e.GetMessageString() << '\n'; return EXIT_FAILURE; }
catch (const std::exception& e) { std::cerr << e.what() << '\n'; return EXIT_FAILURE; }
