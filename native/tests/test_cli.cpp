#include <QCoreApplication>
#include <QProcess>
#include <QTemporaryDir>

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <thread>
#include <iostream>
#include <stdexcept>
#include <string>

#include <nlohmann/json.hpp>

namespace {

int failures = 0;

void expect(bool condition, const std::string& message) {
  if (!condition) {
    std::cerr << "FAIL: " << message << '\n';
    ++failures;
  }
}

struct Completed {
  int code = -1;
  std::string out;
  std::string err;
};

Completed run(const QString& program, const QStringList& arguments) {
  QProcess process;
  process.start(program, arguments);
  if (!process.waitForStarted(30000)) {
    throw std::runtime_error("cannot start " + program.toStdString());
  }
  if (!process.waitForFinished(240000)) {
    process.kill();
    process.waitForFinished();
    throw std::runtime_error("timeout: " + program.toStdString());
  }
  Completed result;
  result.code = process.exitStatus() == QProcess::NormalExit ? process.exitCode() : -1;
  result.out = process.readAllStandardOutput().toStdString();
  result.err = process.readAllStandardError().toStdString();
  return result;
}

bool contains(const std::string& text, const std::string& needle) {
  return text.find(needle) != std::string::npos;
}

}  // namespace

int main(int argc, char** argv) {
  QCoreApplication app(argc, argv);
  if (argc != 4) {
    std::cerr << "usage: cli_tests <meshflow.exe> <box.step> <box.recipe.json>\n";
    return EXIT_FAILURE;
  }
  const QString executable = QString::fromLocal8Bit(argv[1]);
  const QString step = QString::fromLocal8Bit(argv[2]);
  const QString recipe = QString::fromLocal8Bit(argv[3]);
  QTemporaryDir temporary;
  if (!temporary.isValid()) {
    std::cerr << "FAIL: cannot create temporary directory\n";
    return EXIT_FAILURE;
  }
  const auto local = [&](const char* name) {
    return std::filesystem::path(temporary.filePath(QString::fromUtf8(name)).toStdU16String());
  };
  const auto qpath = [](const std::filesystem::path& path) {
    return QString::fromStdU16String(path.u16string());
  };

  try {
    // providers：能力声明与禁止静默 fallback。
    {
      const Completed result = run(executable, {"providers"});
      expect(result.code == 0 && !result.out.empty(), "providers: exit code and output");
      const auto providers = nlohmann::json::parse(result.out);
      expect(providers["protocol"] == "meshflow.stage/1", "providers: protocol");
      expect(providers["gmsh_compiled"] == true && providers["fallback"] == false,
             "providers: gmsh compiled without fallback");
      expect(providers["routes"].size() >= 7, "providers: route count");
      expect(providers["plugins"].is_array() && providers["plugins"].empty(),
             "providers: no plugins by default");
      bool automatic = false;
      bool gmsh_dual = false;
      bool gmsh_dual_layers = false;
      bool gmsh_hybrid = false;
      bool gmsh_hex = false;
      for (const auto& route : providers["routes"]) {
        if (route["surface"] == "gmsh" && route["volume"] == "auto" &&
            route["dual"] == "native" && route["layers"] == true &&
            route["unavailable"].get<std::string>().empty()) {
          automatic = true;
        }
        if (route["surface"] == "gmsh" && route["volume"] == "gmsh-dual" &&
            route["dual"] == "native" && route["layers"] == false &&
            route["unavailable"].get<std::string>().empty()) {
          gmsh_dual = true;
        }
        if (route["surface"] == "gmsh" && route["volume"] == "gmsh-dual" &&
            route["dual"] == "native" && route["layers"] == true &&
            route["unavailable"].get<std::string>().empty() &&
            route.contains("parameters") && route["parameters"].value("boundary_layer", 0.0) == 1.0) {
          gmsh_dual_layers = true;
        }
        if (route["surface"] == "gmsh" && route["volume"] == "gmsh-hybrid" &&
            route["dual"] == "native" && route["layers"] == false &&
            route["unavailable"].get<std::string>().empty()) {
          gmsh_hybrid = true;
        }
        if (route["surface"] == "gmsh" && route["volume"] == "gmsh-hex" &&
            route["dual"] == "native" && route["layers"] == false &&
            route["unavailable"].get<std::string>().empty()) {
          gmsh_hex = true;
        }
      }
      expect(automatic, "providers: automatic gmsh route available");
      expect(gmsh_dual, "providers: gmsh-dual polyhedral route available");
      expect(gmsh_dual_layers, "providers: gmsh-dual experimental layer route available");
      expect(gmsh_hybrid, "providers: gmsh hybrid hex-dominant route available");
      expect(gmsh_hex, "providers: gmsh all-hex route available");
    }
    for (const auto flag : {"--help", "-h"}) {
      const auto r=run(executable,{flag});
      expect(r.code==0 && contains(r.out,"meshflow inspect") && r.err.empty(),"explicit help");
    }
    {
      const auto r=run(executable,{"--invalid-option"});
      expect(r.code!=0 && r.out.empty() && contains(r.err,"--invalid-option"),"unrecognized flag");
      const auto missing=run(executable,{"inspect",step+".missing.step"});
      expect(missing.code!=0 && contains(missing.err,"missing.step") && !contains(missing.err,"points"),"missing CAD is not a mesh");
      const auto extra=run(executable,{"inspect",step,"--extra"});
      expect(extra.code!=0 && contains(extra.err,"--extra"),"extra inspect argument");
    }
    // 未知命令必须返回非零并打印用法。
    {
      const Completed result = run(executable, {"unknown-command", "argument", "extra"});
      expect(result.code != 0 && contains(result.out, "meshflow native"),
             "usage: unknown command fails with usage");
    }
    // 检查 STEP 几何。
    {
      const Completed result = run(executable, {"inspect", step});
      expect(result.code == 0 && contains(result.out, "faces 6") &&
             contains(result.out, "solids 1"),
             "inspect geometry: box counts");
    }
    // 生成体网格并写出 polyMesh。
    const auto mesh = local("box_mesh");
    const QString mesh_path = qpath(mesh);
    {
      const Completed result = run(executable, {"mesh", step, mesh_path, "2", "mm"});
      expect(result.code == 0 && contains(result.out, "cells ") &&
             contains(result.out, "quality ok"),
             "mesh: cells and quality ok");
      expect(contains(result.out, "patches 6") && std::filesystem::exists(mesh / "points") &&
             std::filesystem::exists(mesh / "faces") &&
             std::filesystem::exists(mesh / "boundary"),
             "mesh: six patches and polyMesh files");
    }
    // 检查 polyMesh 与质量报告。
    std::string inspect_mesh;
    {
      const Completed result = run(executable, {"inspect", mesh_path});
      inspect_mesh = result.out;
      expect(result.code == 0 && contains(result.out, "points ") &&
             contains(result.out, "patches 6"),
             "inspect mesh: counts");
    }
    {
      const Completed result = run(executable, {"check", mesh_path});
      expect(result.code == 0 && contains(result.out, "status ok") &&
             contains(result.out, "non_positive_volumes 0"),
             "check: closed valid mesh");
    }
    {
      const auto report = local("quality.json");
      const Completed result = run(executable, {"quality", mesh_path, "--json", qpath(report)});
      expect(result.code == 0 && contains(result.out, "status: ok"),
             "quality: text report");
      const auto payload = nlohmann::json::parse(std::ifstream(report));
      expect(payload["pass"] == true && payload["status"] == "ok",
             "quality: JSON verdict");
      expect(payload.contains("fv_skew") && payload["fv_skew"]["pass"] == true &&
             payload["fv_skew"].contains("boundary") &&
             payload["fv_skew"].contains("internal"),
             "quality: finite-volume skew diagnostics");
    }
    {
      const auto criteria = local("bad_criteria.json");
      {
        std::ofstream stream(criteria);
        stream << R"({"unknown_key": 1})";
      }
      const Completed result =
          run(executable, {"quality", mesh_path, "--criteria", qpath(criteria)});
      expect(result.code != 0 && contains(result.err, "unknown criteria keys"),
             "quality: rejects unknown criteria");
    }
    // CGNS 导出模式、VTK、分区合并与尺寸匹配。
    {
      const auto poly = local("poly.cgns");
      const auto compat = local("compat.cgns");
      Completed result =
          run(executable, {"export", mesh_path, qpath(poly), "--mode", "poly"});
      expect(result.code == 0 && contains(result.out, "mode=poly") &&
             std::filesystem::file_size(poly) > 0,
             "export: poly mode");
      result = run(executable, {"export", mesh_path, qpath(compat), "--mode", "compat"});
      expect(result.code == 0 && contains(result.out, "mode=compat") &&
             std::filesystem::file_size(compat) > 0,
             "export: compat mode");
      result = run(executable, {"export", mesh_path, qpath(local("bogus.cgns")), "--mode",
                                "bogus"});
      expect(result.code != 0 && contains(result.err, "expected poly, compat or qflux"),
             "export: rejects unknown mode");
      const auto vtk = local("mesh.vtk");
      result = run(executable, {"vtk", mesh_path, qpath(vtk)});
      std::string vtk_text;
      {
        std::ifstream stream(vtk);
        vtk_text.assign((std::istreambuf_iterator<char>(stream)),
                        std::istreambuf_iterator<char>());
      }
      expect(result.code == 0 && contains(result.out, "vtk ") &&
             contains(vtk_text, "DATASET UNSTRUCTURED_GRID") &&
             contains(vtk_text, "CELL_TYPES"),
             "vtk: unstructured grid output");
      const auto combined = local("combined.cgns");
      result = run(executable,
                   {"export-zones", qpath(combined), "A", mesh_path, "B", mesh_path});
      expect(result.code == 0 && contains(result.out, "A cells=") &&
             contains(result.out, "B cells=") && std::filesystem::file_size(combined) > 0,
             "export-zones: two zones");
      const auto duplicate = local("duplicate.cgns");
      result = run(executable, {"export-zones", qpath(duplicate), "A", mesh_path, "A",
                                mesh_path});
      expect(result.code != 0 && contains(result.err, "duplicate zone") &&
             !std::filesystem::exists(duplicate),
             "export-zones: duplicate zone rejected before writing");

      const std::size_t position = inspect_mesh.find("startFace=");
      expect(position != std::string::npos, "match-size: inspect exposes startFace");
      const int first_face = std::stoi(inspect_mesh.substr(position + 10));
      const auto contacts = local("contacts.tsv");
      {
        std::ofstream stream(contacts);
        stream << first_face << " 0.002 4e-6\n";
      }
      const auto matched = local("matched");
      result = run(executable, {"match-size", mesh_path, qpath(contacts), qpath(matched), "16"});
      expect(result.code == 0 && contains(result.out, "contacts=1") &&
             std::filesystem::exists(matched / "faces"),
             "match-size: matches a boundary face");
      result = run(executable, {"match-size", mesh_path, qpath(contacts), qpath(matched), "16"});
      expect(result.code != 0 && contains(result.err, "must be new"),
             "match-size: refuses to overwrite output");
    }
    {
      const auto result = run(executable, {"mesh", step, qpath(local("implicit_mm")), "2", "--threads", "2"});
      expect(result.code == 0, "mesh: optional unit before threads");
      for (const auto& value : {"0", "-1", "2xyz", "1025", "1.5"}) {
        for (const auto& command : {"mesh", "run"}) {
          const auto bad = run(executable, {command, command == std::string("mesh") ? step : recipe,
                                qpath(local("invalid_threads")), "--threads", value});
          expect(bad.code != 0 && contains(bad.err, "--threads"), "CLI: reject invalid thread count");
        }
      }
      auto input = nlohmann::json::parse(std::ifstream(std::filesystem::path(recipe.toStdU16String())));
      input["geometry"]["path"] = step.toStdString();
      input["parallel"] = {{"threads", 1}};
      const auto file = local("override.json"), dir = local("override");
      std::ofstream(file) << input.dump();
      const auto test = run(executable, {"run", qpath(file), qpath(dir), "--threads", "2"});
      expect(test.code == 0, "run: explicit override");
      const auto manifest = nlohmann::json::parse(std::ifstream(dir / "manifest.json"));
      expect(manifest.at("stats").at("meshing").at("backend").at("threads") ==
             (std::thread::hardware_concurrency() > 1 ? 2 : 1), "run: CLI takes precedence");
    }
    // 完整配方运行与导出。
    const auto case_directory = local("box_case");
    {
      const Completed result = run(executable, {"run", recipe, qpath(case_directory)});
      expect(result.code == 0 && contains(result.out, "quality ok") &&
             contains(result.out, "output "),
             "run: recipe completes");
      const auto manifest = nlohmann::json::parse(std::ifstream(case_directory / "manifest.json"));
      expect(manifest["status"] == "ok" && manifest["stats"]["cells"].get<long long>() > 0,
             "run: manifest status and cells");
      expect(manifest["versions"]["gmsh"].get<std::string>().rfind("5.", 0) == 0,
             "run: manifest records gmsh 5");
      expect(std::filesystem::exists(case_directory / "constant" / "polyMesh" / "points") &&
             std::filesystem::exists(case_directory / "mesh.vtk") &&
             std::filesystem::exists(case_directory / "mesh.cgns") &&
             std::filesystem::exists(case_directory / "solver" / "case.json"),
             "run: recipe exports written");
      const auto solver =
          nlohmann::json::parse(std::ifstream(case_directory / "solver" / "case.json"));
      expect(solver["exchange"]["weights_owner"] == "solver",
             "run: solver owns exchange weights");
      const Completed invalid_flag =
          run(executable, {"run", recipe, qpath(case_directory), "--bogus"});
      expect(invalid_flag.code != 0 &&
             contains(invalid_flag.err, "unknown or incomplete run flag"),
             "run: unknown flag rejected");
    }
    {
      const auto bad_recipe = local("bad_recipe.json");
      {
        std::ofstream stream(bad_recipe);
        stream << "{not json";
      }
      const Completed result =
          run(executable, {"run", qpath(bad_recipe), qpath(local("bad_case"))});
      expect(result.code != 0 && contains(result.err, "invalid recipe JSON"),
             "run: malformed recipe fails explicitly");
    }
  } catch (const std::exception& error) {
    std::cerr << "FAIL: CLI test aborted: " << error.what() << '\n';
    ++failures;
  }

  if (failures != 0) {
    std::cerr << failures << " check(s) failed\n";
    return EXIT_FAILURE;
  }
  std::cout << "cli checks passed\n";
  return EXIT_SUCCESS;
}
