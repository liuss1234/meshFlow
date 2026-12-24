#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <string>
#include <vector>

#include <cgnslib.h>

#include "meshflow/export.hpp"
#include "meshflow/polymesh.hpp"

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

meshflow::PolyMesh unit_cube() {
  std::vector<meshflow::Vec3> points = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0},
                                        {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}};
  meshflow::Cell cell;
  cell.type = "hex";
  cell.nodes = {0, 1, 2, 3, 4, 5, 6, 7};
  meshflow::PolyMesh mesh;
  mesh.points = points;
  mesh.cells.push_back(cell);
  const std::vector<std::vector<int>> outward = {
      {0, 3, 2, 1}, {4, 5, 6, 7}, {0, 1, 5, 4},
      {1, 2, 6, 5}, {2, 3, 7, 6}, {3, 0, 4, 7},
  };
  for (std::size_t index = 0; index < outward.size(); ++index) {
    meshflow::Face face;
    face.nodes = outward[index];
    face.owner = 0;
    mesh.faces.push_back(face);
  }
  mesh.cell_faces.push_back({0, 1, 2, 3, 4, 5});
  mesh.patches.push_back({"walls", "wall", "wall", 0, 6});
  return mesh;
}

struct Summary {
  int zones = 0;
  int sections = 0;
  int ngon = 0;
  int nface = 0;
  int volume_hex = 0;
  int boundary_quads = 0;
  int bcs = 0;
  long long points = 0;
};

Summary summarize(const std::filesystem::path& path) {
  Summary summary;
  int file = 0;
  if (cg_open(path.string().c_str(), CG_MODE_READ, &file) != CG_OK) {
    throw std::runtime_error(std::string("cg_open read: ") + cg_get_error());
  }
  cg_nzones(file, 1, &summary.zones);
  char zone_name[33] = {};
  cgsize_t sizes[3] = {};
  cg_zone_read(file, 1, 1, zone_name, sizes);
  summary.points = sizes[0];
  cg_nsections(file, 1, 1, &summary.sections);
  for (int section = 1; section <= summary.sections; ++section) {
    char name[33] = {};
    CGNS_ENUMT(ElementType_t) type;
    cgsize_t start = 0;
    cgsize_t end = 0;
    int nbndry = 0;
    int parent = 0;
    cg_section_read(file, 1, 1, section, name, &type, &start, &end, &nbndry, &parent);
    if (type == CGNS_ENUMV(NGON_n)) {
      ++summary.ngon;
    } else if (type == CGNS_ENUMV(NFACE_n)) {
      ++summary.nface;
    } else if (type == CGNS_ENUMV(HEXA_8)) {
      ++summary.volume_hex;
    } else if (type == CGNS_ENUMV(QUAD_4)) {
      ++summary.boundary_quads;
    }
  }
  cg_nbocos(file, 1, 1, &summary.bcs);
  cg_close(file);
  return summary;
}

void test_poly_mode() {
  const std::filesystem::path path =
      std::filesystem::temp_directory_path() / "meshflow_native_export_poly.cgns";
  std::filesystem::remove(path);
  meshflow::write_cgns(unit_cube(), path, meshflow::CgnsMode::poly);
  const Summary summary = summarize(path);
  expect(summary.zones == 1, "poly: one zone");
  expect(summary.points == 8, "poly: point count");
  expect(summary.ngon == 1 && summary.nface == 1, "poly: NGON_n + NFACE_n sections");
  expect(summary.bcs == 1, "poly: one boundary condition");
  std::filesystem::remove(path);
}

void test_qflux_sections() {
  const auto path = std::filesystem::temp_directory_path() / "meshflow_qflux_zones.cgns";
  std::filesystem::remove(path);
  auto a = unit_cube();
  a.patches = {{"inlet", "patch", "inflow", 0, 1}, {"walls", "wall", "wall", 1, 5}};
  auto b = a;
  b.patches[0] = {"outlet", "patch", "outflow", 0, 1};
  for (auto& p : b.points) p.z += 2.;
  meshflow::write_qflux_cgns({{"A", &a}, {"B", &b}}, path);
  const auto summary = summarize(path);
  expect(summary.zones == 2 && summary.ngon == 2 && summary.nface == 1 && summary.bcs == 2,
         "QFlux: two named surface sections even without interior faces");
  int file = 0;
  if (cg_open(path.string().c_str(), CG_MODE_READ, &file) != CG_OK)
    throw std::runtime_error(cg_get_error());
  for (int z : {1, 2}) {
    const std::string zone = z == 1 ? "A" : "B";
    const std::string names[] = {z == 1 ? "inlet" : "outlet", zone + "_walls", zone};
    for (int section = 1; section <= 3; ++section) {
      char name[33] = {};
      CGNS_ENUMT(ElementType_t) type;
      cgsize_t first = 0, last = 0;
      int nb = 0, parent = 0;
      expect(cg_section_read(file, 1, z, section, name, &type, &first, &last, &nb, &parent) == CG_OK &&
             name == names[section - 1], "QFlux: section names, shared walls qualified by zone");
      expect(first == (section == 3 ? 7 : section) && last == (section == 2 ? 6 : first),
             "QFlux: consecutive nonduplicated ranges");
      cgsize_t nodes[24] = {}, offsets[8] = {};
      expect(cg_poly_elements_read(file, 1, z, section, nodes, offsets, nullptr) == CG_OK &&
             offsets[0] == 0 && offsets[last-first+1] == (section == 3 ? 6 : 4*(last-first+1)),
             "QFlux: offsets relative to each section");
      if (section == 3) {
        for (int i = 0; i < 6; ++i) expect(nodes[i] == i+1, "QFlux: global NFACE ids");
      } else {
        char bcname[33] = {};
        CGNS_ENUMT(BCType_t) bc;
        CGNS_ENUMT(PointSetType_t) pt;
        CGNS_ENUMT(DataType_t) dt;
        CGNS_ENUMT(GridLocation_t) location;
        cgsize_t count = 0, normals = 0, range[2] = {};
        int normal[3] = {}, sets = 0;
        expect(cg_boco_info(file, 1, z, section, bcname, &bc, &pt, &count, normal, &normals, &dt, &sets) == CG_OK &&
               names[section-1] == bcname && pt == CGNS_ENUMV(PointRange) && count == 2 &&
               cg_boco_read(file, 1, z, section, range, nullptr) == CG_OK && range[0] == first && range[1] == last &&
               cg_boco_gridlocation_read(file, 1, z, section, &location) == CG_OK && location == CGNS_ENUMV(FaceCenter),
               "QFlux: BC name and global face range match the section");
      }
    }
  }
  cg_close(file);
  std::filesystem::remove(path);
  auto invalid = a;
  invalid.patches[1].start = 0;
  expect_throws([&] {meshflow::write_qflux_cgns({{"A", &invalid}}, path);}, "invalid boundary range", "overlap");
  invalid.patches.pop_back();
  expect_throws([&] {meshflow::write_qflux_cgns({{"A", &invalid}}, path);}, "unassigned", "incomplete coverage");
  invalid = a;
  invalid.patches[0].name = std::string(32, 'a') + "x";
  invalid.patches[1].name = std::string(32, 'a') + "y";
  expect_throws([&] {meshflow::write_qflux_cgns({{"A", &invalid}}, path);}, "duplicate", "32-byte name collision");
  expect(!std::filesystem::exists(path), "QFlux: validation before opening the output file");
}

void test_compat_mode() {
  const std::filesystem::path path =
      std::filesystem::temp_directory_path() / "meshflow_native_export_compat.cgns";
  std::filesystem::remove(path);
  meshflow::write_cgns(unit_cube(), path, meshflow::CgnsMode::compat);
  const Summary summary = summarize(path);
  expect(summary.zones == 1, "compat: one zone");
  expect(summary.volume_hex == 1, "compat: one hex volume section");
  expect(summary.boundary_quads == 1, "compat: one quad boundary section");
  expect(summary.bcs == 1, "compat: one boundary condition");
  std::filesystem::remove(path);
}

void test_compat_rejects_polyhedra() {
  meshflow::PolyMesh mesh = unit_cube();
  mesh.cells[0].type = "polyhedron";
  expect_throws(
      [&mesh] {
        const std::filesystem::path path =
            std::filesystem::temp_directory_path() / "meshflow_native_export_bad.cgns";
        meshflow::write_cgns(mesh, path, meshflow::CgnsMode::compat);
      },
      "compat mode cannot write polyhedra", "compat: polyhedron rejected");
}

}  // namespace

int main() {
  test_poly_mode();
  test_qflux_sections();
  test_compat_mode();
  test_compat_rejects_polyhedra();
  if (failures != 0) {
    std::cerr << failures << " check(s) failed\n";
    return EXIT_FAILURE;
  }
  std::cout << "export checks passed\n";
  return EXIT_SUCCESS;
}
