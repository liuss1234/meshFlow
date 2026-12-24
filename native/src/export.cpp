#include "meshflow/export.hpp"
#include "ordered_nodes.hpp"

#include <algorithm>
#include <cctype>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

#include <cgnslib.h>

namespace meshflow {
namespace {

void check(int status, const std::string& what) {
  if (status != CG_OK) {
    throw std::runtime_error(what + ": " + std::string(cg_get_error()));
  }
}

std::string safe_name(const std::string& name) {
  std::string cleaned;
  for (char character : name) {
    const bool allowed = std::isalnum(static_cast<unsigned char>(character)) || character == '_' ||
                         character == '.' || character == '-';
    cleaned.push_back(allowed ? character : '_');
  }
  if (cleaned.empty() || std::isdigit(static_cast<unsigned char>(cleaned.front()))) {
    cleaned = "patch_" + cleaned;
  }
  return cleaned.substr(0, 32);
}

struct Section {
  std::string name;
  CGNS_ENUMT(ElementType_t) type = CGNS_ENUMV(ElementTypeNull);
  cgsize_t start = 1;
  cgsize_t end = 0;
  std::vector<cgsize_t> elements;
  std::vector<cgsize_t> offsets;
};

CGNS_ENUMT(ElementType_t) element_code(const std::string& cell_type) {
  if (cell_type == "tet") {
    return CGNS_ENUMV(TETRA_4);
  }
  if (cell_type == "pyramid") {
    return CGNS_ENUMV(PYRA_5);
  }
  if (cell_type == "prism") {
    return CGNS_ENUMV(PENTA_6);
  }
  if (cell_type == "hex") {
    return CGNS_ENUMV(HEXA_8);
  }
  return CGNS_ENUMV(ElementTypeNull);
}

// Generic CAD names such as face_1 often occur in several input zones.
// Qualify just those shared names; keep unique physical names unchanged.
using SharedNames = std::set<std::string>;
std::string surface_name(const std::string& zone, const std::string& patch,
                         const SharedNames& shared) {
  return safe_name(shared.contains(patch) ? zone + "_" + patch : patch);
}

void write_zone(int file, int base, const std::string& zone_name, const PolyMesh& mesh,
                CgnsMode mode, const SharedNames& shared) {
  std::vector<cgsize_t> sizes = {static_cast<cgsize_t>(mesh.points.size()),
                                 static_cast<cgsize_t>(mesh.cells.size()), 0};
  int zone = 0;
  check(cg_zone_write(file, base, safe_name(zone_name).c_str(), sizes.data(),
                      CGNS_ENUMV(Unstructured), &zone),
        "cg_zone_write");

  std::vector<double> x;
  std::vector<double> y;
  std::vector<double> z;
  x.reserve(mesh.points.size());
  y.reserve(mesh.points.size());
  z.reserve(mesh.points.size());
  for (const Vec3& point : mesh.points) {
    x.push_back(point.x);
    y.push_back(point.y);
    z.push_back(point.z);
  }
  int coordinate = 0;
  check(cg_coord_write(file, base, zone, CGNS_ENUMV(RealDouble), "CoordinateX", x.data(),
                       &coordinate),
        "cg_coord_write X");
  check(cg_coord_write(file, base, zone, CGNS_ENUMV(RealDouble), "CoordinateY", y.data(),
                       &coordinate),
        "cg_coord_write Y");
  check(cg_coord_write(file, base, zone, CGNS_ENUMV(RealDouble), "CoordinateZ", z.data(),
                       &coordinate),
        "cg_coord_write Z");

  std::map<std::string, std::vector<cgsize_t>> patch_ids;
  if (mode != CgnsMode::compat) {
    // QFlux uses section names (not only ZoneBC) to build surface and zone
    // managers. Split the existing face array, never duplicate boundary faces.
    // Offsets restart at zero in each section; NFACE references stay zone-global.
    const bool named = mode == CgnsMode::qflux;
    int section = 0;
    auto write_faces = [&](const std::string& name, std::size_t first, std::size_t count) {
      if (!count) return;
      std::vector<cgsize_t> nodes, offsets{0};
      offsets.reserve(count + 1);
      for (std::size_t i = first; i < first + count; ++i) {
        for (int node : mesh.faces[i].nodes) nodes.push_back(static_cast<cgsize_t>(node) + 1);
        offsets.push_back(static_cast<cgsize_t>(nodes.size()));
      }
      check(cg_poly_section_write(file, base, zone, name.c_str(), CGNS_ENUMV(NGON_n),
                                  first + 1, first + count, 0, nodes.data(), offsets.data(), &section),
            "cg_poly_section_write NGON_n " + name);
    };
    if (named) {
      const auto first = std::find_if(mesh.faces.begin(), mesh.faces.end(),
                                      [](const Face& f) { return f.neighbour < 0; });
      write_faces("InternalFaces", 0, first - mesh.faces.begin());
      for (const auto& patch : mesh.patches)
        write_faces(surface_name(zone_name, patch.name, shared), patch.start, patch.count);
    } else {
      write_faces("NGON_n", 0, mesh.faces.size());
    }
    Section nface;
    nface.name = named ? safe_name(zone_name) : "NFACE_n";
    nface.type = CGNS_ENUMV(NFACE_n);
    nface.start = static_cast<cgsize_t>(mesh.faces.size()) + 1;
    nface.end = static_cast<cgsize_t>(mesh.faces.size() + mesh.cells.size());
    nface.offsets.push_back(0);
    for (std::size_t cell = 0; cell < mesh.cells.size(); ++cell) {
      const auto& faces = mesh.cell_faces.at(cell);
      for (int face_index : faces) {
        const bool owner = mesh.faces[static_cast<std::size_t>(face_index)].owner ==
                           static_cast<int>(cell);
        nface.elements.push_back((owner ? 1 : -1) *
                                 (static_cast<cgsize_t>(face_index) + 1));
      }
      nface.offsets.push_back(static_cast<cgsize_t>(nface.elements.size()));
    }
    check(cg_poly_section_write(file, base, zone, nface.name.c_str(),
                                CGNS_ENUMV(NFACE_n), nface.start, nface.end, 0,
                                nface.elements.data(), nface.offsets.data(), &section),
          "cg_poly_section_write NFACE_n");

    for (const Patch& patch : mesh.patches) {
      std::vector<cgsize_t> ids;
      ids.reserve(static_cast<std::size_t>(patch.count));
      for (int face = patch.start; face < patch.start + patch.count; ++face) {
        ids.push_back(static_cast<cgsize_t>(face) + 1);
      }
      patch_ids[patch.name] = ids;
    }
  } else {
    for (const Cell& cell : mesh.cells) {
      if (cell.type == "polyhedron") {
        throw std::runtime_error(
            "compat mode cannot write polyhedra; disable polyhedral agglomeration "
            "or use CGNS poly mode");
      }
    }
    // CGNS 读入方（如 Gmsh）期望先出现低维边界段，再出现体单元段。
    cgsize_t next = 1;
    for (const Patch& patch : mesh.patches) {
      std::map<int, std::vector<std::vector<int>>> by_size;
      for (int face_index = patch.start; face_index < patch.start + patch.count; ++face_index) {
        const std::vector<int>& nodes = mesh.faces[static_cast<std::size_t>(face_index)].nodes;
        by_size[static_cast<int>(nodes.size())].push_back(nodes);
      }
      std::vector<cgsize_t> ids;
      for (const auto& [size, faces] : by_size) {
        if (size != 3 && size != 4) {
          throw std::runtime_error("unsupported boundary face with " + std::to_string(size) +
                                   " nodes in patch " + patch.name);
        }
        Section section;
        section.type = size == 3 ? CGNS_ENUMV(TRI_3) : CGNS_ENUMV(QUAD_4);
        section.name = "Boundary_" + safe_name(patch.name) + "_" + std::to_string(size);
        section.start = next;
        section.end = next + static_cast<cgsize_t>(faces.size()) - 1;
        for (const std::vector<int>& face : faces) {
          for (int node : face) {
            section.elements.push_back(static_cast<cgsize_t>(node) + 1);
          }
        }
        int section_id = 0;
        check(cg_section_write(file, base, zone, section.name.c_str(), section.type,
                               section.start, section.end, 0, section.elements.data(),
                               &section_id),
              "cg_section_write boundary");
        for (cgsize_t id = section.start; id <= section.end; ++id) {
          ids.push_back(id);
        }
        next = section.end + 1;
      }
      patch_ids[patch.name] = ids;
    }

    for (const std::string type : {"tet", "prism", "hex", "pyramid"}) {
      std::vector<const Cell*> selected;
      for (const Cell& cell : mesh.cells) {
        if (cell.type == type) {
          selected.push_back(&cell);
        }
      }
      if (selected.empty()) {
        continue;
      }
      Section section;
      section.name = "Elements_" + type;
      section.type = element_code(type);
      section.start = next;
      section.end = next + static_cast<cgsize_t>(selected.size()) - 1;
      for (const Cell* cell : selected) {
        for (int node : ordered_nodes(*cell)) {
          section.elements.push_back(static_cast<cgsize_t>(node) + 1);
        }
      }
      int section_id = 0;
      check(cg_section_write(file, base, zone, section.name.c_str(), section.type, section.start,
                             section.end, 0, section.elements.data(), &section_id),
            "cg_section_write volumes");
      next = section.end + 1;
    }
  }

  // ZoneBC：每个 patch 一个 BC_t，位置在面心。
  std::set<std::string> families;
  for (const Patch& patch : mesh.patches) {
    const std::string name = surface_name(zone_name, patch.name, shared);
    const std::vector<cgsize_t>& ids = patch_ids[patch.name];
    if (ids.empty()) {
      continue;
    }
    const auto bc_type=(patch.bc=="wall" || patch.type=="wall") ? CGNS_ENUMV(BCWall) :
        patch.bc=="inflow" ? CGNS_ENUMV(BCInflow) : patch.bc=="outflow" ? CGNS_ENUMV(BCOutflow) :
        patch.bc=="symmetry" || patch.type=="symmetry" ? CGNS_ENUMV(BCSymmetryPlane) :
        patch.bc=="farfield" ? CGNS_ENUMV(BCFarfield) : CGNS_ENUMV(BCGeneral);
    int bc = 0;
    std::vector<cgsize_t> points = ids;
    // 连续 id 用 PointRange 更紧凑。
    bool contiguous = true;
    for (std::size_t index = 1; index < ids.size(); ++index) {
      if (ids[index] != ids[index - 1] + 1) {
        contiguous = false;
        break;
      }
    }
    if (contiguous) {
      std::vector<cgsize_t> range = {ids.front(), ids.back()};
      check(cg_boco_write(file, base, zone, name.c_str(), bc_type,
                          CGNS_ENUMV(PointRange), 2, range.data(), &bc),
            "cg_boco_write");
    } else {
      check(cg_boco_write(file, base, zone, name.c_str(), bc_type,
                          CGNS_ENUMV(PointList), static_cast<cgsize_t>(points.size()),
                          points.data(), &bc),
            "cg_boco_write");
    }
    check(cg_boco_gridlocation_write(file, base, zone, bc, CGNS_ENUMV(FaceCenter)),
          "cg_boco_gridlocation_write");
    if (families.insert(name).second) {
      int family = 0;
      check(cg_family_write(file, base, name.c_str(), &family), "cg_family_write");
      int fbc=0;
      check(cg_fambc_write(file,base,family,"FamilyBC",bc_type,&fbc),"cg_fambc_write");
    }
    check(cg_goto(file,base,"Zone_t",zone,"ZoneBC_t",1,"BC_t",bc,"end"),"cg_goto BC");
    check(cg_famname_write(name.c_str()),"cg_famname_write");
  }
}

}  // namespace

void export_vtk(const PolyMesh& mesh, const std::filesystem::path& path) {
  static const std::map<std::string, int> codes{
      {"tet", 10}, {"hex", 12}, {"prism", 13}, {"pyramid", 14}, {"polyhedron", 42}};
  if (mesh.cells.empty()) throw std::invalid_argument("VTK requires volume cells");
  std::size_t words = mesh.cells.size();
  for (std::size_t i = 0; i < mesh.cells.size(); ++i) {
    const auto& cell = mesh.cells[i];
    if (!codes.contains(cell.type)) throw std::invalid_argument("unknown VTK cell: " + cell.type);
    if (cell.type != "polyhedron") {
      words += cell.nodes.size();
    } else {
      ++words;
      for (int f : mesh.cell_faces.at(i)) words += 1 + mesh.faces.at(f).nodes.size();
    }
  }
  if (words > std::numeric_limits<int>::max() || mesh.points.size() > std::numeric_limits<int>::max())
    throw std::overflow_error("legacy VTK exceeds 32-bit connectivity");
  if (path.has_parent_path()) std::filesystem::create_directories(path.parent_path());
  std::ofstream file(path);
  file.exceptions(std::ios::badbit | std::ios::failbit);
  file.imbue(std::locale::classic());
  file << "# vtk DataFile Version 3.0\nmeshflow (m)\nASCII\nDATASET UNSTRUCTURED_GRID\n"
       << "POINTS " << mesh.points.size() << " double\n" << std::setprecision(17);
  for (const auto& p : mesh.points) file << p.x << ' ' << p.y << ' ' << p.z << '\n';
  file << "CELLS " << mesh.cells.size() << ' ' << words << '\n';
  for (std::size_t i = 0; i < mesh.cells.size(); ++i) {
    const auto& cell = mesh.cells[i];
    if (cell.type == "polyhedron") {
      const auto& faces = mesh.cell_faces.at(i);
      std::size_t length = 1;
      for (int f : faces) length += 1 + mesh.faces.at(f).nodes.size();
      file << length << ' ' << faces.size();
      for (int f : faces) {
        const auto& face = mesh.faces.at(f);
        file << ' ' << face.nodes.size();
        if (face.owner == static_cast<int>(i)) {
          for (int node : face.nodes) file << ' ' << node;
        } else {
          for (auto it = face.nodes.rbegin(); it != face.nodes.rend(); ++it) file << ' ' << *it;
        }
      }
    } else {
      auto nodes = ordered_nodes(cell);
      file << nodes.size();
      for (int node : nodes) file << ' ' << node;
    }
    file << '\n';
  }
  file << "CELL_TYPES " << mesh.cells.size() << '\n';
  for (const auto& cell : mesh.cells) file << codes.at(cell.type) << '\n';
  file.close();
}

namespace {
void validate_sections(const std::string& zone, const PolyMesh& mesh, std::set<std::string>& names,
                       const SharedNames& shared) {
  if (mesh.cells.empty() || mesh.faces.empty() || mesh.cell_faces.size() != mesh.cells.size())
    throw std::invalid_argument("QFlux: empty mesh or missing cell incidence: " + zone);
  std::size_t next = 0;
  while (next < mesh.faces.size() && mesh.faces[next].neighbour >= 0) ++next;
  if (std::any_of(mesh.faces.begin() + next, mesh.faces.end(),
                  [](const Face& f) { return f.neighbour >= 0; }))
    throw std::invalid_argument("QFlux: internal faces must precede boundary faces");
  for (const auto& p : mesh.patches) {
    if (p.start < 0 || p.count < 0 || static_cast<std::size_t>(p.start) != next ||
        static_cast<std::size_t>(p.count) > mesh.faces.size() - next)
      throw std::invalid_argument("QFlux: invalid boundary range: " + p.name);
    if (p.count && (p.name.empty() || !names.insert(surface_name(zone, p.name, shared)).second))
      throw std::invalid_argument("QFlux: duplicate or reserved boundary name after sanitization: " + p.name);
    next += p.count;
  }
  if (next != mesh.faces.size()) throw std::invalid_argument("QFlux: unassigned boundary faces: " + zone);
}

void write_zones(const MeshZones& zones, const std::filesystem::path& path, CgnsMode mode) {
  if (zones.empty()) {
    throw std::runtime_error("at least one mesh zone is required");
  }
  std::set<std::string> names;
  SharedNames shared;
  if (mode == CgnsMode::qflux) {
    names = {"GridCoordinates", "ZoneType", "InternalFaces", "ZoneBC", "DimensionalUnits", "DataClass"};
    std::set<std::string> seen;
    for (const auto& [zone, view] : zones) {
      if (!view) throw std::invalid_argument("null CGNS zone");
      for (const auto& p : view->patches)
        if (p.count && (!seen.insert(p.name).second || zones.contains(p.name))) shared.insert(p.name);
    }
  }
  for (const auto& [name, view] : zones) {
    if (!view) throw std::invalid_argument("null CGNS zone");
    const auto& mesh = *view;
    if (name.empty() || !names.insert(safe_name(name)).second) {
      throw std::runtime_error("CGNS zone names are not unique after sanitization");
    }
    if (mode == CgnsMode::qflux) validate_sections(name, mesh, names, shared);
    if (mode == CgnsMode::compat) {
      for (const Cell& cell : mesh.cells) {
        if (cell.type == "polyhedron") {
          throw std::runtime_error(
              "compat mode cannot write polyhedra; disable polyhedral agglomeration "
              "or use CGNS poly mode");
        }
      }
    }
  }
  if (path.has_parent_path()) std::filesystem::create_directories(path.parent_path());

  int file = 0;
  check(cg_open(path.string().c_str(), CG_MODE_WRITE, &file), "cg_open");
  try {
    int base = 0;
    check(cg_base_write(file, "base", 3, 3, &base), "cg_base_write");
    if (mode == CgnsMode::qflux) {
      check(cg_goto(file, base, "end"), "cg_goto base");
      check(cg_dataclass_write(CGNS_ENUMV(Dimensional)), "cg_dataclass_write");
      check(cg_units_write(CGNS_ENUMV(Kilogram), CGNS_ENUMV(Meter), CGNS_ENUMV(Second),
                           CGNS_ENUMV(Kelvin), CGNS_ENUMV(Radian)), "cg_units_write");
    }
    for (const auto& [name, mesh] : zones) {
      write_zone(file, base, name, *mesh, mode, shared);
    }
    check(cg_close(file), "cg_close");
  } catch (...) {
    cg_close(file);
    throw;
  }
}

}  // namespace

void write_qflux_cgns(const MeshZones& zones, const std::filesystem::path& path) {
  write_zones(zones, path, CgnsMode::qflux);
}

void write_cgns(const std::map<std::string, PolyMesh>& zones, const std::filesystem::path& path,
                CgnsMode mode) {
  MeshZones views;
  for (const auto& [name, mesh] : zones) views.emplace(name, &mesh);
  write_zones(views, path, mode);
}

void write_cgns(const PolyMesh& mesh, const std::filesystem::path& path, CgnsMode mode) {
  write_zones({{"Zone1", &mesh}}, path, mode);
}

}  // namespace meshflow
