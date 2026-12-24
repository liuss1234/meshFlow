#pragma once
#include "meshflow/meshing.hpp"
#include <nlohmann/json.hpp>

namespace meshflow::backend {
using Labels = std::map<std::vector<int>, std::string>;
using Types = std::map<std::string, std::pair<std::string, std::string>>;
using Resolved = std::map<std::string, std::vector<int>>;
using json = nlohmann::json;
struct SizeField {
  double max_h, min_h, grading;
  std::map<int, double> local;
  std::vector<SizingDisk> disks;
  struct Site {Vec3 position;double h;};
  struct PatchSize {std::vector<int> faces;double size;};
  std::vector<PatchSize> groups;
  std::vector<Site> sites;
  std::string site_hash;
  int port_id=0;
  bool graded=false;
  double disk_limit(Vec3,double) const;
  json parameters(double scale,bool sample=false) const;
};
SizeField sizes(const GeometryModel&, const Recipe&, const Resolved&, MeshResult&);
// The triangle table is in the caller's units. A frozen fill may only append points.
struct Triangulation {
  std::vector<Vec3> points;
  std::vector<Cell> cells;
  Labels patches;
};
void imprint(Triangulation&,const SizeField&,const std::string&);
Triangulation fill(const GeometryModel&, const SizeField&, double scale, const std::vector<Vec3>&,
                   const Labels&, MeshResult&,const Backend&);
Triangulation surface(const GeometryModel&,const SizeField&,const Backend&,MeshResult&);
Triangulation occ(const GeometryModel&, const SizeField&, MeshResult&);
PolyMesh foam_dual(const PolyMesh&, MeshResult&);
void signature(const PolyMesh&, MeshResult&);
void record(MeshResult&, const json&);
void record_surface(const std::vector<Vec3>&, const Labels&, MeshResult&);
}  // namespace meshflow::backend
