#pragma once
#include "meshflow/meshing.hpp"

namespace meshflow {
struct RadialDomain {
  Vec3 origin, axis;  // metres, unit direction
  double inner=0, outer=0;
  std::string inside, outside;
};
using PatchTypes=std::map<std::string,std::pair<std::string,std::string>>;
using LayerProfiles=std::map<int,std::vector<Vec3>>; // wall to interface, inclusive
struct CrossSection {
  std::vector<Vec3> xy;
  std::vector<std::vector<int>> polygons;
  std::map<std::pair<int,int>,std::string> sides;
};
PolyMesh sweep_section(const CrossSection&,Vec3,Vec3,int,const std::string&,const std::string&,const PatchTypes&);
PrismStats insert_profiles(PolyMesh&,const std::set<std::string>&,const BoundaryLayer&,PrismStats,const LayerProfiles&);
PrismStats layer_spacing(const BoundaryLayer&,double);
void limit_spacing(PrismStats&,double);
void check_gap(PrismStats&,const BoundaryLayer&,double,int,const std::vector<std::string>&);
PrismStats preview_pins(const GeometryModel&,const std::set<std::string>&,const BoundaryLayer&);
void generate_pins(const GeometryModel&,const Recipe&,const std::set<std::string>&,const PatchTypes&,MeshResult&,double);
PrismStats preflight_planar(const GeometryModel&,const std::set<std::string>&,const BoundaryLayer&);
PrismStats radial_spacing(const RadialDomain&,const std::set<std::string>&,const BoundaryLayer&,double);
PrismStats insert_radial(PolyMesh&,const std::set<std::string>&,const BoundaryLayer&,const RadialDomain&,PrismStats);
bool use_freeform(const GeometryModel&,const BoundaryLayer&);
PrismStats preview_freeform(const GeometryModel&,const TessellatedGeometry&,const std::set<std::string>&,const BoundaryLayer&);
void generate_freeform(const GeometryModel&,const TessellatedGeometry&,const Recipe&,const std::set<std::string>&,const PatchTypes&,MeshResult&);
void generate_round(const GeometryModel&,const Recipe&,const std::set<std::string>&,const PatchTypes&,MeshResult&);
} // namespace meshflow
