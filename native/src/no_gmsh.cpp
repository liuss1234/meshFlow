#include "gmsh_adapter.hpp"
#include "round.hpp"
#include <stdexcept>
namespace meshflow {
std::unique_ptr<backend::CadMesher> backend::gmsh_provider(const GeometryModel&,const Recipe&,const SizeField&,MeshResult&){
  throw std::invalid_argument("Gmsh was disabled at build time; select an installed CAD provider");
}
PrismStats preview_pins(const GeometryModel&,const std::set<std::string>&,const BoundaryLayer&){throw std::invalid_argument("pin sweep requires Gmsh");}
void generate_pins(const GeometryModel&,const Recipe&,const std::set<std::string>&,const PatchTypes&,MeshResult&,double){throw std::invalid_argument("pin sweep requires Gmsh");}
}
