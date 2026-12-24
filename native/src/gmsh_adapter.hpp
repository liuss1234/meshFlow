#pragma once
#include "backend.hpp"
#include <memory>
namespace meshflow::backend {
// Scoped adapter: any imported Gmsh model is released with the session.
struct CadMesher {
  virtual ~CadMesher()=default;
  virtual TessellatedGeometry surface()=0;
  virtual PolyMesh volume(const Types&,MeshResult&)=0;
};
std::unique_ptr<CadMesher> gmsh_provider(const GeometryModel&,const Recipe&,const SizeField&,const Resolved&,MeshResult&);
}
