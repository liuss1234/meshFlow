#pragma once
#include "Viewport.hpp"
#include "meshflow/polymesh.hpp"

inline double component(const meshflow::Vec3& p,int axis) {
  return axis==0?p.x:axis==1?p.y:p.z;
}
// The entity of a section triangle is a cell id. Coordinates are in metres.
ViewportContent section_at(const meshflow::PolyMesh& mesh, int axis, double plane);
ViewportContent section_x(const meshflow::PolyMesh& mesh, int percent);
