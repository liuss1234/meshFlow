#pragma once
#include "meshflow/polymesh.hpp"

namespace meshflow {
// Detached cells for freeform::join. The frozen surface occupies the first
// front_size point IDs, in exactly the order used by the prism stacks.
struct LayerDual {
  std::vector<Vec3> points, offsets;
  std::vector<Cell> cells;
  std::size_t seeds = 0, rejected = 0;
};
LayerDual restricted_dual(const PolyMesh& primal, std::size_t front_size,
                          const std::vector<Vec3>& shifts);
std::size_t balance_residuals(PolyMesh& mesh, int max_faces);
void pack_wall_columns(PolyMesh& mesh,int max_faces=32, std::vector<Vec3>* offsets=nullptr);
std::size_t restore_shared_lids(PolyMesh& mesh,int max_faces);
// After dual grading, replace eligible split disks by one true internal face.
std::size_t rebuild_layer_caps(PolyMesh& mesh,int max_faces,bool adaptive=false);
// Merge a pinched termination only if both centre conventions improve.
std::size_t repair_layer_rim(PolyMesh& mesh, int max_faces);
}  // namespace meshflow
