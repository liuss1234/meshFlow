#pragma once
#include <set>

#include "meshflow/polymesh.hpp"

namespace meshflow {

struct AgglomerationStats {
  std::size_t cells_before = 0;
  std::size_t merged_pairs = 0;
  std::size_t rejected_non_orthogonal = 0;
  int max_faces = 0;
};

// Construction decisions only. Counts are not final mesh violations.
struct FvGuardStats {
  std::size_t weak_contacts=0, alternate_sites=0, unresolved=0, layer_vetoes=0;
  std::size_t contact_trials=0, placed_sites=0, star_splits=0, unplaced_contacts=0;
  std::map<std::string,std::size_t> rollbacks;
  int first_face=-1;
  double first_owner=0, first_neighbour=0;
};

// 按四面体的边邻域构造对偶多边形面，保留边界分区与折线。
PolyMesh vertex_dual(const PolyMesh& primal);
// Unlayered dual with local protection of unsupported boundary corners.
PolyMesh guarded_dual(const PolyMesh& primal, std::size_t& blocked,
                      const std::vector<Vec3>& moves={}, std::vector<Vec3>* offsets=nullptr,
                      FvGuardStats* guard_stats=nullptr);

// 仅聚合共享内部面的凸单元对；不移动节点或改变边界、棱柱层。
AgglomerationStats agglomerate_cells(PolyMesh& mesh, int max_faces = 16, bool avoid_warnings = false,
                                     const std::set<int>& protected_cells = {});

// Generation only: never run repair on readback or during quality assessment.
std::size_t improve_interior(PolyMesh& mesh,bool protect_corners=false);
// 对偶多面体面平面度/非正交联合优化：仅移动内部对偶点，降低翘曲并改善扭转与非正交。
std::size_t improve_planarity(PolyMesh& mesh);
std::size_t repair_pairs(PolyMesh& mesh,int max_faces);
// Generation only, for an unlayered dual. Never alter CAD patches.
std::size_t repair_volume_jumps(PolyMesh& mesh,int max_faces);
// Quality-constrained graph aggregation on the joined freeform mesh.
// Preserve all prism and transition cells and report unmatched tets as such.
void pack_layer_core(PolyMesh& mesh,int max_faces,bool avoid_warnings, bool graded=false,
                     FvGuardStats* guard_stats=nullptr);

}  // namespace meshflow
