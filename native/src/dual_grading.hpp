#pragma once
#include "meshflow/meshing.hpp"

namespace meshflow {
// Generation only. A trial tetra mesh shares node IDs with the frozen scaffold.
// The offsets are transported through the actual dual interpolation stencils.
std::vector<Vec3> fit_tetra_sites(const PolyMesh& scaffold, double grading,
                                 const std::vector<double>& outer_height, GradingStats& stats);
void grade_dual(PolyMesh& mesh, const std::vector<Vec3>& offsets, bool layered, GradingStats& stats);
std::vector<double> clipped_targets(const PolyMesh&,const std::map<std::string,double>& sizes);
std::size_t repair_clipped_dual(PolyMesh&,int,const std::map<std::string,double>& sizes);
void balance_patch_dual(PolyMesh&,const std::map<std::string,double>& sizes,GradingStats&);
int place_first_row(PolyMesh&,int max_faces);
// Final generation pass, before ordering and exporting the face graph.
void improve_joint_core(PolyMesh&,int max_faces,GradingStats&);
} // namespace meshflow
