#pragma once
#include "meshflow/polyhedral.hpp"

namespace meshflow::fv {
// Construction of residual dual sites and the core side of frozen layer caps.
void place_contacts(PolyMesh&, FvGuardStats&, std::vector<Vec3>& offsets);
}
