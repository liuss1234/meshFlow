#pragma once
#include "Viewport.hpp"
#include "meshflow/multi_region.hpp"

// No geometry engines run in the modal editor. The worker supplies a snapshot.
ViewportContent regionPreviewMesh(const meshflow::GeometryModel& geometry);
struct RegionChoice {
  std::string recipe;
  bool generate = false;
};
RegionChoice editRegionPlan(QWidget* parent, const meshflow::MultiRegionPlan& plan,
                            ViewportContent preview, const QString& blocked);
