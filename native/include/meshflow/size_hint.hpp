#pragma once
// CAD-space suggestions only. No mesher, boundary conditions or layer physics implied.
#include "meshflow/geometry.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <utility>
#include <vector>

namespace meshflow::size_hint {
struct Range { double maximum, minimum; };
struct Plan {
  std::array<double,3> span{};
  double base=0, smallRadius=0;
  bool volumeBased=false, limited=false;
  bool valid() const { return std::isfinite(base) && base>=3e-7 && base<=6e8; }
};
// Two significant digits, with precision matched to the existing CAD controls.
inline double neat(double x) {
  if (!(x>0) || !std::isfinite(x)) return 1e-7;
  const double p=std::pow(10.0, std::floor(std::log10(x))-1.0);
  return std::clamp(std::round(std::round(x/p)*p*1e7)/1e7,1e-7,1e9);
}
inline Plan analyze(const meshflow::GeometryModel& model) {
  Plan plan;
  if(model.faces.empty()) return plan;
  const auto box=model.bbox();
  for(int j=0;j<3;++j){
    plan.span[j]=box[j+3]-box[j];
    if(!std::isfinite(plan.span[j]) || plan.span[j]<0) return Plan{};
  }
  auto axes=plan.span; std::sort(axes.begin(),axes.end());
  if(!(axes[2]>0))return plan;
  double area=0;
  for(const auto& face:model.faces) if(face.area>0 && std::isfinite(face.area)) area+=face.area;
  double vol=model.solids.size()==1 ? model.solids.front().volume : 0;
  plan.volumeBased=vol>0 && std::isfinite(vol) && area>0 && std::isfinite(area) && axes[0]>0;
  if(!plan.volumeBased){
    // Do not infer a volume or a thin gap from an open or multi-solid input.
    plan.base=axes[2]/24;
    return plan;
  }
  double effectiveFaces=0;
  std::vector<std::pair<double,double>> radii;
  for(const auto& face:model.faces){
    if(!(face.area>0) || !std::isfinite(face.area))continue;
    // Sub-percent fillets contribute by area rather than by how finely CAD was split.
    effectiveFaces+=std::min(1.,face.area/(.005*area));
    if(face.radius>0 && std::isfinite(face.radius))radii.emplace_back(face.radius,face.area);
  }
  std::sort(radii.begin(),radii.end());
  double curved=0;
  for(auto [radius,a]:radii){curved+=a;if(curved>=0.01*area){plan.smallRadius=radius;break;}}
  const double scale=std::cbrt(vol);
  const double detail=std::clamp(std::sqrt(effectiveFaces/12.),1.,2.2);
  // 2V/A is a characteristic thickness, not a measured minimum clearance.
  const double h=std::min({scale/(13.*detail),0.60*(2.*vol/area),axes[0]/2.});
  // Prevent a lone thin feature from setting an unbounded whole-domain cost.
  const double guard=std::max(scale/45.,std::sqrt(area)/220.);
  plan.limited=guard>h;
  plan.base=std::max(h,guard);
  return plan;
}
inline Range range(const Plan& plan,int mode){
  const double factor=mode==0 ? 1.5 : (mode==2 ? 0.67 : 1.0);
  const double top=neat(plan.base*factor);
  double floor=top*.16;
  if(plan.smallRadius>0)floor=std::clamp(plan.smallRadius*.36*factor,top*.055,top*.16);
  return {top,std::min(top,neat(floor))};
}
inline double faceSize(const meshflow::FaceRecord& f,Range r){
  if(!(r.minimum>0 && r.minimum<=r.maximum))return 0;
  double h=r.maximum*.6;
  if(f.area>0)h=std::min(h,std::sqrt(f.area)/5.);
  if(f.radius>0)h=std::min(h,.35*f.radius);
  return std::clamp(neat(h),r.minimum,r.maximum);
}
} // namespace meshflow::size_hint
