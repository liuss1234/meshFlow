#pragma once
#include "meshflow/polymesh.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace meshflow {
// Only claim intersection on a planar ring. Project along its largest
// normal component: no grazing projection, and no assumption of convexity.
// Endpoints on a non-adjacent segment (including overlaps) are invalid too.
inline bool crossed_planar_ring(const std::vector<Vec3>& xyz,const std::vector<int>& v,Vec3 n){
  const int count=int(v.size());if(count<4)return false;
  auto p=[&](int i){return xyz[v[i%count]];};
  const auto origin=p(0);
  double span=0,depth=0;
  for(int i=1;i<count;++i){
    auto d=p(i)-origin;span=std::max(span,norm(d));depth=std::max(depth,std::abs(dot(d,n)));
  }
  if(!(span>0))return false; // duplicate/zero-area checks are separate
  if(norm(n)<.5){
    // The two lobes of a bow tie may cancel in the signed area vector.
    for(int i=2;i<count;++i){
      n=cross(p(1)-origin,p(i)-origin);
      if(norm(n)>1e-14*span*span)break;
    }
    if(!(norm(n)>0))return false;
    n=n/norm(n);depth=0;
    for(int i=1;i<count;++i)depth=std::max(depth,std::abs(dot(p(i)-origin,n)));
  }
  if(depth>1.e-9*span)return false;
  int axis=std::abs(n.x)>std::abs(n.y)?0:1;
  if(std::abs(n.z)>std::max(std::abs(n.x),std::abs(n.y)))axis=2;
  auto x=[axis](Vec3 a){return axis==0?a.y:a.x;};
  auto y=[axis](Vec3 a){return axis==2?a.y:a.z;};
  auto sign=[&](Vec3 a,Vec3 b,Vec3 c){
    const long double det=(static_cast<long double>(x(b))-x(a))*(static_cast<long double>(y(c))-y(a))-
                          (static_cast<long double>(y(b))-y(a))*(static_cast<long double>(x(c))-x(a));
    return (det>0)-(det<0);
  };
  auto outside=[](double a,double b,double c,double d){return std::max(a,b)<std::min(c,d)||std::max(c,d)<std::min(a,b);};
  for(int i=0;i<count-2;++i){
    auto a=p(i),b=p(i+1);
    for(int j=i+2;j<count;++j){
      if(!i && j==count-1)continue;
      auto c=p(j),d=p(j+1);
      if(outside(x(a),x(b),x(c),x(d))||outside(y(a),y(b),y(c),y(d)))continue;
      if(sign(a,b,c)*sign(a,b,d)<=0 && sign(c,d,a)*sign(c,d,b)<=0)return true;
    }
  }
  return false;
}
} // namespace meshflow
