#include "Section.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>

namespace {
using Edge=std::pair<int,int>;
using Loop=std::vector<int>;

// A cap may be concave. Ear clipping avoids drawing across a re-entrant edge.
void fill_cap(ViewportContent& out, Loop loop, int cell, ViewportContent::Material material) {
  const auto& p=out.points;
  auto turn=[&](int a, int b, int c) {return component(cross(p[b]-p[a],p[c]-p[a]),out.section_axis);};
  double area=0;
  for (std::size_t j=2; j<loop.size(); ++j) area+=turn(loop[0],loop[j-1],loop[j]);
  if (area<0) std::reverse(loop.begin(),loop.end());
  const int group=-2;
  out.boundary_loops.push_back(loop); out.boundary_groups.push_back(group);
  while (loop.size()>=3) {
    bool found=false;
    for (std::size_t i=0; i<loop.size(); ++i) {
      const int a=loop[(i+loop.size()-1)%loop.size()], b=loop[i], c=loop[(i+1)%loop.size()];
      if (turn(a,b,c)<=0) continue;
      if (std::any_of(loop.begin(),loop.end(),[&](int n){
        return n!=a && n!=b && n!=c && turn(a,b,n)>=0 && turn(b,c,n)>=0 && turn(c,a,n)>=0;
      })) continue;
      out.triangles.push_back({{a,b,c},group,cell,material});
      loop.erase(loop.begin()+i);
      found=true; break;
    }
    if (!found) break;
  }
}
}  // namespace

ViewportContent section_x(const meshflow::PolyMesh& mesh, int percent) {
  if (mesh.points.empty()) return {};
  const auto [lo,hi]=std::minmax_element(mesh.points.begin(),mesh.points.end(),
      [](const auto& a, const auto& b){return a.x<b.x;});
  return section_at(mesh,0,lo->x+(hi->x-lo->x)*percent/100.0);
}

ViewportContent section_at(const meshflow::PolyMesh& mesh, int axis, double plane) {
  if (axis<0 || axis>2 || !std::isfinite(plane)) throw std::invalid_argument("invalid section plane");
  ViewportContent out;
  out.section=true;out.section_axis=axis;
  if (mesh.points.empty()) return out;
  auto coord=[axis](const meshflow::Vec3& p){return component(p,axis);};
  const auto [lo,hi]=std::minmax_element(mesh.points.begin(),mesh.points.end(),
      [&](const auto& a, const auto& b){return coord(a)<coord(b);});
  // Consistent one-sided limit when the cutting plane hits a vertex.
  const double tol=(coord(*hi)-coord(*lo))*1e-10;
  if (std::any_of(mesh.points.begin(),mesh.points.end(),[&](const auto& p){return std::abs(plane-coord(p))<tol;})) plane+=2*tol;
  std::map<Edge,int> cut;
  std::map<int,std::vector<Edge>> segments;
  for (int i=0;i<static_cast<int>(mesh.faces.size());++i) {
    const auto& f=mesh.faces[i];const auto& nodes=f.nodes;
    const bool side=coord(mesh.points[nodes.front()])<plane;
    if (std::all_of(nodes.begin()+1,nodes.end(),[&](int v){return (coord(mesh.points[v])<plane)==side;}))continue;
    // For non-planar polygons intersect the signed-volume centroid fan, not
    // a straight chord between the first and last edge hits. Negative tags
    // share radial cuts on this face only. Both cells reuse every segment.
    meshflow::Vec3 center;
    if (nodes.size()>3) {
      center=face_geometry(mesh.points,nodes).centroid;
      if (std::abs(coord(center)-plane)<tol) {
        if (axis==0) center.x+=2*tol;
        else if (axis==1) center.y+=2*tol;
        else center.z+=2*tol;
      }
    }
    auto intersect=[&](std::array<int,3> tri){
      int hits[2],count=0;
      for(int j=0;j<3;++j) {
        const int a=tri[j],b=tri[(j+1)%3];
        const auto &u=a<0?center:mesh.points[a], &v=b<0?center:mesh.points[b];
        if ((coord(u)<plane)==(coord(v)<plane))continue;
        auto [it,fresh]=cut.try_emplace(std::minmax(a,b),static_cast<int>(out.points.size()));
        if (fresh)out.points.push_back(u+(v-u)*((plane-coord(u))/(coord(v)-coord(u))));
        hits[count++]=it->second;
      }
      if (count==2)for(int id:{f.owner,f.neighbour})if(id>=0&&id<int(mesh.cells.size()))
        segments[id].emplace_back(hits[0],hits[1]);
    };
    if(nodes.size()==3)intersect({nodes[0],nodes[1],nodes[2]});
    else for(std::size_t j=0;j<nodes.size();++j)intersect({nodes[j],nodes[(j+1)%nodes.size()],-i-1});
  }
  for (auto& [cell,edges] : segments) {
    const bool prism=mesh.is_layer(cell);
    const bool transition=mesh.transition_cells.contains(cell);
    out.show_materials|=prism || transition;
    out.show_transitions|=transition;
    const auto material=transition?ViewportContent::Transition:prism?ViewportContent::Prism:ViewportContent::Core;
    while (!edges.empty()) {
      Loop loop{edges.back().first,edges.back().second}; edges.pop_back();
      while (loop.front()!=loop.back()) {
        const auto edge=std::find_if(edges.begin(),edges.end(),[&](Edge e){return e.first==loop.back() || e.second==loop.back();});
        if (edge==edges.end()) break;
        loop.push_back(edge->first==loop.back()?edge->second:edge->first);
        *edge=edges.back(); edges.pop_back();
      }
      if (loop.size()<4 || loop.front()!=loop.back()) continue;
      loop.pop_back(); fill_cap(out,std::move(loop),cell,material);
    }
  }
  return out;
}
