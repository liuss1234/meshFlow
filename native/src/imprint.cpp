#include "backend.hpp"
#include <BRepMesh_Delaun.hxx>
#include <BRepMesh_DataStructureOfDelaun.hxx>
#include <NCollection_IncAllocator.hxx>
#include <algorithm>
#include <set>
#include <stdexcept>

namespace meshflow::backend {
// Remesh a planar patch, never a CAD edge. OCCT enforces the original oriented
// wire(s), including holes. The rest of the tessellation is preserved by ID.
// A constraint that cannot be honoured aborts the job before volume generation.
void imprint(Triangulation& body,const SizeField& field,const std::string& patch){
  using Edge=std::pair<int,int>;
  using Wire=std::map<Edge,Edge>;
  const auto& xyz=body.points;
  std::set<int> pool,rim;
  Wire wire;
  Vec3 normal,base,axis;double area=0;
  auto add=[&](Wire& edges,int a,int b,int c){
    auto n=cross(xyz[b]-xyz[a],xyz[c]-xyz[a]);
    if(dot(n,normal)<0)std::swap(a,b);
    for(Edge e: {Edge{a,b},Edge{b,c},Edge{c,a}}){
      auto [it,ok]=edges.emplace(std::minmax(e.first,e.second),e);
      if(!ok){if(it->second==e)throw std::invalid_argument("overlapping port triangles");edges.erase(it);}
    }
    return norm(n)*.5;
  };
  for(auto it=body.patches.begin();it!=body.patches.end();){
    if(it->second!=patch){++it;continue;}
    const auto& v=it->first;
    if(pool.empty()){
      base=xyz[v[0]];axis=xyz[v[1]]-base;normal=cross(axis,xyz[v[2]]-base);
      if(!(norm(normal)>0))throw std::invalid_argument("degenerate port");
      normal=normal/norm(normal);axis=axis/norm(axis);
    }
    area+=add(wire,v[0],v[1],v[2]);pool.insert(v.begin(),v.end());it=body.patches.erase(it);
  }
  if(wire.empty())throw std::invalid_argument("no trimmed port");
  for(auto [_,e]:wire){rim.insert(e.first);rim.insert(e.second);}
  const auto orth=cross(normal,axis);
  std::set<int> omit;
  for(const auto& site:field.sites){
    if(std::abs(dot(site.position-base,normal))>1.e-7*site.h)throw std::invalid_argument("off-plane port point");
    for(int i:pool)if(!rim.contains(i)&&norm(xyz[i]-site.position)<.65*site.h)omit.insert(i);
  }
  for(auto& [tri,name]:body.patches)for(int v:tri)if(omit.contains(v))throw std::invalid_argument("cannot replace a shared feature point");
  for(int i:omit)pool.erase(i);
  const int first=int(xyz.size());
  for(const auto& site:field.sites){pool.insert(int(xyz.size()));body.points.push_back(site.position);}
  Handle(BRepMesh_DataStructureOfDelaun) ds=new BRepMesh_DataStructureOfDelaun(new NCollection_IncAllocator,int(pool.size()));
  IMeshData::VectorOfInteger ids;
  std::map<int,int> index;
  for(int i:pool){
    auto d=xyz[i]-base;
    auto id=ds->AddNode(BRepMesh_Vertex(gp_XY(dot(d,axis),dot(d,orth)),i+1,rim.contains(i)?BRepMesh_Frontier:BRepMesh_Free));
    if(ds->GetNode(id).Location3d()!=i+1)throw std::invalid_argument("duplicate port or boundary vertex");
    ids.Append(id);index[i]=id;
  }
  for(auto [_,e]:wire)ds->AddLink(BRepMesh_Edge(index.at(e.first),index.at(e.second),BRepMesh_Frontier));
  BRepMesh_Delaun triangulate(ds,ids);
  Wire check;double after=0;
  for(IMeshData::MapOfInteger::Iterator it(ds->ElementsOfDomain());it.More();it.Next()){
    int ids3[3];ds->ElementNodes(ds->GetElement(it.Key()),ids3);
    std::vector<int> tri;
    for(int i:ids3){int j=ds->GetNode(i).Location3d()-1;if(!index.contains(j))throw std::runtime_error("invalid imprint node");tri.push_back(j);pool.erase(j);}
    after+=add(check,tri[0],tri[1],tri[2]);std::sort(tri.begin(),tri.end());
    if(!body.patches.emplace(tri,patch).second)throw std::runtime_error("duplicate imprint triangle");
  }
  if(!pool.empty()||wire!=check||std::abs(after-area)>1.e-9*area)throw std::invalid_argument("port site outside trimmed patch or lost wire");
  // Compact replaced interior samples without touching the order of other points.
  std::vector<int> map(xyz.size());int next=0;
  for(int i=0;i<int(xyz.size());++i)if(i>=first||!omit.contains(i)){map[i]=next;body.points[next++]=xyz[i];}
  body.points.resize(next);Labels out;
  for(auto& [tri,name]:body.patches)out.emplace(std::vector<int>{map[tri[0]],map[tri[1]],map[tri[2]]},name);
  body.patches=std::move(out);
}
} // namespace meshflow::backend
