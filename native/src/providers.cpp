#include "meshflow/providers.hpp"
#include "meshflow/paths.hpp"
#include <QCryptographicHash>
#include <QFile>
#include <QFileInfo>
#include <nlohmann/json.hpp>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <stdexcept>

namespace meshflow::providers {
namespace fs=std::filesystem;
using json=nlohmann::json;
namespace {
thread_local Options policy;
#ifdef MESHFLOW_HAS_GMSH
constexpr bool gmsh=true;
#else
constexpr bool gmsh=false;
#endif
bool valid(const std::string& s){
  return !s.empty() && s.size()<=64 && std::all_of(s.begin(),s.end(),[](unsigned char c){
    return (c>='a'&&c<='z')||(c>='0'&&c<='9')||c=='-'||c=='_';});
}
struct Catalog {
  std::map<std::string,Stage> stages;
  std::vector<std::string> rejected;
};
Catalog discover(){
  Catalog out;
  const auto dir=qEnvironmentVariable("MESHFLOW_TRUSTED_PLUGINS");
  if(dir.isEmpty())return out;
  try {
    const fs::path root(dir.toStdU16String());
    if(!root.is_absolute() || !fs::is_directory(root) || fs::is_symlink(root))
      throw std::invalid_argument("plugin root must be an absolute trusted directory");
    for(const auto& x:fs::directory_iterator(root)){
      auto path=x.path();if(path.extension()!=".json")continue;
      try{
        auto local=[&](const fs::path& f){return fs::is_regular_file(f)&&!fs::is_symlink(f)&&fs::canonical(f).parent_path()==fs::canonical(root);};
        if(!local(path)||fs::file_size(path)>65536)throw std::invalid_argument("invalid manifest");
        json q;std::ifstream(path)>>q;Stage s;
        s.id=q.at("id");s.kind=q.at("stage");s.version=q.at("version");s.digest=q.at("sha256");s.layers=q.at("layers");s.spatial=q.value("spatial",std::string{})=="meshflow.spatial/1";
        if(!s.id.starts_with("ext-")||!valid(s.id)||s.id!=utf8(path.stem())||s.version.empty()||s.version.size()>64||
            q.at("protocol")!="meshflow.stage/1"||(s.kind!="surface"&&s.kind!="volume")||
            q.at("input")!=(s.kind=="surface"?"brep":"frozen-tri32")||
            q.at("output")!=(s.kind=="surface"?"tri32":"tet32"))throw std::invalid_argument("invalid ID, stage or protocol");
        s.entry=root/(s.id+".py");
        if(!local(s.entry)||fs::file_size(s.entry)>4194304||digest(s.entry)!=s.digest)
          throw std::invalid_argument("missing or unpinned entry point");
        const auto& limits=q.at("parameters");if(!limits.is_object())throw std::invalid_argument("expected limits object");
        for(const auto& [name,v]:limits.items()){
          if(!valid(name)||!v.is_array()||v.size()!=2)throw std::invalid_argument("invalid parameters");
          double lo=v[0].get<double>(),hi=v[1].get<double>();
          if(!std::isfinite(lo)||!std::isfinite(hi)||hi<lo)throw std::invalid_argument("invalid bounds");
          s.limits[name]={lo,hi};
        }
        out.stages.emplace(s.id,s);
      }catch(const std::exception& e){out.rejected.push_back(utf8(path.filename())+": "+e.what());}
    }
  }catch(const std::exception& e){out.rejected.push_back(e.what());}
  return out;
}
std::vector<Route> choices(const Catalog& catalog){
  std::vector<Route> list;
  auto add=[&](std::string title,std::string surface,std::string volume,std::string dual,bool layers,
               std::map<std::string,double> parameters={}){
    std::string error;
    if(surface=="gmsh"&&!gmsh)error="Gmsh disabled in this build";
    else if(volume=="netgen"||volume.starts_with("ext-")||dual=="foam14"){
      QFileInfo python(qEnvironmentVariable("MESHFLOW_BACKEND_PYTHON"));
      QFileInfo worker(qEnvironmentVariable("MESHFLOW_BACKEND_WORKER",QStringLiteral(MESHFLOW_PROVIDER_FILE)));
      if(!python.isAbsolute()||!python.isExecutable()||!python.isFile())error="MESHFLOW_BACKEND_PYTHON missing or not executable";
      else if((volume=="netgen"||dual=="foam14")&&(!worker.isAbsolute()||!worker.isFile()))error="missing backend worker";
    }
    list.push_back({title,surface,volume,dual,layers,error,std::move(parameters)});
  };
  add("自动 · 保留原路径","gmsh","auto","native",true);
  add("Gmsh · Delaunay","gmsh","gmsh-delaunay","native",true);
  add("Gmsh · Frontal","gmsh","gmsh-frontal","native",true);
  add("独立 Netgen · 冻结三角面","gmsh","netgen","native",true);
  add("独立 Netgen · CAD 全流程（无层）","netgen","netgen","native",false);
  add("Gmsh Delaunay → OF14 对偶（无层）","gmsh","gmsh-delaunay","foam14",false);
  add("独立 Netgen → OF14 对偶（无层）","gmsh","netgen","foam14",false);
  add("Netgen OCC → OF14 对偶（无层）","netgen","netgen","foam14",false);
  add("Gmsh Frontal → OF14 对偶（无层）","gmsh","gmsh-frontal","foam14",false);
  add("自动母网 → OF14 对偶（无层）","gmsh","auto","foam14",false);
  add("Gmsh 5 · DualMesh 多面体对偶（无层）","gmsh","gmsh-dual","native",false);
  add("Gmsh 5 · DualMesh 多面体 + 边界层（实验）","gmsh","gmsh-dual","native",true,{{"boundary_layer",1.0}});
  add("Gmsh 5 · 六面体主导混合网格","gmsh","gmsh-hybrid","native",false);
  add("Gmsh 5 · 全六面体网格","gmsh","gmsh-hex","native",false);
  for(const auto& [id,stage]:catalog.stages){
    if(stage.kind=="surface")add(id+" → Netgen",id,"netgen","native",stage.layers);
    else add("Gmsh → "+id,"gmsh",id,"native",stage.layers);
  }
  return list;
}
} // namespace
std::vector<Route> routes(){return choices(discover());}
Stage plugin(const std::string& id,const std::string& kind){
  const auto entries=discover();auto it=entries.stages.find(id);
  if(it==entries.stages.end()||it->second.kind!=kind)throw std::invalid_argument("unknown or rejected stage: "+id);
  return it->second;
}
std::string describe(){
  auto cat=discover();json list=json::array(),stages=json::array();
  for(const auto& r:choices(cat)){
    json route{{"title",r.title},{"surface",r.surface},{"volume",r.volume},{"dual",r.dual},
               {"layers",r.layers},{"unavailable",r.unavailable}};
    if(!r.parameters.empty())route["parameters"]=r.parameters;
    list.push_back(route);
  }
  for(const auto& [id,u]:cat.stages)stages.push_back({{"id",id},{"kind",u.kind},{"sha256",u.digest},{"version",u.version},{"parameters",u.limits},{"spatial",u.spatial}});
  return json{{"protocol","meshflow.stage/1"},{"gmsh_compiled",gmsh},{"routes",list},{"plugins",stages},{"rejected",cat.rejected},
      {"front","native/frozen-tri32"},{"quality","native; checkMesh external"},{"fallback",false}}.dump(2);
}
void validate(const Backend& b,bool layers,bool disks){
  for(const auto& r:routes())if(r.surface==b.surface && r.volume==b.volume && r.dual==b.dual){
    if(!r.unavailable.empty())throw std::invalid_argument(r.unavailable+"; no fallback");
    if(b.volume=="gmsh-dual"){
      for(auto [key,value]:b.parameters){
        if((key=="voronoi"||key=="boundary_layer") && (value==0.0||value==1.0)) continue;
        throw std::invalid_argument("unrecognized or out-of-range parameter: "+key);
      }
    }
    const bool dual_layers=gmsh_dual_boundary_layer(b);
    if(layers&&!r.layers&&!dual_layers)
      throw std::invalid_argument("provider combination does not support layers");
    if(dual_layers&&!layers)
      throw std::invalid_argument("backend.parameters.boundary_layer=1 requires a boundary_layer recipe section");
    const bool port=!policy.sites.empty();
    if(port && (b.dual!="native" || (b.volume!="auto" && b.volume!="netgen")))
      throw std::invalid_argument("port/1 requires native dual with auto or independent Netgen filling");
    if(port || disks){
      auto spatial=[](const std::string& id,const char* stage){return id.starts_with("ext-")&&plugin(id,stage).spatial;};
      if(b.surface!="gmsh"&&!spatial(b.surface,"surface"))throw std::invalid_argument("surface lacks spatial-size/1 (disks or port sites)");
      if(b.volume.starts_with("ext-")&&!spatial(b.volume,"volume"))throw std::invalid_argument("fill lacks spatial-size/1");
    }
    bool external=b.surface.starts_with("ext-")||b.volume.starts_with("ext-");
    if(b.volume!="gmsh-dual"&&!external&&!b.parameters.empty()){
      throw std::invalid_argument("unknown provider parameters");
    }
    if(external){
      auto stage=b.surface.starts_with("ext-")?plugin(b.surface,"surface"):plugin(b.volume,"volume");
      for(auto [key,h]:b.parameters){auto j=stage.limits.find(key);
        if(j==stage.limits.end()||!std::isfinite(h)||h<j->second.first||h>j->second.second)
          throw std::invalid_argument("unrecognized or out-of-range parameter: "+key);
      }
    }
    return;
  }
  throw std::invalid_argument("unavailable surface/volume/dual route: "+b.surface+"/"+b.volume+"/"+b.dual+"; no fallback");
}
std::string digest(const fs::path& file){
  QFile f(QString::fromStdU16String(file.u16string()));QCryptographicHash h(QCryptographicHash::Sha256);
  if(!f.open(QIODevice::ReadOnly)||!h.addData(&f))throw std::runtime_error("cannot hash stage input");
  return h.result().toHex().toStdString();
}
void configure(Options o){
  if(!o.trace.empty()&&!fs::create_directories(o.trace))throw std::invalid_argument("use a fresh stage trace directory");
  policy=std::move(o);
}
const Options& options(){return policy;}
TraceScope::TraceScope(const std::string& child):previous_(policy.trace) {
  if (previous_.empty()) return;
  auto next=previous_/child;
  if (child.empty() || child=="." || child==".." || fs::path(child).has_parent_path() || !fs::create_directory(next))
    throw std::invalid_argument("use a fresh stage trace subdirectory");
  policy.trace=std::move(next);
}
TraceScope::~TraceScope(){policy.trace=std::move(previous_);}
void capture(const PolyMesh& m,const std::string& stage){
  if(policy.trace.empty())return;
  auto out=policy.trace/stage;
  if(!fs::create_directory(out))throw std::runtime_error("duplicate stage in trace; use a single-region run");
  write_polymesh(m,out/"constant"/"polyMesh");
}
} // namespace meshflow::providers
