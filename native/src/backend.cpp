#include "backend.hpp"
#include "meshflow/providers.hpp"
#include "meshflow/parallel.hpp"
#include <QCryptographicHash>
#include <QProcessEnvironment>
#include <QFile>
#include <QFileInfo>
#include <QProcess>
#include <QTemporaryDir>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <stdexcept>
#include <array>
#include <set>

namespace meshflow::backend {
namespace fs = std::filesystem;
namespace {
using Hash = QCryptographicHash;
std::string hex(Hash& h) { return h.result().toHex().toStdString(); }
void put(Hash& h, const auto& x) { h.addData(QByteArrayView(reinterpret_cast<const char*>(&x), sizeof(x))); }
struct Job {
  QTemporaryDir work;
  fs::path root;
  Job() {
    if (!work.isValid()) throw std::runtime_error("cannot create backend scratch directory");
    root = fs::path(work.path().toStdU16String());
  }
  void run(json request, MeshResult& result, const providers::Stage* plugin=nullptr) {
    QString exe = qEnvironmentVariable("MESHFLOW_BACKEND_PYTHON");
    if (!QFileInfo(exe).isAbsolute() || !QFileInfo(exe).isExecutable())
      throw std::invalid_argument(
          "MESHFLOW_BACKEND_PYTHON must be an absolute path to the provider Python; no fallback");
    QString worker = qEnvironmentVariable("MESHFLOW_BACKEND_WORKER", QStringLiteral(MESHFLOW_PROVIDER_FILE));
    if(plugin){
      // Pin a private copy, not a mutable plugin path or working-directory import.
      fs::copy_file(plugin->entry,root/"entry.py");
      if(providers::digest(root/"entry.py")!=plugin->digest)throw std::invalid_argument("stage fingerprint changed");
      worker=work.filePath("entry.py");
      request["plugin"]=plugin->id;request["protocol"]="meshflow.stage/1";
      request["version"]=plugin->version;
    }
    if (!QFileInfo(worker).isAbsolute() || !QFileInfo(worker).isFile())
      throw std::invalid_argument("missing backend worker");
    // 将工具栏并行核心数传递给外部 provider，并通过环境变量控制 OpenMP/BLAS 线程。
    const int threads = parallel_threads();
    request["threads"] = threads;
    std::ofstream(root / "request.json") << request.dump();
    QProcess process;
    QProcessEnvironment environment = QProcessEnvironment::systemEnvironment();
    environment.insert("OMP_NUM_THREADS", QString::number(threads));
    environment.insert("OPENBLAS_NUM_THREADS", QString::number(threads));
    environment.insert("MKL_NUM_THREADS", QString::number(threads));
    process.setProcessEnvironment(environment);
    process.setWorkingDirectory(work.path());
    process.setStandardOutputFile(work.filePath("stdout.log"));
    process.setStandardErrorFile(work.filePath("stderr.log"));
    process.start(exe, {"-I", "-B", "-X", "utf8", worker, work.path()});
    if (!process.waitForStarted(15000))
      throw std::runtime_error("provider start: " + process.errorString().toStdString());
    if (!process.waitForFinished(900000)) {
      process.kill();
      process.waitForFinished();
      throw std::runtime_error("provider timed out; no fallback");
    }
    std::ifstream stream(root / "result.json");
    json r;
    if (stream) stream >> r;
    if (process.exitStatus() != QProcess::NormalExit || process.exitCode() != 0 || !r.is_object() ||
        !r.value("ok", false)) {
      QFile err(work.filePath("stderr.log"));
      const bool readable = err.open(QIODevice::ReadOnly);
      throw std::runtime_error("backend " + request.at("op").get<std::string>() + " rejected (exit " +
                               std::to_string(process.exitCode()) + "): " +
                               (r.is_object() ? r.dump()
                                : readable    ? err.readAll().right(1400).toStdString()
                                              : "worker exited without diagnostics"));
    }
    if(plugin){
      if(r.at("protocol")!=request.at("protocol")||r.at("plugin")!=plugin->id||r.at("version")!=plugin->version||
          r.at("operation")!=request.at("op")||r.at("fallback")!=false||!r.at("seconds").is_number() ||
          !r.at("engine").is_string()||!r.at("diagnostics").is_object())throw std::runtime_error("invalid stage receipt");
      if(request.contains("size")){
        auto& size=request.at("size");auto& d=r.at("diagnostics");
        if((!size.at("sites").empty()||!size.at("disk_samples").empty())&&
           (d.at("site_sha256")!=size.at("site_sha256") || d.at("port_sites")!=size.at("sites").size() ||
            d.at("disk_samples")!=size.at("disk_samples").size()))throw std::runtime_error("spatial constraint receipt mismatch");
      }
      r["entry_sha256"]=plugin->digest;r["parameters"]=request["parameters"];
    }
    record(result, {{request.at("op").get<std::string>(), r}});
  }
};
void integer(std::ostream& os, int i) {
  static_assert(sizeof(int) == 4);
  os.write(reinterpret_cast<const char*>(&i), sizeof(i));
}
int number(std::istream& is) {
  int i;
  if (!is.read(reinterpret_cast<char*>(&i), sizeof(i))) throw std::runtime_error("truncated provider output");
  return i;
}
Triangulation decode(const fs::path& f, const GeometryModel& model,bool skin_only=false) {
  std::ifstream in(f, std::ios::binary);
  int np = number(in), nf = number(in), nt = number(in);
  if (np < 4 || nf < 4 || (skin_only ? nt != 0 : nt <= 0) || nt > 1500000 || np > 6000000 || nf > 6000000 ||
      fs::file_size(f) != 12ull + 24ull * np + 16ull * (nf + nt))
    throw std::runtime_error("invalid or excessive provider counts");
  Triangulation r;
  r.points.reserve(np);
  r.cells.reserve(nt);
  for (int i = 0; i < np; i++) {
    double p[3];
    in.read(reinterpret_cast<char*>(p), sizeof(p));
    if (!in || !std::isfinite(p[0]) || !std::isfinite(p[1]) || !std::isfinite(p[2]))
      throw std::runtime_error("bad provider point");
    r.points.push_back({p[0], p[1], p[2]});
  }
  auto elem = [&](int k) {
    std::vector<int> nodes;
    while (k--) {
      int a = number(in);
      if (a < 0 || a >= np || std::find(nodes.begin(), nodes.end(), a) != nodes.end())
        throw std::runtime_error("bad provider connectivity");
      nodes.push_back(a);
    }
    return nodes;
  };
  for (int i = 0; i < nf; ++i) {
    auto tri = elem(3);
    std::sort(tri.begin(), tri.end());
    auto* face = model.face_by_id(number(in));
    if (!face || !r.patches.emplace(tri, face->name).second)
      throw std::runtime_error("unlabelled or duplicate surface triangle");
  }
  for (int i = 0; i < nt; ++i) {
    auto v = elem(4);
    const auto& p = r.points;
    const double det = dot(p[v[1]] - p[v[0]], cross(p[v[2]] - p[v[0]], p[v[3]] - p[v[0]]));
    if (!std::isfinite(det) || det == 0) throw std::runtime_error("degenerate upstream tet");
    if (det < 0) std::swap(v[0], v[1]);
    r.cells.push_back({"tet", std::move(v), {}});
  }
  return r;
}
}  // namespace
void record(MeshResult& r, const json& fields) {
  json t = r.backend_json.empty() ? json::object() : json::parse(r.backend_json);
  t.update(fields);
  r.backend_json = t.dump();
}
SizeField sizes(const GeometryModel& model, const Recipe& recipe, const Resolved& resolved,
                MeshResult& result) {
  const auto& s = recipe.sizing;
  SizeField field{result.global_size, result.min_size, s.growth.value_or(1.3) - 1., {}, s.disks, {}, {}, {}, 0, false};
  field.graded=s.growth.has_value();
  if(!std::isfinite(field.grading)||field.grading<0||(!field.disks.empty()&&!field.graded))
    throw std::invalid_argument("size disks require finite growth >= 1");
  for(auto& d:field.disks){
    const double length=norm(d.normal);
    if(!(length>0 && std::isfinite(length) && d.radius>0 && std::isfinite(d.radius) &&
         std::isfinite(d.center.x)&&std::isfinite(d.center.y)&&std::isfinite(d.center.z)&&
         d.size>=field.min_h && d.size<=field.max_h))throw std::invalid_argument("invalid sizing disk or target outside [min_size, global_size]");
    d.normal=d.normal/length;
  }
  for (const auto& item : s.local){
    const auto& faces=resolved.at(item.selection);
    if(faces.empty()||!std::isfinite(item.size))throw std::invalid_argument("invalid local sizing: "+item.selection);
    field.groups.push_back({faces,item.size});
    for (int id : faces) {
      if (!model.face_by_id(id) || !(item.size > 0)) throw std::invalid_argument("invalid local size target");
      double h = std::clamp(item.size, field.min_h, field.max_h);
      auto [it, added] = field.local.emplace(id, h);
      if (!added) it->second = std::min(it->second, h);
    }
  }
  const auto& file=providers::options().sites;
  if(!file.empty()){
    field.site_hash=providers::digest(file);
    std::ifstream in(file);json req;in>>req;
    if(req.at("protocol")!="meshflow.port/1"||req.at("units")!="m"||!req.at("sites").is_array()||
       req.at("sites").empty()||req.at("sites").size()>50000||!req.at("cad_face").is_number_integer()||field.site_hash!=providers::digest(file))
      throw std::invalid_argument("invalid port-site table");
    field.port_id=req.at("cad_face").get<int>();const auto* face=model.face_by_id(field.port_id);
    if(!face||face->surface_type!="plane")throw std::invalid_argument("port sites require a planar surface");
    std::set<std::array<double,3>> seen;
    for(const auto& row:req.at("sites")){
      if(!row.is_array()||row.size()!=4)throw std::invalid_argument("invalid [x,y,z,h] port site");
      double q[4];for(int i=0;i<4;++i){q[i]=row[i].get<double>()/model.length_unit;
        if(!std::isfinite(q[i]))throw std::invalid_argument("non-finite port site");}
      if(!(q[3]>=field.min_h*(1.-1.e-10)&&q[3]<=field.max_h*(1.+1.e-10)))throw std::invalid_argument("site size outside recipe");
      if(!seen.insert({q[0],q[1],q[2]}).second)throw std::invalid_argument("duplicate port site");
      field.sites.push_back({{q[0],q[1],q[2]},q[3]});
    }
    record(result,{{"port_front",{{"cad_face",field.port_id},{"count",field.sites.size()},{"contract","meshflow.port/1"},
      {"sites_sha256",field.site_hash},{"placement",recipe.backend.surface=="gmsh"?"prior-to-surface":"restrict-h+constrained-delaunay"}}}});
  }
  record(result, {{"request",
                   {{"surface", recipe.backend.surface},
                    {"volume", recipe.backend.volume},
                    {"dual", recipe.backend.dual},{"parameters",recipe.backend.parameters}}},
                  {"size_cad", field.parameters(1.)},
                  {"fallback", false}});
  return field;
}
// Upper envelope of metric restrictions in CAD units, independent of mesher.
double SizeField::disk_limit(Vec3 position,double h) const {
  for(const auto& d:disks){
    auto v=position-d.center;double depth=dot(v,d.normal);
    double outside=std::max(0.,norm(v-d.normal*depth)-d.radius);
    h=std::min(h,d.size+grading*std::hypot(depth,outside));
  }
  return h;
}
json SizeField::parameters(double scale,bool sample) const {
  json by_face = json::object(), targets = json::array();
  for (auto [i, h] : local) by_face[std::to_string(i)] = h * scale;
  for (const auto& d : disks) {
    auto c = d.center * scale, n = d.normal;
    targets.push_back({{c.x, c.y, c.z}, {n.x, n.y, n.z}, d.radius * scale, d.size * scale});
  }
  json points=json::array();
  for(auto& s:sites){auto p=s.position*scale;points.push_back({p.x,p.y,p.z,s.h*scale});}
  json cloud=json::array();
  if(sample)for(const auto& d:disks){
    const auto n=d.normal;
    const auto axis=std::abs(n.x)<.8?Vec3{1,0,0}:Vec3{0,1,0};
    auto u=cross(n,axis);u=u/norm(u);const auto v=cross(n,u);
    if(d.radius/d.size>160)throw std::invalid_argument("disk exceeds discrete sampling budget");
    const int m=std::max(1,int(std::ceil(d.radius/d.size)));
    for(int i=-m;i<=m;++i)for(int j=-m;j<=m;++j)if(i*i+j*j<=m*m){
      auto p=(d.center+(u*i+v*j)*(d.radius/m))*scale;
      cloud.push_back({p.x,p.y,p.z,d.size*scale});
    }
  }
  return {{"contract","meshflow.spatial/1"},{"disk_samples",cloud},{"sites",points},{"site_face",port_id},{"site_sha256",site_hash},{"min", min_h * scale},
          {"max", max_h * scale},
          {"grading", grading},
          {"local", by_face},
          {"disks", targets}};
}
void record_surface(const std::vector<Vec3>& p, const Labels& patches, MeshResult& result) {
  // Sort by physical coordinates; a pure node renumbering does not change the digest.
  std::vector<std::pair<std::string, std::array<std::array<double, 3>, 3>>> tris;
  for (const auto& [key, label] : patches) {
    if (key.size() < 3) throw std::runtime_error("expected a polygonal PLC");
    for (std::size_t i = 1; i + 1 < key.size(); ++i) {
      auto& t = tris.emplace_back().second;
      tris.back().first = label;
      const std::array<int, 3> triangle{key[0], key[i], key[i + 1]};
      for (int k = 0; k < 3; ++k) {
        const auto v = p.at(triangle[k]);
        t[k] = {v.x, v.y, v.z};
      }
      std::sort(t.begin(), t.end());
    }
  }
  std::sort(tris.begin(), tris.end());
  Hash h(Hash::Sha256);
  for (auto& [name, x] : tris) {
    h.addData(QByteArray::fromStdString(name));
    put(h, x);
  }
  record(result, {{"skin_sha256", hex(h)}, {"skin_triangles", tris.size()}});
}
Triangulation fill(const GeometryModel& model, const SizeField& field, double scale,
                   const std::vector<Vec3>& p, const Labels& tags, MeshResult& result,const Backend& engine) {
  Job job;
  std::map<std::string, int> faces;
  for (auto& face : model.faces) faces.emplace(face.name, face.id);
  std::vector<std::vector<int>> loops;
  for (auto& [key, name] : tags) loops.push_back(key);
  orient_closed_shell(p, loops);
  std::ofstream out(job.root / "skin.bin", std::ios::binary);
  integer(out, int(p.size()));
  integer(out, int(loops.size()));
  for (auto v : p) {
    double q[] = {v.x, v.y, v.z};
    out.write(reinterpret_cast<const char*>(q), sizeof(q));
  }
  auto it = tags.begin();
  for (auto& loop : loops) {
    for (int v : loop) integer(out, v);
    integer(out, faces.at(it++->second));
  }
  out.close();
  if (!out) throw std::runtime_error("failed to write frozen interface");
  json request={{"op","fill"},{"size",field.parameters(scale,true)}, {"meters_per_unit",model.length_unit/scale},
      {"patch_labels",faces},{"frozen",true},{"skin_sha256",providers::digest(job.root/"skin.bin")}};
  if(engine.volume.starts_with("ext-")){
    auto stage=providers::plugin(engine.volume,"volume");request["parameters"]=engine.parameters;
    job.run(request,result,&stage);
  }else job.run(request,result);
  auto r = decode(job.root / "tet.bin", model);
  if (r.points.size() < p.size() || r.patches != tags)
    throw std::runtime_error("provider changed frozen patch map");
  for (size_t i = 0; i < p.size(); ++i)
    if (norm(p[i] - r.points[i]) != 0.) throw std::runtime_error("provider moved frozen point");
  return r;
}
Triangulation surface(const GeometryModel& model,const SizeField& field,const Backend& engine,MeshResult& result){
  auto stage=providers::plugin(engine.surface,"surface");
  Job job;
  if(!model.write_brep(job.root/"cad.brep"))throw std::runtime_error("surface plugin BREP export failed");
  json faces=json::array();std::map<std::string,int> labels;
  for(const auto& f:model.faces){faces.push_back({f.id,f.area,f.centroid.x,f.centroid.y,f.centroid.z});labels[f.name]=f.id;}
  job.run({{"op","surface"},{"size",field.parameters(1.,true)},{"faces",faces},{"meters_per_unit",model.length_unit},
           {"patch_labels",labels},{"parameters",engine.parameters},{"features","brep-edges"},
           {"brep_sha256",providers::digest(job.root/"cad.brep")}},result,&stage);
  auto body=decode(job.root/"skin.bin",model,true);
  if(!field.sites.empty()){
    imprint(body,field,model.face_by_id(field.port_id)->name);
    record(result,{{"imprinted_sites",field.sites.size()}});
  }
  std::vector<std::vector<int>> loops;std::set<std::string> seen;std::vector<bool> used(body.points.size());
  for(const auto& [v,key]:body.patches){
    seen.insert(key);loops.push_back(v);for(int node:v)used[node]=true;
    auto u=body.points[v[1]]-body.points[v[0]],w=body.points[v[2]]-body.points[v[0]];
    if(!(norm(cross(u,w))>1e-12*std::max(dot(u,u),dot(w,w))))throw std::runtime_error("degenerate surface triangle");
  }
  if(seen.size()!=labels.size() || std::find(used.begin(),used.end(),false)!=used.end())throw std::runtime_error("surface labels or vertices lost");
  orient_closed_shell(body.points,loops);
  record(result,{{"surface_provider",engine.surface},{"skin_sha256",providers::digest(job.root/"skin.bin")}});
  return body;
}
Triangulation occ(const GeometryModel& model, const SizeField& field, MeshResult& result) {
  if (!field.disks.empty())
    throw std::invalid_argument("Netgen OCC: disk sizing not supported; select frozen Netgen explicitly");
  Job job;
  if (!model.write_brep(job.root / "cad.brep")) throw std::runtime_error("provider BREP export failed");
  json faces = json::array();
  for (const auto& f : model.faces) faces.push_back({f.id, f.area, f.centroid.x, f.centroid.y, f.centroid.z});
  job.run({{"op", "occ"}, {"size", field.parameters(1.)}, {"faces", faces}}, result);
  return decode(job.root / "tet.bin", model);
}
void signature(const PolyMesh& mesh, MeshResult& r) {
  Hash h(Hash::Sha256);
  for (const auto& p : mesh.points) {
    put(h, p.x);
    put(h, p.y);
    put(h, p.z);
  }
  for (const auto& cell : mesh.cells) {
    if (cell.type != "tet") throw std::invalid_argument("dual requires a pure tet scaffold");
    for (int v : cell.nodes) put(h, v);
  }
  record(r, {{"parent_sha256", hex(h)}, {"parent_tets", mesh.cells.size()}});
}
PolyMesh foam_dual(const PolyMesh& m, MeshResult& result) {
  if (!m.layer_depths.empty() || m.requested_layers) throw std::invalid_argument("cannot dualise layers");
  Job job;
  const auto path = job.root / "constant/polyMesh";
  write_polymesh(m, path);
  job.run({{"op", "foam"}}, result);
  auto out = read_polymesh(path);
  build_cells(out);
  if (out.cells.empty() || m.cells.size() == out.cells.size() ||
      !std::any_of(out.cells.begin(), out.cells.end(), [](const auto& c) { return c.type == "polyhedron"; }))
    throw std::runtime_error("polyDualMesh did not produce a polyhedral dual");
  std::map<std::string, Patch> names;
  for (auto& p : m.patches) names.emplace(p.name, p);
  auto area = [](const PolyMesh& mesh, const Patch& p) {
    double a = 0;
    for (int i = p.start; i < p.start + p.count; ++i)
      a += face_geometry(mesh.points, mesh.faces.at(i).nodes).area;
    return a;
  };
  for (auto& p : out.patches) {
    auto old = names.find(p.name);
    if (old == names.end() || !p.count) throw std::runtime_error("polyDualMesh changed patch labels");
    double a = area(m, old->second), b = area(out, p);
    if (std::abs(a - b) > a * .02)
      throw std::runtime_error("polyDualMesh patch area drift exceeds 2%: " + p.name);
    p.type = old->second.type;
    p.bc = old->second.bc;
    names.erase(old);
  }
  if (!names.empty()) throw std::runtime_error("polyDualMesh lost a patch");
  out.patch_types = m.patch_types;
  return out;
}
}  // namespace meshflow::backend

