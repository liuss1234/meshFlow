#include "meshflow/polymesh.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <numeric>
#include <sstream>
#include <stdexcept>

namespace meshflow {
namespace {

constexpr const char* kHeader = R"(/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | meshflow native                              |
|  \\    /   O peration     | polyMesh writer                              |
|   \\  /    A nd           |                                              |
|    \\/     M anipulation  |                                              |
\*---------------------------------------------------------------------------*/
FoamFile
{
    version     2.0;
    format      ascii;
    class       %CLASS%;
    location    "constant/polyMesh";
    object      %OBJECT%;
}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
)";

std::string header(const std::string& klass, const std::string& object) {
  std::string text = kHeader;
  const std::string class_token = "%CLASS%";
  const std::string object_token = "%OBJECT%";
  text.replace(text.find(class_token), class_token.size(), klass);
  text.replace(text.find(object_token), object_token.size(), object);
  return text;
}

void open_file(std::ofstream& stream, const std::filesystem::path& path, const std::string& klass,
               const std::string& object) {
  stream.open(path, std::ios::binary);
  if (!stream) {
    throw std::runtime_error("cannot write " + path.string());
  }
  stream << header(klass, object) << '\n';
  stream << std::setprecision(17);
}

std::vector<std::string> tokenize(const std::string& text) {
  std::vector<std::string> tokens;
  std::string current;
  for (char character : text) {
    const bool separator = character == ' ' || character == '\n' || character == '\r' ||
                           character == '\t' || character == '(' || character == ')' ||
                           character == ';' || character == '{' || character == '}';
    if (separator) {
      if (!current.empty()) {
        tokens.push_back(current);
        current.clear();
      }
      if (character == '(' || character == ')' || character == ';' || character == '{' ||
          character == '}') {
        tokens.emplace_back(1, character);
      }
      continue;
    }
    current.push_back(character);
  }
  if (!current.empty()) {
    tokens.push_back(current);
  }
  return tokens;
}

std::string read_text(const std::filesystem::path& path) {
  std::ifstream stream(path, std::ios::binary);
  if (!stream) {
    throw std::runtime_error("cannot read " + path.string());
  }
  std::ostringstream buffer;
  buffer << stream.rdbuf();
  return buffer.str();
}

// 跳过 FoamFile 头块，返回数据列表左括号的位置。
std::size_t find_list_start(const std::vector<std::string>& tokens) {
  std::size_t cursor = 0;
  while (cursor < tokens.size() && tokens[cursor] != "FoamFile") {
    ++cursor;
  }
  if (cursor < tokens.size()) {
    while (cursor < tokens.size() && tokens[cursor] != "}") {
      ++cursor;
    }
    if (cursor < tokens.size()) {
      ++cursor;
    }
  }
  while (cursor < tokens.size() && tokens[cursor] != "(") {
    ++cursor;
  }
  return cursor;
}

// labelList 的条目数由文件自身决定（neighbour 可能为空），读到右括号为止。
std::vector<int> parse_labels(const std::vector<std::string>& tokens) {
  std::vector<int> labels;
  const std::size_t start = find_list_start(tokens) + 1;
  for (std::size_t index = start; index < tokens.size() && tokens[index] != ")"; ++index) {
    labels.push_back(std::stoi(tokens[index]));
  }
  return labels;
}

auto face_pair(const Face& f) { return std::pair{f.owner,f.neighbour}; }

// Return zero if already ordered; reject malformed input rather than hiding
// topology errors by sorting boundary faces into the internal prefix.
std::size_t unordered_prefix(const PolyMesh& mesh) {
  bool ordered=true;
  std::size_t n=0;
  for (const auto& f:mesh.faces) {
    if (f.owner<0) throw std::invalid_argument("invalid face owner");
    if (f.neighbour<0) continue;
    if (&f!=&mesh.faces[n] || f.owner>=f.neighbour)
      throw std::invalid_argument("expected internal faces first and owner < neighbour");
    if (n && face_pair(f)<face_pair(mesh.faces[n-1])) ordered=false;
    ++n;
  }
  return ordered?0:n;
}
}  // namespace

void order_internal_faces(PolyMesh& mesh) {
  const auto n=unordered_prefix(mesh);
  if (!n) return;
  std::vector<int> indices(n),inverse(n);
  std::iota(indices.begin(),indices.end(),0);
  std::stable_sort(indices.begin(),indices.end(),[&](int a,int b) {
    return face_pair(mesh.faces[a])<face_pair(mesh.faces[b]);
  });
  std::vector<Face> sorted;
  sorted.reserve(n);
  for (std::size_t i=0;i<n;++i) {
    inverse[indices[i]]=static_cast<int>(i);
    sorted.push_back(std::move(mesh.faces[indices[i]]));
  }
  std::move(sorted.begin(),sorted.end(),mesh.faces.begin());
  auto remap=[&](std::vector<int>& ids) {
    for (int& i:ids) if (i>=0 && std::size_t(i)<n) i=inverse[i];
  };
  for (auto& ids:mesh.cell_faces) remap(ids);
  // The stack keys, layer_depths and patch starts refer to boundary faces.
  for (auto& [wall,stack]:mesh.polygon_stacks) {
    remap(stack.bases); remap(stack.caps);
  }
}

void write_polymesh(const PolyMesh& mesh, const std::filesystem::path& directory) {
  // Standalone callers may bypass the runner. Preserve their const input.
  if (unordered_prefix(mesh)) {
    auto copy=mesh;
    order_internal_faces(copy);
    return write_polymesh(copy,directory);
  }
  std::filesystem::create_directories(directory);

  std::ofstream points;
  open_file(points, directory / "points", "vectorField", "points");
  points << mesh.points.size() << "\n(\n";
  for (const Vec3& point : mesh.points) {
    points << '(' << point.x << ' ' << point.y << ' ' << point.z << ")\n";
  }
  points << ")\n";

  std::ofstream faces;
  open_file(faces, directory / "faces", "faceList", "faces");
  faces << mesh.faces.size() << "\n(\n";
  for (const Face& face : mesh.faces) {
    faces << face.nodes.size() << '(';
    for (std::size_t index = 0; index < face.nodes.size(); ++index) {
      if (index > 0) {
        faces << ' ';
      }
      faces << face.nodes[index];
    }
    faces << ")\n";
  }
  faces << ")\n";

  std::ofstream owner;
  open_file(owner, directory / "owner", "labelList", "owner");
  owner << mesh.faces.size() << "\n(\n";
  for (const Face& face : mesh.faces) {
    owner << face.owner << '\n';
  }
  owner << ")\n";

  std::size_t internal = 0;
  for (const Face& face : mesh.faces) {
    if (face.neighbour >= 0) {
      ++internal;
    }
  }
  std::ofstream neighbour;
  open_file(neighbour, directory / "neighbour", "labelList", "neighbour");
  neighbour << internal << "\n(\n";
  for (const Face& face : mesh.faces) {
    if (face.neighbour >= 0) {
      neighbour << face.neighbour << '\n';
    }
  }
  neighbour << ")\n";

  std::ofstream boundary;
  open_file(boundary, directory / "boundary", "polyBoundaryMesh", "boundary");
  boundary << mesh.patches.size() << "\n(\n";
  for (const Patch& patch : mesh.patches) {
    boundary << "    " << patch.name << "\n    {\n";
    boundary << "        type            " << patch.type << ";\n";
    if (!patch.bc.empty() && patch.bc!="generic")
      boundary << "        physicalType    " << patch.bc << ";\n";
    boundary << "        nFaces          " << patch.count << ";\n";
    boundary << "        startFace       " << patch.start << ";\n";
    boundary << "    }\n";
  }
  boundary << ")\n";
  const auto path=directory/"meshflowLayers";
  if (!mesh.layer_depths.empty()) {
    std::ofstream plan(path);
    const bool termination=std::any_of(mesh.layer_depths.begin(),mesh.layer_depths.end(),
                                       [](const auto& e){return e.second==0;});
    plan<<(!mesh.polygon_stacks.empty()?"meshflowLayers-v3 ":termination?"meshflowLayers-v2 ":"meshflowLayers-v1 ")<<mesh.faces.size()<<' '<<mesh.cells.size()<<' '<<mesh.requested_layers
        <<' '<<mesh.layer_depths.size()<<' '<<mesh.transition_cells.size()<<'\n';
    for (auto [i,n]:mesh.layer_depths) {
      const auto& face=mesh.faces.at(i);
      plan<<i<<' '<<n<<' '<<face.owner;
      for (auto id:face.nodes) plan<<' '<<id;
      plan<<'\n';
    }
    for (int c:mesh.transition_cells) plan<<c<<'\n';
    if (!plan.flush()) throw std::runtime_error("不能保存逐面层数计划");
  } else if (std::filesystem::exists(path)) {
    std::ifstream old(path);std::string magic;old>>magic;old.close();
    if (magic=="meshflowLayers-v1" || magic=="meshflowLayers-v2" || magic=="meshflowLayers-v3") std::filesystem::remove(path);
  }
}

PolyMesh read_polymesh(const std::filesystem::path& directory) {
  PolyMesh mesh;
  const std::vector<std::string> point_tokens = tokenize(read_text(directory / "points"));
  if (!point_tokens.empty()) {
    std::size_t index = find_list_start(point_tokens) + 1;
    while (index + 4 < point_tokens.size() && point_tokens[index] == "(") {
      Vec3 point;
      point.x = std::stod(point_tokens[index + 1]);
      point.y = std::stod(point_tokens[index + 2]);
      point.z = std::stod(point_tokens[index + 3]);
      mesh.points.push_back(point);
      index += 5;
    }
  }

  const std::vector<std::string> face_tokens = tokenize(read_text(directory / "faces"));
  if (!face_tokens.empty()) {
    std::size_t index = find_list_start(face_tokens) + 1;
    while (index < face_tokens.size() && face_tokens[index] != ")") {
      const int count = std::stoi(face_tokens[index]);
      // 每个面形如 4(1 2 3 4)：数量、(、节点……、)。
      if (count<3 || index+static_cast<std::size_t>(count)+2>=face_tokens.size() ||
          face_tokens[index+1]!="(" || face_tokens[index+2+count]!=")")
        throw std::runtime_error("invalid face loop in polyMesh");
      Face face;
      face.nodes.reserve(static_cast<std::size_t>(count));
      for (int node = 0; node < count; ++node) {
        face.nodes.push_back(std::stoi(face_tokens[index + 2 + static_cast<std::size_t>(node)]));
      }
      mesh.faces.push_back(face);
      index += static_cast<std::size_t>(count) + 3;
    }
  }

  const std::vector<std::string> owner_tokens = tokenize(read_text(directory / "owner"));
  if (!owner_tokens.empty() && !mesh.faces.empty()) {
    const std::vector<int> labels = parse_labels(owner_tokens);
    if (labels.size()!=mesh.faces.size()) throw std::runtime_error("polyMesh owner size mismatch");
    for (std::size_t face = 0; face < labels.size() && face < mesh.faces.size(); ++face) {
      mesh.faces[face].owner = labels[face];
    }
  }

  const std::vector<std::string> neighbour_tokens = tokenize(read_text(directory / "neighbour"));
  if (!neighbour_tokens.empty() && !mesh.faces.empty()) {
    const std::vector<int> labels = parse_labels(neighbour_tokens);
    if (labels.size()>mesh.faces.size() || std::any_of(labels.begin(),labels.end(),[](int v){return v<0;}))
      throw std::runtime_error("invalid neighbour list");
    for (std::size_t face = 0; face < labels.size() && face < mesh.faces.size(); ++face) {
      mesh.faces[face].neighbour = labels[face];
    }
  }

  std::filesystem::path boundary_path = directory / "boundary";
  if (std::filesystem::exists(boundary_path)) {
    const std::vector<std::string> tokens = tokenize(read_text(boundary_path));
    // 极简解析：name { type X; nFaces N; startFace S; }
    const std::size_t list_start = find_list_start(tokens) + 1;
    for (std::size_t position = list_start; position + 1 < tokens.size(); ++position) {
      if (tokens[position + 1] != "{") {
        continue;
      }
      Patch patch;
      patch.name = tokens[position];
      std::size_t cursor = position + 2;
      while (cursor < tokens.size() && tokens[cursor] != "}") {
        if (tokens[cursor] == "type" && cursor + 2 < tokens.size()) {
          patch.type = tokens[cursor + 1];
          cursor += 3;
          continue;
        }
        if (tokens[cursor]=="physicalType" && cursor+2<tokens.size()) {
          patch.bc=tokens[cursor+1]; cursor+=3; continue;
        }
        if (tokens[cursor] == "nFaces" && cursor + 2 < tokens.size()) {
          patch.count = std::stoi(tokens[cursor + 1]);
          cursor += 3;
          continue;
        }
        if (tokens[cursor] == "startFace" && cursor + 2 < tokens.size()) {
          patch.start = std::stoi(tokens[cursor + 1]);
          cursor += 3;
          continue;
        }
        ++cursor;
      }
      if (patch.bc.empty()) patch.bc=patch.type=="wall"?"wall":"generic";
      mesh.patches.push_back(patch);
    }
  }
  if (std::filesystem::exists(directory/"meshflowLayers")) {
    std::ifstream plan(directory/"meshflowLayers");
    auto require=[](bool ok){if (!ok) throw std::runtime_error("meshflowLayers 与网格不匹配，无法确认逐面层数");};
    std::size_t nf,nc,n,t;std::string magic;
    int count=0;
    for (const auto& face:mesh.faces) count=std::max({count,face.owner+1,face.neighbour+1});
    require((plan>>magic>>nf>>nc>>mesh.requested_layers>>n>>t) && (magic=="meshflowLayers-v1" || magic=="meshflowLayers-v2" || magic=="meshflowLayers-v3") &&
             nf==mesh.faces.size() && nc==static_cast<std::size_t>(count) && mesh.requested_layers>=1 &&
             mesh.requested_layers<=100 && n>0 && n<=nf && t<=nc);
    for (std::size_t j=0;j<n;++j) {
      int i,d,owner;
      require((plan>>i>>d>>owner) && i>=0 && static_cast<std::size_t>(i)<nf &&
               mesh.faces[i].owner==owner && mesh.faces[i].neighbour<0 &&
               d>=(magic=="meshflowLayers-v1"?1:0) && d<=mesh.requested_layers && mesh.layer_depths.emplace(i,d).second);
      const auto& nodes=mesh.faces[i].nodes;
      require(nodes.size()==3 || (magic=="meshflowLayers-v3" && nodes.size()>=5 && d==mesh.requested_layers));
      for (int v:nodes) {int stored;require((plan>>stored) && stored==v);}
    }
    for (std::size_t j=0;j<t;++j) {
      int id;require((plan>>id) && id>=0 && id<count && mesh.transition_cells.insert(id).second);
    }
    require(!(plan>>magic));
  }
  return mesh;
}

PolyMesh from_cells(const std::vector<Vec3>& points, const std::vector<Cell>& cells,
                    const std::map<std::vector<int>, std::string>& boundary_lookup,
                    const std::map<std::string, std::pair<std::string, std::string>>& patch_types) {
  struct Entry {
    std::vector<int> nodes;
    int owner = -1;
    int neighbour = -1;
  };

  std::map<std::vector<int>, Entry> face_map;
  std::vector<std::vector<std::vector<int>>> cell_faces_all;
  cell_faces_all.reserve(cells.size());

  for (std::size_t cell_index = 0; cell_index < cells.size(); ++cell_index) {
    const Cell& cell = cells[cell_index];
    std::vector<int> unique = cell.nodes;
    std::sort(unique.begin(), unique.end());
    unique.erase(std::unique(unique.begin(), unique.end()), unique.end());
    if (unique.empty()) {
      throw std::invalid_argument("cell " + std::to_string(cell_index) + " has no nodes");
    }
    for (int node : unique) {
      if (node < 0 || static_cast<std::size_t>(node) >= points.size()) {
        throw std::invalid_argument("cell " + std::to_string(cell_index) +
                                    " references unknown point");
      }
    }

    std::vector<std::vector<int>> local_faces = cell_local_faces(cell);
    try {
      orient_closed_shell(points, local_faces);
    } catch (const std::invalid_argument& e) {
      throw std::invalid_argument("cell " + std::to_string(cell_index) + ": " + e.what());
    }
    for (const auto& face : local_faces) {
      std::vector<int> key = face;
      std::sort(key.begin(), key.end());
      auto iterator = face_map.find(key);
      if (iterator == face_map.end()) {
        face_map.emplace(key, Entry{face, static_cast<int>(cell_index), -1});
      } else {
        if (iterator->second.neighbour >= 0) {
          throw std::invalid_argument("non-manifold face detected");
        }
        // Equal vertex sets alone cannot establish matching polygon connectivity.
        const auto& owner=iterator->second.nodes;
        const auto offset=std::find(owner.begin(),owner.end(),face.front())-owner.begin();
        for (std::size_t j=0;j<face.size();++j)
          if (face[j]!=owner[(offset+owner.size()-j)%owner.size()])
            throw std::invalid_argument("incompatible shared face winding between cells " +
                std::to_string(iterator->second.owner)+" and "+std::to_string(cell_index));
        iterator->second.neighbour = static_cast<int>(cell_index);
      }
    }
    cell_faces_all.push_back(local_faces);
  }

  std::vector<std::size_t> internal_keys;
  std::vector<std::pair<std::string, std::size_t>> boundary_keys;
  std::size_t face_position = 0;
  for (const auto& [key, entry] : face_map) {
    if (entry.neighbour >= 0) {
      internal_keys.push_back(face_position);
    } else {
      const auto lookup = boundary_lookup.find(key);
      boundary_keys.emplace_back(lookup == boundary_lookup.end() ? "default" : lookup->second,
                                 face_position);
    }
    ++face_position;
  }
  std::stable_sort(boundary_keys.begin(), boundary_keys.end(),
                   [](const auto& left, const auto& right) { return left.first < right.first; });

  // map 迭代顺序与 face_position 一致，这里保留一份按位置的入口表。
  std::vector<const Entry*> entries;
  entries.reserve(face_map.size());
  for (const auto& item : face_map) {
    entries.push_back(&item.second);
  }

  PolyMesh mesh;
  mesh.points = points;
  mesh.cells = cells;
  for (std::size_t i=0;i<cells.size();++i)
    if (!cells[i].faces.empty()) mesh.cells[i].faces=cell_faces_all[i];
  mesh.boundary_lookup = boundary_lookup;
  mesh.patch_types = patch_types;

  std::vector<std::size_t> ordered;
  ordered.reserve(entries.size());
  ordered.insert(ordered.end(), internal_keys.begin(), internal_keys.end());
  for (const auto& item : boundary_keys) {
    ordered.push_back(item.second);
  }

  std::map<std::vector<int>, int> key_to_face;
  for (std::size_t new_index = 0; new_index < ordered.size(); ++new_index) {
    const Entry& entry = *entries[ordered[new_index]];
    Face face;
    face.nodes = entry.nodes;
    face.owner = entry.owner;
    face.neighbour = entry.neighbour;
    mesh.faces.push_back(face);
    std::vector<int> key = entry.nodes;
    std::sort(key.begin(), key.end());
    key_to_face.emplace(key, static_cast<int>(new_index));
  }

  // 回填每个单元的全局面索引。
  mesh.cell_faces.assign(cells.size(), {});
  for (std::size_t cell_index = 0; cell_index < cells.size(); ++cell_index) {
    for (std::vector<int>& nodes : cell_faces_all[cell_index]) {
      std::vector<int> key = nodes;
      std::sort(key.begin(), key.end());
      const auto iterator = key_to_face.find(key);
      if (iterator != key_to_face.end()) {
        mesh.cell_faces[cell_index].push_back(iterator->second);
      }
    }
  }

  const int boundary_start = static_cast<int>(internal_keys.size());
  std::size_t cursor = 0;
  int start = boundary_start;
  while (cursor < boundary_keys.size()) {
    const std::string& name = boundary_keys[cursor].first;
    std::size_t end = cursor;
    while (end < boundary_keys.size() && boundary_keys[end].first == name) {
      ++end;
    }
    const int count = static_cast<int>(end - cursor);
    std::string type = "patch";
    std::string bc = "generic";
    const auto iterator = patch_types.find(name);
    if (iterator != patch_types.end()) {
      type = iterator->second.first;
      bc = iterator->second.second;
    }
    mesh.patches.push_back({name, type, bc, start, count});
    start += count;
    cursor = end;
  }
  return mesh;
}

// A polygonal column has one lateral quad per base edge. Each inner
// section is a single polygon. Only the final cap can be a triangulated
// disk, with every triangle shared by a genuine non-layer core cell.
static void trace_polygon(PolyMesh& m,int wall) {
  auto fail=[](){throw std::runtime_error("多边形边界层拓扑不匹配或未连接核心");};
  PolygonStack stack;
  int base=wall,cell=m.faces.at(wall).owner;
  const auto sides=m.faces[wall].nodes.size();
  for(int k=0;k<m.requested_layers;++k) {
    if(cell<0 || m.cells.at(cell).type!="polyhedron" || m.transition_cells.contains(cell) ||
       !m.polygon_layer_cells.insert(cell).second) fail();
    stack.cells.push_back(cell); stack.bases.push_back(base);
    const auto& ring=m.faces[base].nodes;
    std::set<int> lower(ring.begin(),ring.end()),upper;
    std::set<std::pair<int,int>> edges, upper_edges;
    for(std::size_t i=0;i<sides;++i) edges.insert(std::minmax(ring[i],ring[(i+1)%sides]));
    std::vector<int> tops;
    for(int j:m.cell_faces.at(cell)) if(j!=base) {
      const auto& q=m.faces[j].nodes;
      std::vector<int> lo;
      for(int v:q) if(lower.contains(v)) lo.push_back(v);
      if(lo.empty()) tops.push_back(j);
      else {
        if(q.size()!=4 || lo.size()!=2 || !edges.erase(std::minmax(lo[0],lo[1]))) fail();
        for(int v:q) if(!lower.contains(v)) upper.insert(v);
        for(int i=0;i<4;++i) {
          int u=q[i],v=q[(i+1)%4];
          if(!lower.contains(u) && !lower.contains(v) &&
             !upper_edges.insert(std::minmax(u,v)).second) fail();
        }
      }
    }
    if(!edges.empty() || upper.size()!=sides || upper_edges.size()!=sides || tops.empty()) fail();
    // The unsplit section must follow the actual upper edges of the sides,
    // not merely reference the same vertex set in an arbitrary order.
    if(tops.size()==1) {
      const auto& loop=m.faces[tops[0]].nodes;
      if(loop.size()!=sides) fail();
      for(std::size_t i=0;i<sides;++i)
        if(!upper_edges.erase(std::minmax(loop[i],loop[(i+1)%sides]))) fail();
    }
    auto across=[&](int j){const auto& f=m.faces[j];return f.owner==cell?f.neighbour:f.owner;};
    if(k+1<m.requested_layers) {
      if(tops.size()!=1) fail();
      base=tops[0];cell=across(base);
    } else {
      if(tops.size()!=1 && tops.size()!=sides && tops.size()!=sides-2) fail();
      for(int j:tops) {
        int far=across(j);
        if((tops.size()!=1 && m.faces[j].nodes.size()!=3) || far<0 || m.is_layer(far) || m.transition_cells.contains(far)) fail();
      }
      stack.caps=std::move(tops);
    }
  }
  m.polygon_stacks.emplace(wall,std::move(stack));
}

void rebuild_layer_columns(PolyMesh& mesh) {
  mesh.polygon_stacks.clear();mesh.polygon_layer_cells.clear();
  if (!mesh.layer_depths.empty()) {
    std::size_t found=0;
    for (const auto& p:mesh.patches) {
      const auto it=mesh.layer_depths.lower_bound(p.start);
      if (it==mesh.layer_depths.end() || it->first>=p.start+p.count) continue;
      bool any=false;
      for (int f=p.start;f<p.start+p.count;++f) {
        if (mesh.faces.at(f).nodes.size()>=5 && mesh.layer_depths.contains(f)) {
          if (mesh.layer_depths.at(f)!=mesh.requested_layers || mesh.requested_layers<2)
            throw std::runtime_error("多边形壁面只能由完整列合并");
          trace_polygon(mesh,f);
        }
        const bool prism=mesh.is_layer(mesh.faces.at(f).owner);
        any|=prism;
        if (p.type!="wall" || !mesh.layer_depths.contains(f) || (mesh.layer_depths.at(f)>0)!=prism)
          throw std::runtime_error("meshflowLayers 壁面计划不完整或与网格不匹配："+p.name);
        ++found;
      }
      if (!any) throw std::runtime_error("meshflowLayers 计划完全无棱柱："+p.name);
    }
    if (found!=mesh.layer_depths.size()) throw std::runtime_error("meshflowLayers 引用未知壁面");
    // A contact cannot end on a column visited later in patch order.
    for(const auto& [wall,stack]:mesh.polygon_stacks) for(int j:stack.caps) {
      const auto& f=mesh.faces[j];
      if(mesh.is_layer(f.owner==stack.cells.back()?f.neighbour:f.owner))
        throw std::runtime_error("多边形层顶未连接核心");
    }
    for (int id:mesh.transition_cells) {
      const auto& type=mesh.cells.at(id).type;
      bool on_cap=false, on_rim=false;
      for (int i:mesh.cell_faces[id]) {
        const auto& f=mesh.faces[i];const int other=f.owner==id?f.neighbour:f.owner;
        if (other>=0 && f.nodes.size()==3 && mesh.cells[other].type=="prism") on_cap=true;
        if (other<0 && mesh.layer_depths.contains(i) && mesh.layer_depths.at(i)==0) on_rim=true;
      }
      if (!((on_cap || on_rim) && (type=="tet" || type=="pyramid" || (on_rim && type=="polyhedron"))))
        throw std::runtime_error("meshflowLayers 过渡单元与网格不匹配");
    }
  }
}

void build_cells(PolyMesh& mesh) {
  int cell_count = 0;
  for (const Face& face : mesh.faces) {
    if (face.owner<0 || face.neighbour< -1 || face.neighbour==face.owner ||
        static_cast<std::size_t>(std::max(face.owner,face.neighbour))>=mesh.faces.size())
      throw std::runtime_error("invalid polyMesh owner/neighbour");
    for (int v:face.nodes) if (v<0 || static_cast<std::size_t>(v)>=mesh.points.size())
      throw std::runtime_error("invalid polyMesh point index");
    cell_count = std::max(cell_count, face.owner + 1);
    cell_count = std::max(cell_count, face.neighbour + 1);
  }
  mesh.cells.assign(static_cast<std::size_t>(cell_count), Cell{});
  mesh.cell_faces.assign(static_cast<std::size_t>(cell_count), {});
  for (std::size_t face_index = 0; face_index < mesh.faces.size(); ++face_index) {
    const Face& face = mesh.faces[face_index];
    if (face.owner >= 0) {
      mesh.cell_faces[static_cast<std::size_t>(face.owner)].push_back(static_cast<int>(face_index));
      for (int node : face.nodes) {
        std::vector<int>& nodes = mesh.cells[static_cast<std::size_t>(face.owner)].nodes;
        if (std::find(nodes.begin(), nodes.end(), node) == nodes.end()) {
          nodes.push_back(node);
        }
      }
    }
    if (face.neighbour >= 0) {
      mesh.cell_faces[static_cast<std::size_t>(face.neighbour)].push_back(
          static_cast<int>(face_index));
      for (int node : face.nodes) {
        std::vector<int>& nodes = mesh.cells[static_cast<std::size_t>(face.neighbour)].nodes;
        if (std::find(nodes.begin(), nodes.end(), node) == nodes.end()) {
          nodes.push_back(node);
        }
      }
    }
  }

  // polyMesh 不保存单元类型，按面节点数重新推断，并保留显式面表：
  // 读回时节点顺序已被排序，不能再依赖类型表推导局部面。
  for (std::size_t cell = 0; cell < mesh.cells.size(); ++cell) {
    std::vector<int> sizes;
    sizes.reserve(mesh.cell_faces[cell].size());
    for (int face_index : mesh.cell_faces[cell]) {
      const std::vector<int>& nodes = mesh.faces[static_cast<std::size_t>(face_index)].nodes;
      sizes.push_back(static_cast<int>(nodes.size()));
      if (mesh.faces[face_index].owner==static_cast<int>(cell)) mesh.cells[cell].faces.push_back(nodes);
      else mesh.cells[cell].faces.emplace_back(nodes.rbegin(),nodes.rend());
    }
    mesh.cells[cell].type = infer_cell_type(sizes);
  }

  rebuild_layer_columns(mesh);

  // 由 patches 重建边界查找表，使读回的网格也能参与多区域重置名与导出。
  for (const Patch& patch : mesh.patches) {
    mesh.patch_types[patch.name] = {patch.type, patch.bc};
    for (int face = patch.start; face < patch.start + patch.count; ++face) {
      if (face < 0 || static_cast<std::size_t>(face) >= mesh.faces.size()) {
        continue;
      }
      std::vector<int> key = mesh.faces[static_cast<std::size_t>(face)].nodes;
      std::sort(key.begin(), key.end());
      mesh.boundary_lookup[key] = patch.name;
    }
  }
}

}  // namespace meshflow
