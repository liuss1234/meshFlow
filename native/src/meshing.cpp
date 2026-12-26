#include "fv_contacts.hpp"
#include "meshflow/meshing.hpp"
#include "backend.hpp"
#include "dual_grading.hpp"
#include "round.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <limits>
#include <stdexcept>

#include "meshflow/parallel.hpp"
#include "meshflow/providers.hpp"
#include "gmsh_adapter.hpp"
namespace meshflow {
namespace {

double model_diagonal(const GeometryModel& model) {
  const std::array<double, 6> box = model.bbox();
  const double dx = box[3] - box[0];
  const double dy = box[4] - box[1];
  const double dz = box[5] - box[2];
  return std::sqrt(dx * dx + dy * dy + dz * dz);
}

double default_size(const GeometryModel& model) {
  return std::max(model_diagonal(model) / 20.0, 1e-9);
}

std::string face_candidates(const GeometryModel& model) {
  std::string text;
  const std::size_t limit = std::min<std::size_t>(model.faces.size(), 20);
  for (std::size_t index = 0; index < limit; ++index) {
    if (!text.empty()) {
      text += ", ";
    }
    text += model.faces[index].name + "(" + model.faces[index].surface_type + ")";
  }
  return text;
}

}  // namespace

std::vector<int> resolve_selection(const GeometryModel& model, const Selection& selection) {
  const Selector& selector = selection.selector;
  const double diagonal = std::max(model_diagonal(model), 1.0);

  if (selector.kind == "cad_face") {
    std::vector<int> face_ids = selector.face_ids;
    if (face_ids.empty() && selector.face_id.has_value()) {
      face_ids.push_back(*selector.face_id);
    }
    if (face_ids.empty()) {
      throw std::invalid_argument("selection '" + selection.name +
                                  "' has no face_id or face_ids");
    }
    std::string missing;
    for (int face_id : face_ids) {
      if (model.face_by_id(face_id) == nullptr) {
        if (!missing.empty()) {
          missing += ", ";
        }
        missing += std::to_string(face_id);
      }
    }
    if (!missing.empty()) {
      throw std::invalid_argument("faces [" + missing + "] not found");
    }
    return face_ids;
  }

  std::vector<int> matched;
  for (const FaceRecord& face : model.faces) {
    if (selector.surface_type.has_value()) {
      std::string expected = *selector.surface_type;
      std::transform(expected.begin(), expected.end(), expected.begin(),
                     [](unsigned char character) {
                       return static_cast<char>(std::tolower(character));
                     });
      if (face.surface_type != expected) {
        continue;
      }
    }
    if (selector.min_area.has_value() && face.area < *selector.min_area) {
      continue;
    }
    if (selector.max_area.has_value() && face.area > *selector.max_area) {
      continue;
    }
    if (selector.centroid.has_value() &&
        norm(face.centroid - *selector.centroid) > selector.centroid_tol * diagonal) {
      continue;
    }
    if (selector.bbox.size() == 6) {
      const double x = face.centroid.x;
      const double y = face.centroid.y;
      const double z = face.centroid.z;
      if (!(selector.bbox[0] <= x && x <= selector.bbox[3] && selector.bbox[1] <= y &&
            y <= selector.bbox[4] && selector.bbox[2] <= z && z <= selector.bbox[5])) {
        continue;
      }
    }
    matched.push_back(face.id);
  }

  if (matched.empty()) {
    throw std::invalid_argument("selection '" + selection.name +
                                "' matched no faces; available: " + face_candidates(model));
  }
  return matched;
}

std::map<std::string, std::vector<int>> resolve_selections(const GeometryModel& model,
                                                           const Recipe& recipe) {
  std::map<std::string, std::vector<int>> resolved;
  for (const Selection& selection : recipe.selections) {
    resolved[selection.name] = resolve_selection(model, selection);
  }
  return resolved;
}

namespace {
// Squeezing an unconstrained tetrahedral dual into a very thin gap may
// preserve its volume sign while destroying orthogonality. For rectangular
// plates choose the number of core rows in the *remaining* clearance, then
// use exactly the same planar offset, column and interface checks as before.
std::optional<PolyMesh> plate_core(const GeometryModel& model,const PrismStats& plan,
                                   const std::set<std::string>& walls,double size,const PatchTypes& types) {
  if (model.faces.size()!=6 || walls.size()!=2 || plan.fronts!=2 ||
      plan.remaining_gap_m>.5*plan.gap_m) return std::nullopt;
  const auto& faces=model.faces;
  const auto wall=std::find_if(faces.begin(),faces.end(),[&](const auto& f){return walls.contains(f.name);});
  const auto side=std::find_if(faces.begin(),faces.end(),[&](const auto& f){return !walls.contains(f.name);});
  if (wall==faces.end() || side==faces.end()) return std::nullopt;
  const auto x=side->direction,z=wall->direction,y=cross(z,x);
  if (std::abs(dot(x,z))>1e-9) return std::nullopt;
  const std::array<Vec3,3> axis{x,y,z};
  Vec3 center;
  for (const auto& f:faces) center+=f.centroid;
  center=center/6.;
  std::array<std::array<std::string,2>,3> label;
  std::array<double,3> length{};
  for (const auto& f:faces) {
    int k=0;
    while (k<3 && norm(cross(axis[k],f.direction))>1e-8) ++k;
    if (k==3 || (k==2)!=walls.contains(f.name)) return std::nullopt;
    const auto delta=f.centroid-center;
    const double h=dot(delta,axis[k]);
    if (norm(delta-axis[k]*h)>1e-7*std::abs(h) || h==0) return std::nullopt;
    auto& name=label[k][h>0];
    if (!name.empty()) return std::nullopt;
    name=f.name; length[k]+=std::abs(h);
  }
  const double volume=length[0]*length[1]*length[2];
  if (std::abs(volume-model.solids[0].volume)>1e-7*volume) return std::nullopt;
  center=center*model.length_unit;
  for (auto& l:length) l*=model.length_unit;
  const double target=std::min(size*model.length_unit,1.5*plan.remaining_gap_m);
  const double nu=std::ceil(length[0]/target),nv=std::ceil(length[1]/target);
  const double nw=std::ceil(plan.remaining_gap_m/std::min(target,4*plan.heights_m.back()));
  if (!(nu*nv*(nw+8*plan.heights_m.size())<1500000))
    throw std::invalid_argument("狭缝扫掠预计超过 150 万单元，请调整尺寸或层厚");
  const int nx=static_cast<int>(nu),ny=static_cast<int>(nv),nz=static_cast<int>(nw);
  auto id=[=](int i,int j,int k){return (k*(ny+1)+j)*(nx+1)+i;};
  std::vector<Vec3> points;
  for (int k=0;k<=nz;++k) for (int j=0;j<=ny;++j) for (int i=0;i<=nx;++i)
    points.push_back(center+x*(length[0]*(i/nu-.5))+y*(length[1]*(j/nv-.5))+z*(length[2]*(k/nw-.5)));
  std::vector<Cell> cells;
  std::map<std::vector<int>,std::string> boundary;
  for (int k=0;k<nz;++k) for (int j=0;j<ny;++j) for (int i=0;i<nx;++i) {
    Cell c{"hex",{id(i,j,k),id(i+1,j,k),id(i+1,j+1,k),id(i,j+1,k),
                  id(i,j,k+1),id(i+1,j,k+1),id(i+1,j+1,k+1),id(i,j+1,k+1)}, {}};
    for (auto f:cell_local_faces(c)) {
      const auto g=face_geometry(points,f);
      for (int a=0;a<3;++a) {
        const double pos=dot(g.centroid-center,axis[a]);
        if (std::abs(std::abs(pos)-length[a]*.5)>1e-8*length[a]) continue;
        std::sort(f.begin(),f.end()); boundary.emplace(f,label[a][pos>0]); break;
      }
    }
    cells.push_back(std::move(c));
  }
  return from_cells(points,cells,boundary,types);
}

void init(const GeometryModel& model,const Recipe& recipe,MeshResult& result) {
  providers::validate(recipe.backend,recipe.boundary_layer.has_value(),!recipe.sizing.disks.empty());
  if (!model.shape) {
    throw std::invalid_argument("mesh generation requires an imported geometry");
  }

  if (recipe.algorithm == "cartesian")
    throw std::invalid_argument("cartesian 尚未实现，请改用 netgen 或 polyhedral");
  if (recipe.backend.volume == "gmsh-dual") {
    const bool polyhedral = recipe.algorithm == "polyhedral" ||
        (recipe.polyhedral.enabled && recipe.polyhedral.strategy != "none");
    if (!polyhedral)
      throw std::invalid_argument("backend.volume=gmsh-dual directly produces polyhedral cells; request algorithm=polyhedral");
    if (recipe.polyhedral.strategy == "agglomerate")
      throw std::invalid_argument("backend.volume=gmsh-dual outputs Voronoi polyhedra directly; agglomerate strategy is incompatible");
  }
  if (providers::gmsh_hex_mesh(recipe.backend)) {
    if (recipe.boundary_layer)
      throw std::invalid_argument("gmsh hex/hybrid 内核不支持边界层；请改选多面体 + 边界层实验模式或原生铺层");
    if (recipe.algorithm == "polyhedral" ||
        (recipe.polyhedral.enabled && recipe.polyhedral.strategy != "none"))
      throw std::invalid_argument("gmsh hex/hybrid 内核直接输出六面体/混合单元；请使用 algorithm=netgen 并关闭 polyhedral");
    if (recipe.sizing.growth)
      throw std::invalid_argument("gmsh hex/hybrid 内核暂不支持体尺寸渐变；请使用均匀或按面局部尺寸");
    if (!recipe.sizing.disks.empty())
      throw std::invalid_argument("gmsh hex/hybrid 内核暂不支持 disk sizing");
  }
  if (providers::gmsh_dual_boundary_layer(recipe.backend)) {
    if (!recipe.boundary_layer)
      throw std::invalid_argument("backend.parameters.boundary_layer=1 requires a boundary_layer recipe section");
    const BoundaryLayer& layer = *recipe.boundary_layer;
    if (layer.honeycomb || layer.polygon_walls)
      throw std::invalid_argument("gmsh-dual boundary layer experimental mode does not support honeycomb/polygon_walls");
    if (layer.terminate_at_features)
      throw std::invalid_argument("gmsh-dual boundary layer experimental mode does not support terminate_at_features");
    if (layer.collision_mode != "strict")
      throw std::invalid_argument("gmsh-dual boundary layer experimental mode requires collision_mode=strict");
    // 与原生铺层共用层数与层厚规则；实际层数由 gmsh 插件按 Thickness 决定。
    layer_spacing(layer, model.length_unit);
  }
  result.algorithm = recipe.algorithm;
  result.global_size = recipe.sizing.global_size.value_or(default_size(model));
  result.min_size = recipe.sizing.min_size.value_or(std::max(result.global_size / 10.0, 1e-12));
  const double size = result.global_size;
  const double min_size = result.min_size;

  if (!(min_size > 0 && size >= min_size))
    throw std::invalid_argument("尺寸必须满足 0 < 最小尺寸 <= 全局尺寸");

}
TessellatedGeometry skin_from_provider(const GeometryModel& model,const Recipe& recipe,
    const backend::SizeField& field,MeshResult& result,backend::CadMesher* adapter) {
  if(adapter)return adapter->surface();
  auto body=recipe.backend.surface=="netgen" ? backend::occ(model,field,result)
                 : backend::surface(model,field,recipe.backend,result);
  TessellatedGeometry surf;surf.vertices=std::move(body.points);
  std::map<std::string,int> ids;for(const auto& f:model.faces)ids[f.name]=f.id;
  for(const auto& [t,label]:body.patches)surf.triangles.push_back({{t[0],t[1],t[2]},ids.at(label)});
  return surf;
}
}  // namespace

TessellatedGeometry generate_surface_mesh(const GeometryModel& model, const Recipe& recipe) {
  ScopedParallelThreads threads_guard(recipe.threads);
  MeshResult settings;init(model,recipe,settings);
  auto resolved=resolve_selections(model,recipe);
  auto field=backend::sizes(model,recipe,resolved,settings);
  auto cad=recipe.backend.surface=="gmsh"?backend::gmsh_provider(model,recipe,field,resolved,settings):nullptr;
  return skin_from_provider(model,recipe,field,settings,cad.get());
}
static MeshResult generate_impl(const GeometryModel& model, const Recipe& recipe,
                         const std::map<std::string, std::vector<int>>& resolved) {
  MeshResult result;
  if (model.promoted_shells>1 && !model.selected_solid)
    throw std::invalid_argument("导入了多个独立闭壳，请用 geometry.solid_id 选择单区，不能自动拼接接触面");
  if (model.solids.empty()) throw std::invalid_argument("未找到有效闭合实体，请检查开放边或嵌套壳");
  init(model,recipe,result);
  const auto field=backend::sizes(model,recipe,resolved,result);
  const auto& engine=recipe.backend;
  const bool gmsh_dual = engine.volume == "gmsh-dual";
  const bool gmsh_hex = providers::gmsh_hex_mesh(engine);
  const bool dual_layers = providers::gmsh_dual_boundary_layer(engine);
  auto cad=recipe.backend.surface=="gmsh"?backend::gmsh_provider(model,recipe,field,resolved,result):nullptr;
  const bool occ=engine.surface=="netgen";
  const auto surface = [&]{return skin_from_provider(model,recipe,field,result,cad.get());};
  std::set<std::string> walls;
  if (recipe.boundary_layer) {
    const auto& name = recipe.boundary_layer->selection;
    const auto selection = resolved.find(name);
    if (selection == resolved.end() || selection->second.empty())
      throw std::invalid_argument("边界层选择为空：" + name);
    if (model.solids.size() != 1)
      throw std::invalid_argument("每个棱柱层区域需要单个封闭的流体实体");
    for (int id : selection->second) {
      const auto* face = model.face_by_id(id);
      if (!face) throw std::invalid_argument("未找到边界层 CAD 面");
      if(!field.sites.empty() && field.port_id==id)throw std::invalid_argument("a port cannot be a growing wall");
      walls.insert(face->name);
    }
  }

  std::map<std::string, std::pair<std::string, std::string>> patch_types;
  for (const Selection& selection : recipe.selections) {
    const auto entry = resolved.find(selection.name);
    if (entry == resolved.end()) {
      continue;
    }
    for (int face_id : entry->second) {
      const FaceRecord* face = model.face_by_id(face_id);
      if (face != nullptr) {
        if (walls.contains(face->name) && (selection.patch_type != "wall" ||
            (selection.bc_type != "wall" && selection.bc_type != "generic")))
          throw std::invalid_argument("棱柱层只能在壁面生长，请取消选择 " + face->name);
        patch_types[face->name] = {selection.patch_type, selection.bc_type};
      }
    }
  }

  const bool use_dual = !gmsh_dual && !gmsh_hex && (recipe.algorithm == "polyhedral"
      ? recipe.polyhedral.strategy != "agglomerate"
      : recipe.polyhedral.enabled && recipe.polyhedral.strategy == "native");
  if(engine.dual=="foam14" && (recipe.boundary_layer || !use_dual))
    throw std::invalid_argument("polyDualMesh only supports an unlayered tetrahedral parent and native polyhedral output");
  if (recipe.boundary_layer && !dual_layers) {
    if (use_freeform(model,*recipe.boundary_layer)) {
      generate_freeform(model,surface(),recipe,walls,patch_types,result);
      return result;
    }
    if(!field.sites.empty())throw std::invalid_argument("dedicated sweep cannot preserve port sites");
    if(engine.volume!="auto")throw std::invalid_argument("dedicated swept/planar layer path: external volume engine unsupported");
    const bool planar=std::all_of(model.faces.begin(),model.faces.end(),[](const auto& f){return f.surface_type=="plane";});
    if (!planar) {
      if (!use_dual) throw std::invalid_argument("曲面棱柱层请使用多面体填充");
      generate_round(model,recipe,walls,patch_types,result);
      return result;
    }
    const auto plan=preflight_planar(model,walls,*recipe.boundary_layer);
    if (use_dual) {
      double size=result.global_size;
      for (const auto& local:recipe.sizing.local) size=std::min(size,std::max(local.size,result.min_size));
      if (auto core=plate_core(model,plan,walls,size,patch_types)) {
        if (size<result.global_size) result.warnings.push_back("狭缝扫掠使用最小局部尺寸作为全域目标尺寸");
        result.prisms=insert_prisms(*core,walls,*recipe.boundary_layer,model.length_unit);
        result.boundary_layer=true; result.sweep_strategy="plate-sweep";
        result.mesh=std::move(*core); return result;
      }
    }
  }

  PolyMesh mesh;
  TessellatedGeometry skin;
  if(!occ)skin=surface();
  if(engine.volume=="netgen" || engine.volume.starts_with("ext-")){
    backend::Triangulation body;
    if(occ){
      body=backend::occ(model,field,result);
      backend::record(result,{{"surface","netgen-occ"}});
    }else{
      backend::Labels tags;
      for(const auto& tri:skin.triangles){
        std::vector<int> key{tri.nodes[0],tri.nodes[1],tri.nodes[2]};std::sort(key.begin(),key.end());
        if(!tags.emplace(key,model.face_by_id(tri.face_id)->name).second)throw std::runtime_error("duplicate input triangle");
      }
      body=backend::fill(model,field,1.,skin.vertices,tags,result,engine);
    }
    backend::record_surface(body.points,body.patches,result);
    backend::record(result,{{"volume",engine.volume},{"optimizer",engine.volume=="netgen"?"netgen-native":"external-see-fill"}});
    mesh=from_cells(body.points,body.cells,body.patches,patch_types);
    size_t matched=0;
    for(const auto& f:mesh.faces)if(f.neighbour<0){auto key=f.nodes;std::sort(key.begin(),key.end());
      if(!body.patches.contains(key))throw std::runtime_error("tet boundary not in declared surface");
      ++matched;}
    if(matched!=body.patches.size())throw std::runtime_error("interface coverage mismatch");
  }else{
    mesh=cad->volume(patch_types,result);
  }
  for (Vec3& point : mesh.points) {
    point = point * model.length_unit;
  }
  providers::capture(mesh,"parent");
  if(!recipe.boundary_layer && !gmsh_dual && !gmsh_hex)backend::signature(mesh,result);
  if(engine.dual=="foam14"){
    result.dual_input_cells=mesh.cells.size();result.mesh=backend::foam_dual(mesh,result);
    backend::record(result,{{"dual","foam14-polyDualMesh"}});return result;
  }
  backend::record(result,{{"dual",gmsh_dual?"gmsh-dualmesh-voronoi":(use_dual?"meshflow-native":"none")}});
  if (use_dual) {
    result.dual_input_cells = mesh.cells.size();
    std::vector<Vec3> offsets;
    if (recipe.boundary_layer) mesh=vertex_dual(mesh);
    else {
      auto& stats=result.grading.emplace();
      const auto slope=recipe.sizing.growth ? *recipe.sizing.growth-1. : .30;
      auto moves=fit_tetra_sites(mesh,slope,{},stats);
      mesh=guarded_dual(mesh,result.rejected_seeds,moves,&offsets,&stats.fv_guard);
    }
    if (!recipe.boundary_layer) {
      providers::capture(mesh,"generated");
      if(!providers::options().skip_joint){
      result.moved_interior_points=improve_interior(mesh,result.rejected_seeds!=0);
      result.quality_merges=repair_volume_jumps(mesh,recipe.polyhedral.max_faces);
      grade_dual(mesh,offsets,false,*result.grading);
      std::map<std::string,double> sizes;
      for(const auto& local:recipe.sizing.local){
        for(int id:resolved.at(local.selection)){
          const auto* face=model.face_by_id(id);
          if(!face || !patch_types.contains(face->name) || patch_types.at(face->name).first!="patch")continue;
          const double h=std::clamp(local.size,result.min_size,result.global_size)*model.length_unit;
          auto [it,first]=sizes.emplace(face->name,h);
          if(!first)it->second=std::min(it->second,h);
        }
      }
      result.quality_merges+=repair_clipped_dual(mesh,recipe.polyhedral.max_faces,sizes);
      balance_patch_dual(mesh,sizes,*result.grading);
      improve_joint_core(mesh,recipe.polyhedral.max_faces,*result.grading);
      result.quality_merges+=result.grading->core_cancellations;
      providers::capture(mesh,"before-planarity");
      improve_planarity(mesh);
      providers::capture(mesh,"after-planarity");
      result.quality_merges += repair_pairs(mesh, recipe.polyhedral.max_faces);
      }
      // A site belongs to the finished dual stencil, not the temporary
      // fragments preceding agglomeration. Fit once after partner selection.
      providers::capture(mesh,"contact-input");
      fv::place_contacts(mesh,result.grading->fv_guard,offsets);
    }
  } else if (!gmsh_dual && !gmsh_hex && (recipe.algorithm == "polyhedral" ||
      (recipe.polyhedral.enabled && recipe.polyhedral.strategy == "agglomerate"))) {
    result.agglomeration = agglomerate_cells(mesh, recipe.polyhedral.max_faces);
    if (!result.agglomeration->merged_pairs)
      result.warnings.push_back("未找到符合凸性、非正交角和 max_faces 限制的可合并单元对");
  }
  if (recipe.boundary_layer && !dual_layers) {
    result.prisms = insert_prisms(mesh, walls, *recipe.boundary_layer, model.length_unit);
    result.boundary_layer = true;
  } else if (dual_layers) {
    result.boundary_layer = true;
    result.layer_mode = "dualized-polyhedra";
  }
  result.mesh = std::move(mesh);
  return result;
}

MeshResult generate_mesh(const GeometryModel& model,const Recipe& recipe,const backend::Resolved& resolved){
  const auto start=std::chrono::steady_clock::now();
  // 配方指定线程数时，仅在本体网格生成期间覆盖全局设置，退出自动恢复。
  ScopedParallelThreads threads_guard(recipe.threads);
  auto result=generate_impl(model,recipe,resolved);
  providers::capture(result.mesh,"final");
  backend::record(result,{{"protocol",1},{"skip_optional_repairs",providers::options().skip_joint},{"meshing_seconds",std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()}});
  if(!result.sweep_strategy.empty() && !result.sweep_strategy.starts_with("freeform"))
    backend::record(result,{{"volume",result.sweep_strategy},{"dual","none"},{"optimizer","meshflow"}});
  return result;
}
} // namespace meshflow
