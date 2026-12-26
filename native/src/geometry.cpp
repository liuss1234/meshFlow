#include "meshflow/paths.hpp"
#include "meshflow/geometry.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>

#include <BRepAdaptor_Surface.hxx>
#include <Precision.hxx>
#include <BOPAlgo_Builder.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <nlohmann/json.hpp>
#include <Standard_Failure.hxx>
#include "meshflow/multi_region.hpp"
#include <BRepBuilderAPI_MakeSolid.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepLib.hxx>
#include <GeomConvert_ApproxSurface.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom2d_Curve.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Solid.hxx>
#include <set>
#include <BRepBndLib.hxx>
#include <BRepGProp.hxx>
#include <BRepMesh_IncrementalMesh.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <Bnd_Box.hxx>
#include <GProp_GProps.hxx>
#include <IFSelect_ReturnStatus.hxx>
#include <Poly_Triangulation.hxx>
#include <STEPCAFControl_Reader.hxx>
#include <STEPControl_Reader.hxx>
#include <TCollection_AsciiString.hxx>
#include <TDataStd_Name.hxx>
#include <TDF_LabelSequence.hxx>
#include <TDocStd_Document.hxx>
#include <TopAbs_ShapeEnum.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopLoc_Location.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <XCAFDoc_DocumentTool.hxx>
#include <XCAFDoc_ShapeTool.hxx>

namespace meshflow {

class GeometryShape {
 public:
  GeometryShape() = default;
  explicit GeometryShape(const TopoDS_Shape& shape) : shape_(shape) {}

  const TopoDS_Shape& shape() const { return shape_; }

 private:
  TopoDS_Shape shape_;
};

namespace {

// ---- SHA1（与 Python hashlib.sha1(...).hexdigest()[:16] 对齐） ----

std::uint32_t rotate_left(std::uint32_t value, int bits) {
  return (value << bits) | (value >> (32 - bits));
}

std::string sha1_hex(const std::string& text) {
  std::vector<std::uint32_t> words;
  std::uint64_t bit_length = static_cast<std::uint64_t>(text.size()) * 8U;
  std::string padded = text;
  padded.push_back(static_cast<char>(0x80));
  while (padded.size() % 64 != 56) {
    padded.push_back('\0');
  }
  for (int shift = 56; shift >= 0; shift -= 8) {
    padded.push_back(static_cast<char>((bit_length >> shift) & 0xFFU));
  }

  std::uint32_t h0 = 0x67452301U;
  std::uint32_t h1 = 0xEFCDAB89U;
  std::uint32_t h2 = 0x98BADCFEU;
  std::uint32_t h3 = 0x10325476U;
  std::uint32_t h4 = 0xC3D2E1F0U;

  for (std::size_t chunk = 0; chunk < padded.size(); chunk += 64) {
    std::uint32_t w[80] = {};
    for (int index = 0; index < 16; ++index) {
      const auto* bytes = reinterpret_cast<const unsigned char*>(padded.data() + chunk +
                                                                  index * 4);
      w[index] = (static_cast<std::uint32_t>(bytes[0]) << 24) |
                 (static_cast<std::uint32_t>(bytes[1]) << 16) |
                 (static_cast<std::uint32_t>(bytes[2]) << 8) |
                 static_cast<std::uint32_t>(bytes[3]);
    }
    for (int index = 16; index < 80; ++index) {
      w[index] = rotate_left(w[index - 3] ^ w[index - 8] ^ w[index - 14] ^ w[index - 16], 1);
    }

    std::uint32_t a = h0;
    std::uint32_t b = h1;
    std::uint32_t c = h2;
    std::uint32_t d = h3;
    std::uint32_t e = h4;
    for (int index = 0; index < 80; ++index) {
      std::uint32_t f = 0;
      std::uint32_t k = 0;
      if (index < 20) {
        f = (b & c) | ((~b) & d);
        k = 0x5A827999U;
      } else if (index < 40) {
        f = b ^ c ^ d;
        k = 0x6ED9EBA1U;
      } else if (index < 60) {
        f = (b & c) | (b & d) | (c & d);
        k = 0x8F1BBCDCU;
      } else {
        f = b ^ c ^ d;
        k = 0xCA62C1D6U;
      }
      const std::uint32_t temp = rotate_left(a, 5) + f + e + k + w[index];
      e = d;
      d = c;
      c = rotate_left(b, 30);
      b = a;
      a = temp;
    }
    h0 += a;
    h1 += b;
    h2 += c;
    h3 += d;
    h4 += e;
  }

  char buffer[41];
  std::snprintf(buffer, sizeof(buffer), "%08x%08x%08x%08x%08x", h0, h1, h2, h3, h4);
  return std::string(buffer, 16);  // 与 Python [:16] 一致
}

std::string format_general(double value) {
  char buffer[64];
  std::snprintf(buffer, sizeof(buffer), "%.9g", value);
  return buffer;
}

std::string format_fixed(double value) {
  char buffer[64];
  std::snprintf(buffer, sizeof(buffer), "%.6f", value);
  return buffer;
}

std::string face_digest(const std::string& surface_type, double area, const Vec3& centroid,
                        const std::array<double, 6>& bbox) {
  std::ostringstream payload;
  payload << surface_type << '|' << format_general(area) << '|' << format_fixed(centroid.x) << ','
          << format_fixed(centroid.y) << ',' << format_fixed(centroid.z) << '|'
          << format_fixed(bbox[0]) << ',' << format_fixed(bbox[1]) << ',' << format_fixed(bbox[2])
          << ',' << format_fixed(bbox[3]) << ',' << format_fixed(bbox[4]) << ','
          << format_fixed(bbox[5]);
  return sha1_hex(payload.str());
}

std::string lower(std::string value) {
  std::transform(value.begin(), value.end(), value.begin(),
                 [](unsigned char character) { return static_cast<char>(std::tolower(character)); });
  return value;
}

std::string upper(std::string value) {
  std::transform(value.begin(), value.end(), value.begin(),
                 [](unsigned char character) { return static_cast<char>(std::toupper(character)); });
  return value;
}

std::string surface_type_name(GeomAbs_SurfaceType type) {
  switch (type) {
    case GeomAbs_Plane:
      return "plane";
    case GeomAbs_Cylinder:
      return "cylinder";
    case GeomAbs_Cone:
      return "cone";
    case GeomAbs_Sphere:
      return "sphere";
    case GeomAbs_Torus:
      return "torus";
    case GeomAbs_BezierSurface:
      return "bezier";
    case GeomAbs_BSplineSurface:
      return "bspline";
    case GeomAbs_SurfaceOfRevolution:
      return "revolution";
    case GeomAbs_SurfaceOfExtrusion:
      return "extrusion";
    case GeomAbs_OffsetSurface:
      return "offset";
    case GeomAbs_OtherSurface:
    default:
      return "other";
  }
}

double unit_to_meter(const std::string& units) {
  const std::string key = lower(units);
  if (key == "mm") {
    return 0.001;
  }
  if (key == "cm") {
    return 0.01;
  }
  if (key == "m") {
    return 1.0;
  }
  if (key == "in") {
    return 0.0254;
  }
  throw std::invalid_argument("unsupported units '" + units + "'");
}

struct NamedFace {
  TopoDS_Face face;
  std::string name;
};

void collect_face_labels(const Handle(XCAFDoc_ShapeTool)& tool, const TDF_Label& label,
                         std::vector<NamedFace>& named) {
  TDF_LabelSequence components;
  tool->GetComponents(label, components);
  if (components.Length() > 0) {
    for (Standard_Integer index = 1; index <= components.Length(); ++index) {
      TDF_Label component = components.Value(index);
      if (tool->IsReference(component)) {
        TDF_Label referred;
        tool->GetReferredShape(component, referred);
        collect_face_labels(tool, referred, named);
      } else {
        collect_face_labels(tool, component, named);
      }
    }
    return;
  }

  const TopoDS_Shape shape = tool->GetShape(label);
  if (shape.IsNull()) {
    return;
  }
  if (shape.ShapeType() == TopAbs_FACE) {
    std::string name;
    Handle(TDataStd_Name) attribute;
    if (label.FindAttribute(TDataStd_Name::GetID(), attribute)) {
      name = TCollection_AsciiString(attribute->Get()).ToCString();
    }
    if (!name.empty()) {
      named.push_back({TopoDS::Face(shape), name});
    }
    return;
  }
  TDF_LabelSequence sub_shapes;
  tool->GetSubShapes(label, sub_shapes);
  for (Standard_Integer index = 1; index <= sub_shapes.Length(); ++index) {
    collect_face_labels(tool, sub_shapes.Value(index), named);
  }
}

TopoDS_Shape read_step(const std::filesystem::path& path, std::map<int, std::string>& labels) {
  std::error_code size_error;
  const auto bytes = std::filesystem::file_size(path, size_error);
  // 大型 STEP（如 4 万行外壳 / 2 万余面）启用快速导入：跳过 XCAF 名称/颜色
  // 标签树，面名称退回 face_N，避免导入阶段数分钟卡顿。
  constexpr std::uintmax_t kFastStepBytes = 8ULL * 1024 * 1024;
  if (!size_error && bytes > kFastStepBytes) {
    STEPControl_Reader reader;
    std::ifstream input(path, std::ios::binary);
    if (!input || reader.ReadStream(utf8(path).c_str(), input) != IFSelect_RetDone) {
      throw std::runtime_error("cannot read STEP geometry: " + utf8(path));
    }
    reader.TransferRoots();
    labels.clear();
    return reader.OneShape();
  }

  Handle(TDocStd_Document) document = new TDocStd_Document("meshflow");
  STEPCAFControl_Reader reader;
  reader.SetNameMode(true);
  reader.SetColorMode(false);
  reader.SetLayerMode(false);
  std::ifstream input(path, std::ios::binary);
  if (!input || reader.ReadStream(utf8(path).c_str(), input) != IFSelect_RetDone) {
    throw std::runtime_error("cannot read STEP geometry: " + utf8(path));
  }
  if (!reader.Transfer(document)) {
    throw std::runtime_error("cannot transfer STEP geometry: " + utf8(path));
  }
  Handle(XCAFDoc_ShapeTool) tool = XCAFDoc_DocumentTool::ShapeTool(document->Main());
  TDF_LabelSequence roots;
  tool->GetFreeShapes(roots);
  BRep_Builder builder;
  TopoDS_Compound compound;
  builder.MakeCompound(compound);
  std::vector<NamedFace> named;
  for (Standard_Integer index = 1; index <= roots.Length(); ++index) {
    const TopoDS_Shape root = tool->GetShape(roots.Value(index));
    if (!root.IsNull()) builder.Add(compound, root);
    collect_face_labels(tool, roots.Value(index), named);
  }
  // 面标签匹配使用索引映射，避免面对数量大时 O(N²) 的 IsSame 比较。
  TopTools_IndexedMapOfShape face_map;
  TopExp::MapShapes(compound, TopAbs_FACE, face_map);
  for (const NamedFace& item : named) {
    const int face_id = face_map.FindIndex(item.face);
    if (face_id > 0) labels[face_id] = item.name;
  }
  return compound;
}

TopoDS_Shape read_brep(const std::filesystem::path& path) {
  TopoDS_Shape shape;
  BRep_Builder builder;
  std::ifstream input(path,std::ios::binary);
  if (input) BRepTools::Read(shape,input,builder);
  if (shape.IsNull()) {
    throw std::runtime_error("cannot read BREP geometry: " + utf8(path));
  }
  return shape;
}

std::array<double, 6> shape_bbox(const TopoDS_Shape& shape, bool precise = true) {
  Bnd_Box box;
  if (precise) {
    // AddOptimal 不放大包围盒，避免形状公差把边界坐标推成 -1e-7。
    BRepBndLib::AddOptimal(shape, box, false, false);
  } else {
    // 大型面数模型预览/指纹只需要快速包络，避免 AddOptimal 在复杂裁剪面上
    // 逐面做数值优化导致导入阶段长时间卡住。
    BRepBndLib::Add(shape, box, false);
  }
  std::array<double, 6> bounds{};
  if (box.IsVoid()) {
    return bounds;
  }
  box.Get(bounds[0], bounds[1], bounds[2], bounds[3], bounds[4], bounds[5]);
  return bounds;
}

// 对包含数万面的巨大实体，逐面合并快速包络，避免对整个实体调用
// BRepBndLib 在未三角化时出现分钟级耗时。
std::array<double, 6> shape_bbox_from_faces(const TopoDS_Shape& shape, bool precise) {
  std::array<double, 6> bounds{std::numeric_limits<double>::max(),
                               std::numeric_limits<double>::max(),
                               std::numeric_limits<double>::max(),
                               -std::numeric_limits<double>::max(),
                               -std::numeric_limits<double>::max(),
                               -std::numeric_limits<double>::max()};
  bool any = false;
  for (TopExp_Explorer face(shape, TopAbs_FACE); face.More(); face.Next()) {
    const auto box = shape_bbox(face.Current(), precise);
    for (int axis = 0; axis < 3; ++axis) {
      bounds[axis] = std::min(bounds[axis], box[axis]);
      bounds[axis + 3] = std::max(bounds[axis + 3], box[axis + 3]);
    }
    any = true;
  }
  if (!any) return shape_bbox(shape, precise);
  return bounds;
}

// Promote only a complete collection of verified, closed surface shells. Do not
// guess cavity semantics or discard stray faces in a mixed STEP assembly.
int promote_closed_shells(TopoDS_Shape& shape, bool large_model = false) {
  if (TopExp_Explorer(shape,TopAbs_SOLID).More() ||
      TopExp_Explorer(shape,TopAbs_FACE,TopAbs_SHELL).More()) return 0;
  BRep_Builder builder;
  TopoDS_Compound compound;
  builder.MakeCompound(compound);
  std::vector<std::array<double,6>> boxes;
  auto valid = [&](const TopoDS_Shape& candidate) {
    // 数万面大型壳的 BRepCheck_Analyzer（即使仅拓扑检查）也可能耗时数十秒；
    // 大型模型依赖 IsClosed + 定向/体积/包络检查完成提升，小型模型保持完整校验。
    if (large_model) return true;
    return BRepCheck_Analyzer(candidate).IsValid();
  };
  for (TopExp_Explorer it(shape,TopAbs_SHELL);it.More();it.Next()) {
    const auto sh=TopoDS::Shell(it.Current());
    if (!BRep_Tool::IsClosed(sh)) return 0;
    if (!valid(sh)) return 0;
    BRepBuilderAPI_MakeSolid make(sh);
    if (!make.IsDone()) return 0;
    auto solid=make.Solid();
    if (!BRepLib::OrientClosedSolid(solid) || !valid(solid)) return 0;
    GProp_GProps props;
    BRepGProp::VolumeProperties(solid,props);
    if (!(props.Mass()>0) || !std::isfinite(props.Mass())) return 0;
    const auto box = large_model ? shape_bbox_from_faces(solid, false) : shape_bbox(solid);
    auto contains=[](const auto& a,const auto& b) {
      for (int k=0;k<3;++k) if (a[k]>b[k]+1e-7 || a[k+3]<b[k+3]-1e-7) return false;
      return true;
    };
    for (const auto& prior:boxes) if (contains(prior,box) || contains(box,prior)) return 0;
    boxes.push_back(box);
    builder.Add(compound,solid);
  }
  if (!boxes.empty()) shape=compound;
  return static_cast<int>(boxes.size());
}

// Replace only explicitly requested, trimmed, non-seam supports. Wires, 3D
// edges and p-curves stay in the original parameter domain. The input shape
// is private to this import and is discarded on any failed postcondition.
double bound_periodic_supports(TopoDS_Shape& shape,const std::vector<int>& ids) {
  if (ids.empty()) return 0;
  std::set<int> pending(ids.begin(),ids.end());
  if (pending.size()!=ids.size() || *pending.begin()<=0) throw std::invalid_argument("invalid bounded_faces");
  GProp_GProps before, after;
  BRepGProp::VolumeProperties(shape,before);
  BRep_Builder builder;
  double maximum=0;
  int id=0;
  constexpr double tol=1e-8;
  for (TopExp_Explorer it(shape,TopAbs_FACE);it.More();it.Next()) {
    if (!pending.erase(++id)) continue;
    auto f=TopoDS::Face(it.Current());
    const auto type=BRepAdaptor_Surface(f).GetType();
    if (type!=GeomAbs_Cylinder && type!=GeomAbs_Torus)
      throw std::invalid_argument("bounded_faces requires a cylinder or torus: "+std::to_string(id));
    TopLoc_Location loc;
    auto source=BRep_Tool::Surface(f,loc);
    double u,v,r,t; BRepTools::UVBounds(f,u,r,v,t);
    if (!(r>u && t>v) || (source->IsUPeriodic() && r-u+.2>=source->UPeriod()) ||
        (source->IsVPeriodic() && t-v+.2>=source->VPeriod()))
      throw std::invalid_argument("cannot localize full periodic face "+std::to_string(id));
    Handle(Geom_Surface) patch=new Geom_RectangularTrimmedSurface(source,u-.1,r+.1,v-.1,t+.1);
    GeomConvert_ApproxSurface approx(patch,tol,GeomAbs_C2,GeomAbs_C2,12,12,64,1);
    if (!approx.IsDone() || !(approx.MaxError()<=tol)) throw std::runtime_error("surface approximation failed");
    patch=approx.Surface();
    maximum=std::max(maximum,approx.MaxError());
    for (int j=0;j<=40;++j) for (int k=0;k<=40;++k) {
      const double x=u+(r-u)*j/40., y=v+(t-v)*k/40.;
      const double d=source->Value(x,y).Distance(patch->Value(x,y));
      if (!(d<=tol)) throw std::runtime_error("localized face exceeds tolerance at "+std::to_string(id));
      maximum=std::max(maximum,d);
    }
    for (TopExp_Explorer edge(f,TopAbs_EDGE);edge.More();edge.Next()) {
      auto e=TopoDS::Edge(edge.Current());
      double a,b;
      const auto uv=BRep_Tool::CurveOnSurface(e,f,a,b);
      if (BRep_Tool::IsClosed(e,f) || uv.IsNull()) throw std::invalid_argument("seam or missing p-curve");
      builder.UpdateEdge(e,uv,patch,loc,BRep_Tool::Tolerance(e));
      builder.Range(e,patch,loc,a,b);
    }
    builder.UpdateFace(f,patch,loc,BRep_Tool::Tolerance(f));
  }
  if (!pending.empty()) throw std::invalid_argument("unknown bounded face "+std::to_string(*pending.begin()));
  BRepGProp::VolumeProperties(shape,after);
  if (!BRepCheck_Analyzer(shape).IsValid() || !(before.Mass()>0) ||
      !(std::abs(after.Mass()-before.Mass())<=1e-6*before.Mass()))
    throw std::runtime_error("bounded faces failed BREP validity or volume check");
  return maximum;
}

void populate_geometry_records(GeometryModel& model, const TopoDS_Shape& shape,
                               const std::map<int, std::string>& labels,
                               bool fast_metadata = false) {
  int face_id = 1;
  for (TopExp_Explorer explorer(shape, TopAbs_FACE); explorer.More();
       explorer.Next(), ++face_id) {
    const TopoDS_Face face = TopoDS::Face(explorer.Current());
    GProp_GProps properties;
    BRepGProp::SurfaceProperties(face, properties);
    const gp_Pnt center = properties.CentreOfMass();

    FaceRecord record;
    record.id = face_id;
    const BRepAdaptor_Surface surface(face);
    record.surface_type = surface_type_name(surface.GetType());
    if (surface.GetType()==GeomAbs_Cylinder || surface.GetType()==GeomAbs_Plane) {
      const auto axis=surface.GetType()==GeomAbs_Cylinder ? surface.Cylinder().Axis() : surface.Plane().Axis();
      const auto& d=axis.Direction(); const auto& o=axis.Location();
      record.direction={d.X(),d.Y(),d.Z()}; record.axis_origin={o.X(),o.Y(),o.Z()};
      if (surface.GetType()==GeomAbs_Cylinder) record.radius=surface.Cylinder().Radius();
    }
    if (surface.GetType()==GeomAbs_Torus) {
      const auto torus=surface.Torus();
      const auto axis=torus.Axis();
      const auto& d=axis.Direction(); const auto& o=axis.Location();
      record.direction={d.X(),d.Y(),d.Z()}; record.axis_origin={o.X(),o.Y(),o.Z()};
      record.radius=torus.MinorRadius(); record.major_radius=torus.MajorRadius();
    }
    record.area = std::abs(properties.Mass());
    record.centroid = {center.X(), center.Y(), center.Z()};
    record.bbox = shape_bbox(face, !fast_metadata);
    const auto label = labels.find(face_id);
    record.name = label == labels.end() ? "face_" + std::to_string(face_id) : label->second;
    record.digest = face_digest(record.surface_type, record.area, record.centroid, record.bbox);
    model.faces.push_back(record);
  }

  int local_solid_id = 1;
  for (TopExp_Explorer explorer(shape, TopAbs_SOLID); explorer.More();
       explorer.Next(), ++local_solid_id) {
    const TopoDS_Shape solid = explorer.Current();
    GProp_GProps properties;
    BRepGProp::VolumeProperties(solid, properties);
    SolidRecord record;
    record.id = local_solid_id;
    record.volume = std::abs(properties.Mass());
    record.bbox = fast_metadata ? shape_bbox_from_faces(solid, false) : shape_bbox(solid);
    model.solids.push_back(record);
  }
}

}  // namespace

std::array<double, 6> GeometryModel::bbox() const {
  if (faces.empty()) {
    std::array<double, 6> zeros{};
    return zeros;
  }
  std::array<double, 6> bounds = faces.front().bbox;
  for (const FaceRecord& face : faces) {
    bounds[0] = std::min(bounds[0], face.bbox[0]);
    bounds[1] = std::min(bounds[1], face.bbox[1]);
    bounds[2] = std::min(bounds[2], face.bbox[2]);
    bounds[3] = std::max(bounds[3], face.bbox[3]);
    bounds[4] = std::max(bounds[4], face.bbox[4]);
    bounds[5] = std::max(bounds[5], face.bbox[5]);
  }
  return bounds;
}

const FaceRecord* GeometryModel::face_by_id(int id) const {
  if (id <= 0) return nullptr;
  // 模型导入/拆分后的面编号总是从 1 连续递增；优先 O(1) 直查，
  // 避免大模型在表面映射与批量重命名时反复线性扫描。
  const std::size_t index = static_cast<std::size_t>(id - 1);
  if (index < faces.size() && faces[index].id == id) {
    return &faces[index];
  }
  for (const FaceRecord& face : faces) {
    if (face.id == id) {
      return &face;
    }
  }
  return nullptr;
}

bool GeometryModel::write_brep(const std::filesystem::path& path) const {
  if (!shape) {
    return false;
  }
  if (!path.parent_path().empty()) std::filesystem::create_directories(path.parent_path());
  std::ofstream out(path,std::ios::binary);
  if (!out) return false;
  BRepTools::Write(shape->shape(),out);
  return static_cast<bool>(out.flush());
}

bool GeometryModel::attach_brep_shape(const std::filesystem::path& path) {
  try {
    TopoDS_Shape loaded = read_brep(path);
    if (loaded.IsNull()) return false;
    shape = std::make_shared<GeometryShape>(loaded);
    return true;
  } catch (const std::exception&) {
    return false;
  }
}

GeometryModel load_geometry(const std::filesystem::path& path, const std::string& units,
                            int solid_id, const std::vector<int>& bounded_faces) {
  if (!std::filesystem::exists(path)) {
    throw std::runtime_error("geometry not found: " + utf8(path));
  }

  const std::string suffix = lower(path.extension().string());
  std::map<int, std::string> labels;
  TopoDS_Shape shape;
  std::string unit_name;
  double length_unit = unit_to_meter(units);
  if (suffix == ".step" || suffix == ".stp") {
    shape = read_step(path, labels);
    // OCCT 默认把 STEP 长度换算为系统单位毫米。
    unit_name = "MM";
    length_unit = 0.001;
  } else if (suffix == ".brep") {
    shape = read_brep(path);
    unit_name = upper(units);
  } else {
    throw std::runtime_error("unsupported geometry format '" + suffix +
                             "'; use STEP, STP or BREP");
  }

  GeometryModel model;
  model.source = utf8(path);
  int face_count = 0;
  for (TopExp_Explorer counter(shape, TopAbs_FACE); counter.More(); counter.Next()) ++face_count;
  model.promoted_shells=promote_closed_shells(shape, face_count > 4000);
  if (solid_id) {
    TopExp_Explorer it(shape,TopAbs_SOLID);
    for (int i=1;i<solid_id && it.More();++i) it.Next();
    if (!it.More() || solid_id<1) throw std::invalid_argument("unknown solid_id "+std::to_string(solid_id));
    const auto selected=it.Current();
    std::map<int,std::string> local;
    if (!labels.empty()) {
      // 命名 STEP 选实体时用索引映射把整形状面号一次性映射到实体局部面号，
      // 避免旧实现“每个实体面 × 全部形状面”的 O(F²) IsSame 比较。
      TopTools_IndexedMapOfShape whole_faces;
      TopExp::MapShapes(shape, TopAbs_FACE, whole_faces);
      int i = 0;
      for (TopExp_Explorer f(selected,TopAbs_FACE);f.More();f.Next()) {
        ++i;
        const int j = whole_faces.FindIndex(f.Current());
        if (j > 0 && labels.contains(j)) local[i] = labels.at(j);
      }
    }
    labels=std::move(local);
    shape=selected;
    model.selected_solid=solid_id;
  }
  model.max_support_error=bound_periodic_supports(shape,bounded_faces);
  model.bounded_faces=bounded_faces;
  model.shape = std::make_shared<GeometryShape>(shape);
  model.unit_name = unit_name;
  model.length_unit = length_unit;

  populate_geometry_records(model, shape, labels, face_count > 4000);
  return model;
}

std::vector<GeometryModel> split_solid_models(const GeometryModel& model) {
  std::vector<GeometryModel> result;
  if (!model.shape || model.selected_solid) return result;
  const TopoDS_Shape& root = model.shape->shape();
  int solid_id = 0;
  for (TopExp_Explorer explorer(root, TopAbs_SOLID); explorer.More(); explorer.Next()) {
    ++solid_id;
    GeometryModel region;
    region.source = model.source;
    region.promoted_shells = model.promoted_shells;
    region.selected_solid = solid_id;
    region.unit_name = model.unit_name;
    region.length_unit = model.length_unit;
    region.shape = std::make_shared<GeometryShape>(explorer.Current());
    populate_geometry_records(region, explorer.Current(), {});
    result.push_back(std::move(region));
  }
  return result;
}

std::string planar_contact_preview(const GeometryModel& model) {
  using json = nlohmann::json;
  const auto regions=split_solid_models(model);
  json pairs=json::array(), failures=json::array();
  std::vector<std::vector<TopoDS_Shape>> faces(regions.size());
  for (size_t i=0; i<regions.size(); ++i) {
    for (TopExp_Explorer it(regions[i].shape->shape(),TopAbs_FACE); it.More(); it.Next())
      faces[i].push_back(it.Current());
    if (faces[i].size()!=regions[i].faces.size()) throw std::runtime_error("CAD face order changed");
  }
  for (size_t i=0; i<regions.size(); ++i) for (size_t j=i+1; j<regions.size(); ++j) {
    for (const auto& a:regions[i].faces) for (const auto& b:regions[j].faces) {
      if (a.surface_type!="plane" || b.surface_type!="plane" ||
          norm(cross(a.direction,b.direction))>1e-9 ||
          std::abs(dot(a.direction,b.centroid-a.centroid))>Precision::Confusion()) continue;
      bool disjoint=false;
      for (int k=0;k<3;++k) disjoint |= a.bbox[k+3]<b.bbox[k] || b.bbox[k+3]<a.bbox[k];
      if (disjoint) continue;
      const auto& left=faces[i].at(a.id-1);
      const auto& right=faces[j].at(b.id-1);
      const bool same=left.Orientation()==right.Orientation();
      if ((same?1.:-1.)*dot(a.direction,b.direction)>0) continue;
      json entry={{"a",i+1},{"b",j+1},{"face_a",a.id},{"face_b",b.id},
                  {"area_a",a.area},{"area_b",b.area}};
      try {
        BRepAlgoAPI_Common common;
        TopTools_ListOfShape l,r; l.Append(left); r.Append(right);
        common.SetArguments(l); common.SetTools(r);
        common.SetNonDestructive(true); common.SetRunParallel(false); common.Build();
        if (!common.IsDone() || common.HasErrors()) { failures.push_back(entry); continue; }
        GProp_GProps p; BRepGProp::SurfaceProperties(common.Shape(),p);
        const auto area=std::abs(p.Mass());
        if (area>Precision::SquareConfusion()) {entry["overlap"]=area; pairs.push_back(entry);}
      } catch (const Standard_Failure&) { failures.push_back(entry); }
    }
  }
  return json{{"regions",regions.size()},{"units",model.unit_name},{"preview_only",true},
    {"method","planar-trimmed-common"},{"overlaps",pairs},{"unresolved",failures}}.dump(2);
}

GeometryModel partition_solid_contacts(const GeometryModel& input) {
  // General Fuse does not unite the fluids. It gives both sides the SAME
  // trimmed OCCT face, including when several ports meet one large face.
  const auto sources=split_solid_models(input);
  if (sources.size()<2) throw std::invalid_argument("多区域预览需要至少两个实体");
  try {
    BOPAlgo_Builder partition;
    partition.SetNonDestructive(true);
    partition.SetRunParallel(false);
    for (const auto& s:sources) partition.AddArgument(s.shape->shape());
    partition.Perform();
    if (partition.HasErrors()) {
      std::ostringstream errors; partition.DumpErrors(errors);
      throw std::runtime_error("OCCT 公共面分割失败："+errors.str());
    }
    BRep_Builder builder;
    TopoDS_Compound ordered;
    builder.MakeCompound(ordered);
    TopTools_IndexedMapOfShape unique;
    for (const auto& s:sources) {
      const auto& original=s.shape->shape();
      const auto& changed=partition.Modified(original);
      if (partition.IsDeleted(original) || changed.Extent()>1)
        throw std::invalid_argument("实体重叠或被切成多个体，不能作为接触面："+std::to_string(s.selected_solid));
      const auto& solid=changed.IsEmpty()?original:changed.First();
      if (solid.ShapeType()!=TopAbs_SOLID || unique.Contains(solid))
        throw std::invalid_argument("实体重合或丢失，拒绝装配");
      unique.Add(solid);
      GProp_GProps props;
      // Use the same adaptive quadrature on the two trimmed domains. The
      // default fixed integration rule changes when a face is subdivided.
      GProp_GProps reference;
      const double e0=BRepGProp::VolumePropertiesGK(original,reference,1.e-9,true,true);
      const double e1=BRepGProp::VolumePropertiesGK(solid,props,1.e-9,true,true);
      if (!(e0>=0 && e1>=0)) throw std::runtime_error("Gauss-Kronrod volume integration failed");
      const double expected=std::abs(reference.Mass());
      const auto label=std::to_string(s.selected_solid);
      if (!(expected>0) || !(std::abs(std::abs(props.Mass())-expected)<=1.e-7*expected))
        throw std::runtime_error("分割后实体体积变化："+label+" "+std::to_string(expected)+" -> "+std::to_string(std::abs(props.Mass())));
      if (!changed.IsEmpty() && !BRepCheck_Analyzer(solid).IsValid())
        throw std::runtime_error("分割后实体拓扑校验失败："+label);
      builder.Add(ordered,solid);
    }
    GeometryModel result;
    result.source=input.source;
    result.unit_name=input.unit_name;
    result.length_unit=input.length_unit;
    result.shape=std::make_shared<GeometryShape>(ordered);
    populate_geometry_records(result,ordered,{});
    return result;
  } catch (const Standard_Failure& e) {
    throw std::runtime_error(std::string("OCCT 接触分割：")+(e.GetMessageString()?e.GetMessageString():"unknown"));
  }
}

// Verify that a geometric match is a shared face with opposite orientation,
// not two unrelated faces with coincident bounding boxes and centroids.
std::vector<std::vector<int>> shared_face_keys(const std::vector<GeometryModel>& regions) {
  TopTools_IndexedMapOfShape map;
  std::vector<std::vector<int>> keys;
  for (const auto& s:regions) {
    auto& ids=keys.emplace_back(1,0);
    for (TopExp_Explorer it(s.shape->shape(),TopAbs_FACE);it.More();it.Next()) {
      const auto& face=it.Current();
      int id=map.Add(face);
      ids.push_back(face.Orientation()==TopAbs_REVERSED?-id:id);
    }
  }
  return keys;
}

TessellatedGeometry tessellate_geometry(const GeometryModel& model, double linear_deflection) {
  TessellatedGeometry result;
  if (!model.shape) {
    return result;
  }
  const TopoDS_Shape& shape = model.shape->shape();
  if (linear_deflection <= 0.0) {
    const std::array<double, 6> box = model.bbox();
    const double dx = box[3] - box[0];
    const double dy = box[4] - box[1];
    const double dz = box[5] - box[2];
    double deflection = std::sqrt(dx * dx + dy * dy + dz * dz) * 0.002;
    // 超大面数模型使用自适应预览精度：面数越多按超线性放宽弦高公差，
    // 把数万面模型的预览三角片控制在约 50 万级别，保证导入与选面流畅。
    if (model.faces.size() > 5000) {
      deflection *= std::min(10.0, std::pow(static_cast<double>(model.faces.size()) / 5000.0, 1.33));
    }
    linear_deflection = std::max(deflection, 1e-7);
  }

  BRepMesh_IncrementalMesh mesher(shape, linear_deflection, Standard_False, 0.5, Standard_True);
  if (!mesher.IsDone()) {
    return result;
  }

  int face_id = 1;
  for (TopExp_Explorer explorer(shape, TopAbs_FACE); explorer.More();
       explorer.Next(), ++face_id) {
    const TopoDS_Face face = TopoDS::Face(explorer.Current());
    TopLoc_Location location;
    Handle(Poly_Triangulation) triangulation = BRep_Tool::Triangulation(face, location);
    if (triangulation.IsNull()) {
      continue;
    }
    const gp_Trsf transform = location.Transformation();
    const int offset = static_cast<int>(result.vertices.size());
    for (Standard_Integer node = 1; node <= triangulation->NbNodes(); ++node) {
      const gp_Pnt point = triangulation->Node(node).Transformed(transform);
      result.vertices.push_back({point.X(), point.Y(), point.Z()});
    }
    const bool reversed = face.Orientation() == TopAbs_REVERSED;
    for (Standard_Integer index = 1; index <= triangulation->NbTriangles(); ++index) {
      Standard_Integer a = 0;
      Standard_Integer b = 0;
      Standard_Integer c = 0;
      triangulation->Triangle(index).Get(a, b, c);
      TessellatedGeometry::Triangle triangle;
      triangle.face_id = face_id;
      if (reversed) {
        triangle.nodes[0] = offset + a - 1;
        triangle.nodes[1] = offset + c - 1;
        triangle.nodes[2] = offset + b - 1;
      } else {
        triangle.nodes[0] = offset + a - 1;
        triangle.nodes[1] = offset + b - 1;
        triangle.nodes[2] = offset + c - 1;
      }
      result.triangles.push_back(triangle);
    }
  }
  return result;
}

}  // namespace meshflow
