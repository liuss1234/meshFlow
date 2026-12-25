#include "Viewport.hpp"

#include <QMatrix4x4>
#include <QMouseEvent>
#include <QApplication>
#include <QPainter>
#include <QLinearGradient>
#include <QOpenGLBuffer>
#include <QOpenGLShaderProgram>
#include <QOpenGLVertexArrayObject>
#include <QPainterPath>
#include <QRubberBand>
#include <QVector3D>
#include <QVector4D>
#include <QWheelEvent>
#include <QtMath>
#include <QDebug>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace {

// 轨道相机俯仰上限（略小于 90°）：避免与 up 向量共线，同时从 Top 视图起步时
// 不会出现大角度翻转。
constexpr float kMaxOrbitPitch = 1.553343034f;

constexpr const char* kVertexShader = R"(
attribute vec3 aPos;
attribute vec3 aNormal;
attribute vec3 aColor;
uniform mat4 uMVP;
varying vec3 vNormal;
varying vec3 vColor;
void main() {
  vNormal = aNormal;
  vColor = aColor;
  gl_Position = uMVP * vec4(aPos, 1.0);
}
)";

constexpr const char* kFragmentShader = R"(
varying vec3 vNormal;
varying vec3 vColor;
void main() {
  vec3 light = normalize(vec3(0.35, 0.65, 0.72));
  float shade = length(vNormal) > 0.5
      ? 0.57 + 0.43 * abs(dot(normalize(vNormal), light))
      : 1.0;
  gl_FragColor = vec4(vColor * shade, 1.0);
}
)";

QVector3D to_vector(const meshflow::Vec3& value) {
  return {static_cast<float>(value.x), static_cast<float>(value.y),
          static_cast<float>(value.z)};
}

bool ray_triangle(const QVector3D& origin, const QVector3D& direction, const QVector3D& a,
                  const QVector3D& b, const QVector3D& c, float* distance) {
  const float epsilon = 1e-7f;
  const QVector3D edge1 = b - a;
  const QVector3D edge2 = c - a;
  const QVector3D p_vector = QVector3D::crossProduct(direction, edge2);
  const float determinant = QVector3D::dotProduct(edge1, p_vector);
  if (std::abs(determinant) <= epsilon * edge1.length() * edge2.length()) {
    return false;
  }
  const float inverse = 1.0f / determinant;
  const QVector3D t_vector = origin - a;
  const float u = QVector3D::dotProduct(t_vector, p_vector) * inverse;
  if (u < -epsilon || u > 1.0f + epsilon) {
    return false;
  }
  const QVector3D q_vector = QVector3D::crossProduct(t_vector, edge1);
  const float v = QVector3D::dotProduct(direction, q_vector) * inverse;
  if (v < -epsilon || u + v > 1.0f + epsilon) {
    return false;
  }
  const float t = QVector3D::dotProduct(edge2, q_vector) * inverse;
  if (t <= epsilon) {
    return false;
  }
  *distance = t;
  return true;
}

// 2D 分离轴（SAT）判定屏幕空间三角形与轴对齐矩形是否相交，
// 用于框选时排除“组包围盒与选框重叠但三角形实际不在框内”的误选。
bool triangle_intersects_rect(const QPointF triangle[3], const QRectF& rect) {
  const QPointF corners[4] = {rect.topLeft(), rect.topRight(), rect.bottomRight(),
                              rect.bottomLeft()};
  auto separated = [&](const QPointF& axis) {
    if (axis.x() == 0.0 && axis.y() == 0.0) {
      return false;
    }
    double min_triangle = QPointF::dotProduct(triangle[0], axis);
    double max_triangle = min_triangle;
    for (int i = 1; i < 3; ++i) {
      const double value = QPointF::dotProduct(triangle[i], axis);
      min_triangle = std::min(min_triangle, value);
      max_triangle = std::max(max_triangle, value);
    }
    double min_rect = QPointF::dotProduct(corners[0], axis);
    double max_rect = min_rect;
    for (int i = 1; i < 4; ++i) {
      const double value = QPointF::dotProduct(corners[i], axis);
      min_rect = std::min(min_rect, value);
      max_rect = std::max(max_rect, value);
    }
    return max_triangle < min_rect || max_rect < min_triangle;
  };
  if (separated(QPointF(1.0, 0.0)) || separated(QPointF(0.0, 1.0))) {
    return false;
  }
  for (int i = 0; i < 3; ++i) {
    const QPointF edge = triangle[(i + 1) % 3] - triangle[i];
    if (separated(QPointF(-edge.y(), edge.x()))) {
      return false;
    }
  }
  return true;
}

// —— 视角立方体（ViewCube）静态几何与投影 ——
// 面顺序：0=+X(右)，1=-X(左)，2=+Y(后)，3=-Y(前)，4=+Z(上)，5=-Z(下)。
constexpr float kViewCubePixelScale = 23.0f;
constexpr qreal kViewCubeOffset = 80.0;
constexpr qreal kViewCubeAxisLength = 58.0;

struct CubeFaceDef {
  QVector3D normal;
  std::array<int, 4> corners{};
  const char* label = "";
};

struct CubeEdgeDef {
  int face_a = 0;
  int face_b = 0;
  int vertex_a = 0;
  int vertex_b = 0;
};

struct CubeGeometry {
  std::array<QVector3D, 8> vertices{};
  std::array<CubeFaceDef, 6> faces{};
  std::array<CubeEdgeDef, 12> edges{};
};

const CubeGeometry& cube_geometry() {
  static const CubeGeometry geometry = [] {
    CubeGeometry result;
    // 顶点编号按 (x 正?, y 正?, z 正?) 位编码：0=(-,-,-) … 7=(+,+,+)。
    for (int i = 0; i < 8; ++i) {
      result.vertices[static_cast<std::size_t>(i)] =
          QVector3D((i & 1) ? 1.0f : -1.0f, (i & 2) ? 1.0f : -1.0f, (i & 4) ? 1.0f : -1.0f);
    }
    result.faces = {{
        {QVector3D(1, 0, 0), {1, 3, 7, 5}, "右"},
        {QVector3D(-1, 0, 0), {0, 4, 6, 2}, "左"},
        {QVector3D(0, 1, 0), {2, 3, 7, 6}, "后"},
        {QVector3D(0, -1, 0), {0, 1, 5, 4}, "前"},
        {QVector3D(0, 0, 1), {4, 5, 7, 6}, "上"},
        {QVector3D(0, 0, -1), {0, 2, 3, 1}, "下"},
    }};
    int edge_count = 0;
    for (int a = 0; a < 6; ++a) {
      for (int b = a + 1; b < 6; ++b) {
        if (std::abs(QVector3D::dotProduct(result.faces[static_cast<std::size_t>(a)].normal,
                                           result.faces[static_cast<std::size_t>(b)].normal)) >
            0.5f) {
          continue;
        }
        int shared[2] = {-1, -1};
        int count = 0;
        for (int va : result.faces[static_cast<std::size_t>(a)].corners) {
          for (int vb : result.faces[static_cast<std::size_t>(b)].corners) {
            if (va == vb && count < 2) shared[count++] = va;
          }
        }
        if (count == 2 && edge_count < 12) {
          result.edges[static_cast<std::size_t>(edge_count++)] = {a, b, shared[0], shared[1]};
        }
      }
    }
    return result;
  }();
  return geometry;
}

struct ProjectedCube {
  std::array<QPointF, 8> points{};
  std::array<float, 8> depth{};
  std::array<bool, 8> vertex_visible{};
  std::array<bool, 6> face_visible{};
  std::array<float, 6> face_depth{};
  std::array<float, 6> face_facing{};
  std::array<bool, 12> edge_visible{};
};

ProjectedCube project_cube(const QMatrix4x4& view, const QPointF& center, float pixel_scale) {
  const CubeGeometry& cube = cube_geometry();
  ProjectedCube projected;
  for (int i = 0; i < 8; ++i) {
    const QVector3D camera = view.mapVector(cube.vertices[static_cast<std::size_t>(i)]);
    projected.depth[static_cast<std::size_t>(i)] = camera.z();
    projected.points[static_cast<std::size_t>(i)] =
        center + QPointF(camera.x(), -camera.y()) * pixel_scale;
  }
  for (int i = 0; i < 6; ++i) {
    const auto& face = cube.faces[static_cast<std::size_t>(i)];
    const QVector3D normal = view.mapVector(face.normal);
    projected.face_facing[static_cast<std::size_t>(i)] = normal.z();
    projected.face_visible[static_cast<std::size_t>(i)] = normal.z() > 1e-4f;
    float depth = 0.0f;
    for (int vertex : face.corners) {
      depth += projected.depth[static_cast<std::size_t>(vertex)];
    }
    projected.face_depth[static_cast<std::size_t>(i)] = depth * 0.25f;
    if (projected.face_visible[static_cast<std::size_t>(i)]) {
      for (int vertex : face.corners) {
        projected.vertex_visible[static_cast<std::size_t>(vertex)] = true;
      }
    }
  }
  for (int i = 0; i < 12; ++i) {
    const auto& edge = cube.edges[static_cast<std::size_t>(i)];
    projected.edge_visible[static_cast<std::size_t>(i)] =
        projected.face_visible[static_cast<std::size_t>(edge.face_a)] ||
        projected.face_visible[static_cast<std::size_t>(edge.face_b)];
  }
  return projected;
}

double point_segment_distance2(const QPointF& point, const QPointF& a, const QPointF& b) {
  const QPointF ab = b - a;
  const double length2 = QPointF::dotProduct(ab, ab);
  if (length2 <= 1e-12) {
    const QPointF delta = point - a;
    return QPointF::dotProduct(delta, delta);
  }
  const double parameter = std::clamp(QPointF::dotProduct(point - a, ab) / length2, 0.0, 1.0);
  const QPointF delta = point - (a + ab * parameter);
  return QPointF::dotProduct(delta, delta);
}

}  // namespace

Viewport::Viewport(QWidget* parent) : QOpenGLWidget(parent) {
  setMinimumSize(420, 320);
  // 开启鼠标跟踪用于视角立方体悬停高亮；未按键移动时不会改变模型视角。
  setMouseTracking(true);
  setFocusPolicy(Qt::StrongFocus);
  rubber_band_ = new QRubberBand(QRubberBand::Rectangle, this);
  rubber_band_->setStyleSheet("QRubberBand { border: 1px dashed #225a86; background: rgba(34,90,134,38); }");
  rubber_band_->hide();
}

Viewport::~Viewport() {
  makeCurrent();
  delete program_;
  delete surface_vao_;
  delete surface_buffer_;
  delete selection_vao_;
  delete selection_buffer_;
  delete edge_vao_;
  delete edge_buffer_;
  doneCurrent();
}

void Viewport::setHighlights(std::vector<std::vector<meshflow::Vec3>> loops) {
  highlights_ = std::move(loops);
  update();
}

void Viewport::setContent(ViewportContent content, bool fit) {
  highlights_.clear();
  if (content.section && (fit || !content_.section))
    setViewPreset(content.section_axis==0?ViewPreset::Right:content.section_axis==1?ViewPreset::Front:ViewPreset::Top);
  if (!content.section && content_.section) setViewPreset(ViewPreset::Isometric);
  if (content.section && !fit && !content.points.empty())
    target_[content.section_axis]=to_vector(content.points.front())[content.section_axis];
  content_ = std::move(content);
  updateSceneBounds();
  updateGroupBounds();
  bvh_dirty_ = true;
  selected_groups_.clear();
  hidden_groups_.clear();
  if (fit) fitView();
  rebuildSurfaceBuffers();
  rebuildSelectionBuffers();
  update();
}

void Viewport::clearContent() {
  highlights_.clear();
  content_ = ViewportContent{};
  updateSceneBounds();
  group_bounds_.clear();
  group_triangles_.clear();
  bvh_nodes_.clear();
  bvh_triangles_.clear();
  bvh_order_.clear();
  bvh_dirty_ = true;
  selected_groups_.clear();
  hidden_groups_.clear();
  surface_vertices_.clear();
  selection_vertices_.clear();
  edge_vertices_.clear();
  dirty_ = true;
  selection_dirty_ = true;
  update();
}

bool Viewport::isGroupHidden(int group) const {
  return std::binary_search(hidden_groups_.begin(), hidden_groups_.end(), group);
}

void Viewport::setHiddenGroups(const std::vector<int>& groups) {
  highlights_.clear();
  hidden_groups_ = groups;
  std::sort(hidden_groups_.begin(), hidden_groups_.end());
  hidden_groups_.erase(std::unique(hidden_groups_.begin(), hidden_groups_.end()),
                       hidden_groups_.end());
  if (!selected_groups_.empty() &&
      std::any_of(selected_groups_.begin(), selected_groups_.end(),
                  [this](int group) { return isGroupHidden(group); })) {
    selected_groups_.erase(
        std::remove_if(selected_groups_.begin(), selected_groups_.end(),
                       [this](int group) { return isGroupHidden(group); }),
        selected_groups_.end());
  }
  rebuildSurfaceBuffers();
  rebuildSelectionBuffers();
  update();
}

void Viewport::showAllGroups() {
  if (hidden_groups_.empty()) {
    return;
  }
  hidden_groups_.clear();
  rebuildSurfaceBuffers();
  rebuildSelectionBuffers();
  update();
}

void Viewport::setSelectedGroup(int group) {
  const std::vector<int> next = group >= 0 ? std::vector<int>{group} : std::vector<int>{};
  setSelectedGroups(next);
}

void Viewport::setSelectedGroups(const std::vector<int>& groups) {
  // 隐藏分组始终不参与选择，避免属性面板/重命名/隐藏操作作用到不可见面。
  std::vector<int> next;
  next.reserve(groups.size());
  for (int group : groups) {
    if (group < 0 || group >= static_cast<int>(content_.groups.size()) ||
        isGroupHidden(group)) {
      continue;
    }
    next.push_back(group);
  }
  std::sort(next.begin(), next.end());
  next.erase(std::unique(next.begin(), next.end()), next.end());
  if (next == selected_groups_) {
    return;
  }
  selected_groups_ = std::move(next);
  rebuildSelectionBuffers();
  update();
}

void Viewport::setShowEdges(bool visible) {
  show_edges_ = visible;
  update();
}

QVector3D Viewport::eyePosition() const {
  const float cos_pitch = std::cos(pitch_);
  return target_ + distance_ * QVector3D(cos_pitch * std::cos(yaw_),
                                         cos_pitch * std::sin(yaw_),
                                         std::sin(pitch_));
}

QVector3D Viewport::forwardDirection() const {
  const float cos_pitch = std::cos(pitch_);
  return QVector3D(-cos_pitch * std::cos(yaw_), -cos_pitch * std::sin(yaw_),
                   -std::sin(pitch_));
}

QMatrix4x4 Viewport::projectionMatrix() const {
  // CAD 正交投影：平移相机时近远点缩放一致，不会产生透视视差导致的“轻微转动”。
  constexpr float kHalfFovRadians = 21.0f * 3.14159265358979323846f / 180.0f;
  const float aspect = static_cast<float>(width()) / std::max(height(), 1);
  const float half_height = distance_ * std::tan(kHalfFovRadians);
  const float half_width = half_height * aspect;
  // 裁剪范围必须覆盖整个场景相对当前相机目标的深度；否则放大时近裁剪面会切掉前方网格。
  const float covering_radius = scene_radius_ + (target_ - scene_center_).length();
  const float margin = std::max(covering_radius * 0.1f, 1e-4f);
  const float near_plane = distance_ - covering_radius - margin;
  const float far_plane = distance_ + covering_radius + margin;
  QMatrix4x4 projection;
  projection.ortho(-half_width, half_width, -half_height, half_height, near_plane, far_plane);
  return projection;
}

void Viewport::updateSceneBounds() {
  if (content_.points.empty()) {
    scene_center_ = {0, 0, 0};
    scene_radius_ = 1.0f;
    return;
  }
  QVector3D lower = to_vector(content_.points.front());
  QVector3D upper = lower;
  for (const auto& point : content_.points) {
    const QVector3D current = to_vector(point);
    for (int axis = 0; axis < 3; ++axis) {
      lower[axis] = std::min(lower[axis], current[axis]);
      upper[axis] = std::max(upper[axis], current[axis]);
    }
  }
  scene_center_ = (lower + upper) * 0.5f;
  scene_radius_ = std::max((upper - lower).length() * 0.5f, 1e-6f);
}

QMatrix4x4 Viewport::viewMatrix() const {
  QMatrix4x4 view;
  view.lookAt(eyePosition(), target_, up_);
  return view;
}

void Viewport::setViewPreset(ViewPreset preset) {
  constexpr float kPi = 3.14159265358979323846f;
  switch (preset) {
    case ViewPreset::Front:
      yaw_ = -kPi / 2.0f;
      pitch_ = 0.0f;
      up_ = QVector3D(0, 0, 1);
      break;
    case ViewPreset::Back:
      yaw_ = kPi / 2.0f;
      pitch_ = 0.0f;
      up_ = QVector3D(0, 0, 1);
      break;
    case ViewPreset::Left:
      yaw_ = kPi;
      pitch_ = 0.0f;
      up_ = QVector3D(0, 0, 1);
      break;
    case ViewPreset::Right:
      yaw_ = 0.0f;
      pitch_ = 0.0f;
      up_ = QVector3D(0, 0, 1);
      break;
    case ViewPreset::Top:
      // 与从接近俯视时使用 up=(0,0,1) 的轨道姿态对齐（屏幕右为 +X、上为 +Y），
      // 第一次左键拖动不会发生 90° 滚转跳变。
      yaw_ = -kPi / 2.0f;
      pitch_ = kPi / 2.0f;
      up_ = QVector3D(0, 1, 0);
      break;
    case ViewPreset::Bottom:
      // 从下往上看：屏幕右为 +X、上为 -Y，保证左右方向不镜像翻转。
      yaw_ = -kPi / 2.0f;
      pitch_ = -kPi / 2.0f;
      up_ = QVector3D(0, -1, 0);
      break;
    case ViewPreset::Isometric:
      yaw_ = 0.78f;
      pitch_ = 0.42f;
      up_ = QVector3D(0, 0, 1);
      break;
  }
  cube_hover_ = {};
  update();
}

void Viewport::setViewDirection(const QVector3D& direction, const QVector3D& up_hint) {
  if (direction.lengthSquared() < 1e-12f) {
    return;
  }
  const QVector3D dir = direction.normalized();
  // 与 eyePosition()/forwardDirection() 的球坐标参数化保持严格一致。
  yaw_ = std::atan2(dir.y(), dir.x());
  pitch_ = std::asin(std::clamp(dir.z(), -1.0f, 1.0f));
  // 将上方向提示投影到垂直于观察方向的平面，避免 lookAt 退化。
  QVector3D up = up_hint - dir * QVector3D::dotProduct(up_hint, dir);
  if (up.lengthSquared() < 1e-8f) {
    const QVector3D fallback =
        std::abs(dir.z()) > 0.9f ? QVector3D(0, 1, 0) : QVector3D(0, 0, 1);
    up = fallback - dir * QVector3D::dotProduct(fallback, dir);
  }
  up_ = up.normalized();
  cube_hover_ = {};
  update();
}

void Viewport::snapViewDirection(const QVector3D& target_direction) {
  if (target_direction.lengthSquared() < 1e-12f) {
    return;
  }
  const QVector3D target = target_direction.normalized();
  const QVector3D current = viewDirection().normalized();
  // 取当前真实屏幕“上”方向（投影到垂直于视线的平面），后续只做最短弧旋转，
  // 保留用户已有滚转；避免轻微偏离时用固定预设把整幅画面大幅翻转。
  QVector3D current_up = up_ - current * QVector3D::dotProduct(up_, current);
  if (current_up.lengthSquared() < 1e-8f) {
    const QVector3D fallback =
        std::abs(current.z()) > 0.9f ? QVector3D(0, 1, 0) : QVector3D(0, 0, 1);
    current_up = fallback - current * QVector3D::dotProduct(fallback, current);
  }
  current_up.normalize();
  const float cosine = std::clamp(QVector3D::dotProduct(current, target), -1.0f, 1.0f);
  const QVector3D axis = QVector3D::crossProduct(current, target);
  QVector3D target_up = current_up;
  if (axis.lengthSquared() > 1e-10f) {
    // 最短弧旋转：轴为 current×target，角度为两者夹角；对 up 施加同一旋转。
    constexpr float kPi = 3.14159265358979323846f;
    const float angle = std::acos(cosine);
    QMatrix4x4 rotation;
    rotation.rotate(angle * 180.0f / kPi, axis.normalized());
    target_up = rotation.mapVector(current_up);
  }
  // axis≈0 且反向（180°）时绕当前屏幕 up 翻转，画面保持正立不滚转。
  setViewDirection(target, target_up);
  cube_hover_ = {};
  update();
}

void Viewport::setViewCubeVisible(bool visible) {
  view_cube_visible_ = visible;
  cube_hover_ = {};
  cube_press_ = {};
  if (!visible) unsetCursor();
  update();
}

QPointF Viewport::viewCubeCenter() const {
  return QPointF(width() - kViewCubeOffset, height() - kViewCubeOffset);
}

QPointF Viewport::viewCubeAnchor(ViewCubePart part, int index) const {
  if (width() <= 0 || height() <= 0) {
    return {};
  }
  const CubeGeometry& cube = cube_geometry();
  const ProjectedCube projected =
      project_cube(viewMatrix(), viewCubeCenter(), kViewCubePixelScale);
  if (part == ViewCubePart::Face && index >= 0 && index < 6) {
    QPointF sum;
    for (int vertex : cube.faces[static_cast<std::size_t>(index)].corners) {
      sum += projected.points[static_cast<std::size_t>(vertex)];
    }
    return sum / 4.0;
  }
  if (part == ViewCubePart::Edge && index >= 0 && index < 12) {
    const auto& edge = cube.edges[static_cast<std::size_t>(index)];
    return (projected.points[static_cast<std::size_t>(edge.vertex_a)] +
            projected.points[static_cast<std::size_t>(edge.vertex_b)]) *
           0.5;
  }
  if (part == ViewCubePart::Corner && index >= 0 && index < 8) {
    return projected.points[static_cast<std::size_t>(index)];
  }
  return {};
}

Viewport::ViewCubeHit Viewport::viewCubeHitTest(const QPoint& position) const {
  if (!view_cube_visible_ || width() < 150 || height() < 150) {
    return {};
  }
  const CubeGeometry& cube = cube_geometry();
  const ProjectedCube projected =
      project_cube(viewMatrix(), viewCubeCenter(), kViewCubePixelScale);
  const QPointF cursor(position);

  // 1) 角点优先（热点半径 8px）；正视时前后顶点投影重合，取离相机更近者。
  int corner = -1;
  double best_corner_distance2 = 8.0 * 8.0 + 1e-9;
  float best_corner_depth = -1e9f;
  for (int i = 0; i < 8; ++i) {
    if (!projected.vertex_visible[static_cast<std::size_t>(i)]) continue;
    const QPointF delta = projected.points[static_cast<std::size_t>(i)] - cursor;
    const double distance2 = QPointF::dotProduct(delta, delta);
    if (distance2 > best_corner_distance2) continue;
    const float depth = projected.depth[static_cast<std::size_t>(i)];
    if (distance2 < best_corner_distance2 - 1e-6 ||
        (std::abs(distance2 - best_corner_distance2) <= 1e-6 && depth > best_corner_depth)) {
      best_corner_distance2 = distance2;
      best_corner_depth = depth;
      corner = i;
    }
  }
  if (corner >= 0) {
    return {ViewCubePart::Corner, corner};
  }

  // 2) 棱边：只检测可见棱，阈值 5.5px。
  int edge_hit = -1;
  double best_edge_distance2 = 5.5 * 5.5 + 1e-9;
  float best_edge_depth = -1e9f;
  for (int i = 0; i < 12; ++i) {
    if (!projected.edge_visible[static_cast<std::size_t>(i)]) continue;
    const auto& edge = cube.edges[static_cast<std::size_t>(i)];
    const QPointF a = projected.points[static_cast<std::size_t>(edge.vertex_a)];
    const QPointF b = projected.points[static_cast<std::size_t>(edge.vertex_b)];
    const double distance2 = point_segment_distance2(cursor, a, b);
    if (distance2 > best_edge_distance2) continue;
    const float depth = (projected.depth[static_cast<std::size_t>(edge.vertex_a)] +
                         projected.depth[static_cast<std::size_t>(edge.vertex_b)]) *
                        0.5f;
    if (distance2 < best_edge_distance2 - 1e-6 ||
        (std::abs(distance2 - best_edge_distance2) <= 1e-6 && depth > best_edge_depth)) {
      best_edge_distance2 = distance2;
      best_edge_depth = depth;
      edge_hit = i;
    }
  }
  if (edge_hit >= 0) {
    return {ViewCubePart::Edge, edge_hit};
  }

  // 3) 面：只选正对相机的可见面，重叠时取离相机更近的面。
  int face_hit = -1;
  float best_face_depth = -1e9f;
  for (int i = 0; i < 6; ++i) {
    if (!projected.face_visible[static_cast<std::size_t>(i)]) continue;
    QPolygonF polygon;
    for (int vertex : cube.faces[static_cast<std::size_t>(i)].corners) {
      polygon << projected.points[static_cast<std::size_t>(vertex)];
    }
    if (!polygon.containsPoint(cursor, Qt::OddEvenFill)) continue;
    const float depth = projected.face_depth[static_cast<std::size_t>(i)];
    if (face_hit < 0 || depth > best_face_depth) {
      face_hit = i;
      best_face_depth = depth;
    }
  }
  if (face_hit >= 0) {
    return {ViewCubePart::Face, face_hit};
  }
  return {};
}

void Viewport::applyViewCubeHit(const ViewCubeHit& hit) {
  const CubeGeometry& cube = cube_geometry();
  // 所有面/棱/角点点击统一使用最短弧旋转回正，避免固定视角预设造成大幅跳转。
  if (hit.part == ViewCubePart::Face && hit.index >= 0 && hit.index < 6) {
    snapViewDirection(cube.faces[static_cast<std::size_t>(hit.index)].normal);
    return;
  }
  if (hit.part == ViewCubePart::Edge && hit.index >= 0 && hit.index < 12) {
    const auto& edge = cube.edges[static_cast<std::size_t>(hit.index)];
    QVector3D direction = cube.faces[static_cast<std::size_t>(edge.face_a)].normal +
                          cube.faces[static_cast<std::size_t>(edge.face_b)].normal;
    if (direction.lengthSquared() < 1e-8f) return;
    snapViewDirection(direction.normalized());
    return;
  }
  if (hit.part == ViewCubePart::Corner && hit.index >= 0 && hit.index < 8) {
    QVector3D direction = cube.vertices[static_cast<std::size_t>(hit.index)];
    if (direction.lengthSquared() < 1e-8f) return;
    snapViewDirection(direction.normalized());
  }
}

QVector3D Viewport::groupColor(int group, bool selected) const {
  if (selected) {
    return {1.0f, 0.55f, 0.12f};
  }
  static const std::array<QVector3D, 12> palette = {
      QVector3D(0.30f, 0.55f, 0.82f), QVector3D(0.36f, 0.68f, 0.48f),
      QVector3D(0.78f, 0.45f, 0.38f), QVector3D(0.58f, 0.47f, 0.75f),
      QVector3D(0.72f, 0.66f, 0.34f), QVector3D(0.34f, 0.70f, 0.72f),
      QVector3D(0.66f, 0.42f, 0.58f), QVector3D(0.50f, 0.60f, 0.36f),
      QVector3D(0.45f, 0.52f, 0.80f), QVector3D(0.76f, 0.56f, 0.30f),
      QVector3D(0.40f, 0.64f, 0.58f), QVector3D(0.62f, 0.44f, 0.44f)};
  if (group < 0) {
    return {0.62f, 0.66f, 0.72f};
  }
  return palette[static_cast<std::size_t>(group) % palette.size()];
}

void Viewport::fitView(bool align_patch) {
  if (content_.points.empty()) {
    target_ = {0, 0, 0};
    distance_ = 10.0f;
    return;
  }
  // Hidden patches must not determine the zoom level of an isolated wall.
  QVector3D lower,upper,normal;
  bool empty=true;
  auto include=[&](const QVector3D& current) {
    if (empty) {lower=upper=current;empty=false;}
    for (int k=0;k<3;++k) {
      lower[k]=std::min(lower[k],current[k]);
      upper[k]=std::max(upper[k],current[k]);
    }
  };
  if (hidden_groups_.empty() && !align_patch) {
    for (const auto& point:content_.points) include(to_vector(point));
  } else {
    for (const auto& t:content_.triangles) if (!isGroupHidden(t.group)) {
      const auto a=to_vector(content_.points[t.nodes[0]]), b=to_vector(content_.points[t.nodes[1]]),
                 c=to_vector(content_.points[t.nodes[2]]);
      include(a);include(b);include(c);
      normal+=QVector3D::crossProduct(b-a,c-a);
    }
    if (empty) return;
    if (align_patch && normal.lengthSquared()>1.e-24f) {
      const float horizontal=std::hypot(normal.x(),normal.y());
      if (horizontal<1.e-6f) {
        const float kPi=3.14159265358979323846f;
        yaw_=normal.z()>=0.0f?-kPi/2.0f:kPi/2.0f;
        pitch_=normal.z()>=0.0f?kPi/2.0f:-kPi/2.0f;
        up_=QVector3D(0,1,0);
      } else {
        yaw_=std::atan2(normal.y(),normal.x());
        pitch_=std::atan2(normal.z(),horizontal);
        up_=QVector3D(0,0,1);
      }
    }
  }
  target_ = (lower + upper) * 0.5f;
  const float diagonal = (upper - lower).length();
  distance_ = std::max(diagonal * (content_.show_materials ? 1.23f : 1.58f), 1e-4f);
  if (content_.section) {
    const float aspect=static_cast<float>(width())/std::max(height(),1);
    const auto span=upper-lower;
    const float h=content_.section_axis==2?span.y():span.z();
    const float w=content_.section_axis==0?span.y():span.x();
    distance_=std::max(1.0e-4f,1.43f*std::max(h,w/aspect));
  }
}

void Viewport::updateGroupBounds() {
  group_bounds_.assign(content_.groups.size(), GroupBounds{});
  group_triangles_.assign(content_.groups.size(), {});
  for (std::size_t index = 0; index < content_.triangles.size(); ++index) {
    const auto& triangle = content_.triangles[index];
    if (triangle.group < 0 || triangle.group >= static_cast<int>(group_bounds_.size())) {
      continue;
    }
    group_triangles_[static_cast<std::size_t>(triangle.group)].push_back(static_cast<int>(index));
    auto& bounds = group_bounds_[static_cast<std::size_t>(triangle.group)];
    for (int corner = 0; corner < 3; ++corner) {
      const auto index = static_cast<std::size_t>(triangle.nodes[corner]);
      if (index >= content_.points.size()) continue;
      const float x = static_cast<float>(content_.points[index].x);
      const float y = static_cast<float>(content_.points[index].y);
      const float z = static_cast<float>(content_.points[index].z);
      const float values[3] = {x, y, z};
      if (!bounds.valid) {
        bounds.valid = true;
        for (int k = 0; k < 3; ++k) bounds.min[k] = bounds.max[k] = values[k];
      } else {
        for (int k = 0; k < 3; ++k) {
          bounds.min[k] = std::min(bounds.min[k], values[k]);
          bounds.max[k] = std::max(bounds.max[k], values[k]);
        }
      }
    }
  }
}

void Viewport::rebuildSurfaceBuffers() {
  surface_vertices_.clear();
  edge_vertices_.clear();

  for (const ViewportContent::Triangle& triangle : content_.triangles) {
    if (isGroupHidden(triangle.group)) {
      continue;
    }
    const QVector3D a = to_vector(content_.points[static_cast<std::size_t>(triangle.nodes[0])]);
    const QVector3D b = to_vector(content_.points[static_cast<std::size_t>(triangle.nodes[1])]);
    const QVector3D c = to_vector(content_.points[static_cast<std::size_t>(triangle.nodes[2])]);
    QVector3D normal;
    const QVector3D face_normal = to_vector(triangle.normal);
    if (face_normal.lengthSquared() > 0.0f) {
      normal = face_normal * (1.f / std::sqrt(face_normal.lengthSquared()));
    } else {
      normal = QVector3D::crossProduct(b - a, c - a);
      if (normal.lengthSquared() > 0.0f) {
        // Small faces use metre coordinates; Qt may treat a tiny normal as zero.
        normal *= 1.f / std::sqrt(normal.lengthSquared());
      }
    }
    QVector3D color = groupColor(triangle.group, false);
    if (triangle.material!=ViewportContent::Patch) {
      const float level=static_cast<float>(triangle.entity%5)*.018f;
      color=triangle.material==ViewportContent::Transition ? QVector3D(.73f,.39f,.89f)
            : triangle.material==ViewportContent::Prism ? QVector3D(1.f,.66f+level,.26f)
                                                    : QVector3D(.49f+level,.78f+level,.94f);
    }
    if (content_.section) normal={}; // flat colors for a 2-D section
    MeshVertex vertices[3];
    const QVector3D positions[3] = {a, b, c};
    for (int index = 0; index < 3; ++index) {
      vertices[index].position = {positions[index].x(), positions[index].y(),
                                  positions[index].z()};
      vertices[index].normal = {normal.x(), normal.y(), normal.z()};
      vertices[index].color = {color.x(), color.y(), color.z()};
      surface_vertices_.push_back(vertices[index]);
    }
  }

  for (std::size_t loop_index = 0; loop_index < content_.boundary_loops.size(); ++loop_index) {
    const std::vector<int>& loop = content_.boundary_loops[loop_index];
    const int loop_group =
        loop_index < content_.boundary_groups.size()
            ? content_.boundary_groups[loop_index]
            : -1;
    if (loop_group >= 0 && isGroupHidden(loop_group)) {
      continue;
    }
    if (loop.size() < 2) {
      continue;
    }
    const QVector3D edge_color{0.075f, 0.13f, 0.19f};
    for (std::size_t index = 0; index < loop.size(); ++index) {
      const int first = loop[index];
      const int second = loop[(index + 1) % loop.size()];
      const QVector3D a = to_vector(content_.points[static_cast<std::size_t>(first)]);
      const QVector3D b = to_vector(content_.points[static_cast<std::size_t>(second)]);
      MeshVertex va{};
      MeshVertex vb{};
      va.position = {a.x(), a.y(), a.z()};
      vb.position = {b.x(), b.y(), b.z()};
      va.color = {edge_color.x(), edge_color.y(), edge_color.z()};
      vb.color = va.color;
      edge_vertices_.push_back(va);
      edge_vertices_.push_back(vb);
    }
  }
  dirty_ = true;
}

void Viewport::rebuildSelectionBuffers() {
  selection_vertices_.clear();
  if (!selected_groups_.empty()) {
    // 选面高亮只遍历所选分组自己的三角形，不再扫描全模型的百万级三角片。
    std::size_t triangle_count = 0;
    for (int group : selected_groups_) {
      if (group >= 0 && group < static_cast<int>(group_triangles_.size()) &&
          !isGroupHidden(group)) {
        triangle_count += group_triangles_[static_cast<std::size_t>(group)].size();
      }
    }
    selection_vertices_.reserve(triangle_count * 3);
    const QVector3D highlight = groupColor(0, true) * 1.08f;
    const QVector3D color{std::min(highlight.x(), 1.0f), std::min(highlight.y(), 1.0f),
                          std::min(highlight.z(), 1.0f)};
    auto append_group = [&](int group) {
      for (int index : group_triangles_[static_cast<std::size_t>(group)]) {
        const ViewportContent::Triangle& triangle =
            content_.triangles[static_cast<std::size_t>(index)];
        const QVector3D a = to_vector(content_.points[static_cast<std::size_t>(triangle.nodes[0])]);
        const QVector3D b = to_vector(content_.points[static_cast<std::size_t>(triangle.nodes[1])]);
        const QVector3D c = to_vector(content_.points[static_cast<std::size_t>(triangle.nodes[2])]);
        QVector3D normal;
        const QVector3D face_normal = to_vector(triangle.normal);
        if (face_normal.lengthSquared() > 0.0f) {
          normal = face_normal * (1.f / std::sqrt(face_normal.lengthSquared()));
        } else {
          normal = QVector3D::crossProduct(b - a, c - a);
          if (normal.lengthSquared() > 0.0f) normal *= 1.f / std::sqrt(normal.lengthSquared());
        }
        const QVector3D positions[3] = {a, b, c};
        for (int corner = 0; corner < 3; ++corner) {
          MeshVertex vertex{};
          vertex.position = {positions[corner].x(), positions[corner].y(), positions[corner].z()};
          vertex.normal = {normal.x(), normal.y(), normal.z()};
          vertex.color = {color.x(), color.y(), color.z()};
          selection_vertices_.push_back(vertex);
        }
      }
    };
    for (int group : selected_groups_) {
      if (group >= 0 && group < static_cast<int>(group_triangles_.size()) &&
          !isGroupHidden(group)) {
        append_group(group);
      }
    }
  }
  selection_dirty_ = true;
}

void Viewport::ensureBvh() const {
  if (!bvh_dirty_) return;
  bvh_dirty_ = false;
  const int count = static_cast<int>(content_.triangles.size());
  bvh_nodes_.clear();
  bvh_triangles_.clear();
  bvh_order_.clear();
  if (count == 0) return;
  bvh_triangles_.resize(static_cast<std::size_t>(count));
  bvh_order_.resize(static_cast<std::size_t>(count));
  for (int index = 0; index < count; ++index) {
    const auto& triangle = content_.triangles[static_cast<std::size_t>(index)];
    const QVector3D a = to_vector(content_.points[static_cast<std::size_t>(triangle.nodes[0])]);
    const QVector3D b = to_vector(content_.points[static_cast<std::size_t>(triangle.nodes[1])]);
    const QVector3D c = to_vector(content_.points[static_cast<std::size_t>(triangle.nodes[2])]);
    auto& bounds = bvh_triangles_[static_cast<std::size_t>(index)];
    bounds.min[0] = std::min({a.x(), b.x(), c.x()});
    bounds.min[1] = std::min({a.y(), b.y(), c.y()});
    bounds.min[2] = std::min({a.z(), b.z(), c.z()});
    bounds.max[0] = std::max({a.x(), b.x(), c.x()});
    bounds.max[1] = std::max({a.y(), b.y(), c.y()});
    bounds.max[2] = std::max({a.z(), b.z(), c.z()});
    for (int k = 0; k < 3; ++k) bounds.center[k] = 0.5f * (bounds.min[k] + bounds.max[k]);
    bvh_order_[static_cast<std::size_t>(index)] = index;
  }
  bvh_nodes_.reserve(static_cast<std::size_t>(count) * 2);
  struct Build {
    const Viewport* self;
    int operator()(int start, int count) const {
      const int node_index = static_cast<int>(self->bvh_nodes_.size());
      self->bvh_nodes_.push_back(BvhNode{});
      BvhNode node;
      for (int k = 0; k < 3; ++k) {
        node.min[k] = std::numeric_limits<float>::max();
        node.max[k] = -std::numeric_limits<float>::max();
      }
      for (int i = 0; i < count; ++i) {
        const auto& bounds =
            self->bvh_triangles_[static_cast<std::size_t>(self->bvh_order_[static_cast<std::size_t>(start + i)])];
        for (int k = 0; k < 3; ++k) {
          node.min[k] = std::min(node.min[k], bounds.min[k]);
          node.max[k] = std::max(node.max[k], bounds.max[k]);
        }
      }
      node.start = start;
      node.count = count;
      if (count > 8) {
        int axis = 0;
        for (int k = 1; k < 3; ++k) {
          if (node.max[k] - node.min[k] > node.max[axis] - node.min[axis]) axis = k;
        }
        const int middle = start + count / 2;
        const auto& triangles = self->bvh_triangles_;
        std::nth_element(self->bvh_order_.begin() + start, self->bvh_order_.begin() + middle,
                         self->bvh_order_.begin() + start + count,
                         [&](int lhs, int rhs) {
                           return triangles[static_cast<std::size_t>(lhs)].center[axis] <
                                  triangles[static_cast<std::size_t>(rhs)].center[axis];
                         });
        const int left = (*this)(start, count / 2);
        const int right = (*this)(middle, count - count / 2);
        node.left = left;
        node.right = right;
        node.count = 0;
      }
      self->bvh_nodes_[static_cast<std::size_t>(node_index)] = node;
      return node_index;
    }
  };
  Build{this}(0, count);
}

void Viewport::initializeGL() {
  initializeOpenGLFunctions();
  glClearColor(0.93f, 0.94f, 0.96f, 1.0f);
  glEnable(GL_DEPTH_TEST);
  glDisable(GL_CULL_FACE);

  program_ = new QOpenGLShaderProgram(this);
  if (!program_->addShaderFromSourceCode(QOpenGLShader::Vertex, kVertexShader) ||
      !program_->addShaderFromSourceCode(QOpenGLShader::Fragment, kFragmentShader)) {
    qWarning() << "shader compile failed:" << program_->log();
  }
  program_->bindAttributeLocation("aPos", 0);
  program_->bindAttributeLocation("aNormal", 1);
  program_->bindAttributeLocation("aColor", 2);
  if (!program_->link()) {
    qWarning() << "shader link failed:" << program_->log();
  }

  surface_vao_ = new QOpenGLVertexArrayObject(this);
  surface_vao_->create();
  surface_buffer_ = new QOpenGLBuffer(QOpenGLBuffer::VertexBuffer);
  surface_buffer_->create();

  selection_vao_ = new QOpenGLVertexArrayObject(this);
  selection_vao_->create();
  selection_buffer_ = new QOpenGLBuffer(QOpenGLBuffer::VertexBuffer);
  selection_buffer_->create();

  edge_vao_ = new QOpenGLVertexArrayObject(this);
  edge_vao_->create();
  edge_buffer_ = new QOpenGLBuffer(QOpenGLBuffer::VertexBuffer);
  edge_buffer_->create();
}

void Viewport::uploadBuffers() {
  if (!dirty_ && !selection_dirty_) {
    return;
  }
  if (dirty_) {
    dirty_ = false;
    surface_vertex_count_ = static_cast<int>(surface_vertices_.size());
    surface_vao_->bind();
    surface_buffer_->bind();
    surface_buffer_->allocate(surface_vertices_.data(),
                              static_cast<int>(surface_vertices_.size() * sizeof(MeshVertex)));
    glEnableVertexAttribArray(0);
    glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, sizeof(MeshVertex),
                          reinterpret_cast<void*>(offsetof(MeshVertex, position)));
    glEnableVertexAttribArray(1);
    glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, sizeof(MeshVertex),
                          reinterpret_cast<void*>(offsetof(MeshVertex, normal)));
    glEnableVertexAttribArray(2);
    glVertexAttribPointer(2, 3, GL_FLOAT, GL_FALSE, sizeof(MeshVertex),
                          reinterpret_cast<void*>(offsetof(MeshVertex, color)));
    surface_vao_->release();
  }
  if (selection_dirty_) {
    selection_dirty_ = false;
    selection_vertex_count_ = static_cast<int>(selection_vertices_.size());
    selection_vao_->bind();
    selection_buffer_->bind();
    selection_buffer_->allocate(selection_vertices_.data(),
                                static_cast<int>(selection_vertices_.size() * sizeof(MeshVertex)));
    glEnableVertexAttribArray(0);
    glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, sizeof(MeshVertex),
                          reinterpret_cast<void*>(offsetof(MeshVertex, position)));
    glEnableVertexAttribArray(1);
    glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, sizeof(MeshVertex),
                          reinterpret_cast<void*>(offsetof(MeshVertex, normal)));
    glEnableVertexAttribArray(2);
    glVertexAttribPointer(2, 3, GL_FLOAT, GL_FALSE, sizeof(MeshVertex),
                          reinterpret_cast<void*>(offsetof(MeshVertex, color)));
    selection_vao_->release();
  }

  edge_vertex_count_ = static_cast<int>(edge_vertices_.size());
  edge_vao_->bind();
  edge_buffer_->bind();
  edge_buffer_->allocate(edge_vertices_.data(),
                         static_cast<int>(edge_vertices_.size() * sizeof(MeshVertex)));
  glEnableVertexAttribArray(0);
  glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, sizeof(MeshVertex),
                        reinterpret_cast<void*>(offsetof(MeshVertex, position)));
  glEnableVertexAttribArray(1);
  glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, sizeof(MeshVertex),
                        reinterpret_cast<void*>(offsetof(MeshVertex, normal)));
  glEnableVertexAttribArray(2);
  glVertexAttribPointer(2, 3, GL_FLOAT, GL_FALSE, sizeof(MeshVertex),
                        reinterpret_cast<void*>(offsetof(MeshVertex, color)));
  edge_vao_->release();
}

void Viewport::resizeGL(int width, int height) {
  glViewport(0, 0, width, height);
}

void Viewport::paintGL() {
  if (!program_ || !program_->isLinked()) return;
  QPainter painter(this);
  QLinearGradient gradient(0, 0, 0, height());
  gradient.setColorAt(0, QColor("#c6d1e2"));
  gradient.setColorAt(1, QColor("#fcfdff"));
  painter.fillRect(rect(), gradient);
  painter.beginNativePainting();
  glEnable(GL_DEPTH_TEST);
  glDepthMask(GL_TRUE);
  glClear(GL_DEPTH_BUFFER_BIT);
  uploadBuffers();

  const QMatrix4x4 projection = projectionMatrix();
  const QMatrix4x4 mvp = projection * viewMatrix();

  program_->bind();
  program_->setUniformValue("uMVP", mvp);

  if (surface_vertex_count_ > 0) {
    glEnable(GL_POLYGON_OFFSET_FILL);
    glPolygonOffset(1.0f, 1.0f);
    surface_vao_->bind();
    glDrawArrays(GL_TRIANGLES, 0, surface_vertex_count_);
    surface_vao_->release();
    glDisable(GL_POLYGON_OFFSET_FILL);
  }
  if (selection_vertex_count_ > 0) {
    glEnable(GL_POLYGON_OFFSET_FILL);
    glPolygonOffset(-1.0f, -1.0f);
    selection_vao_->bind();
    glDrawArrays(GL_TRIANGLES, 0, selection_vertex_count_);
    selection_vao_->release();
    glDisable(GL_POLYGON_OFFSET_FILL);
  }
  if (show_edges_ && edge_vertex_count_ > 0) {
    glLineWidth(1.0f);
    edge_vao_->bind();
    glDrawArrays(GL_LINES, 0, edge_vertex_count_);
    edge_vao_->release();
  }
  program_->release();
  glDisable(GL_DEPTH_TEST);
  painter.endNativePainting();
  painter.setRenderHint(QPainter::Antialiasing);
  if (content_.show_materials) {
    painter.save();
    auto font=painter.font(); font.setPixelSize(13); painter.setFont(font);
    painter.setPen(QColor("#abbccd")); painter.setBrush(QColor(255,255,255,235));
    const int rows=content_.show_transitions?3:2;
    painter.drawRoundedRect(QRectF(14,14,119,14+24*rows),4,4);
    for (int i=0; i<rows; ++i) {
      const int y=24+24*i;
      painter.setPen(QColor("#44566b")); painter.setBrush(QColor(i==2?"#ba63e3":i?"#ffb345":"#8bceef"));
      painter.drawRect(26,y,14,14); painter.setPen(QColor("#183550"));
      painter.drawText(49,y+12,i==2?"阶梯过渡":i?"边界层":"核心网格");
    }
    painter.restore();
  }
  // Draw quality picks after the depth-tested mesh, including buried faces.
  if (!highlights_.empty()) {
    // Rasterize the small diagnostic overlay independently of GL stencil support.
    QImage overlay(size()*devicePixelRatioF(), QImage::Format_ARGB32_Premultiplied);
    overlay.setDevicePixelRatio(devicePixelRatioF());
    overlay.fill(Qt::transparent);
    QPainter marks(&overlay);
    marks.setRenderHint(QPainter::Antialiasing);
    for (const auto& loop : highlights_) {
      QPolygonF polygon;
      for (const auto& p : loop) {
        const auto clip = mvp * QVector4D(to_vector(p),1);
        if (clip.w() <= 0) { polygon.clear(); break; }
        polygon << QPointF(width() * .5 * (1+clip.x()/clip.w()),
                           height() * .5 * (1-clip.y()/clip.w()));
      }
      if (polygon.size()<2) continue;
      if (polygon.size()==2) {
        // 两点的开放折线用于高亮表面诊断问题边（自由边/多重边）。
        marks.setBrush(Qt::NoBrush);
        marks.setPen(QPen(QColor(255,255,255,210),4));
        marks.drawLine(polygon[0], polygon[1]);
        marks.setPen(QPen(QColor("#dd3014"),2));
        marks.drawLine(polygon[0], polygon[1]);
        continue;
      }
      marks.setBrush(Qt::NoBrush);
      marks.setPen(QPen(QColor(255,255,255,210),4));
      marks.drawPolygon(polygon);
      marks.setBrush(QColor(255,102,0,85));
      marks.setPen(QPen(QColor("#dd3014"),2));
      marks.drawPolygon(polygon);
    }
    marks.end();
    painter.drawImage(QPoint(0,0),overlay);
  }
  if (content_.triangles.empty()) {
    painter.setPen(QColor("#526982"));
    auto font = painter.font(); font.setPixelSize(16); painter.setFont(font);
    painter.drawText(rect(), Qt::AlignCenter, "从左侧工作流程导入几何，或打开已有网格");
  }
  // 右下角视角立方体（面/棱/角点可点击快速切换视角）。
  paintViewCube(painter);
}

void Viewport::paintViewCube(QPainter& painter) const {
  if (!view_cube_visible_ || width() < 160 || height() < 160) {
    return;
  }
  const CubeGeometry& cube = cube_geometry();
  const QPointF center = viewCubeCenter();
  const QMatrix4x4 view = viewMatrix();
  const ProjectedCube projected = project_cube(view, center, kViewCubePixelScale);
  painter.save();
  painter.setRenderHint(QPainter::Antialiasing);

  // 坐标轴（参考 Ansys Orientation Gadget：X 红 / Y 绿 / Z 蓝，带箭头与字母）。
  struct AxisStyle {
    QVector3D direction;
    QColor color;
    const char* label;
  };
  const std::array<AxisStyle, 3> axes = {{
      {QVector3D(1, 0, 0), QColor("#d6362b"), "X"},
      {QVector3D(0, 1, 0), QColor("#1b9a55"), "Y"},
      {QVector3D(0, 0, 1), QColor("#2a63d4"), "Z"}}};
  struct AxisLabel {
    QPointF position;
    QColor color;
    QString text;
  };
  std::vector<AxisLabel> axis_labels;
  std::vector<QColor> center_axis_dots;
  for (const AxisStyle& axis : axes) {
    const QVector3D camera = view.mapVector(axis.direction);
    const QPointF screen_direction(camera.x(), -camera.y());
    const double projected_length =
        std::sqrt(QPointF::dotProduct(screen_direction, screen_direction));
    QColor color = axis.color;
    if (camera.z() < -0.05f) color.setAlpha(170);
    if (projected_length * kViewCubeAxisLength < 6.0) {
      center_axis_dots.push_back(color);
      axis_labels.push_back({center + QPointF(12.0, -10.0), color,
                             QString::fromUtf8(axis.label)});
      continue;
    }
    const QPointF tip = center + screen_direction * kViewCubeAxisLength;
    const QPointF unit = screen_direction / projected_length;
    const QPointF normal(-unit.y(), unit.x());
    // 轴线从中心伸出，稍后绘制的立方体会遮住内部段，形成从面穿出的 3D 效果。
    painter.setPen(QPen(color, 2.4, Qt::SolidLine, Qt::RoundCap));
    painter.drawLine(center, tip);
    const QPointF back = tip - unit * 7.5;
    painter.setPen(Qt::NoPen);
    painter.setBrush(color);
    painter.drawPolygon(QPolygonF{tip, back + normal * 3.5, back - normal * 3.5});
    axis_labels.push_back({tip + unit * 9.0 + QPointF(-5.0, 5.0), color,
                           QString::fromUtf8(axis.label)});
  }

  // 可见面与渐变光照（无独立底框，轻投影让方块直接悬浮在视口上）。
  std::vector<int> visible_faces;
  for (int i = 0; i < 6; ++i) {
    if (projected.face_visible[static_cast<std::size_t>(i)]) visible_faces.push_back(i);
  }
  std::sort(visible_faces.begin(), visible_faces.end(), [&](int left, int right) {
    return projected.face_depth[static_cast<std::size_t>(left)] <
           projected.face_depth[static_cast<std::size_t>(right)];
  });
  auto face_gradient = [](int index, bool hovered) {
    if (hovered) return std::pair<QColor, QColor>(QColor("#fff2dd"), QColor("#ffc978"));
    switch (index) {
      case 4: return std::pair<QColor, QColor>(QColor("#ffffff"), QColor("#e8f0f8"));  // +Z 上
      case 5: return std::pair<QColor, QColor>(QColor("#e8eef5"), QColor("#cfd9e4"));  // -Z 下
      case 0: return std::pair<QColor, QColor>(QColor("#f6f9fc"), QColor("#dbe5ef"));  // +X 右
      case 1: return std::pair<QColor, QColor>(QColor("#eef4fa"), QColor("#d3dee9"));  // -X 左
      case 2: return std::pair<QColor, QColor>(QColor("#f8fafd"), QColor("#dfe8f1"));  // +Y 后
      default: return std::pair<QColor, QColor>(QColor("#f0f5fa"), QColor("#d7e1ec")); // -Y 前
    }
  };
  painter.setPen(Qt::NoPen);
  painter.setBrush(QColor(28, 48, 70, 38));
  for (int index : visible_faces) {
    QPolygonF shadow;
    for (int vertex : cube.faces[static_cast<std::size_t>(index)].corners) {
      shadow << projected.points[static_cast<std::size_t>(vertex)] + QPointF(2.4, 3.2);
    }
    painter.drawPolygon(shadow);
  }
  for (int index : visible_faces) {
    QPolygonF polygon;
    for (int vertex : cube.faces[static_cast<std::size_t>(index)].corners) {
      polygon << projected.points[static_cast<std::size_t>(vertex)];
    }
    const bool hovered =
        cube_hover_.part == ViewCubePart::Face && cube_hover_.index == index;
    const auto colors = face_gradient(index, hovered);
    const QRectF bounds = polygon.boundingRect();
    QLinearGradient gradient(bounds.topLeft(), bounds.bottomRight());
    gradient.setColorAt(0.0, colors.first);
    gradient.setColorAt(1.0, colors.second);
    painter.setBrush(gradient);
    painter.setPen(QPen(hovered ? QColor("#c46d12") : QColor("#8296ab"),
                        hovered ? 1.5 : 1.1));
    painter.drawPolygon(polygon);
  }

  // 轴几乎正对/背对屏幕时在面中心画彩色圆点（参考 Orientation Gadget 的表现）。
  for (const QColor& color : center_axis_dots) {
    painter.setPen(QPen(QColor(255, 255, 255, 225), 1.5));
    painter.setBrush(color);
    painter.drawEllipse(center, 4.2, 4.2);
  }

  // 面文字：过度侧对屏幕的面不画字，避免文字挤在棱边附近。
  QFont font = painter.font();
  font.setPixelSize(11);
  font.setBold(true);
  painter.setFont(font);
  const bool has_center_dot = !center_axis_dots.empty();
  for (int index : visible_faces) {
    if (projected.face_facing[static_cast<std::size_t>(index)] < 0.22f) continue;
    const auto& face = cube.faces[static_cast<std::size_t>(index)];
    QPointF label_center;
    for (int vertex : face.corners) {
      label_center += projected.points[static_cast<std::size_t>(vertex)];
    }
    label_center /= 4.0;
    if (has_center_dot) label_center += QPointF(0.0, -11.0);
    const bool hovered =
        cube_hover_.part == ViewCubePart::Face && cube_hover_.index == index;
    painter.setPen(hovered ? QColor("#6d3500") : QColor("#2b4259"));
    painter.drawText(QRectF(label_center.x() - 15.0, label_center.y() - 10.0, 30.0, 20.0),
                     Qt::AlignCenter, QString::fromUtf8(face.label));
  }

  // 可见棱边：悬停时加粗高亮。
  for (int i = 0; i < 12; ++i) {
    if (!projected.edge_visible[static_cast<std::size_t>(i)]) continue;
    const auto& edge = cube.edges[static_cast<std::size_t>(i)];
    const bool hovered =
        cube_hover_.part == ViewCubePart::Edge && cube_hover_.index == i;
    painter.setPen(QPen(hovered ? QColor("#e87812") : QColor(88, 110, 132, 210),
                        hovered ? 3.0 : 1.0, Qt::SolidLine, Qt::RoundCap));
    painter.drawLine(projected.points[static_cast<std::size_t>(edge.vertex_a)],
                     projected.points[static_cast<std::size_t>(edge.vertex_b)]);
  }

  // +X,+Y,+Z 角点常显小灰点（参考 Orientation Gadget），其余角点仅悬停高亮。
  if (projected.vertex_visible[7]) {
    painter.setPen(QPen(QColor(255, 255, 255, 210), 0.8));
    painter.setBrush(QColor("#8a98a8"));
    painter.drawEllipse(projected.points[7], 2.1, 2.1);
  }
  if (cube_hover_.part == ViewCubePart::Corner && cube_hover_.index >= 0 &&
      cube_hover_.index < 8 &&
      projected.vertex_visible[static_cast<std::size_t>(cube_hover_.index)]) {
    const QPointF position = projected.points[static_cast<std::size_t>(cube_hover_.index)];
    painter.setPen(QPen(QColor(255, 255, 255, 230), 2.0));
    painter.setBrush(QColor("#ffb347"));
    painter.drawEllipse(position, 4.8, 4.8);
  }

  // 坐标轴字母：带白色描边光晕，确保在模型背景上清晰。
  QFont axis_font = painter.font();
  axis_font.setPixelSize(12);
  axis_font.setBold(true);
  for (const AxisLabel& label : axis_labels) {
    QPainterPath path;
    path.addText(label.position, axis_font, label.text);
    painter.setBrush(QColor(255, 255, 255, 195));
    painter.setPen(QPen(QColor(255, 255, 255, 195), 2.4, Qt::SolidLine, Qt::RoundCap,
                        Qt::RoundJoin));
    painter.drawPath(path);
    painter.setBrush(label.color);
    painter.setPen(QPen(label.color, 0.8));
    painter.drawPath(path);
  }
  painter.restore();
}

QVector3D Viewport::unproject(const QPoint& position, float depth) const {
  const QMatrix4x4 projection = projectionMatrix();
  const QMatrix4x4 view = viewMatrix();
  const qreal dpr = devicePixelRatioF();
  const QRect viewport(0, 0, static_cast<int>(width() * dpr),
                       static_cast<int>(height() * dpr));
  const QVector3D mapped(position.x() * dpr, (height() - position.y()) * dpr, depth);
  return mapped.unproject(view, projection, viewport);
}

bool Viewport::pickAt(const QPoint& position, int* group, int* entity) const {
  if (content_.triangles.empty()) {
    return false;
  }
  ensureBvh();
  if (bvh_nodes_.empty()) return false;
  const QVector3D near_point = unproject(position, 0.0f);
  const QVector3D far_point = unproject(position, 1.0f);
  const QVector3D origin = near_point;
  const QVector3D direction = (far_point - near_point).normalized();

  // BVH 射线遍历：大网格选面不再逐三角形全量检测。
  const auto ray_box = [&](const BvhNode& node, float limit) {
    float tmin = 0.0f;
    float tmax = limit;
    const float o[3] = {origin.x(), origin.y(), origin.z()};
    const float d[3] = {direction.x(), direction.y(), direction.z()};
    for (int axis = 0; axis < 3; ++axis) {
      if (std::abs(d[axis]) < 1e-12f) {
        if (o[axis] < node.min[axis] || o[axis] > node.max[axis]) return false;
        continue;
      }
      float t0 = (node.min[axis] - o[axis]) / d[axis];
      float t1 = (node.max[axis] - o[axis]) / d[axis];
      if (t0 > t1) std::swap(t0, t1);
      tmin = std::max(tmin, t0);
      tmax = std::min(tmax, t1);
      if (tmin > tmax) return false;
    }
    return true;
  };

  float best = std::numeric_limits<float>::max();
  int best_index = -1;
  std::vector<int> stack;
  stack.reserve(64);
  stack.push_back(0);
  while (!stack.empty()) {
    const int node_index = stack.back();
    stack.pop_back();
    const BvhNode& node = bvh_nodes_[static_cast<std::size_t>(node_index)];
    if (!ray_box(node, best)) continue;
    if (node.left < 0) {
      for (int offset = 0; offset < node.count; ++offset) {
        const int index = bvh_order_[static_cast<std::size_t>(node.start + offset)];
        const auto& triangle = content_.triangles[static_cast<std::size_t>(index)];
        if (isGroupHidden(triangle.group)) continue;
        const QVector3D a = to_vector(content_.points[static_cast<std::size_t>(triangle.nodes[0])]);
        const QVector3D b = to_vector(content_.points[static_cast<std::size_t>(triangle.nodes[1])]);
        const QVector3D c = to_vector(content_.points[static_cast<std::size_t>(triangle.nodes[2])]);
        float distance = 0.0f;
        if (ray_triangle(origin, direction, a, b, c, &distance) && distance < best) {
          best = distance;
          best_index = index;
        }
      }
      continue;
    }
    stack.push_back(node.left);
    if (node.right >= 0) stack.push_back(node.right);
  }
  if (best_index < 0) {
    return false;
  }
  const auto& hit=content_.triangles[static_cast<std::size_t>(best_index)];
  *group=hit.group;
  *entity=hit.entity;
  return true;
}

std::vector<int> Viewport::groupsInRect(const QRect& rect) const {
  std::vector<int> result;
  if (rect.width() < 2 || rect.height() < 2 || content_.triangles.empty() || width() <= 0 ||
      height() <= 0) {
    return result;
  }
  const QRectF selection(QRectF(rect).normalized());
  const QMatrix4x4 mvp = projectionMatrix() * viewMatrix();
  const float view_width = static_cast<float>(width());
  const float view_height = static_cast<float>(height());
  auto project = [&](const meshflow::Vec3& point, QPointF* out) {
    const QVector4D clip = mvp * QVector4D(static_cast<float>(point.x), static_cast<float>(point.y),
                                           static_cast<float>(point.z), 1.0f);
    if (clip.w() <= 1e-9f) return false;
    *out = QPointF((clip.x() / clip.w() * 0.5f + 0.5f) * view_width,
                   (0.5f - clip.y() / clip.w() * 0.5f) * view_height);
    return true;
  };
  for (std::size_t group = 0; group < group_bounds_.size(); ++group) {
    if (isGroupHidden(static_cast<int>(group))) continue;
    const auto& bounds = group_bounds_[group];
    if (!bounds.valid) continue;
    bool visible = true;
    float min_x = std::numeric_limits<float>::max();
    float min_y = std::numeric_limits<float>::max();
    float max_x = -std::numeric_limits<float>::max();
    float max_y = -std::numeric_limits<float>::max();
    for (int corner = 0; corner < 8; ++corner) {
      const QVector4D clip = mvp * QVector4D(corner & 1 ? bounds.max[0] : bounds.min[0],
                                             corner & 2 ? bounds.max[1] : bounds.min[1],
                                             corner & 4 ? bounds.max[2] : bounds.min[2], 1.0f);
      if (clip.w() <= 1e-9f) { visible = false; break; }
      const float x = (clip.x() / clip.w() * 0.5f + 0.5f) * view_width;
      const float y = (0.5f - clip.y() / clip.w() * 0.5f) * view_height;
      min_x = std::min(min_x, x); max_x = std::max(max_x, x);
      min_y = std::min(min_y, y); max_y = std::max(max_y, y);
    }
    if (!visible) continue;
    const QRectF projected(min_x, min_y, max_x - min_x, max_y - min_y);
    if (!projected.intersects(selection)) continue;
    // 组包围盒完全落入选框时直接选中，无需逐三角形测试。
    if (selection.contains(projected) ||
        group >= group_triangles_.size()) {
      result.push_back(static_cast<int>(group));
      continue;
    }
    bool hit = false;
    for (int index : group_triangles_[group]) {
      const auto& triangle = content_.triangles[static_cast<std::size_t>(index)];
      QPointF projected_triangle[3];
      if (!project( content_.points[static_cast<std::size_t>(triangle.nodes[0])], &projected_triangle[0]) ||
          !project(content_.points[static_cast<std::size_t>(triangle.nodes[1])], &projected_triangle[1]) ||
          !project(content_.points[static_cast<std::size_t>(triangle.nodes[2])], &projected_triangle[2])) {
        continue;
      }
      const double tri_min_x = std::min({projected_triangle[0].x(), projected_triangle[1].x(),
                                         projected_triangle[2].x()});
      const double tri_max_x = std::max({projected_triangle[0].x(), projected_triangle[1].x(),
                                         projected_triangle[2].x()});
      const double tri_min_y = std::min({projected_triangle[0].y(), projected_triangle[1].y(),
                                         projected_triangle[2].y()});
      const double tri_max_y = std::max({projected_triangle[0].y(), projected_triangle[1].y(),
                                         projected_triangle[2].y()});
      if (tri_max_x < selection.left() || tri_min_x > selection.right() ||
          tri_max_y < selection.top() || tri_min_y > selection.bottom()) {
        continue;
      }
      if (triangle_intersects_rect(projected_triangle, selection)) {
        hit = true;
        break;
      }
    }
    if (hit) result.push_back(static_cast<int>(group));
  }
  std::sort(result.begin(), result.end());
  return result;
}

void Viewport::mousePressEvent(QMouseEvent* event) {
  press_mouse_ = last_mouse_ = event->pos();
  cube_swallow_release_ = false;
  if (event->button() == Qt::LeftButton) {
    const ViewCubeHit hit = viewCubeHitTest(event->pos());
    if (hit.part != ViewCubePart::None) {
      // 命中视角立方体：记录按下项，未经拖动时在释放事件里执行视角切换。
      cube_press_ = hit;
      dragging_ = false;
      moved_ = false;
      drag_button_ = Qt::NoButton;
      box_selecting_ = false;
      box_additive_ = false;
      return;
    }
  }
  cube_press_ = {};
  dragging_ = true;
  moved_ = false;
  drag_button_ = event->button();
  box_selecting_ = event->button() == Qt::LeftButton &&
                   (event->modifiers() & Qt::ControlModifier);
  box_additive_ = box_selecting_ && (event->modifiers() & Qt::ShiftModifier);
  if (box_selecting_) {
    rubber_band_->setGeometry(QRect(press_mouse_, QSize()));
    rubber_band_->show();
  }
}

void Viewport::mouseDoubleClickEvent(QMouseEvent* event) {
  if (event->button() == Qt::LeftButton &&
      viewCubeHitTest(event->pos()).part != ViewCubePart::None) {
    // 双击视角立方体回到标准等轴测并适配窗口（ViewCube 的 Home 行为）。
    cube_press_ = {};
    cube_swallow_release_ = true;
    dragging_ = false;
    box_selecting_ = false;
    box_additive_ = false;
    setViewPreset(ViewPreset::Isometric);
    fitView();
    update();
    return;
  }
  mousePressEvent(event);
}

void Viewport::leaveEvent(QEvent* event) {
  if (cube_hover_.part != ViewCubePart::None) {
    cube_hover_ = {};
    unsetCursor();
    update();
  }
  QOpenGLWidget::leaveEvent(event);
}

void Viewport::mouseReleaseEvent(QMouseEvent* event) {
  const QPoint position = event->pos();
  if (cube_swallow_release_) {
    cube_swallow_release_ = false;
    cube_press_ = {};
    dragging_ = false;
    return;
  }
  if (cube_press_.part != ViewCubePart::None) {
    const ViewCubeHit pressed = cube_press_;
    cube_press_ = {};
    dragging_ = false;
    if (event->button() == Qt::LeftButton) {
      const ViewCubeHit released = viewCubeHitTest(event->pos());
      if (released == pressed) applyViewCubeHit(pressed);
    }
    cube_hover_ = viewCubeHitTest(event->pos());
    update();
    return;
  }
  const bool was_box = box_selecting_;
  const bool was_moved = moved_;
  const bool additive = box_additive_;
  box_selecting_ = false;
  box_additive_ = false;
  dragging_ = false;
  if (was_box) {
    rubber_band_->hide();
    if (!was_moved) {
      // Ctrl+单击：切换点击面的选中状态，实现多选。
      int group = -1;
      int entity = -1;
      if (pickAt(position, &group, &entity)) {
        std::vector<int> next = selected_groups_;
        const auto found = std::find(next.begin(), next.end(), group);
        if (found == next.end()) next.push_back(group); else next.erase(found);
        setSelectedGroups(next);
        emit selectionChanged(selected_groups_);
      }
      return;
    }
    const QRect rect = QRect(press_mouse_, position).normalized();
    if (rect.width() >= 2 && rect.height() >= 2) {
      std::vector<int> next = additive ? selected_groups_ : std::vector<int>{};
      for (int group : groupsInRect(rect)) {
        if (std::find(next.begin(), next.end(), group) == next.end()) next.push_back(group);
      }
      setSelectedGroups(next);
      emit selectionChanged(selected_groups_);
    }
    return;
  }
  if (event->button() == Qt::LeftButton && !was_moved) {
    if (!(event->modifiers() & Qt::ShiftModifier)) {
      int group = -1;
      int entity = -1;
      if (pickAt(position, &group, &entity)) {
        setSelectedGroup(group);
        emit entityPicked(group, entity);
      } else {
        setSelectedGroup(-1);
        emit nothingPicked();
      }
    } else {
      // Shift+单击：把面加入当前多选集。
      int group = -1;
      int entity = -1;
      if (pickAt(position, &group, &entity)) {
        std::vector<int> next = selected_groups_;
        if (std::find(next.begin(), next.end(), group) == next.end()) next.push_back(group);
        setSelectedGroups(next);
        emit selectionChanged(selected_groups_);
      }
    }
    return;
  }
  if (event->button() == Qt::RightButton && !was_moved) {
    int group = -1;
    int entity = -1;
    const bool hit = pickAt(position, &group, &entity);
    if (hit && std::find(selected_groups_.begin(), selected_groups_.end(), group) ==
                   selected_groups_.end()) {
      setSelectedGroup(group);
      emit selectionChanged(selected_groups_);
    }
    emit contextMenuRequested(event->globalPosition().toPoint(), hit ? group : -1);
  }
}

void Viewport::mouseMoveEvent(QMouseEvent* event) {
  if (!dragging_) {
    // 未按住鼠标时只更新视角立方体悬停高亮，不旋转模型。
    const ViewCubeHit hover = viewCubeHitTest(event->pos());
    if (!(hover == cube_hover_)) {
      cube_hover_ = hover;
      if (cube_hover_.part == ViewCubePart::None) unsetCursor();
      else setCursor(Qt::PointingHandCursor);
      update();
    }
    return;
  }
  if (cube_press_.part != ViewCubePart::None) {
    return;
  }
  if (!moved_ && (event->pos() - press_mouse_).manhattanLength() < QApplication::startDragDistance()) return;
  moved_ = true;
  if (box_selecting_) {
    rubber_band_->setGeometry(QRect(press_mouse_, event->pos()).normalized());
    return;
  }
  const QPoint delta = event->pos() - last_mouse_;
  last_mouse_ = event->pos();

  if (drag_button_ == Qt::LeftButton) {
    up_ = QVector3D(0,0,1);
    // 模型跟随鼠标（抓取旋转）：向右拖动时相机向左绕，向下拖动时相机抬高。
    yaw_ -= delta.x() * 0.008f;
    pitch_ = std::clamp(pitch_ + delta.y() * 0.008f, -kMaxOrbitPitch, kMaxOrbitPitch);
    update();
  } else if (drag_button_ == Qt::RightButton || drag_button_ == Qt::MiddleButton) {
    // 正交投影下按像素 1:1 平移；只移动 target，不修改 yaw/pitch/up，镜头朝向严格不变。
    constexpr float kHalfFovRadians = 21.0f * 3.14159265358979323846f / 180.0f;
    const float scale = 2.0f * distance_ * std::tan(kHalfFovRadians) /
                        static_cast<float>(std::max(height(), 1));
    const QVector3D forward = forwardDirection();
    const QVector3D right = QVector3D::crossProduct(forward, up_).normalized();
    const QVector3D up = QVector3D::crossProduct(right, forward).normalized();
    target_ -= right * (delta.x() * scale);
    target_ += up * (delta.y() * scale);
    update();
  }
}

void Viewport::wheelEvent(QWheelEvent* event) {
  const int steps = event->angleDelta().y();
  if (steps == 0) {
    return;
  }
  const float before=distance_;
  distance_=std::clamp(before*std::exp(-steps/1200.f),1e-4f,1e9f);
  // 正交投影下让鼠标位置下的世界点保持不动：以指针为缩放中心补偿视图目标。
  if (height()>0 && !content_.points.empty()) {
    const auto forward=forwardDirection();
    const auto right=QVector3D::crossProduct(forward,up_).normalized();
    const auto up=QVector3D::crossProduct(right,forward).normalized();
    const auto d=event->position()-QPointF(width()*.5,height()*.5);
    constexpr float kHalfFovRadians=21.0f*3.14159265358979323846f/180.0f;
    const float scale=2*std::tan(kHalfFovRadians)*(before-distance_)/height();
    target_+=(right*d.x()-up*d.y())*scale;
  }
  update();
}
