#pragma once

#include <QOpenGLFunctions>
#include <QOpenGLWidget>
#include <QPoint>
#include <QPointF>
#include <QRect>
#include <QString>
#include <QVector3D>

#include <array>
#include <cstdint>
#include <vector>

#include "meshflow/mesh.hpp"

class QOpenGLShaderProgram;
class QOpenGLBuffer;
class QOpenGLVertexArrayObject;
class QPainter;
class QRubberBand;

// 视口内容：三角形 soup + 可选边界环线。group 用于 patch/CAD 面高亮，
// entity 保存 polyMesh 全局面索引或 CAD face id。
struct ViewportContent {
  bool section = false;
  int section_axis = 0;
  bool show_materials = false;
  bool show_transitions = false;
  enum Material { Patch, Core, Prism, Transition };
  std::vector<meshflow::Vec3> points;
  struct Triangle {
    int nodes[3] = {0, 0, 0};
    int group = 0;
    int entity = -1;
    Material material = Patch;
    // 非零时表示整个多边形面的统一显示法向，避免非共面多边形被扇形三角化后
    // 每个三角片受光不同而显得像多个小面。
    meshflow::Vec3 normal{};
  };
  std::vector<Triangle> triangles;
  std::vector<QString> groups;
  std::vector<std::vector<int>> boundary_loops;
  // 与 boundary_loops 一一对应的 group；旧内容未提供时按可见处理。
  std::vector<int> boundary_groups;
};

class Viewport : public QOpenGLWidget, protected QOpenGLFunctions {
  Q_OBJECT

 public:
  explicit Viewport(QWidget* parent = nullptr);
  ~Viewport() override;

  void setContent(ViewportContent content, bool fit = true);
  void setHighlights(std::vector<std::vector<meshflow::Vec3>> loops);
  bool hasHighlights() const { return !highlights_.empty(); }
  void clearContent();
  void setSelectedGroup(int group);
  void setSelectedGroups(const std::vector<int>& groups);
  const std::vector<int>& selectedGroups() const { return selected_groups_; }
  const std::vector<int>& hiddenGroups() const { return hidden_groups_; }
  void setHiddenGroups(const std::vector<int>& groups);
  void showAllGroups();
  bool isGroupHidden(int group) const;
  void setShowEdges(bool visible);
  void fitView(bool align_patch = false);
  // 按屏幕矩形框选可见分组（CAD 面/Patch），用于框选与批量命名。
  std::vector<int> groupsInRect(const QRect& rect) const;

  enum class ViewPreset { Isometric, Front, Back, Left, Right, Top, Bottom };
  void setViewPreset(ViewPreset preset);
  // 由“目标→相机”方向向量设置视角（用于 ViewCube 的棱边/角点斜视图）。
  void setViewDirection(const QVector3D& direction,
                        const QVector3D& up_hint = QVector3D(0, 0, 1));
  // 以最短弧旋转把当前视线对齐到目标方向，同时保持屏幕滚转（up）不发生跳变。
  void snapViewDirection(const QVector3D& target_direction);
  QVector3D viewDirection() const { return -forwardDirection(); }
  QVector3D viewUp() const { return up_.normalized(); }

  // 视角立方体（类似 Pointwise/SolidWorks 的 ViewCube）：面/棱/角点均可点击切换视角。
  void setViewCubeVisible(bool visible);
  bool viewCubeVisible() const { return view_cube_visible_; }
  enum class ViewCubePart { None, Face, Edge, Corner };
  struct ViewCubeHit {
    ViewCubePart part = ViewCubePart::None;
    int index = -1;
    bool operator==(const ViewCubeHit&) const = default;
  };
  ViewCubeHit viewCubeHitTest(const QPoint& position) const;
  QPointF viewCubeAnchor(ViewCubePart part, int index) const;

  // 供单元测试与外部复用的拾取入口（不依赖 GL 初始化）。
  bool pickAtPoint(const QPoint& position, int* group, int* entity) const {
    return pickAt(position, group, entity);
  }

 signals:
  // group 为分组下标（patch/CAD 面序号），entity 为面索引/CAD face id。
  void entityPicked(int group, int entity);
  void nothingPicked();
  // 多选/框选/取消选择后的完整分组列表。
  void selectionChanged(const std::vector<int>& groups);
  // 右键单击面或空白处触发的上下文菜单请求（global_pos 为屏幕坐标）。
  void contextMenuRequested(const QPoint& global_pos, int group);

 protected:
  void initializeGL() override;
  void resizeGL(int width, int height) override;
  void paintGL() override;
  void mousePressEvent(QMouseEvent* event) override;
  void mouseReleaseEvent(QMouseEvent* event) override;
  void mouseDoubleClickEvent(QMouseEvent* event) override;
  void mouseMoveEvent(QMouseEvent* event) override;
  void leaveEvent(QEvent* event) override;
  void wheelEvent(QWheelEvent* event) override;

 private:
  struct MeshVertex {
    std::array<float, 3> position{};
    std::array<float, 3> normal{};
    std::array<float, 3> color{};
  };
  struct BvhNode {
    float min[3]{};
    float max[3]{};
    int left = -1;
    int right = -1;
    int start = 0;
    int count = 0;
  };
  struct TriBounds {
    float min[3]{};
    float max[3]{};
    float center[3]{};
  };
  struct GroupBounds {
    bool valid = false;
    float min[3]{};
    float max[3]{};
  };

  void rebuildSurfaceBuffers();
  void rebuildSelectionBuffers();
  void updateGroupBounds();
  void ensureBvh() const;
  void updateSceneBounds();
  void uploadBuffers();
  QMatrix4x4 viewMatrix() const;
  QMatrix4x4 projectionMatrix() const;
  QVector3D eyePosition() const;
  QVector3D forwardDirection() const;
  QVector3D groupColor(int group, bool selected) const;
  bool pickAt(const QPoint& position, int* group, int* entity) const;
  QVector3D unproject(const QPoint& position, float depth) const;
  void paintViewCube(QPainter& painter) const;
  QPointF viewCubeCenter() const;
  void applyViewCubeHit(const ViewCubeHit& hit);

  ViewportContent content_;
  QVector3D scene_center_{0, 0, 0};
  float scene_radius_ = 1.0f;
  std::vector<std::vector<meshflow::Vec3>> highlights_;
  std::vector<int> selected_groups_;
  std::vector<int> hidden_groups_;
  bool show_edges_ = true;

  std::vector<MeshVertex> surface_vertices_;
  std::vector<MeshVertex> selection_vertices_;
  std::vector<MeshVertex> edge_vertices_;
  std::vector<GroupBounds> group_bounds_;
  // 每个分组包含的三角形下标，选面/多选时只重建相关分组的叠加缓冲。
  std::vector<std::vector<int>> group_triangles_;

  mutable std::vector<BvhNode> bvh_nodes_;
  mutable std::vector<TriBounds> bvh_triangles_;
  mutable std::vector<int> bvh_order_;
  mutable bool bvh_dirty_ = true;

  QOpenGLShaderProgram* program_ = nullptr;
  QOpenGLVertexArrayObject* surface_vao_ = nullptr;
  QOpenGLBuffer* surface_buffer_ = nullptr;
  int surface_vertex_count_ = 0;
  QOpenGLVertexArrayObject* selection_vao_ = nullptr;
  QOpenGLBuffer* selection_buffer_ = nullptr;
  int selection_vertex_count_ = 0;
  QOpenGLVertexArrayObject* edge_vao_ = nullptr;
  QOpenGLBuffer* edge_buffer_ = nullptr;
  int edge_vertex_count_ = 0;
  bool dirty_ = true;
  bool selection_dirty_ = false;
  QRubberBand* rubber_band_ = nullptr;
  bool box_selecting_ = false;
  bool box_additive_ = false;
  bool view_cube_visible_ = true;
  ViewCubeHit cube_hover_;
  ViewCubeHit cube_press_;
  bool cube_swallow_release_ = false;

  QVector3D target_{0, 0, 0};
  QVector3D up_{0, 0, 1};
  float distance_ = 10.0f;
  float yaw_ = 0.78f;
  float pitch_ = 0.42f;
  QPoint press_mouse_;
  QPoint last_mouse_;
  bool moved_ = false;
  bool dragging_ = false;
  Qt::MouseButton drag_button_ = Qt::NoButton;
};
