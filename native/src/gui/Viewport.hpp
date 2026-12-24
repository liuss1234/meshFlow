#pragma once

#include <QOpenGLFunctions>
#include <QOpenGLWidget>
#include <QString>
#include <QVector3D>

#include <array>
#include <cstdint>
#include <vector>

#include "meshflow/mesh.hpp"

class QOpenGLShaderProgram;
class QOpenGLBuffer;
class QOpenGLVertexArrayObject;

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
  void setHiddenGroups(const std::vector<int>& groups);
  void showAllGroups();
  bool isGroupHidden(int group) const;
  void setShowEdges(bool visible);
  void fitView(bool align_patch = false);

  enum class ViewPreset { Isometric, Front, Right, Top };
  void setViewPreset(ViewPreset preset);

  // 供单元测试与外部复用的拾取入口（不依赖 GL 初始化）。
  bool pickAtPoint(const QPoint& position, int* group, int* entity) const {
    return pickAt(position, group, entity);
  }

 signals:
  // group 为分组下标（patch/CAD 面序号），entity 为面索引/CAD face id。
  void entityPicked(int group, int entity);
  void nothingPicked();

 protected:
  void initializeGL() override;
  void resizeGL(int width, int height) override;
  void paintGL() override;
  void mousePressEvent(QMouseEvent* event) override;
  void mouseReleaseEvent(QMouseEvent* event) override;
  void mouseMoveEvent(QMouseEvent* event) override;
  void wheelEvent(QWheelEvent* event) override;

 private:
  struct MeshVertex {
    std::array<float, 3> position{};
    std::array<float, 3> normal{};
    std::array<float, 3> color{};
  };

  void rebuildBuffers();
  void updateSceneBounds();
  void uploadBuffers();
  QMatrix4x4 viewMatrix() const;
  QMatrix4x4 projectionMatrix() const;
  QVector3D eyePosition() const;
  QVector3D forwardDirection() const;
  QVector3D groupColor(int group, bool selected) const;
  bool pickAt(const QPoint& position, int* group, int* entity) const;
  QVector3D unproject(const QPoint& position, float depth) const;

  ViewportContent content_;
  QVector3D scene_center_{0, 0, 0};
  float scene_radius_ = 1.0f;
  std::vector<std::vector<meshflow::Vec3>> highlights_;
  std::vector<int> selected_groups_;
  std::vector<int> hidden_groups_;
  bool show_edges_ = true;

  std::vector<MeshVertex> surface_vertices_;
  std::vector<MeshVertex> edge_vertices_;

  QOpenGLShaderProgram* program_ = nullptr;
  QOpenGLVertexArrayObject* surface_vao_ = nullptr;
  QOpenGLBuffer* surface_buffer_ = nullptr;
  int surface_vertex_count_ = 0;
  QOpenGLVertexArrayObject* edge_vao_ = nullptr;
  QOpenGLBuffer* edge_buffer_ = nullptr;
  int edge_vertex_count_ = 0;
  bool dirty_ = true;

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
