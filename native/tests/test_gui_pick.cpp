#include <QApplication>
#include <QMatrix4x4>
#include <QMouseEvent>
#include <QPoint>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>

#include "Viewport.hpp"

namespace {

int failures = 0;

void expect(bool condition, const char* message) {
  if (!condition) {
    std::cerr << "FAIL: " << message << '\n';
    ++failures;
  }
}

ViewportContent cube_content() {
  ViewportContent content;
  content.points = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0},
                    {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}};
  content.groups = {"face_a", "face_b"};

  const int faces[6][4] = {
      {0, 3, 2, 1}, {4, 5, 6, 7}, {0, 1, 5, 4},
      {1, 2, 6, 5}, {2, 3, 7, 6}, {3, 0, 4, 7}};
  for (int face = 0; face < 6; ++face) {
    const int group = face < 3 ? 0 : 1;
    for (int index = 1; index + 1 < 4; ++index) {
      ViewportContent::Triangle triangle;
      triangle.nodes[0] = faces[face][0];
      triangle.nodes[1] = faces[face][index];
      triangle.nodes[2] = faces[face][index + 1];
      triangle.group = group;
      triangle.entity = face;
      content.triangles.push_back(triangle);
    }
  }
  return content;
}

}  // namespace

int main(int argc, char** argv) {
  QApplication application(argc, argv);

  Viewport viewport;
  viewport.resize(800, 600);
  viewport.setContent(cube_content());

  int group = -1;
  int entity = -1;
  // fitView 后立方体中心投影在视口中心；中心点应命中某个面。
  const bool hit = viewport.pickAtPoint(QPoint(400, 300), &group, &entity);
  expect(hit, "center ray hits the cube");
  expect(group == 0 || group == 1, "hit group is valid");
  expect(0 <= entity && entity < 6, "hit entity is one of six faces");

  viewport.setHiddenGroups({0});
  viewport.setViewPreset(Viewport::ViewPreset::Right);
  viewport.fitView();
  expect(viewport.pickAtPoint(QPoint(400,300),&group,&entity) && group==1 && entity==3,
         "isolating later patches retains the original face id");
  viewport.setHiddenGroups({0, 1});
  int hidden_group = -1;
  int hidden_entity = -1;
  expect(!viewport.pickAtPoint(QPoint(400, 300), &hidden_group, &hidden_entity),
         "hidden groups are excluded from picking");

  viewport.showAllGroups();
  expect(viewport.pickAtPoint(QPoint(400, 300), &group, &entity),
         "show all restores picking");

  int missed_group = 99;
  int missed_entity = 99;
  // 左上角在当前轨道视角下大概率落在背景；即便命中也必须返回合法 id。
  viewport.pickAtPoint(QPoint(2, 2), &missed_group, &missed_entity);
  if (missed_group != 99) {
    expect(missed_group == 0 || missed_group == 1, "corner hit group valid");
  }

  // 前视图中心命中 y=0 的前表面（entity 2）；模型跟随鼠标向下转时，
  // 相机抬高到上方，中心射线改命中 z=1 的顶面（entity 1）。
  viewport.showAllGroups();
  viewport.setViewPreset(Viewport::ViewPreset::Front);
  viewport.fitView();
  expect(viewport.pickAtPoint(QPoint(400, 300), &group, &entity) && entity == 2,
         "front view center hits front face");
  const QPointF press_position(400, 300);
  const QPointF move_position(400, 520);
  QMouseEvent press_event(QEvent::MouseButtonPress, press_position, press_position,
                          Qt::LeftButton, Qt::LeftButton, Qt::NoModifier);
  QApplication::sendEvent(&viewport, &press_event);
  QMouseEvent move_event(QEvent::MouseMove, move_position, move_position,
                         Qt::NoButton, Qt::LeftButton, Qt::NoModifier);
  QApplication::sendEvent(&viewport, &move_event);
  QMouseEvent release_event(QEvent::MouseButtonRelease, move_position, move_position,
                            Qt::LeftButton, Qt::NoButton, Qt::NoModifier);
  QApplication::sendEvent(&viewport, &release_event);
  expect(viewport.pickAtPoint(QPoint(400, 300), &group, &entity) && entity == 1,
         "dragging down rotates model down and shows top face");

  // 模型跟随鼠标向右转：前视图向右拖动后相机绕到左侧，中心射线命中左面 entity 5。
  viewport.setViewPreset(Viewport::ViewPreset::Front);
  viewport.fitView();
  const QPointF right_press(400, 300);
  const QPointF right_move(550, 300);
  QMouseEvent right_press_event(QEvent::MouseButtonPress, right_press, right_press,
                                Qt::LeftButton, Qt::LeftButton, Qt::NoModifier);
  QApplication::sendEvent(&viewport, &right_press_event);
  QMouseEvent right_move_event(QEvent::MouseMove, right_move, right_move,
                               Qt::NoButton, Qt::LeftButton, Qt::NoModifier);
  QApplication::sendEvent(&viewport, &right_move_event);
  QMouseEvent right_release_event(QEvent::MouseButtonRelease, right_move, right_move,
                                  Qt::LeftButton, Qt::NoButton, Qt::NoModifier);
  QApplication::sendEvent(&viewport, &right_release_event);
  expect(viewport.pickAtPoint(QPoint(400, 300), &group, &entity) && entity == 5,
         "dragging right rotates model right and shows left face");

  // 右键拖动平移只做屏幕平面平移，不能改变相机朝向。
  viewport.setViewPreset(Viewport::ViewPreset::Front);
  viewport.fitView();
  expect(viewport.pickAtPoint(QPoint(400, 300), &group, &entity) && entity == 2,
         "pan setup hits front face");
  const QPointF pan_press(400, 300);
  const QPointF pan_move(550, 300);
  QMouseEvent pan_press_event(QEvent::MouseButtonPress, pan_press, pan_press,
                              Qt::RightButton, Qt::RightButton, Qt::NoModifier);
  QApplication::sendEvent(&viewport, &pan_press_event);
  QMouseEvent pan_move_event(QEvent::MouseMove, pan_move, pan_move,
                             Qt::NoButton, Qt::RightButton, Qt::NoModifier);
  QApplication::sendEvent(&viewport, &pan_move_event);
  QMouseEvent pan_release_event(QEvent::MouseButtonRelease, pan_move, pan_move,
                                Qt::RightButton, Qt::NoButton, Qt::NoModifier);
  QApplication::sendEvent(&viewport, &pan_release_event);
  expect(!viewport.pickAtPoint(QPoint(400, 300), &group, &entity),
         "panning translates the cube away from the viewport center");
  expect(viewport.pickAtPoint(QPoint(550, 300), &group, &entity) && entity == 2,
         "panning translates cube 1:1 with mouse and preserves front-face orientation");

  // 放大时裁剪面必须覆盖整个场景，前方网格不能被近裁剪面隐藏。
  viewport.setViewPreset(Viewport::ViewPreset::Front);
  viewport.fitView();
  expect(viewport.pickAtPoint(QPoint(400, 300), &group, &entity) && entity == 2,
         "zoom setup hits front face");
  const QPointF zoom_pos(400, 300);
  QWheelEvent zoom_event(zoom_pos, zoom_pos, QPoint(0, 0), QPoint(0, 120 * 120),
                         Qt::NoButton, Qt::NoModifier, Qt::NoScrollPhase, false);
  QApplication::sendEvent(&viewport, &zoom_event);
  expect(viewport.pickAtPoint(QPoint(400, 300), &group, &entity) && entity == 2,
         "zooming in keeps front geometry unclipped");

  // 滚轮缩放以鼠标位置为中心：在左边缘处放大后，左边缘应保持在鼠标像素位置。
  viewport.setViewPreset(Viewport::ViewPreset::Front);
  viewport.fitView();
  int left = 400;
  while (left > 0 && viewport.pickAtPoint(QPoint(left - 1, 300), &group, &entity) &&
         entity == 2) {
    --left;
  }
  expect(viewport.pickAtPoint(QPoint(left, 300), &group, &entity) && entity == 2,
         "zoom anchor setup hits left edge");
  const QPointF anchor_pos(left, 300);
  QWheelEvent centered_zoom(anchor_pos, anchor_pos, QPoint(0, 0), QPoint(0, 120 * 2),
                            Qt::NoButton, Qt::NoModifier, Qt::NoScrollPhase, false);
  QApplication::sendEvent(&viewport, &centered_zoom);
  expect(!viewport.pickAtPoint(QPoint(left - 1, 300), &group, &entity),
         "mouse-centered zoom keeps left edge fixed outside cursor");
  expect(viewport.pickAtPoint(QPoint(left + 3, 300), &group, &entity) && entity == 2,
         "mouse-centered zoom expands geometry around cursor");

  // 框选（Ctrl+左键拖动）应选中矩形内所有可见分组；Ctrl+单击在已有选择上切换。
  viewport.showAllGroups();
  viewport.setViewPreset(Viewport::ViewPreset::Right);
  viewport.fitView();
  {
    std::vector<int> boxed = viewport.groupsInRect(QRect(100, 100, 600, 400));
    expect(boxed == std::vector<int>({0, 1}), "box rectangle covers both cube groups");
  }
  const QPointF box_press(100, 100);
  const QPointF box_move(700, 500);
  QMouseEvent box_press_event(QEvent::MouseButtonPress, box_press, box_press,
                              Qt::LeftButton, Qt::LeftButton, Qt::ControlModifier);
  QApplication::sendEvent(&viewport, &box_press_event);
  QMouseEvent box_move_event(QEvent::MouseMove, box_move, box_move,
                             Qt::NoButton, Qt::LeftButton, Qt::ControlModifier);
  QApplication::sendEvent(&viewport, &box_move_event);
  QMouseEvent box_release_event(QEvent::MouseButtonRelease, box_move, box_move,
                                Qt::LeftButton, Qt::NoButton, Qt::ControlModifier);
  QApplication::sendEvent(&viewport, &box_release_event);
  expect(viewport.selectedGroups() == std::vector<int>({0, 1}),
         "ctrl+drag box selection selects all visible groups");

  // 右视图中心命中的是 group 1；Ctrl+单击将其从多选中移除。
  const QPointF toggle_pos(400, 300);
  QMouseEvent toggle_press(QEvent::MouseButtonPress, toggle_pos, toggle_pos,
                           Qt::LeftButton, Qt::LeftButton, Qt::ControlModifier);
  QApplication::sendEvent(&viewport, &toggle_press);
  QMouseEvent toggle_release(QEvent::MouseButtonRelease, toggle_pos, toggle_pos,
                             Qt::LeftButton, Qt::NoButton, Qt::ControlModifier);
  QApplication::sendEvent(&viewport, &toggle_release);
  expect(viewport.selectedGroups() == std::vector<int>({0}),
         "ctrl+click toggles multi-selection");

  // 右键单击未选中面：先选中该面并发出上下文菜单请求；隐藏后框选不再包含它。
  int menu_group = -99;
  QPoint menu_pos;
  QObject::connect(&viewport, &Viewport::contextMenuRequested,
                   [&](const QPoint& pos, int group) { menu_pos = pos; menu_group = group; });
  viewport.setViewPreset(Viewport::ViewPreset::Right);
  viewport.fitView();
  viewport.setSelectedGroup(-1);
  QMouseEvent menu_press(QEvent::MouseButtonPress, toggle_pos, toggle_pos,
                         Qt::RightButton, Qt::RightButton, Qt::NoModifier);
  QApplication::sendEvent(&viewport, &menu_press);
  QMouseEvent menu_release(QEvent::MouseButtonRelease, toggle_pos, toggle_pos,
                           Qt::RightButton, Qt::NoButton, Qt::NoModifier);
  QApplication::sendEvent(&viewport, &menu_release);
  expect(menu_group == 1, "right click reports the hit group");
  expect(viewport.selectedGroups() == std::vector<int>({1}),
         "right click selects an unselected face before the context menu");
  viewport.setHiddenGroups({1});
  expect(viewport.selectedGroups().empty(), "hiding a selected group drops it from selection");
  const std::vector<int> after_hide = viewport.groupsInRect(QRect(100, 100, 600, 400));
  expect(after_hide == std::vector<int>({0}), "box selection skips hidden groups");
  viewport.setSelectedGroups({0, 1});
  expect(viewport.selectedGroups() == std::vector<int>({0}),
         "hidden groups are filtered from programmatic selection");
  viewport.showAllGroups();

  // 中空方框组：组包围盒覆盖中心空洞，但三角形不在空洞内。
  // 框选应做精确屏幕空间相交，避免仅按 AABB 误选空洞内的面。
  ViewportContent frame;
  frame.points = {{-2, -2, 0}, {2, -2, 0}, {2, 2, 0}, {-2, 2, 0},
                  {-1, -1, 0}, {1, -1, 0}, {1, 1, 0}, {-1, 1, 0}};
  frame.groups = {"ring"};
  auto add_triangle = [&](int a, int b, int c) {
    ViewportContent::Triangle triangle;
    triangle.nodes[0] = a;
    triangle.nodes[1] = b;
    triangle.nodes[2] = c;
    triangle.group = 0;
    triangle.entity = 0;
    frame.triangles.push_back(triangle);
  };
  add_triangle(0, 1, 5); add_triangle(0, 5, 4);  // 下边条带
  add_triangle(1, 2, 6); add_triangle(1, 6, 5);  // 右边条带
  add_triangle(2, 3, 7); add_triangle(2, 7, 6);  // 上边条带
  add_triangle(3, 0, 4); add_triangle(3, 4, 7);  // 左边条带
  Viewport frame_view;
  frame_view.resize(800, 600);
  frame_view.setContent(frame);
  frame_view.setViewPreset(Viewport::ViewPreset::Top);
  frame_view.fitView();
  expect(frame_view.groupsInRect(QRect(395, 295, 10, 10)).empty(),
         "box selection over a hollow center does not select the surrounding ring");
  expect(frame_view.groupsInRect(QRect(0, 0, 800, 600)) == std::vector<int>({0}),
         "full-viewport box selects the visible ring");
  int hole_group = -1;
  int hole_entity = -1;
  expect(!frame_view.pickAtPoint(QPoint(400, 300), &hole_group, &hole_entity),
         "center ray misses the hollow frame");

  // —— 视角立方体（ViewCube）：面/棱/角点点击切换视角与双击回正 ——
  Viewport cube_view;
  cube_view.resize(800, 600);
  const auto nearly = [](const QVector3D& left, const QVector3D& right,
                         double tolerance = 1e-4) {
    return (left - right).length() < tolerance;
  };
  cube_view.setViewPreset(Viewport::ViewPreset::Back);
  expect(nearly(cube_view.viewDirection(), {0, 1, 0}), "back preset looks from +Y");
  cube_view.setViewPreset(Viewport::ViewPreset::Left);
  expect(nearly(cube_view.viewDirection(), {-1, 0, 0}), "left preset looks from -X");
  cube_view.setViewPreset(Viewport::ViewPreset::Bottom);
  expect(nearly(cube_view.viewDirection(), {0, 0, -1}) &&
             nearly(cube_view.viewUp(), {0, -1, 0}),
         "bottom preset looks from -Z with up -Y");

  cube_view.setViewPreset(Viewport::ViewPreset::Isometric);
  const QVector3D isometric_direction = cube_view.viewDirection();
  expect(cube_view.viewCubeHitTest(QPoint(10, 10)).part == Viewport::ViewCubePart::None,
         "clicks far from the view cube are not cube hits");
  for (int face : {0, 2, 4}) {
    const QPointF anchor = cube_view.viewCubeAnchor(Viewport::ViewCubePart::Face, face);
    const auto hit = cube_view.viewCubeHitTest(anchor.toPoint());
    expect(hit.part == Viewport::ViewCubePart::Face && hit.index == face,
           "view cube face anchor hits the expected visible face");
  }
  // 点击 +Y 面应回正到后视图。
  const QPointF face_position = cube_view.viewCubeAnchor(Viewport::ViewCubePart::Face, 2);
  QMouseEvent face_press(QEvent::MouseButtonPress, face_position, face_position,
                         Qt::LeftButton, Qt::LeftButton, Qt::NoModifier);
  QApplication::sendEvent(&cube_view, &face_press);
  QMouseEvent face_release(QEvent::MouseButtonRelease, face_position, face_position,
                           Qt::LeftButton, Qt::NoButton, Qt::NoModifier);
  QApplication::sendEvent(&cube_view, &face_release);
  expect(nearly(cube_view.viewDirection(), {0, 1, 0}),
         "clicking a view cube face snaps to that orthographic view");

  // 点击 +X/+Y 之间的棱边索引 0，应切到两面斜视方向 (1,1,0)。
  cube_view.setViewPreset(Viewport::ViewPreset::Isometric);
  const QPointF edge_position = cube_view.viewCubeAnchor(Viewport::ViewCubePart::Edge, 0);
  const auto edge_hit = cube_view.viewCubeHitTest(edge_position.toPoint());
  expect(edge_hit.part == Viewport::ViewCubePart::Edge && edge_hit.index == 0,
         "view cube edge anchor hits the expected edge");
  QMouseEvent edge_press(QEvent::MouseButtonPress, edge_position, edge_position,
                         Qt::LeftButton, Qt::LeftButton, Qt::NoModifier);
  QApplication::sendEvent(&cube_view, &edge_press);
  QMouseEvent edge_release(QEvent::MouseButtonRelease, edge_position, edge_position,
                           Qt::LeftButton, Qt::NoButton, Qt::NoModifier);
  QApplication::sendEvent(&cube_view, &edge_release);
  expect(nearly(cube_view.viewDirection(), QVector3D(1, 1, 0).normalized()),
         "clicking a view cube edge snaps to the adjacent two-face diagonal view");

  // 点击角点 (+,+,+) 切到三面等轴测斜视，且 up 与视线正交。
  cube_view.setViewPreset(Viewport::ViewPreset::Isometric);
  const QPointF corner_position = cube_view.viewCubeAnchor(Viewport::ViewCubePart::Corner, 7);
  const auto corner_hit = cube_view.viewCubeHitTest(corner_position.toPoint());
  expect(corner_hit.part == Viewport::ViewCubePart::Corner && corner_hit.index == 7,
         "view cube corner anchor hits the expected corner");
  QMouseEvent corner_press(QEvent::MouseButtonPress, corner_position, corner_position,
                           Qt::LeftButton, Qt::LeftButton, Qt::NoModifier);
  QApplication::sendEvent(&cube_view, &corner_press);
  QMouseEvent corner_release(QEvent::MouseButtonRelease, corner_position, corner_position,
                             Qt::LeftButton, Qt::NoButton, Qt::NoModifier);
  QApplication::sendEvent(&cube_view, &corner_release);
  expect(nearly(cube_view.viewDirection(), QVector3D(1, 1, 1).normalized()),
         "clicking a view cube corner snaps to the corner diagonal view");
  expect(std::abs(QVector3D::dotProduct(cube_view.viewDirection(), cube_view.viewUp())) < 1e-4 &&
             std::abs(cube_view.viewUp().length() - 1.0f) < 1e-4,
         "diagonal view keeps a normalized orthogonal up vector");

  // 最小转动回正：轻微偏离正视图且画面带滚转时，点击该面只做小角度旋转并保持滚转。
  const QVector3D near_front = QVector3D(0.08f, -1.0f, 0.04f).normalized();
  const QVector3D rolled_hint(std::sin(0.35f), 0.0f, std::cos(0.35f));
  cube_view.setViewDirection(near_front, rolled_hint);
  const QVector3D rolled_up_before = cube_view.viewUp();
  const QVector3D front_target(0, -1, 0);
  const float front_angle =
      std::acos(std::clamp(QVector3D::dotProduct(near_front, front_target), -1.0f, 1.0f));
  const QVector3D front_axis =
      QVector3D::crossProduct(near_front, front_target).normalized();
  QMatrix4x4 front_rotation;
  front_rotation.rotate(front_angle * 180.0f / 3.14159265358979323846f, front_axis);
  const QVector3D expected_up_after =
      front_rotation.mapVector(rolled_up_before).normalized();
  const QPointF front_face_position =
      cube_view.viewCubeAnchor(Viewport::ViewCubePart::Face, 3);
  const auto front_hit = cube_view.viewCubeHitTest(front_face_position.toPoint());
  expect(front_hit.part == Viewport::ViewCubePart::Face && front_hit.index == 3,
         "near-front view cube face anchor hits front face");
  QMouseEvent front_press(QEvent::MouseButtonPress, front_face_position,
                          front_face_position, Qt::LeftButton, Qt::LeftButton,
                          Qt::NoModifier);
  QApplication::sendEvent(&cube_view, &front_press);
  QMouseEvent front_release(QEvent::MouseButtonRelease, front_face_position,
                            front_face_position, Qt::LeftButton, Qt::NoButton,
                            Qt::NoModifier);
  QApplication::sendEvent(&cube_view, &front_release);
  expect(nearly(cube_view.viewDirection(), front_target),
         "near-front click snaps to the exact front direction");
  expect(std::abs(QVector3D::dotProduct(cube_view.viewUp(), expected_up_after)) > 0.9999 &&
             std::abs(QVector3D::dotProduct(cube_view.viewUp(), QVector3D(0, 0, 1))) < 0.98,
         "minimal-rotation snap preserves current roll instead of resetting preset up");

  // 180° 反向：绕当前屏幕 up 翻转，不产生额外滚转。
  cube_view.setViewDirection({0, 1, 0}, rolled_hint);
  const QVector3D back_up = cube_view.viewUp();
  cube_view.snapViewDirection({0, -1, 0});
  expect(nearly(cube_view.viewDirection(), {0, -1, 0}) &&
             std::abs(QVector3D::dotProduct(cube_view.viewUp(), back_up)) > 0.9999,
         "opposite-direction snap keeps up and avoids roll flip");

  // 双击视角立方体回到等轴测标准视角。
  cube_view.setViewPreset(Viewport::ViewPreset::Front);
  const QPointF double_click_position =
      cube_view.viewCubeAnchor(Viewport::ViewCubePart::Face, 3);
  QMouseEvent double_click(QEvent::MouseButtonDblClick, double_click_position,
                           double_click_position, Qt::LeftButton, Qt::LeftButton,
                           Qt::NoModifier);
  QApplication::sendEvent(&cube_view, &double_click);
  QMouseEvent double_release(QEvent::MouseButtonRelease, double_click_position,
                             double_click_position, Qt::LeftButton, Qt::NoButton,
                             Qt::NoModifier);
  QApplication::sendEvent(&cube_view, &double_release);
  expect(nearly(cube_view.viewDirection(), isometric_direction),
         "double-clicking the view cube restores the isometric view");

  // 任意方向设置与隐藏开关。
  cube_view.setViewDirection({1, -1, 0});
  expect(nearly(cube_view.viewDirection(), QVector3D(1, -1, 0).normalized()) &&
             std::abs(QVector3D::dotProduct(cube_view.viewDirection(), cube_view.viewUp())) < 1e-4,
         "setViewDirection aligns view and keeps orthogonal up");
  cube_view.setViewCubeVisible(false);
  const QPointF hidden_anchor = cube_view.viewCubeAnchor(Viewport::ViewCubePart::Face, 3);
  expect(cube_view.viewCubeHitTest(hidden_anchor.toPoint()).part == Viewport::ViewCubePart::None,
         "hidden view cube ignores pointer hits");
  cube_view.setViewCubeVisible(true);

  if (failures != 0) {
    std::cerr << failures << " GUI pick check(s) failed\n";
    return EXIT_FAILURE;
  }
  std::cout << "gui pick checks passed\n";
  return EXIT_SUCCESS;
}
