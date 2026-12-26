#include "meshflow/paths.hpp"
#include "meshflow/parallel.hpp"
#include <QDialog>
#include <QDialogButtonBox>
#include <QComboBox>
#include <QLineEdit>
#include <QLabel>
#include <QRegularExpression>
#include "MainWindow.hpp"
#include "RegionPreview.hpp"
#include <QSaveFile>
#include "GeometryHints.hpp"

#include <QAction>
#include <QButtonGroup>
#include <QSlider>
#include <QSpinBox>
#include <QSettings>
#include <QDoubleSpinBox>
#include <QStandardPaths>
#include <QApplication>
#include <QClipboard>
#include <QDesktopServices>
#include <QUrl>
#include <QBrush>
#include <QCheckBox>
#include <QColor>
#include <QFileDialog>
#include <QFileInfo>
#include <QFont>
#include <QGroupBox>
#include <QHBoxLayout>
#include <QHeaderView>
#include <QInputDialog>
#include <QMainWindow>
#include <QMenu>
#include <QMessageBox>
#include <QPlainTextEdit>
#include <QProgressBar>
#include <QPushButton>
#include <QSplitter>
#include <QStatusBar>
#include <QSize>
#include <QStyle>
#include <QSizePolicy>
#include <QTabWidget>
#include <QTimer>
#include <QToolButton>
#include <QTreeWidget>
#include <QVBoxLayout>
#include <QVariantList>
#include <QWidget>

#include <nlohmann/json.hpp>

#include <algorithm>
#include <filesystem>
#include <cmath>
#include <fstream>
#include <sstream>
#include <memory>
#include <set>
#include <thread>

#include "Viewport.hpp"
#include "Section.hpp"
#include "Workflow.hpp"
#include "Icons.hpp"
#include "meshflow/meshing.hpp"
#include <QLabel>
#include <QCloseEvent>
#include <QLineEdit>
#include <QDir>
#include <QTemporaryDir>
#include <QFile>
#include <QDateTime>
#include <QSignalBlocker>
#include "meshflow/checks.hpp"
#include "meshflow/export.hpp"
#include "meshflow/geometry.hpp"
#include "meshflow/geometry_cache.hpp"
#include "meshflow/multi_region.hpp"
#include "meshflow/polymesh.hpp"

namespace fs = std::filesystem;
using nlohmann::json;

namespace {

meshflow::PolyMesh loadZone(const fs::path& dir);

constexpr int kGroupsRole = Qt::UserRole + 1;
constexpr int kIndicesRole = Qt::UserRole + 2;
constexpr int kIsCellRole = Qt::UserRole + 3;
constexpr int kQualityLinkRole = Qt::UserRole + 4;
enum MeshView { Exterior, Cutaway, FlatSection, OnePoly };

QString type_name(const std::string& type) {
  if (type=="polyhedron") return "多面体";
  if (type=="tet") return "四面体";
  if (type=="hex") return "六面体";
  if (type=="prism") return "棱柱";
  if (type=="pyramid") return "棱锥";
  return QString::fromStdString(type);
}

fs::path nativePath(const QString& text) { return meshflow::from_utf8(text.toStdString()); }
QString q(const std::string& value) { return QString::fromUtf8(value.c_str()); }

QString format_metric(double value, int decimals = 4) {
  if (!std::isfinite(value)) {
    return QStringLiteral("—");
  }
  const double magnitude = std::abs(value);
  if (magnitude != 0.0 && (magnitude < 1e-4 || magnitude >= 1e7)) {
    return QString::number(value, 'g', 4);
  }
  return QString::number(value, 'f', decimals);
}

QTreeWidgetItem* add_report_row(QTreeWidgetItem* parent, const QString& name,
                                const QString& value, const QString& note = {}) {
  auto* item = new QTreeWidgetItem(parent, QStringList{name, value, note});
  item->setFlags(Qt::ItemIsEnabled | Qt::ItemIsSelectable);
  return item;
}

QTreeWidgetItem* add_report_section(QTreeWidget* tree, const QString& title) {
  auto* section = new QTreeWidgetItem(tree, QStringList{title, {}, {}});
  section->setExpanded(true);
  QFont bold = section->font(0);
  bold.setBold(true);
  section->setFont(0, bold);
  section->setFlags(Qt::ItemIsEnabled);
  return section;
}

fs::path find_file_upward(fs::path directory, const std::string& file_name, int max_levels = 5) {
  for (int level = 0; level < max_levels; ++level) {
    fs::path candidate = directory / file_name;
    std::error_code error;
    if (fs::exists(candidate, error)) {
      return candidate;
    }
    if (!directory.has_parent_path() || directory.parent_path() == directory) {
      break;
    }
    directory = directory.parent_path();
  }
  return {};
}

// interfaces.json 中 side.selection -> side.patch。最终是否属于当前网格由调用方过滤。
std::map<std::string, std::string> load_interface_patch_map(const fs::path& mesh_directory) {
  std::map<std::string, std::string> result;
  const fs::path path = find_file_upward(mesh_directory, "interfaces.json");
  if (path.empty()) {
    return result;
  }
  std::ifstream stream(path);
  if (!stream) {
    return result;
  }
  try {
    const json document = json::parse(stream);
    const auto interfaces = document.find("interfaces");
    if (interfaces == document.end() || !interfaces->is_array()) {
      return result;
    }
    for (const json& interface_entry : *interfaces) {
      for (const char* side_key : {"side_a", "side_b"}) {
        const auto side = interface_entry.find(side_key);
        if (side == interface_entry.end() || !side->is_object()) {
          continue;
        }
        const std::string selection = side->value("selection", std::string{});
        const std::string patch = side->value("patch", std::string{});
        if (!selection.empty() && !patch.empty()) {
          result.emplace(selection, patch);
        }
      }
    }
  } catch (const std::exception&) {
    // GUI 的辅助分组信息不应因可选 JSON 损坏而阻断网格浏览。
  }
  return result;
}

// Produce only the exterior of the retained cells. The cutaway exposes
// original internal faces, not triangles from a decorative clipping plane.
ViewportContent mesh_content(const meshflow::PolyMesh& mesh, int axis = -1, int single = -1, double plane = 0) {
  ViewportContent content;
  std::vector<int> face_group(mesh.faces.size(),-1);
  for (const auto& patch : mesh.patches) {
    const int group = static_cast<int>(content.groups.size());
    content.groups.push_back(q(patch.name));
    for (int i=0; i<patch.count; ++i) {
      const int face = patch.start+i;
      if (face>=0 && face<static_cast<int>(face_group.size())) face_group[face]=group;
    }
  }
  if (content.groups.empty()) content.groups.push_back("boundary");
  content.show_materials = axis>=0 && (!mesh.polygon_stacks.empty() || std::any_of(mesh.cells.begin(), mesh.cells.end(),
      [](const auto& cell) {return cell.type=="prism";}));
  auto polygon = [&](int index, int group, const std::vector<int>& nodes,
                     ViewportContent::Material material=ViewportContent::Patch) {
    // 整个多边形共用一个 Newell 法向做平面着色，非共面四边形/多边形不再
    // 因为扇形三角化而显示成多个受光不同的小三角面。
    meshflow::Vec3 face_normal{};
    for (std::size_t j=0; j<nodes.size(); ++j) {
      const auto& a=mesh.points[static_cast<std::size_t>(nodes[j])];
      const auto& b=mesh.points[static_cast<std::size_t>(nodes[(j+1)%nodes.size()])];
      face_normal.x+=(a.y-b.y)*(a.z+b.z);
      face_normal.y+=(a.z-b.z)*(a.x+b.x);
      face_normal.z+=(a.x-b.x)*(a.y+b.y);
    }
    const double length=meshflow::norm(face_normal);
    if (length>0.0) face_normal=face_normal/length;
    for (std::size_t j=1; j+1<nodes.size(); ++j)
      content.triangles.push_back({{nodes[0],nodes[j],nodes[j+1]},group,index,material,face_normal});
    content.boundary_loops.push_back(nodes);
    content.boundary_groups.push_back(group);
  };
  if (single>=0) {
    // Local point numbering ensures fitView frames this cell, not the entire domain.
    std::map<int,int> index;
    for (int n : mesh.cells[single].nodes) {
      index[n]=static_cast<int>(content.points.size());
      content.points.push_back(mesh.points[n]);
    }
    for (int i : mesh.cell_faces[single]) {
      auto nodes=mesh.faces[i].nodes;
      for (int& n : nodes) n=index.at(n);
      polygon(i,static_cast<int>(content.groups.size())+i%6,nodes);
    }
    return content;
  }
  content.points = mesh.points;
  std::vector<bool> keep(mesh.cells.size(),true);
  if (axis>=0) {
    for (std::size_t i=0; i<mesh.cells.size(); ++i) {
      const auto& cell=mesh.cells[i];
      double x=0;
      for (int n : cell.nodes) x+=component(mesh.points[n],axis);
      keep[i]=x<=plane*cell.nodes.size();
    }
  }
  auto visible = [&](int id) { return id>=0 && id<static_cast<int>(keep.size()) && keep[id]; };
  for (std::size_t i=0; i<mesh.faces.size(); ++i) {
    const auto& face=mesh.faces[i];
    if (face.nodes.size()<3 || visible(face.owner)==visible(face.neighbour)) continue;
    int group=std::max(0,face_group[i]);
    if (face.neighbour>=0) {
      const int cell=visible(face.owner) ? face.owner : face.neighbour;
      group=static_cast<int>(content.groups.size())+cell%6;
    }
    auto material=ViewportContent::Patch;
    if (content.show_materials) {
      const int id=visible(face.owner)?face.owner:face.neighbour;
      const bool transition=mesh.transition_cells.contains(id);
      content.show_transitions|=transition;
      material=transition?ViewportContent::Transition:mesh.is_layer(id)?ViewportContent::Prism:ViewportContent::Core;
    }
    polygon(static_cast<int>(i),group,face.nodes,material);
  }
  return content;
}

ViewportContent geometry_content(const meshflow::GeometryModel& model,
                                  const meshflow::TessellatedGeometry& tessellation) {
  ViewportContent content;
  content.points = tessellation.vertices;
  for (const meshflow::FaceRecord& face : model.faces) {
    content.groups.push_back(q(face.name));
  }
  if (content.groups.empty()) {
    content.groups.push_back("geometry");
  }
  for (const auto& triangle : tessellation.triangles) {
    ViewportContent::Triangle item;
    item.nodes[0] = triangle.nodes[0];
    item.nodes[1] = triangle.nodes[1];
    item.nodes[2] = triangle.nodes[2];
    item.entity = triangle.face_id;
    item.group = std::clamp(triangle.face_id - 1, 0,
                            static_cast<int>(content.groups.size()) - 1);
    content.triangles.push_back(item);
  }
  return content;
}

fs::path first_region_mesh(const fs::path& output) {
  const fs::path assembly = output / "assembly" / "constant" / "polyMesh";
  if (fs::exists(assembly / "faces")) {
    return assembly;
  }
  std::vector<fs::path> candidates;
  const fs::path regions = output / "regions";
  if (fs::is_regular_file(regions/"meshflow-zones.json")) return regions;
  if (fs::is_directory(regions)) {
    for (const fs::directory_entry& entry : fs::directory_iterator(regions)) {
      const fs::path mesh_dir = entry.path() / "constant" / "polyMesh";
      if (fs::exists(mesh_dir / "faces")) {
        candidates.push_back(mesh_dir);
      }
    }
  }
  std::sort(candidates.begin(), candidates.end());
  if (!candidates.empty()) {
    return candidates.front();
  }
  const fs::path single = output / "constant" / "polyMesh";
  if (fs::exists(single / "faces")) {
    return single;
  }
  return {};
}

}  // namespace

MainWindow::MainWindow(QWidget* parent) : QMainWindow(parent) {
  browse_directory_ = QStandardPaths::writableLocation(QStandardPaths::DocumentsLocation);
  if (!QDir(browse_directory_).exists()) browse_directory_ = QDir::homePath();
  buildUi();
  const QRect available = screen()->availableGeometry();
  const int width = std::min(1500, available.width() - 24);
  const int height = std::min(940, available.height() - 24);
  resize(width, height);
  move(available.x() + (available.width() - width) / 2,
       available.y() + (available.height() - height) / 2);
  setWindowTitle("MeshFlow");
}

void MainWindow::buildUi() {
  auto* central = new QWidget(this);
  auto* layout = new QVBoxLayout(central);
  layout->setContentsMargins(0, 0, 0, 0);
  layout->setSpacing(0);

  // ------------------------------------------------------------ Ribbon
  setStyleSheet(R"(
    QMainWindow, QWidget#app { background: #e9edf1; }
    QWidget { font-family: "Microsoft YaHei UI", "Segoe UI"; font-size: 12px; color: #193348; }
    QTabWidget::pane { border: 1px solid #b8c3ce; background: #f2f4f6; }
    QTabBar::tab { padding: 5px 17px; color: #41566b; background:#dce3e9; border-right:1px solid #c1ccd6; }
    QTabBar::tab:selected { background: #f6f8fa; color:#12344d; font-weight:600; border-top:2px solid #d69515; }
    QTreeWidget, QTableWidget, QPlainTextEdit { background:#fff; border:1px solid #c5cfd7; alternate-background-color:#f3f6f9; gridline-color:#d9e0e7; }
    QTreeWidget::item { min-height:22px; padding:1px 3px; }
    QTreeWidget::item:hover { background:#e5edf6; }
    QTreeWidget::item:selected, QTableWidget::item:selected { background:#c1d5e9; color:#0c2b48; }
    QHeaderView::section { padding:4px; border:0; border-bottom:1px solid #bdc9d4; border-right:1px solid #c7d0d9; background:#e4eaf0; }
    QSplitter::handle { background:#c5cfd8; width:4px; height:4px; }
    QLineEdit, QComboBox { min-height:22px; background:#f9fbfe; border:1px solid #aec0d2; border-radius:2px; padding:0 3px; }
    QLineEdit:focus, QComboBox:focus { border:1px solid #2379b5; background:white; }
    QWidget:disabled { color:#7d8c99; }
    QPushButton { padding:4px 9px; background:#fafbfd; border:1px solid #aab9c7; border-radius:2px; }
    QPushButton:hover, QToolButton:hover { border:1px solid #719ec6; background:#d8e9f8; }
    QPushButton:pressed, QToolButton:pressed { background:#c7ddee; }
    QPushButton#runTask { background:#175b91; color:white; border:1px solid #124d7d; font-weight:600; padding:5px 14px; }
    QPushButton#runTask:hover { background:#2671ae; }
    QPushButton#runTask:disabled { color:#7d8c99; background:#e5eaf0; border-color:#c0ccd7; }
    QLabel#workflowMode { min-height:26px; background:#f6f9fc; border:1px solid #bac9d6; font-weight:600; }
    QLabel#taskTitle, QLabel#sceneTitle { background:#d9e2eb; min-height:25px; font-weight:600; color:#153754; }
    QLabel#taskNotice { padding:4px; color:#865300; background:#fff2cd; }
    QLabel#properties { background:#f5f8fa; border:1px solid #bccbd7; padding:8px; min-height:62px; }
    QPlainTextEdit#runLog { font-family:"Consolas", "Microsoft YaHei UI"; padding:4px 7px; }
    QToolButton { border:1px solid transparent; padding:2px 5px; }
    QToolButton:checked { border:1px solid #9ab7cd; background:#d6e8f6; }
    QStatusBar { background:#e4eaf0; border-top:1px solid #bac7d2; }
  )");
  central->setObjectName("app");
  demo_action_ = new QAction(toolIcon(Tool::Cube),"多面体示例",this);
  demo_action_->setObjectName("polyDemo");
  prism_demo_=new QAction(toolIcon(Tool::Layers),"棱柱层示例",this);
  prism_demo_->setObjectName("prismDemo");
  prism_demo_->setToolTip("下拉选择方形流道、圆管、环隙、弯管、针柱阵列或自由曲面");
  auto* examples=new QMenu(this);
  auto example=[&](QString id,QString title) {
    auto* action=examples->addAction(title); action->setObjectName(id+"DemoMenu");
    connect(action,&QAction::triggered,this,[this,id]{loadExample(true,id);});
  };
  example("layers","方形流道 · 四壁"); example("pipe","直圆管 · 外壁"); example("annulus","同轴环隙 · 内外壁");
  examples->addSeparator();
  example("elbow","90° 弯管 · 内外弧"); example("pins","针柱阵列 · 局部压缩");
  example("freeform","双喉自由曲面 · 阶梯减层");
  prism_demo_->setMenu(examples);
  demo_action_->setToolTip("从示例 STEP 生成真实对偶多面体，仅在内存中运行");
  geometry_action_ = new QAction(toolIcon(Tool::Import), "打开几何", this);
  mesh_action_ = new QAction(toolIcon(Tool::Folder), "重开原生网格", this);
  mesh_action_->setToolTip("打开原生 polyMesh 目录或含 meshflow-zones.json 的多区目录，不是 CGNS/VTK 文件。");
  run_action_ = new QAction(toolIcon(Tool::Recipe), "运行配方", this);
  multi_action_ = new QAction(toolIcon(Tool::Recipe), "多区域网格", this);
  multi_action_->setObjectName("multiRegionImportAction");
  multi_action_->setToolTip("导入 STEP/BREP 多实体，先预览公共面和区域设置，确认后再生成");
  quality_action_ = new QAction(toolIcon(Tool::Check), "质量检查", this);
  diagnose_action_ = new QAction(toolIcon(Tool::Check), "表面诊断", this);
  diagnose_action_->setObjectName("surfaceDiagnose");
  diagnose_action_->setToolTip("检查面网格的自由边、多重边、退化与重复三角形，并在视口高亮问题位置");
  export_action_ = new QAction(toolIcon(Tool::Save), "导出 CGNS", this);
  vtk_action_ = new QAction(toolIcon(Tool::Vtk), "导出 VTK", this);
  auto* fit_action = new QAction(toolIcon(Tool::Fit), "适应视图", this);
  auto* clear_action = new QAction(toolIcon(Tool::Clear), "清除选择", this);
  auto* iso_action = new QAction(toolIcon(Tool::Cube), "轴测", this);
  auto* front_action = new QAction("前视", this);
  auto* right_action = new QAction("右视", this);
  auto* top_action = new QAction("顶视", this);
  auto* isolate_action = new QAction(toolIcon(Tool::Isolate), "隔离选中", this);
  auto* show_all_action = new QAction(toolIcon(Tool::All), "显示全部", this);
  auto* edges = new QAction(toolIcon(Tool::Edges), "显示网格边", this);
  edges->setCheckable(true); edges->setChecked(true);
  auto* flow = new QAction(toolIcon(Tool::Flow), "工作流程", this);
  auto* outline = new QAction(toolIcon(Tool::Outline), "模型树", this);
  auto* surface = new QAction(toolIcon(Tool::Surface), "面网格", this);
  auto* volume = new QAction(toolIcon(Tool::Mesh), "体网格", this);
  auto* bounds = new QAction(toolIcon(Tool::Bounds), "边界", this);
  auto* layers = new QAction(toolIcon(Tool::Layers), "边界层", this);
  auto* ribbon = new QTabWidget;
  ribbon->setObjectName("ribbon");
  ribbon->setDocumentMode(true);
  ribbon->setFixedHeight(109);
  ribbon->setStyleSheet(R"(
    QTabWidget#ribbon::pane { border:0; border-bottom:1px solid #9aafc1; background:#f1f3f6; }
    QTabWidget#ribbon QTabBar { background:#1b344a; }
    QTabWidget#ribbon QTabBar::tab { background:#1b344a; color:#f4f8fb; border:0; padding:5px 22px; }
    QTabWidget#ribbon QTabBar::tab:selected { background:#f1f3f6; color:#122e47; border-top:2px solid #f3ae23; }
    QWidget#strip { background:#f1f3f6; }
    QWidget#cluster { border-right:1px solid #c2cbd5; }
    QLabel#caption { color:#617185; font-size:11px; }
    QLabel#brand { color:#ffe09c; background:#1b344a; padding:4px 14px; font-weight:bold; }
  )");
  auto* brand = new QLabel("meshflow    /    MESHING");
  brand->setObjectName("brand");
  ribbon->setCornerWidget(brand);
  auto* titleBar = new QWidget;
  titleBar->setObjectName("ribbonBar");
  titleBar->setStyleSheet("QWidget#ribbonBar {background:#1b344a;}");
  auto* barLayout = new QVBoxLayout(titleBar);
  barLayout->setContentsMargins(0,0,0,0);
  barLayout->addWidget(ribbon);
  titleBar->setFixedHeight(ribbon->height());
  auto make_button = [](QAction* action, bool compact = false) {
    auto* button = new QToolButton;
    button->setDefaultAction(action);
    button->setToolTip(action->toolTip());
    if (action->menu()) button->setPopupMode(QToolButton::MenuButtonPopup);
    button->setToolButtonStyle(compact && !action->icon().isNull() ? Qt::ToolButtonIconOnly :
                              action->icon().isNull() ? Qt::ToolButtonTextOnly : Qt::ToolButtonTextUnderIcon);
    button->setIconSize(compact ? QSize(19,19) : QSize(24,24));
    if (compact) button->setFixedSize(36,30);
    else button->setFixedHeight(52);
    return button;
  };
  auto strip = [&](const QString& name) {
    auto* page = new QWidget;
    page->setObjectName("strip");
    ribbon->addTab(page, name);
    auto* row = new QHBoxLayout(page);
    row->setContentsMargins(3,2,3,3); row->setSpacing(0);
    return row;
  };
  auto group = [&](QHBoxLayout* row, const QString& name, QList<QAction*> actions) {
    auto* block = new QWidget;
    block->setObjectName("cluster");
    auto* col = new QVBoxLayout(block);
    col->setContentsMargins(5,0,6,0); col->setSpacing(0);
    auto* tools = new QHBoxLayout;
    tools->setSpacing(0);
    for (auto* action : actions) tools->addWidget(make_button(action));
    col->addLayout(tools);
    auto* caption = new QLabel(name);
    caption->setObjectName("caption");
    col->addWidget(caption,0,Qt::AlignCenter);
    row->addWidget(block);
  };
  auto* home = strip("网格划分");
  group(home,"文件",{geometry_action_,mesh_action_,run_action_,multi_action_});
  group(home,"工作区",{flow,outline});
  group(home,"示例",{demo_action_,prism_demo_});
  group(home,"网格任务",{surface,bounds,layers,volume});
  // 并行核心数：后续所有网格/后端任务统一使用所选线程数。
  auto* parallel_block = new QWidget;
  parallel_block->setObjectName("cluster");
  auto* parallel_col = new QVBoxLayout(parallel_block);
  parallel_col->setContentsMargins(5,0,6,0); parallel_col->setSpacing(0);
  parallel_threads_ = new QSpinBox;
  parallel_threads_->setObjectName("parallelThreads");
  parallel_threads_->setRange(1, std::max(1, meshflow::hardware_threads()));
  QSettings preferences(QSettings::IniFormat, QSettings::UserScope, "MeshFlow", "Parallel");
  parallel_threads_->setValue(preferences.value("threads", meshflow::parallel_threads()).toInt());
  meshflow::set_parallel_threads(parallel_threads_->value());
  parallel_threads_->setSuffix(" 线程");
  parallel_threads_->setToolTip("生成面网格/体网格及后端任务使用的并行核心数（不超过本机逻辑核心数）");
  parallel_threads_->setFixedHeight(32);
  parallel_col->addWidget(parallel_threads_, 0, Qt::AlignVCenter);
  auto* parallel_caption = new QLabel("并行线程数");
  parallel_caption->setObjectName("caption");
  parallel_col->addWidget(parallel_caption, 0, Qt::AlignCenter);
  home->addWidget(parallel_block);
  group(home,"检查与输出",{quality_action_,diagnose_action_,export_action_,vtk_action_});
  home->addStretch();
  auto* view = strip("视图");
  group(view,"标准视角",{iso_action,front_action,right_action,top_action});
  group(view,"图形显示",{edges,fit_action,clear_action,isolate_action,show_all_action});
  view->addStretch();
  auto* horizontal_splitter = new QSplitter(Qt::Horizontal);
  horizontal_splitter->setChildrenCollapsible(false);
  side_ = new QTabWidget;
  side_->setObjectName("navigator");
  side_->setMinimumWidth(306);
  workflow_ = new Workflow;
  side_->addTab(workflow_,"工作流程");
  auto* outline_page = new QWidget;
  auto* outline_layout = new QVBoxLayout(outline_page);
  outline_layout->setContentsMargins(5,5,5,5);
  filter_ = new QLineEdit;
  filter_->setPlaceholderText("筛选名称或类型…");
  filter_->setClearButtonEnabled(true);
  outline_layout->addWidget(filter_);
  tree_ = new QTreeWidget;
  tree_->setObjectName("modelTree");
  tree_->setColumnCount(2);
  tree_->setHeaderLabels({"名称", "详情"});
  tree_->setIndentation(14);
  tree_->setSelectionMode(QAbstractItemView::ExtendedSelection);
  tree_->header()->setSectionResizeMode(0, QHeaderView::Stretch);
  tree_->header()->setSectionResizeMode(1, QHeaderView::Interactive);
  tree_->setColumnWidth(1, 143);
  outline_layout->addWidget(tree_,1);
  properties_ = new QLabel("选中面或边界查看属性");
  properties_->setObjectName("properties");
  properties_->setTextFormat(Qt::PlainText);
  properties_->setWordWrap(true);
  properties_->setSizePolicy(QSizePolicy::Ignored, QSizePolicy::Preferred);
  outline_layout->addWidget(properties_);
  side_->addTab(outline_page,"大纲视图");
  horizontal_splitter->addWidget(side_);
  auto* vertical_splitter = new QSplitter(Qt::Vertical);
  auto* graphics = new QWidget;
  auto* graphics_layout = new QVBoxLayout(graphics);
  graphics_layout->setContentsMargins(0,0,0,0); graphics_layout->setSpacing(0);
  scene_ = new QLabel("  图形  1    /    未载入模型");
  scene_->setObjectName("sceneTitle");
  scene_->setTextFormat(Qt::PlainText);
  scene_->setSizePolicy(QSizePolicy::Ignored, QSizePolicy::Preferred);
  auto* scene_bar = new QWidget;
  scene_bar->setObjectName("sceneBar");
  scene_bar->setStyleSheet("QWidget#sceneBar { background:#d9e2eb; } QToolButton:checked { color:white; background:#225a86; border-color:#225a86; }");
  auto* scene_row = new QHBoxLayout(scene_bar);
  scene_row->setContentsMargins(0,2,5,2);
  zone_picker_ = new QComboBox;
  zone_picker_->setObjectName("meshZonePicker");
  zone_picker_->setToolTip("切换检查的网格区。CGNS 将导出全部区；VTK 仅当前区。");
  scene_row->addWidget(zone_picker_);
  zone_picker_->hide();
  connect(zone_picker_, &QComboBox::activated, this, [this](int row) {
    if (running_ || row < 0 || row >= static_cast<int>(zones_.size())) return;
    const auto path = zones_[row].second;
    if (path == current_mesh_directory_) return;
    // Keep the selector consistent with the visible mesh if loading fails.
    for (int i = 0; i < static_cast<int>(zones_.size()); ++i)
      if (zones_[i].second == current_mesh_directory_) zone_picker_->setCurrentIndex(i);
    background("正在读取网格区 " + q(zones_[row].first), [this, row, path] {
      auto mesh = std::make_shared<meshflow::PolyMesh>(loadZone(path));
      return [this, row, path, mesh] {
        zone_picker_->setCurrentIndex(row);
        displayMesh(std::move(*mesh), path, false);
      };
    });
  });
  scene_row->addWidget(scene_,1);
  mesh_views_=new QWidget;
  auto* options=new QHBoxLayout(mesh_views_);
  options->setContentsMargins(0,0,0,0); options->setSpacing(3);
  display_mode_=new QButtonGroup(this);
  auto mode = [&](int id,const QString& text,const QString& tip) {
    auto* button=new QToolButton;
    button->setText(text); button->setCheckable(true); button->setToolTip(tip);
    display_mode_->addButton(button,id); options->addWidget(button);
  };
  mode(Exterior,"外表面","显示完整体网格的外边界");
  mode(Cutaway,"剖切 X","按单元中心移除一侧，露出真实内部面；右侧可切换方向");
  mode(FlatSection,"截面 X","与网格求交，单击截面查看单元；右侧可切换方向或输入坐标");
  mode(OnePoly,"单个多面体","逐个显示真实多面体单元，不改变导出范围");
  display_mode_->button(Exterior)->setChecked(true);
  cut_axis_=new QComboBox;
  cut_axis_->setObjectName("cutAxis");cut_axis_->addItems({"X","Y","Z"});
  cut_axis_->setToolTip("截面法向 / 剖切轴");
  cut_mm_=new QDoubleSpinBox;
  cut_mm_->setObjectName("cutMillimeters");cut_mm_->setKeyboardTracking(false);
  cut_mm_->setDecimals(5);cut_mm_->setSuffix(" mm");cut_mm_->setToolTip("平面在模型坐标系中的位置（毫米）");
  options->addWidget(cut_axis_);options->addWidget(cut_mm_);
  cut_position_=new QSlider(Qt::Horizontal);
  cut_position_->setObjectName("cutPosition"); cut_position_->setFixedWidth(112);
  cut_position_->setRange(1,99); cut_position_->setValue(50); cut_position_->setTracking(false);
  poly_index_=new QSpinBox;
  poly_index_->setObjectName("polyIndex"); poly_index_->setKeyboardTracking(false);
  poly_index_->setToolTip("多面体序号，左侧标题显示真实单元编号");
  options->addWidget(cut_position_); options->addWidget(poly_index_);
  scene_row->addWidget(mesh_views_); mesh_views_->hide();
  connect(display_mode_,&QButtonGroup::idClicked,this,[this]{refreshMeshView(true);});
  connect(cut_axis_,&QComboBox::currentIndexChanged,this,[this]{setPlaneRange();refreshMeshView(true);});
  connect(cut_position_,&QSlider::valueChanged,this,[this](int percent){
    const QSignalBlocker guard(cut_mm_);
    cut_mm_->setValue(cut_mm_->minimum()+(cut_mm_->maximum()-cut_mm_->minimum())*percent/100.);
    refreshMeshView(false);
  });
  connect(cut_mm_,&QDoubleSpinBox::valueChanged,this,[this](double value){
    const QSignalBlocker guard(cut_position_);
    const double span=cut_mm_->maximum()-cut_mm_->minimum();
    if (span>0)cut_position_->setValue(qRound(100*(value-cut_mm_->minimum())/span));
    refreshMeshView(false);
  });
  connect(poly_index_,&QSpinBox::valueChanged,this,[this]{refreshMeshView(true);});
  graphics_layout->addWidget(scene_bar);
  auto* stage = new QHBoxLayout;
  stage->setSpacing(0);
  viewport_ = new Viewport;
  viewport_->setObjectName("viewport");
  stage->addWidget(viewport_,1);
  auto* rail = new QVBoxLayout;
  rail->setContentsMargins(2,3,2,3); rail->setSpacing(2);
  for (auto* action : {fit_action,iso_action,front_action,right_action,top_action,edges,
                       isolate_action,show_all_action,clear_action}) rail->addWidget(make_button(action,true));
  rail->addStretch(); stage->addLayout(rail);
  graphics_layout->addLayout(stage,1);
  vertical_splitter->addWidget(graphics);
  horizontal_splitter->addWidget(vertical_splitter);
  horizontal_splitter->setStretchFactor(0, 0);
  horizontal_splitter->setStretchFactor(1, 1);
  horizontal_splitter->setSizes({368, 1072});

  log_ = new QPlainTextEdit;
  log_->setObjectName("runLog");
  log_->setReadOnly(true);
  log_->setMinimumHeight(84);
  log_->setMaximumBlockCount(5000);
  log_->setPlaceholderText("运行日志…");

  quality_tree_ = new QTreeWidget;
  quality_tree_->setObjectName("qualityTree");
  quality_tree_->setColumnCount(3);
  quality_tree_->setHeaderLabels({"项目", "数值", "阈值 / 说明"});
  quality_tree_->setMinimumHeight(84);
  quality_tree_->setColumnWidth(0, 230);
  quality_tree_->setColumnWidth(1, 170);
  quality_tree_->header()->setSectionResizeMode(0, QHeaderView::Stretch);
  quality_tree_->header()->setSectionResizeMode(1, QHeaderView::Interactive);
  quality_tree_->setColumnWidth(1,240);
  connect(quality_tree_, &QTreeWidget::itemDoubleClicked, this, &MainWindow::locateQuality);
  quality_tree_->header()->setSectionResizeMode(2, QHeaderView::Stretch);

  bottom_tabs_ = new QTabWidget;
  bottom_tabs_->setObjectName("bottomTabs");
  bottom_tabs_->addTab(log_, "运行日志");
  bottom_tabs_->addTab(quality_tree_, "质量报告");

  save_quality_button_ = new QPushButton("另存 JSON", bottom_tabs_);
  save_quality_button_->setObjectName("saveQualityButton");
  save_quality_button_->setEnabled(false);
  bottom_tabs_->setCornerWidget(save_quality_button_, Qt::TopRightCorner);
  connect(save_quality_button_, &QPushButton::clicked, this, [this] {
    if (last_quality_json_.empty()) {
      return;
    }
    const QString suggested =
        current_mesh_directory_.empty()
            ? QDir(browse_directory_).filePath("quality.json")
            : QString::fromStdString(
                  meshflow::utf8(current_mesh_directory_.parent_path() / "quality_gui.json"));
    const QString path = QFileDialog::getSaveFileName(
        this, "保存质量报告 JSON", suggested, "JSON (*.json)");
    if (path.isEmpty()) {
      return;
    }
    std::ofstream output(nativePath(path), std::ios::binary | std::ios::trunc);
    if (!output) {
      QMessageBox::warning(this, "保存失败", "无法写入所选文件。");
      return;
    }
    output << last_quality_json_;
    appendLog(QString("质量报告 JSON 已保存：%1").arg(path));
    statusBar()->showMessage("质量报告已保存", 4000);
  });

  vertical_splitter->setChildrenCollapsible(false);
  vertical_splitter->addWidget(bottom_tabs_);
  vertical_splitter->setStretchFactor(0, 3);
  vertical_splitter->setStretchFactor(1, 1);
  vertical_splitter->setSizes({680, 180});

  layout->addWidget(titleBar);
  layout->addWidget(horizontal_splitter,1);

  // One receipt for all export entry points, outside the tab and workflow scroll areas.
  receipt_ = new QWidget;
  receipt_->setObjectName("exportResult");
  auto* links = new QHBoxLayout(receipt_);
  links->setContentsMargins(10,4,10,4);
  export_info_ = new QLabel;
  export_info_->setObjectName("exportReceipt");
  export_info_->setTextFormat(Qt::PlainText);
  export_info_->setTextInteractionFlags(Qt::TextSelectableByMouse);
  export_info_->setWordWrap(true);
  export_info_->setSizePolicy(QSizePolicy::Ignored, QSizePolicy::Preferred);
  links->addWidget(export_info_,1);
  auto* copy = new QPushButton("复制路径"); copy->setObjectName("copyExportPath");
  auto* open = new QPushButton("打开文件夹"); open->setObjectName("openExportFolder");
  links->addWidget(copy);
  links->addWidget(open);
  connect(copy, &QPushButton::clicked, this, [this] {
    if (!export_path_.isEmpty()) QApplication::clipboard()->setText(export_path_);
  });
  connect(open, &QPushButton::clicked, this, [this] {
    if (!export_path_.isEmpty() && !QDesktopServices::openUrl(QUrl::fromLocalFile(QFileInfo(export_path_).absolutePath())))
      statusBar()->showMessage("未能打开文件夹，请复制路径后在资源管理器中查看。", 8000);
  });
  layout->addWidget(receipt_);
  receipt_->hide();
  setCentralWidget(central);

  connect(demo_action_,&QAction::triggered,this,[this]{loadExample(false);});
  connect(prism_demo_,&QAction::triggered,this,[this]{loadExample(true);});
  connect(geometry_action_, &QAction::triggered, this, &MainWindow::onOpenGeometry);
  connect(mesh_action_, &QAction::triggered, this, &MainWindow::onOpenMesh);
  connect(run_action_, &QAction::triggered, this, &MainWindow::onRunRecipe);
  connect(multi_action_, &QAction::triggered, this, [this] {
    if (running_) return;
    const QString path = QFileDialog::getOpenFileName(
        this, "打开多区域 STEP / BREP 几何", browse_directory_,
        "Geometry (*.step *.stp *.brep);;All files (*.*)");
    if (path.isEmpty()) return;
    browse_directory_ = QFileInfo(path).absolutePath();
    const QString output = QFileDialog::getExistingDirectory(
        this, "选择多区域输出父目录", browse_directory_);
    if (output.isEmpty()) return;
    importMultiRegion(path, output);
  });
  connect(quality_action_, &QAction::triggered, this, &MainWindow::onCheckQuality);
  connect(diagnose_action_, &QAction::triggered, this, &MainWindow::diagnoseSurface);
  connect(export_action_, &QAction::triggered, this, &MainWindow::onExportCgns);
  connect(vtk_action_, &QAction::triggered, this, [this]{ exportMesh(true); });
  connect(edges, &QAction::toggled, viewport_, &Viewport::setShowEdges);
  connect(flow, &QAction::triggered, this, [this]{ side_->setCurrentIndex(0); });
  connect(outline, &QAction::triggered, this, [this]{ side_->setCurrentIndex(1); });
  auto jump = [this](QAction* action, Workflow::Step step) {
    connect(action, &QAction::triggered, this, [this, step] {
      side_->setCurrentIndex(0); workflow_->goTo(step);
    });
  };
  jump(surface, Workflow::Surface); jump(bounds, Workflow::Boundaries);
  jump(layers, Workflow::Layers); jump(volume, Workflow::Volume);
  connect(workflow_, &Workflow::importRequested, this, [this](const QString& path){
    if (path.isEmpty()) onOpenGeometry(); else loadGeometryFile(path);
  });
  connect(workflow_, &Workflow::surfaceRequested, this, &MainWindow::generateSurface);
  connect(workflow_, &Workflow::volumeRequested, this, &MainWindow::generateVolume);
  // 并行核心数实时写入全局设置与配方序列化来源。
  workflow_->setParallelThreadsSpinBox(parallel_threads_);
  connect(parallel_threads_, &QSpinBox::valueChanged, this, [this](int value) {
    meshflow::set_parallel_threads(value);
    QSettings(QSettings::IniFormat, QSettings::UserScope, "MeshFlow", "Parallel").setValue("threads", value);
  });
  connect(workflow_, &Workflow::qualityRequested, this, &MainWindow::onCheckQuality);
  connect(workflow_, &Workflow::exportRequested, this, &MainWindow::exportMesh);
  connect(workflow_, &Workflow::revertRequested, this, [this](bool showSurface) {
    if (!showSurface) surface_ = {};
    showGeometry(showSurface);
    appendLog("回退编辑：已停止使用旧体网格，磁盘上的案例仍保留。");
  });
  connect(workflow_, &Workflow::previewWalls, this, [this](const std::vector<int>& groups) {
    if (!current_mesh_) viewport_->setSelectedGroups(groups);
  });
  connect(workflow_, &Workflow::localFacesSelected, this, [this](const std::vector<int>& groups) {
    if (current_mesh_) return;
    selectTreeGroups(groups); viewport_->setSelectedGroups(groups); updateProperties();
  });
  connect(workflow_, &Workflow::locateQualityRequested, this, [this](bool worst) {
    QTreeWidgetItem* selected=nullptr;
    for (QTreeWidgetItemIterator it(quality_tree_); *it; ++it) {
      const int role=(*it)->data(0,kQualityLinkRole).toInt();
      if (role==(worst ? 3 : 1)) { selected=*it; break; }
      if (!worst && !selected && role==2) selected=*it;
    }
    if (!selected) return;
    bottom_tabs_->setCurrentWidget(quality_tree_);
    if (selected->parent()) selected->parent()->setExpanded(true);
    quality_tree_->setCurrentItem(selected);
    quality_tree_->scrollToItem(selected);
    locateQuality(selected);
  });
  connect(workflow_, &Workflow::faceSelected, this, [this](int group) {
    if (current_mesh_) return;
    selectTreeGroup(group); viewport_->setSelectedGroup(group); updateProperties();
  });
  connect(filter_, &QLineEdit::textChanged, this, [this](const QString& text) {
    auto apply = [&](auto& self, QTreeWidgetItem* item) -> bool {
      bool show = text.isEmpty() || item->text(0).contains(text,Qt::CaseInsensitive) ||
                  item->text(1).contains(text,Qt::CaseInsensitive);
      for (int i=0; i<item->childCount(); ++i) show |= self(self,item->child(i));
      item->setHidden(!show);
      if (show && !text.isEmpty()) item->setExpanded(true);
      return show;
    };
    for (int i=0; i<tree_->topLevelItemCount(); ++i) apply(apply,tree_->topLevelItem(i));
  });
  connect(tree_, &QTreeWidget::itemChanged, this, [this](QTreeWidgetItem* item, int column) {
    if (column || !item->data(0,Qt::UserRole).isValid()) return;
    std::vector<int> hidden;
    for (int i=0; i<static_cast<int>(group_items_.size()); ++i) {
      if (group_items_[i] && group_items_[i]->checkState(0) == Qt::Unchecked) hidden.push_back(i);
    }
    viewport_->setHiddenGroups(hidden);
    // 刚被隐藏的面若仍选中，Viewport 会把它移出选择；同步树选择与属性面板，
    // 避免隐藏后面仍显示为选中并参与重命名/属性统计。
    selectTreeGroups(viewport_->selectedGroups());
    if (!current_mesh_) workflow_->pickedGroups(viewport_->selectedGroups());
    updateProperties();
  });
  connect(fit_action, &QAction::triggered, this, [this] {
    viewport_->fitView();
    viewport_->update();
  });
  connect(iso_action, &QAction::triggered, this, [this] {
    viewport_->setViewPreset(Viewport::ViewPreset::Isometric);
  });
  connect(front_action, &QAction::triggered, this, [this] {
    viewport_->setViewPreset(Viewport::ViewPreset::Front);
  });
  connect(right_action, &QAction::triggered, this, [this] {
    viewport_->setViewPreset(Viewport::ViewPreset::Right);
  });
  connect(top_action, &QAction::triggered, this, [this] {
    viewport_->setViewPreset(Viewport::ViewPreset::Top);
  });
  clear_action->setObjectName("clearSelectionAction");
  connect(clear_action, &QAction::triggered, this, [this] {
    workflow_->pickedGroups({});
    viewport_->setSelectedGroup(-1);
    viewport_->setHighlights({});
    tree_->clearSelection();
  });
  connect(isolate_action, &QAction::triggered, this, &MainWindow::isolateTreeSelection);
  connect(show_all_action, &QAction::triggered, this, &MainWindow::showAllGroups);

  tree_->setContextMenuPolicy(Qt::CustomContextMenu);
  connect(tree_, &QTreeWidget::customContextMenuRequested, this,
          [this, isolate_action, show_all_action](const QPoint& position) {
            const auto selected = selectedTreeGroups();
            QMenu menu(tree_);
            menu.addAction(isolate_action);
            menu.addAction(show_all_action);
            menu.addSeparator();
            QAction* hide = menu.addAction(QString("隐藏所选 (%1)").arg(selected.size()));
            hide->setEnabled(!selected.empty());
            QAction* rename = menu.addAction(QString("重命名所选… (%1)").arg(selected.size()));
            rename->setEnabled(!selected.empty() && !current_mesh_ && current_geometry_);
            QAction* chosen = menu.exec(tree_->viewport()->mapToGlobal(position));
            if (chosen == hide) hideSelectedGroups();
            else if (chosen == rename) renameSelectedFaces();
          });
  connect(tree_, &QTreeWidget::itemDoubleClicked, this,
          [this](QTreeWidgetItem* item, int) {
            if (item != nullptr &&
                (item->data(0, kGroupsRole).isValid() || item->data(0, Qt::UserRole).isValid())) {
              isolateTreeSelection();
            }
          });

  connect(tree_, &QTreeWidget::itemSelectionChanged, this,
          &MainWindow::onTreeSelectionChanged);
  connect(viewport_, &Viewport::entityPicked, this, &MainWindow::onEntityPicked);
  connect(viewport_, &Viewport::nothingPicked, this, &MainWindow::onNothingPicked);
  connect(viewport_, &Viewport::selectionChanged, this, &MainWindow::onViewportSelectionChanged);
  connect(viewport_, &Viewport::contextMenuRequested, this, &MainWindow::onViewportContextMenu);

  progress_ = new QProgressBar;
  progress_->setRange(0, 0);
  progress_->setFixedWidth(180);
  progress_->setTextVisible(false);
  progress_->setVisible(false);
  statusBar()->addPermanentWidget(progress_);
  busy_elapsed_ = new QLabel;
  busy_elapsed_->setObjectName("busyElapsed");
  busy_elapsed_->setStyleSheet("color:#486579; padding:0 6px;");
  busy_elapsed_->setVisible(false);
  statusBar()->addPermanentWidget(busy_elapsed_);
  busy_timer_ = new QTimer(this);
  busy_timer_->setInterval(500);
  connect(busy_timer_, &QTimer::timeout, this, [this] {
    if (!running_ || busy_elapsed_ == nullptr) return;
    const qint64 seconds = busy_clock_.elapsed() / 1000;
    busy_elapsed_->setText(QString("已用 %1:%2")
                               .arg(seconds / 60, 2, 10, QChar('0'))
                               .arg(seconds % 60, 2, 10, QChar('0')));
  });
  auto* hint = new QLabel(
      "  左键旋转 / 单击选面 / Ctrl 框选 / Shift 追加     右键隐藏·重命名     视角方块点击面/棱/角切换 · 双击回正     中键或右键拖动平移     滚轮缩放   ");
  hint->setToolTip("右下角视角立方体：点击面切换到正视图，点击棱边切换到相邻面斜视，点击角点切换到三面斜视，双击回到等轴测并适配窗口");
  statusBar()->addPermanentWidget(hint);
  setBusy(false, "就绪");
  appendLog("水密几何工作流程已就绪。导入 CAD 开始划分，或打开已有网格。 ");
}

void MainWindow::appendLog(const QString& text) {
  log_->appendPlainText(text);
}

void MainWindow::setBusy(bool busy, const QString& status) {
  running_ = busy;
  for (auto* action : {run_action_, geometry_action_, mesh_action_, multi_action_, demo_action_, prism_demo_}) action->setEnabled(!busy);
  for (auto* action : {export_action_, vtk_action_, quality_action_})
    action->setEnabled(!busy && current_mesh_.has_value());
  if (diagnose_action_) {
    diagnose_action_->setEnabled(!busy && current_geometry_.has_value());
  }
  workflow_->setEnabled(!busy);
  mesh_views_->setEnabled(!busy);
  zone_picker_->setEnabled(!busy);
  progress_->setVisible(busy);
  if (busy_elapsed_ != nullptr) {
    busy_elapsed_->setVisible(busy);
    if (busy) {
      busy_clock_.restart();
      busy_elapsed_->setText("已用 0:00");
    }
  }
  if (busy_timer_ != nullptr) {
    if (busy) {
      if (!busy_timer_->isActive()) busy_timer_->start();
    } else {
      busy_timer_->stop();
    }
  }
  statusBar()->showMessage(status);
  if (busy) { bottom_tabs_->setCurrentWidget(log_); appendLog(status); }
}

void MainWindow::closeEvent(QCloseEvent* event) {
  if (running_) {
    event->ignore();
    statusBar()->showMessage("正在处理网格，请等待任务结束后再关闭。");
  } else QMainWindow::closeEvent(event);
}

// 所有 OCCT/gmsh 工作串行进行。worker_ 析构时先 join，避免关闭窗口后访问悬空 this。
void MainWindow::background(const QString& label, std::function<Completion()> work) {
  if (running_) return;
  setBusy(true, label);
  worker_ = std::jthread([this, work = std::move(work)] {
    Completion complete;
    QString error;
    std::vector<std::string> conflicts;
    try { complete = work(); }
    catch (const meshflow::LayerCollision& e) {error=q(e.what()); conflicts=e.walls;}
    catch (const std::exception& e) { error = QString::fromUtf8(e.what()); }
    catch (const std::string& e) { error = q(e); }
    catch (...) { error = "几何或网格引擎返回未知错误"; }
    QMetaObject::invokeMethod(this, [this, complete = std::move(complete), error, conflicts]() mutable {
      setBusy(false, "就绪");
      if (error.isEmpty() && complete) {
        try { complete(); return; }
        catch (const std::exception& e) { error = QString::fromUtf8(e.what()); }
      }
      appendLog("任务失败：" + error);
      statusBar()->showMessage("任务失败，详见运行日志");
      if (!conflicts.empty() && current_geometry_ && !current_mesh_) {
        std::vector<int> groups;
        for (const auto& f:current_geometry_->faces)
          if (std::find(conflicts.begin(),conflicts.end(),f.name)!=conflicts.end()) groups.push_back(f.id-1);
        viewport_->setSelectedGroups(groups);
      }
      workflow_->fail(error);
    }, Qt::QueuedConnection);
  });
}

void MainWindow::diagnoseSurface() {
  if (running_) return;
  if (!current_geometry_ || surface_.triangles.empty()) {
    statusBar()->showMessage("请先生成面网格后再执行表面诊断", 4000);
    appendLog("表面诊断：当前没有面网格，请先在“生成面网格”步骤生成面网格。");
    return;
  }
  if (!surface_diagnostics_) surface_diagnostics_ = meshflow::diagnose_surface(surface_);
  const auto& diagnostics = *surface_diagnostics_;
  std::vector<std::vector<meshflow::Vec3>> loops;
  auto add_edge = [&](const std::array<int, 2>& edge) {
    const std::size_t a = static_cast<std::size_t>(edge[0]);
    const std::size_t b = static_cast<std::size_t>(edge[1]);
    if (a >= surface_.vertices.size() || b >= surface_.vertices.size()) return;
    loops.push_back({surface_.vertices[a], surface_.vertices[b]});
  };
  for (const auto& edge : diagnostics.free_edge_nodes) add_edge(edge);
  for (const auto& edge : diagnostics.multi_edge_nodes) add_edge(edge);
  auto add_face = [&](int face) {
    if (face < 0 || face >= static_cast<int>(surface_.triangles.size())) return;
    const auto& triangle = surface_.triangles[static_cast<std::size_t>(face)];
    std::vector<meshflow::Vec3> loop;
    for (int node : triangle.nodes) {
      if (node >= 0 && node < static_cast<int>(surface_.vertices.size())) {
        loop.push_back(surface_.vertices[static_cast<std::size_t>(node)]);
      }
    }
    if (loop.size() == 3) loops.push_back(std::move(loop));
  };
  for (int face : diagnostics.degenerate_faces) add_face(face);
  for (int face : diagnostics.duplicate_faces) add_face(face);
  viewport_->setHighlights(std::move(loops));
  const QString summary =
      QString("表面诊断：%1 三角形 · 自由边 %2 · 多重边 %3 · 退化 %4 · 重复 %5 · %6")
          .arg(diagnostics.triangles)
          .arg(diagnostics.free_edges)
          .arg(diagnostics.multi_edges)
          .arg(diagnostics.degenerate_triangles)
          .arg(diagnostics.duplicate_triangles)
          .arg(diagnostics.watertight ? "水密" : "存在需修复项");
  appendLog(summary);
  statusBar()->showMessage(summary + "（问题边/面已在视口高亮，清除选择可取消）", 10000);
}

void MainWindow::locateQuality(QTreeWidgetItem* item) {
  if (!current_mesh_ || !item || running_) return;
  const auto ids=item->data(0,kIndicesRole).toList();
  if (ids.empty()) return;
  if (display_mode_->checkedId()!=Exterior) display_mode_->button(Exterior)->click();
  const auto& mesh=*current_mesh_;
  std::vector<std::vector<meshflow::Vec3>> loops;
  auto add=[&](int face) {
    if (face<0 || face>=static_cast<int>(mesh.faces.size())) return;
    auto& loop=loops.emplace_back();
    for (int n : mesh.faces[face].nodes) loop.push_back(mesh.points[n]);
  };
  const bool cells=item->data(0,kIsCellRole).toBool();
  for (const auto& value : ids) {
    const int id=value.toInt();
    if (!cells) add(id);
    else if (id>=0 && id<static_cast<int>(mesh.cell_faces.size()))
      for (int face : mesh.cell_faces[id]) add(face);
  }
  viewport_->setHighlights(std::move(loops));
  statusBar()->showMessage(QString("%1  ·  高亮 %2 个%3（含内部实体） · 清除选择可取消")
      .arg(item->text(0)).arg(ids.size()).arg(cells ? "单元" : "面"),10000);
}

void MainWindow::recordFailedZone(const fs::path& dir) {
  failed_zones_.insert(dir);
  if (export_path_.isEmpty() || (receipt_vtk_ && dir!=current_mesh_directory_) || receipt_flagged_) return;
  receipt_flagged_=true;
  export_info_->setText("后续质检未通过，请勿用于求解 · " + export_info_->text());
  export_info_->setStyleSheet("color:#a32121;");
}

void MainWindow::displayQualityReport(const meshflow::CheckReport& report,
                                      const QString& source) {
  if (quality_tree_ == nullptr || bottom_tabs_ == nullptr) {
    return;
  }

  viewport_->setHighlights({});
  quality_tree_->clear();
  if (!report.pass) recordFailedZone(current_mesh_directory_);
  last_quality_json_ = report.to_json();
  if (save_quality_button_ != nullptr) {
    save_quality_button_->setEnabled(true);
  }
  const auto& topology = report.topology;
  const auto& metrics = report.metrics;
  const auto& criteria = report.criteria;

  int error_count = 0;
  int warning_count = 0;
  for (const meshflow::Violation& violation : report.violations) {
    if (violation.severity == "warning") {
      ++warning_count;
    } else {
      ++error_count;
    }
  }

  auto* overview = add_report_section(quality_tree_, "总览");
  auto* status_row = add_report_row(
      overview, "检查状态", QString::fromStdString(report.status),
      report.pass ? QStringLiteral("硬阈值全部通过") : QStringLiteral("存在失败级判据"));
  const QColor status_color = !report.pass ? QColor("#b91c1c") : warning_count ? QColor("#b45309") : QColor("#15803d");
  status_row->setForeground(1, QBrush(status_color));
  QFont status_font = status_row->font(1);
  status_font.setBold(true);
  status_row->setFont(1, status_font);
  QString source_display = source;
  std::error_code path_error;
  fs::path source_path = fs::weakly_canonical(nativePath(source), path_error);
  if (!path_error && source_path.filename() == "polyMesh") {
    fs::path label_directory = source_path.parent_path();  // .../<region>/constant
    if (label_directory.filename() == "constant" && label_directory.has_parent_path()) {
      label_directory = label_directory.parent_path();     // .../<region>
    }
    source_display = q(meshflow::utf8(label_directory.filename()) + "/polyMesh");
  }
  auto* source_row = add_report_row(overview, "来源", source_display,
                                    QStringLiteral("完整路径见悬停提示"));
  source_row->setToolTip(0, source);
  source_row->setToolTip(1, source);
  source_row->setToolTip(2, source);
  add_report_row(overview, "问题数量",
                 QString("%1 错误 / %2 警告").arg(error_count).arg(warning_count));

  auto* topology_section = add_report_section(quality_tree_, "拓扑与规模");
  add_report_row(topology_section, "单元 / 面 / 点",
                 QString("%1 / %2 / %3")
                     .arg(topology.cells)
                     .arg(topology.faces)
                     .arg(topology.points),
                 QString("内部面 %1，边界面 %2")
                     .arg(topology.internal_faces)
                     .arg(topology.boundary_faces));
  QString cell_types;
  for (const auto& [type, count] : topology.cell_types) {
    if (!cell_types.isEmpty()) {
      cell_types += QStringLiteral("，");
    }
    cell_types += QString("%1×%2").arg(q(type)).arg(count);
  }
  add_report_row(topology_section, "单元类型", cell_types.isEmpty() ? "—" : cell_types);
  add_report_row(topology_section, "重复点 / 退化面",
                 QString("%1 / %2").arg(topology.duplicate_points).arg(topology.degenerate_faces));
  add_report_row(topology_section,"共边绕向冲突单元",QString::number(topology.winding_conflict_cells));
  add_report_row(topology_section, "非闭合单元 / 方向错误",
                 QString("%1 / %2")
                     .arg(topology.non_closed_cells)
                     .arg(topology.orientation_errors));
  add_report_row(topology_section, "非连通区域 / 边界边",
                 QString("%1 / %2")
                     .arg(topology.disconnected_regions)
                     .arg(topology.boundary_edges),
                 QString("单面最大邻接边数 %1").arg(topology.max_edge_faces));

  auto* metric_section = add_report_section(quality_tree_, "关键质量指标");
  add_report_row(metric_section, "最大非正交角",
                 format_metric(metrics.max_non_orthogonality) + "°",
                 QString(">%1° 提示 / >%2° 失败；均值 %3°")
                     .arg(criteria.non_orthogonal_warn)
                     .arg(criteria.non_orthogonal_fail)
                     .arg(format_metric(metrics.avg_non_orthogonality)));
  add_report_row(metric_section, "最小正交质量 OQ",
                 format_metric(metrics.min_orthogonal_quality),
                 QString("均值 %1；Fluent 经验建议 >0.1")
                     .arg(format_metric(metrics.avg_orthogonal_quality)));
  add_report_row(metric_section, "超限面数",
                 QString::number(metrics.non_orthogonality_faces_over_limit));
  add_report_row(metric_section, "最大偏斜度", format_metric(metrics.max_skewness),
                 QString("失败阈值 %1").arg(criteria.skewness_fail));
  add_report_row(metric_section, "最大面翘曲角",
                 format_metric(metrics.max_face_warp_deg, 1) + QStringLiteral("°"),
                 QString("平均 %1° / P95 %2° / >50° %3 面")
                     .arg(format_metric(metrics.avg_face_warp_deg, 1))
                     .arg(format_metric(metrics.p95_face_warp_deg, 1))
                     .arg(metrics.warp_faces_over_50_deg));
  add_report_row(metric_section, "最大长宽比", format_metric(metrics.max_aspect_ratio, 1),
                 QString("失败阈值 %1").arg(criteria.aspect_ratio_fail));
  add_report_row(metric_section, "最小面权重", format_metric(metrics.min_face_weight),
                 QString("阈值 %1").arg(criteria.min_face_weight));
  add_report_row(metric_section, "最小体积比",
                 metrics.has_volume_ratio ? format_metric(metrics.min_volume_ratio) : "—",
                 QString("阈值 %1").arg(criteria.min_volume_ratio));
  add_report_row(metric_section, "最小面扭转", format_metric(metrics.min_face_twist),
                 QString("阈值 %1").arg(criteria.min_twist));
  add_report_row(metric_section, "最大凹性角",
                 format_metric(metrics.max_cell_concavity) + "°",
                 QString("阈值 %1°").arg(criteria.max_concavity));
  add_report_row(metric_section, "边界 / 单元开口度",
                 QString("%1 / %2")
                     .arg(format_metric(metrics.boundary_openness, 6),
                          format_metric(metrics.max_cell_openness, 6)),
                 QString("阈值 %1").arg(criteria.boundary_openness));
  add_report_row(metric_section, "最小单元体积",
                 format_metric(metrics.min_cell_volume, 6) + " m³",
                 QString("阈值 %1").arg(criteria.min_volume));
  add_report_row(metric_section, "总体积",
                 format_metric(metrics.total_volume, 6) + " m³",
                 QString("负体积单元 %1").arg(metrics.negative_volumes));
  if (metrics.has_scaled_jacobian) {
    add_report_row(metric_section, "最小缩放 Jacobian",
                   format_metric(metrics.min_scaled_jacobian),
                   QString("≤ 0 失败 · 六面体低于 %1 告警").arg(criteria.scaled_jacobian_warn));
  }
  if (metrics.has_hex_scaled_jacobian) {
    add_report_row(metric_section, "六面体最小 Jacobian",
                   format_metric(metrics.min_hex_scaled_jacobian));
  }

  if (!report.cell_quality.empty()) {
    auto* cell_section = add_report_section(quality_tree_, "按单元类型统计");
    for (const auto& [type, summary] : report.cell_quality) {
      const auto range=summary.sj_sample_count ? QString("%1 / %2 / %3")
          .arg(format_metric(summary.min)).arg(format_metric(summary.mean)).arg(format_metric(summary.max)) : QString("N/A");
      add_report_row(cell_section,QString("%1 · %2 个单元").arg(q(type)).arg(summary.cell_count),
                     "SJ  "+range,QString("有效样本 %1 · 最小 / 均值 / 最大").arg(summary.sj_sample_count));
    }
  }

  auto locations = [&](QTreeWidgetItem* row,const std::string& name,const std::vector<int>& sample) {
    QVariantList ids;
    for (int id : sample) ids.push_back(id);
    if (ids.empty() && report.worst.contains(name)) {
      for (const auto& entry : report.worst.at(name)) ids.push_back(entry.second);
    }
    if (ids.empty()) return;
    const bool cell = name=="aspect_ratio" || name=="scaled_jacobian" || name=="cell_volume" ||
        name=="cell_edge_incidence" || name=="cell_edge_winding" || name=="non_positive_jacobian" || name=="non_positive_volume" || name=="min_volume" || name=="hex_scaled_jacobian";
    row->setData(0,kIndicesRole,ids); row->setData(0,kIsCellRole,cell);
    const auto tip=QString("双击定位 %1 个%2").arg(ids.size()).arg(cell ? "单元" : "面");
    row->setText(2,tip+(row->text(2).isEmpty()?QString():"  ·  "+row->text(2)));
    for (int col=0; col<3; ++col) row->setToolTip(col,row->text(2)+"\n"+row->text(1));
  };
  if (!report.wall_layers.empty()) {
    auto* section=add_report_section(quality_tree_,"壁面边界层 · 几何实测（非 y+）");
    for (const auto& [name,s]:report.wall_layers) {
      auto* row=add_report_row(section,q(name)+QString(" · 完整 %1 层").arg(s.layers),
          QString("%1%  ·  %2 mm²").arg(100*s.complete_area_m2/std::max(1e-30,s.area_m2),0,'f',2)
              .arg(s.complete_area_m2*1e6,0,'g',7),
          QString("%1 列完整 · %2").arg(s.complete_columns).arg(s.target_known?"配方层数":"以实测最大层数为准"));
      locations(row,"missing_layer_faces",s.missing_faces);
      if (s.variable) {
        QStringList hist;
        for (auto [n,count]:s.depth_histogram) hist<<QString("%1 层 × %2").arg(n).arg(count);
        auto* item=add_report_row(section,"   局部计划覆盖率",
            QString("%1%  ·  减层 %2 / %3 列").arg(100*s.planned_area_m2/std::max(1e-30,s.area_m2),0,'f',2)
                .arg(s.reduced_columns).arg(s.columns),hist.join("  ·  "));
        locations(item,"reduced_faces",s.reduced_faces);
        if (s.terminated_facets) {
          auto* end=add_report_row(section,"   特征收口 · 零层",
            QString("%1 面 · %2 mm²").arg(s.terminated_facets).arg(s.terminated_area_m2*1e6,0,'g',6),
            "不计入完整层覆盖率");
          locations(end,"feature_termination",s.terminated_faces);
        }
      }
      auto quantiles=[&](QString title,const auto& values) {
        const auto text=QString("%1 / %2 / %3 µm").arg(1e6*values[0],0,'g',5)
            .arg(1e6*values[1],0,'g',5).arg(1e6*values[2],0,'g',5);
        add_report_row(section,"   "+title,s.columns?text:QString("N/A"),"P05 / P50 / P95");
      };
      quantiles("首层法向整厚",s.first_height_m); quantiles("壁面至体心法向距",s.center_distance_m);
      if (s.transition_samples) {
        const auto& t=s.transition_ratio;
        auto* item=add_report_row(section,s.variable?"   相邻单元 / 末层体心法向距比":"   核心 / 末层体心法向距比",
            QString("%1 / %2 / %3").arg(t[0],0,'g',4).arg(t[1],0,'g',4).arg(t[2],0,'g',4),
            QString("P05 / P50 / P95 · 最大 %1 · 以共形接口为基准").arg(s.max_transition_ratio,0,'g',4));
        locations(item,"transition",{s.worst_transition_face});
      }
    }
  }
  if (!report.violations.empty()) {
    auto* violation_section =
        add_report_section(quality_tree_, QString("违例明细 (%1)").arg(report.violations.size()));
    for (const meshflow::Violation& violation : report.violations) {
      QString note = QString("阈值 %1%2")
                         .arg(format_metric(violation.limit))
                         .arg(q(violation.unit));
      if (violation.count >= 0) {
        note += QString("；数量 %1").arg(violation.count);
      }
      if (!violation.sample.empty()) {
        QStringList samples;
        const int sample_limit = std::min<int>(5, static_cast<int>(violation.sample.size()));
        for (int index = 0; index < sample_limit; ++index) {
          samples.push_back(QString::number(violation.sample[static_cast<std::size_t>(index)]));
        }
        note += QString("；样例 %1").arg(samples.join(", "));
      }
      auto* row = add_report_row(
          violation_section,
          QString("[%1] %2").arg(q(violation.severity).toUpper(), q(violation.check)),
          format_metric(violation.value) + q(violation.unit), note);
      // Only validated samples are violations; never substitute worst-N for a missing sample.
      if (!violation.sample.empty()) {
        locations(row,violation.check,violation.sample);
        row->setData(0,kQualityLinkRole,violation.severity=="warning" ? 2 : 1);
      }
      const QColor color = violation.severity == "warning" ? QColor("#b45309")
                                                            : QColor("#b91c1c");
      row->setForeground(0, QBrush(color));
      row->setForeground(1, QBrush(color));
    }
  }

  if (!report.worst.empty()) {
    auto* worst_section = add_report_section(quality_tree_, "最差实体");
    for (const auto& [metric, entries] : report.worst) {
      QStringList values;
      for (const auto& [value, index] : entries) {
        values.push_back(QString("%1 (#%2)").arg(format_metric(value)).arg(index));
      }
      auto* row=add_report_row(worst_section, q(metric), values.join("；"));
      locations(row,metric,{});
      if (metric=="non_orthogonality") row->setData(0,kQualityLinkRole,3);
    }
  }

  quality_tree_->expandAll();
  // 顶层分组保持展开；违例很多时允许用户自行折叠。
  bottom_tabs_->setTabText(1, warning_count && report.pass ? QStringLiteral("质量报告 !") : report.pass ? QStringLiteral("质量报告 ✓")
                                          : QStringLiteral("质量报告 ✗"));
}

void MainWindow::setPlaneRange() {
  if (!current_mesh_ || current_mesh_->points.empty()) return;
  const int axis=cut_axis_->currentIndex();
  const auto& p=current_mesh_->points;
  const auto [lo,hi]=std::minmax_element(p.begin(),p.end(),[axis](const auto& a,const auto& b){
    return component(a,axis)<component(b,axis);
  });
  const double lower=1000*component(*lo,axis),upper=1000*component(*hi,axis);
  const QSignalBlocker guard(cut_mm_);
  cut_mm_->setRange(lower,upper);
  cut_mm_->setSingleStep(std::max(.00001,(upper-lower)/100));
  cut_mm_->setValue(lower+(upper-lower)*cut_position_->value()/100.);
  display_mode_->button(FlatSection)->setText("截面 "+cut_axis_->currentText());
  display_mode_->button(Cutaway)->setText("剖切 "+cut_axis_->currentText());
}

bool MainWindow::showPatch(const QString& name) {
  if (!current_mesh_) return false;
  for (int i=0;i<int(current_mesh_->patches.size());++i) {
    if (q(current_mesh_->patches[i].name)!=name) continue;
    if (display_mode_->checkedId()!=Exterior) display_mode_->button(Exterior)->click();
    selectTreeGroup(i);
    isolateTreeSelection();
    return true;
  }
  return false;
}

bool MainWindow::showSection(bool flat,int axis,std::optional<double> at_mm) {
  if (!current_mesh_ || axis<0 || axis>2) return false;
  const QSignalBlocker guard_axis(cut_axis_),guard_cut(cut_position_),guard_mm(cut_mm_);
  cut_axis_->setCurrentIndex(axis);setPlaneRange();
  if (at_mm) {
    const auto low=cut_mm_->minimum(),high=cut_mm_->maximum();
    if (!std::isfinite(*at_mm) || *at_mm<=low || *at_mm>=high) return false;
    cut_mm_->setValue(*at_mm);
    cut_position_->setValue(qRound(100*(*at_mm-low)/(high-low)));
  }
  display_mode_->button(flat?FlatSection:Cutaway)->click();
  return true;
}

void MainWindow::loadExample(bool layers,QString example) {
  if (running_) return;
  const fs::path dir=nativePath(QCoreApplication::applicationDirPath());
  if (example.isEmpty()) example=layers?"layers":"box";
  const QString title=example=="pipe"?"直圆管":example=="annulus"?"同轴环隙":
                      example=="elbow"?"90° 弯管":example=="pins"?"针柱阵列":example=="freeform"?"双喉自由曲面":"方形流道";
  background(layers?"正在生成多面体与棱柱层…":"正在生成多面体示例…",[this,dir,layers,example,title] {
    const auto path=dir/"examples"/"polyhedra"/(example.toStdString()+".recipe.json");
    const auto recipe=meshflow::load_recipe(path);
    if (!recipe.geometry) throw std::runtime_error("示例缺少几何文件");
    const auto model=meshflow::load_geometry(path.parent_path()/meshflow::from_utf8(recipe.geometry->path),recipe.units);
    auto result=meshflow::generate_mesh(model,recipe,meshflow::resolve_selections(model,recipe));
    QString details;
    if (result.prisms) {
      const auto& p=*result.prisms;
      details=title+QString("  ·  %1 个壁面  ·  %2 层  ·  首层 %3 mm  ·  增长率 %4  ·  总厚 %5 mm  ·  %6 个共形接口面")
        .arg(p.walls.size()).arg(p.heights_m.size()).arg(1000*p.heights_m.front()).arg(p.actual_growth)
        .arg(1000*p.thickness_m,0,'g',8).arg(p.columns);
      if (p.freeform) {
        details=title+QString("  ·  %1–%2 层  ·  首层 %3 mm  ·  减层 %4 / %5 列  ·  过渡金字塔 %6、四面体 %7")
            .arg(p.depth_histogram.begin()->first).arg(p.depth_histogram.rbegin()->first).arg(1000*p.heights_m.front())
            .arg(p.reduced_columns).arg(p.columns).arg(p.transition_pyramids).arg(p.transition_tets);
      } else if (p.local_profile && p.compressed) {
        std::size_t count=0;
        for (const auto& entry:p.adjusted_columns) count+=entry.second;
        details=title+QString("  ·  %1 层  ·  首层 %2 mm  ·  总厚 %3–%4 mm  ·  局部压缩 %5 / %6 列  ·  %7 ↔ %8 剩余 %9 mm")
            .arg(p.heights_m.size()).arg(1000*p.heights_m.front()).arg(1000*p.thickness_m)
            .arg(1000*p.max_thickness_m).arg(count).arg(p.columns).arg(q(p.limiting_walls.front()))
            .arg(q(p.limiting_walls.back())).arg(1000*p.remaining_gap_m);
      }
    }
    return [this,layers,title,details,mesh=std::move(result.mesh)] {
      current_geometry_.reset(); cad_={}; surface_={}; current_mesh_directory_.clear();
      setZones({});
      showMesh(mesh,layers?title+" · 多面体与棱柱层":"多面体示例");
      workflow_->loadedMesh(false,mesh.cells.size(),mesh.faces.size(),poly_cells_.size(),prism_count_);
      side_->setCurrentIndex(1); bottom_tabs_->setCurrentWidget(log_);
      setBusy(false,"示例已生成，切换剖切、截面或单个多面体查看拓扑");
      display_mode_->button(layers?FlatSection:Cutaway)->click();
      if (layers) appendLog(details);
      appendLog("剖切和截面只影响显示；导出使用完整体网格。");
    };
  });
}

void MainWindow::refreshMeshView(bool fit) {
  if (!current_mesh_) return;
  const auto& mesh=*current_mesh_;
  const int mode=display_mode_->checkedId();
  const bool slicing=mode==Cutaway || mode==FlatSection;
  cut_position_->setVisible(slicing);cut_axis_->setVisible(slicing);cut_mm_->setVisible(slicing);
  const int axis=cut_axis_->currentIndex();
  const double plane=cut_mm_->value()/1000.;
  poly_index_->setVisible(mode==OnePoly);
  int single=-1;
  QString caption=mesh_caption_;
  if (mode==OnePoly && !poly_cells_.empty()) {
    single=poly_cells_.at(poly_index_->value()-1);
    caption=QString("  多面体  #%1     /    %2 个面    ·    %3 个顶点    ·    仅显示此单元")
                .arg(single).arg(mesh.cell_faces[single].size()).arg(mesh.cells[single].nodes.size());
  } else if (slicing) {
    const double span=cut_mm_->maximum()-cut_mm_->minimum();
    const double percent=span>0?100*(cut_mm_->value()-cut_mm_->minimum())/span:0;
    caption=QString("  %1 %2 %3%   /   %4 单元   ·   多面体 %5   ·   棱柱 %6")
        .arg(cut_axis_->currentText(),mode==FlatSection?"截面":"剖切").arg(percent,0,'f',std::abs(percent-std::round(percent))<.005?0:2)
        .arg(mesh.cells.size()).arg(poly_cells_.size()).arg(prism_count_);
  }
  scene_->setText(caption); scene_->setToolTip(caption);
  tree_->clearSelection();
  viewport_->setContent(mode==FlatSection?section_at(mesh,axis,plane):mesh_content(mesh,mode==Cutaway?axis:-1,single,plane),fit);
  syncVisibility();
}

void MainWindow::showMesh(meshflow::PolyMesh input, const QString& title) {
  clearExportReceipt();
  current_mesh_ = std::move(input);
  const auto& mesh = *current_mesh_;
  const QSignalBlocker guard(tree_);
  filter_->clear();
  properties_->setText("选中边界查看属性");
  poly_cells_.clear();
  std::map<std::string,int> counts;
  int largest=0;
  for (std::size_t i=0; i<mesh.cells.size(); ++i) {
    ++counts[mesh.cells[i].type];
    if (mesh.cells[i].type=="polyhedron") {
      poly_cells_.push_back(static_cast<int>(i));
      if (mesh.cell_faces[i].size()>mesh.cell_faces[poly_cells_[largest]].size())
        largest=static_cast<int>(poly_cells_.size())-1;
    }
  }
  prism_count_=counts.contains("prism")?counts.at("prism"):0;
  QStringList types;
  for (const auto& [type,count] : counts) types << type_name(type)+" "+QString::number(count);
  mesh_caption_=QString("  体网格    /    %1 单元    ·    %2    ·    %3 面    ·    m")
                    .arg(mesh.cells.size()).arg(types.join("    ·    ")).arg(mesh.faces.size());
  scene_->setText(mesh_caption_); scene_->setToolTip(title+"   "+mesh_caption_);
  display_mode_->button(Exterior)->setChecked(true);
  display_mode_->button(OnePoly)->setEnabled(!poly_cells_.empty());
  const QSignalBlocker guard_spin(poly_index_), guard_cut(cut_position_);
  poly_index_->setRange(1,std::max(1,static_cast<int>(poly_cells_.size())));
  poly_index_->setValue(largest+1); poly_index_->setSuffix(QString(" / %1").arg(poly_cells_.size()));
  cut_position_->setValue(50);
  const QSignalBlocker guard_axis(cut_axis_);
  cut_axis_->setCurrentIndex(0);setPlaneRange();cut_axis_->hide();cut_mm_->hide();
  poly_index_->hide(); cut_position_->hide(); mesh_views_->show();
  setWindowTitle(title + " — MeshFlow");
  if (quality_tree_ != nullptr) {
    quality_tree_->clear();
  }
  last_quality_json_.clear();
  if (save_quality_button_ != nullptr) {
    save_quality_button_->setEnabled(false);
  }
  if (bottom_tabs_ != nullptr) {
    bottom_tabs_->setTabText(1, QStringLiteral("质量报告"));
  }
  ViewportContent content = mesh_content(mesh);
  group_items_.assign(content.groups.size(), nullptr);
  viewport_->setContent(std::move(content));

  tree_->clear();
  auto* root = new QTreeWidgetItem(
      tree_, QStringList{title, QString("%1 单元").arg(mesh.cells.size())});
  root->setExpanded(true);
  auto* stats = new QTreeWidgetItem(
      root, QStringList{"网格统计", QString("%1 面 / %2 点 / %3 patch")
                                       .arg(mesh.faces.size())
                                       .arg(mesh.points.size())
                                       .arg(mesh.patches.size())});
  stats->setFlags(Qt::ItemIsEnabled);
  for (const auto& [type,count] : counts) {
    auto* row=new QTreeWidgetItem(stats,QStringList{type_name(type),
        QString("%1  ·  %2%").arg(count).arg(100.0*count/mesh.cells.size(),0,'f',1)});
    row->setIcon(0,toolIcon(Tool::Mesh));
  }
  if (!mesh.polygon_stacks.empty()) {
    new QTreeWidgetItem(stats,QStringList{"多边形壁面列",QString("%1 列 · %2 层单元")
        .arg(mesh.polygon_stacks.size()).arg(mesh.polygon_layer_cells.size())});
  }
  stats->setExpanded(true);

  std::map<std::string, int> patch_index;
  auto* patches_node = new QTreeWidgetItem(
      root, QStringList{"边界 Patch", QString("%1 个").arg(mesh.patches.size())});
  patches_node->setExpanded(true);
  patches_node->setIcon(0, toolIcon(Tool::Bounds));
  root->setIcon(0, toolIcon(Tool::Mesh));

  for (std::size_t group = 0; group < mesh.patches.size(); ++group) {
    const meshflow::Patch& patch = mesh.patches[group];
    patch_index.emplace(patch.name, static_cast<int>(group));
    const QString kind = patch.bc.empty() ? q(patch.type)
                                         : QString("%1/%2").arg(q(patch.type), q(patch.bc));
    auto* item = new QTreeWidgetItem(
        patches_node, QStringList{q(patch.name),
                                  QString("%1 面 · %2").arg(patch.count).arg(kind)});
    item->setData(0, Qt::UserRole, static_cast<int>(group));
    item->setToolTip(0, q(patch.name));
    if (zones_.empty()) item->setIcon(0, toolIcon(Tool::Bounds));
    else {
      item->setToolTip(1, item->text(1));
      item->setText(1, QString("%1 面").arg(patch.count));
    }
    item->setCheckState(0, Qt::Checked);
    group_items_[group] = item;
  }

  // 配方中的命名选择记录在区域目录的 names.json；交界面重命名则从 interfaces.json 补映射。
  if (!current_mesh_directory_.empty()) {
    const fs::path names_path = find_file_upward(current_mesh_directory_, "names.json", 3);
    if (!names_path.empty()) {
      std::ifstream names_stream(names_path);
      try {
        const json names_document = json::parse(names_stream);
        const auto selections_it = names_document.find("selections");
        if (selections_it != names_document.end() && selections_it->is_array()) {
          const auto interface_patch = load_interface_patch_map(current_mesh_directory_);
          auto* selections_node = new QTreeWidgetItem(root, QStringList{"命名选择"});
          selections_node->setExpanded(true);
          int selection_count = 0;

          for (const json& selection : *selections_it) {
            const std::string name = selection.value("name", std::string{});
            const std::string patch_type = selection.value("patch_type", std::string{});
            const std::string bc_type = selection.value("bc_type", std::string{});
            std::map<int, QString> member_patches;  // group -> patch 名（去重）

            auto add_patch_name = [&](const std::string& patch_name) {
              const auto found = patch_index.find(patch_name);
              if (found != patch_index.end()) {
                member_patches.emplace(found->second, q(patch_name));
              }
            };

            const auto face_names = selection.find("face_names");
            if (face_names != selection.end() && face_names->is_array()) {
              for (const json& face_name : *face_names) {
                if (face_name.is_string()) {
                  add_patch_name(face_name.get<std::string>());
                }
              }
            }

            const auto face_ids = selection.find("face_ids");
            if (face_ids != selection.end() && face_ids->is_array()) {
              for (const json& face_id : *face_ids) {
                if (face_id.is_number_integer()) {
                  add_patch_name("face_" + std::to_string(face_id.get<int>()));
                }
              }
            }

            const auto interface_it = interface_patch.find(name);
            if (interface_it != interface_patch.end()) {
              add_patch_name(interface_it->second);
            }

            QVariantList group_variants;
            QStringList patch_labels;
            int total_faces = 0;
            for (const auto& [group, patch_name] : member_patches) {
              group_variants.push_back(group);
              patch_labels.push_back(patch_name);
              if (group >= 0 && static_cast<std::size_t>(group) < mesh.patches.size()) {
                auto& patch=current_mesh_->patches[group];
                total_faces += patch.count;
                if (!bc_type.empty() && patch.type==patch_type) {
                  patch.bc=bc_type;
                  group_items_[group]->setText(1,QString("%1 面 · %2/%3").arg(patch.count).arg(q(patch.type),q(patch.bc)));
                }
              }
            }

            const QString kind = bc_type.empty()
                                     ? q(patch_type)
                                     : QString("%1/%2").arg(q(patch_type), q(bc_type));
            const QString detail =
                group_variants.isEmpty()
                    ? QStringLiteral("无对应 patch")
                    : QString("%1 面 · %2 patch · %3")
                          .arg(total_faces)
                          .arg(group_variants.size())
                          .arg(kind);
            auto* item =
                new QTreeWidgetItem(selections_node, QStringList{q(name), detail});
            item->setToolTip(0, patch_labels.join(", "));
            item->setToolTip(1, patch_labels.join(", "));
            if (!group_variants.isEmpty()) {
              item->setData(0, kGroupsRole, group_variants);
            }
            ++selection_count;
          }
          selections_node->setText(1, QString("%1 项").arg(selection_count));
        }
      } catch (const std::exception& error) {
        appendLog(QString("names.json 解析失败：%1").arg(QString::fromUtf8(error.what())));
      }
    }
  }
  appendLog(QString("已显示 %1：%2 单元 / %3 面 / %4 patch")
                .arg(title)
                .arg(mesh.cells.size())
                .arg(mesh.faces.size())
                .arg(mesh.patches.size()));
}

void MainWindow::showGeometry(bool surface) {
  if (!current_geometry_) return;
  const auto& model = *current_geometry_;
  const QSignalBlocker guard(tree_);
  filter_->clear();
  properties_->setText("选中 CAD 面查看面积与质心");
  setZones({});
  current_mesh_.reset();
  poly_cells_.clear(); mesh_views_->hide();
  current_mesh_directory_.clear();
  setBusy(false,"就绪");
  bottom_tabs_->setCurrentWidget(log_);
  setWindowTitle(QFileInfo(q(model.source)).fileName() + " — MeshFlow");
  if (quality_tree_ != nullptr) {
    quality_tree_->clear();
  }
  last_quality_json_.clear();
  if (save_quality_button_ != nullptr) {
    save_quality_button_->setEnabled(false);
  }
  if (bottom_tabs_ != nullptr) {
    bottom_tabs_->setTabText(1, QStringLiteral("质量报告"));
  }

  const auto& tessellation = surface ? surface_ : cad_;
  scene_->setText(QString("  图形  1    /    %1     %2    ·    %3 个面    ·    %4 三角片    ·    %5")
                      .arg(surface ? "面网格" : "几何", QFileInfo(q(model.source)).fileName())
                      .arg(model.faces.size()).arg(tessellation.triangles.size()).arg(q(model.unit_name).toLower()));
  ViewportContent content = geometry_content(model, tessellation);
  if (surface) {
    for (const auto& tri : tessellation.triangles) {
      content.boundary_loops.push_back({tri.nodes[0],tri.nodes[1],tri.nodes[2]});
      content.boundary_groups.push_back(tri.face_id-1);
    }
  }
  group_items_.assign(content.groups.size(), nullptr);
  viewport_->setContent(std::move(content));

  // 数万面的树节点一次性填充后再统一刷新，避免逐项重绘造成导入末尾卡顿。
  tree_->setUpdatesEnabled(false);
  tree_->clear();
  auto* root = new QTreeWidgetItem(
      tree_, QStringList{QFileInfo(q(model.source)).fileName(),
                         QString("%1 面").arg(model.faces.size())});
  root->setExpanded(true);
  auto* summary = new QTreeWidgetItem(
      root, QStringList{"几何信息", QString("%1 实体 · 单位 %2")
                                       .arg(model.solids.size())
                                       .arg(q(model.unit_name))});
  summary->setFlags(Qt::ItemIsEnabled);

  for (const meshflow::FaceRecord& face : model.faces) {
    auto* item = new QTreeWidgetItem(
        root, QStringList{q(face.name),
                          QString("%1 · A=%2")
                              .arg(q(face.surface_type))
                              .arg(face.area, 0, 'g', 5)});
    item->setData(0, Qt::UserRole, face.id - 1);
    item->setCheckState(0,Qt::Checked);
    item->setIcon(0,toolIcon(Tool::Surface));
    if (face.id - 1 < static_cast<int>(group_items_.size())) {
      group_items_[static_cast<std::size_t>(face.id - 1)] = item;
    }
  }
  root->setIcon(0,toolIcon(Tool::Cube));
  tree_->setUpdatesEnabled(true);
  appendLog(QString(surface ? "面网格已生成：%1 个面，%2 个三角片" : "几何已载入：%1 个面，%2 个三角片")
                .arg(model.faces.size())
                .arg(tessellation.triangles.size()));
}

namespace {
meshflow::PolyMesh loadZone(const fs::path& dir) {
  auto mesh = meshflow::read_polymesh(dir);
  meshflow::build_cells(mesh);
  if (mesh.points.empty() || mesh.cells.empty() || mesh.faces.empty())
    throw std::runtime_error("请选择有效的 polyMesh 或多区网格目录");
  return mesh;
}
}  // namespace

void MainWindow::setZones(Zones zones) {
  const QSignalBlocker guard(zone_picker_);
  // A new input replaces the collection. Merely switching its displayed zone does not.
  failed_zones_.clear();
  clearExportReceipt();
  zones_ = std::move(zones);
  zone_picker_->clear();
  for (const auto& [name, path] : zones_)
    zone_picker_->addItem(QString("%1/%2   %3").arg(zone_picker_->count()+1).arg(zones_.size()).arg(q(name)));
  zone_picker_->setVisible(!zones_.empty());
  // Give physical names (blade number / tip / interface side) priority.
  tree_->setIndentation(zones_.empty() ? 14 : 10);
  tree_->header()->setStretchLastSection(zones_.empty());
  tree_->header()->setSectionResizeMode(0, zones_.empty() ? QHeaderView::Stretch : QHeaderView::Interactive);
  tree_->header()->setSectionResizeMode(1, zones_.empty() ? QHeaderView::Interactive : QHeaderView::Stretch);
  if (zones_.empty()) tree_->setColumnWidth(1, 143);
  else tree_->setColumnWidth(0, 217);
  export_action_->setText(zones_.empty() ? "导出 CGNS" : QString("导出全部 %1 区").arg(zones_.size()));
}

void MainWindow::displayMesh(meshflow::PolyMesh mesh, const fs::path& path, bool guided) {
  if (!guided) { current_geometry_.reset(); cad_ = {}; surface_ = {}; surface_diagnostics_.reset(); cached_brep_path_.clear(); }
  current_mesh_directory_ = path;
  std::string title = meshflow::utf8(path.filename());
  if (title == "polyMesh") {
    fs::path label = path.parent_path();
    if (label.filename() == "constant" && label.has_parent_path()) label = label.parent_path();
    title = meshflow::utf8(label.filename()) + "/polyMesh";
  }
  showMesh(std::move(mesh), q(title));
  workflow_->loadedMesh(guided, current_mesh_->cells.size(), current_mesh_->faces.size(),poly_cells_.size(),prism_count_);
  side_->setCurrentIndex(guided ? 0 : 1);
  bottom_tabs_->setCurrentWidget(log_);
  const QString message = zones_.empty() ? "网格已载入" :
      QString("共 %1 个网格区。上方切换显示；检查与 CGNS 导出覆盖全部区，VTK 仅当前区。").arg(zones_.size());
  setBusy(false, message);
  if (!zones_.empty()) appendLog(message);
  if (guided && prism_count_) display_mode_->button(FlatSection)->click();
}

bool MainWindow::loadMeshDirectory(const QString& directory, bool guided) {
  if (running_) return false;
  try {
    const auto root = nativePath(directory);
    Zones zones;
    // Require an explicit collection: adjacent folders can be alternative
    // meshes of the same volume (e.g. rotor control vs layered blades).
    if (fs::is_regular_file(root / "meshflow-zones.json")) {
      std::ifstream stream(root / "meshflow-zones.json");
      const auto entries = json::parse(stream).at("zones");
      if (!entries.is_array() || entries.size() < 2) throw std::runtime_error("多区清单至少需要两个区");
      std::set<std::string> names;
      std::set<fs::path> dirs;
      for (const auto& entry : entries) {
        auto name = entry.at("name").get<std::string>();
        const auto sub = meshflow::from_utf8(entry.at("folder").get<std::string>());
        if (sub.empty() || sub.has_parent_path() || sub.has_root_path() || sub == "." || sub == "..")
          throw std::runtime_error("区域目录必须是当前工程的子目录");
        const auto path = fs::canonical(root / sub / "constant" / "polyMesh");
        const auto rel = path.lexically_relative(fs::canonical(root));
        if (rel.empty() || *rel.begin()==".." || !fs::is_regular_file(path/"faces") ||
            name.empty() || !names.insert(name).second || !dirs.insert(path).second)
          throw std::runtime_error("区域名称、目录重复或网格不可用：" + name);
        zones.emplace_back(name, path);
      }
    }
    const auto path = zones.empty() ? root : zones.front().second;
    auto mesh = loadZone(path);
    browse_directory_ = QFileInfo(directory).absolutePath();
    setZones(std::move(zones));
    displayMesh(std::move(mesh), path, guided);
    return true;
  } catch (const std::exception& error) {
    QMessageBox::warning(this, "读取 polyMesh 失败", QString::fromUtf8(error.what()));
    appendLog(QString("读取失败：%1").arg(QString::fromUtf8(error.what())));
    return false;
  }
}

bool MainWindow::loadGeometryFile(const QString& path) { return importRegion(path,0,{}); }

bool MainWindow::importMultiRegion(const QString& path, const QString& output_parent,
                                   const QString& units, bool preview,
                                   std::optional<meshflow::GeometryModel> loaded) {
  if (running_ || path.isEmpty() || output_parent.isEmpty()) return false;
  QDir directory(output_parent);
  if (!directory.exists()) {
    appendLog("多区域输出父目录不存在：" + output_parent);
    return false;
  }
  const QString file = QFileInfo(path).absoluteFilePath();
  const std::string selected_units = units.isEmpty() ? workflow_->units().toStdString() : units.toStdString();
  const QString prefix = QFileInfo(file).completeBaseName() + "_multiregion_";
  QTemporaryDir output(directory.absoluteFilePath(prefix + "XXXXXX"));
  if (!output.isValid()) {
    appendLog("无法在所选位置新建多区域案例目录。");
    return false;
  }
  const QString output_directory = output.path();
  output.setAutoRemove(false);
  browse_directory_ = QFileInfo(file).absolutePath();
  appendLog("公共面诊断目录：" + output_directory);
  background("正在检查区域接触与剩余壁面…",
             [this,file,selected_units,output_directory,preview,loaded=std::move(loaded)]() mutable {
    auto model = loaded && loaded->shape ? std::move(*loaded)
                                         : meshflow::load_geometry(nativePath(file),selected_units);
    if (model.solids.size()<2) throw std::runtime_error("多区域导入需要至少两个封闭流体实体");
    const auto directory = nativePath(output_directory);
    meshflow::MultiRegionPlan plan;
    QString blocked;
    try {
      plan = meshflow::prepare_multi_region(model,directory,selected_units);
    } catch (const std::exception& e) {
      if (!preview) throw;
      blocked = QString::fromUtf8(e.what());
      QFile evidence(output_directory + "/contact-candidates.json");
      if (evidence.open(QFile::ReadOnly)) blocked += "\n" + QString::fromUtf8(evidence.readAll());
    }
    auto surface = preview ? regionPreviewMesh(model) : ViewportContent{};
    return [this,preview,plan=std::move(plan),surface=std::move(surface),blocked,output_directory]() mutable {
      if (!blocked.isEmpty()) appendLog("未通过接触分割："+blocked.section('\n',0,0));
      else appendLog(QString("已识别 %1 个区域 / %2 组公共面。尚未生成网格。")
                       .arg(plan.region_names.size()).arg(plan.interfaces.size()));
      if (!preview && !plan.connected) throw std::runtime_error("区域不连通，需人工确认是否隔离");
      const auto choice = preview ? editRegionPlan(this,plan,std::move(surface),blocked)
                                  : RegionChoice{plan.recipe_json,true};
      if (choice.recipe.empty()) return;
      const QString recipe = output_directory + "/workflow.json";
      QSaveFile output(recipe);
      if (!output.open(QIODevice::WriteOnly) ||
          output.write(choice.recipe.data(),choice.recipe.size())!=static_cast<qint64>(choice.recipe.size()) ||
          !output.commit()) throw std::runtime_error("无法保存多区域配方");
      appendLog("多区域配方已保存："+recipe);
      if (choice.generate) runRecipeFile(recipe,output_directory);
    };
  });
  return true;
}

bool MainWindow::importRegion(const QString& path,int solid,const std::vector<int>& bounded,
                              const QString& expectedHash,const QString& expectedLayout) {
  if (running_ || path.isEmpty()) return false;
  const auto file = QFileInfo(path).absoluteFilePath();
  const auto units = workflow_->units().toStdString();
  background("正在导入几何：" + file, [this,file,units,solid,bounded,expectedHash,expectedLayout] {
    const QFileInfo before(file);
    const auto stamp=before.lastModified();
    const auto bytes=before.size();
    const QString sourceHash=cad_hint::fingerprint(file);
    if (!expectedHash.isEmpty() && expectedHash!=sourceHash)
      throw std::runtime_error("选择实体期间文件发生变化，请重新导入。");
    auto notify = [this](const QString& message) {
      QMetaObject::invokeMethod(this, [this, message] {
        statusBar()->showMessage(message);
        appendLog(message);
      }, Qt::QueuedConnection);
    };
    // 大型 STEP 首次解析需数十秒且预览三角化需数秒；成功导入后按内容 SHA256
    // 缓存 BREP 形状与“面元数据+预览三角化”二进制预览，再次导入可近即时打开。
    const bool step_file = file.endsWith(".stp", Qt::CaseInsensitive) ||
                           file.endsWith(".step", Qt::CaseInsensitive);
    const bool cacheable = step_file && bytes > 8LL * 1024 * 1024 && solid == 0 &&
                           bounded.empty() && !sourceHash.isEmpty();
    fs::path cache_brep, cache_preview;
    if (cacheable) {
      const auto cache_root = QStandardPaths::writableLocation(QStandardPaths::CacheLocation);
      if (!cache_root.isEmpty()) {
        std::error_code dir_error;
        const fs::path dir = nativePath(cache_root) / "geometry";
        fs::create_directories(dir, dir_error);
        if (!dir_error) {
          cache_brep = dir / (sourceHash.toStdString() + ".brep");
          cache_preview = dir / (sourceHash.toStdString() + ".mfc");
        }
      }
    }
    meshflow::GeometryModel model;
    meshflow::TessellatedGeometry tessellation;
    QString cache_brep_path;
    bool cache_hit = false;
    bool preview_cache_ready = false;
    // 1) 完整预览缓存命中：直接恢复面元数据与预览三角化，跳过 STEP/BREP 解析。
    if (!cache_preview.empty()) {
      std::error_code exists_error;
      if (fs::is_regular_file(cache_brep, exists_error) &&
          fs::is_regular_file(cache_preview, exists_error)) {
        meshflow::GeometryModel cached_model;
        meshflow::TessellatedGeometry cached_tessellation;
        if (meshflow::read_geometry_cache(cache_preview, &cached_model, &cached_tessellation) &&
            !cached_model.faces.empty() && !cached_tessellation.triangles.empty()) {
          cached_model.source = meshflow::utf8(nativePath(file));
          model = std::move(cached_model);
          tessellation = std::move(cached_tessellation);
          cache_hit = true;
          preview_cache_ready = true;
          cache_brep_path = QString::fromStdString(cache_brep.string());
        } else {
          std::error_code remove_error;
          fs::remove(cache_preview, remove_error);
        }
      }
    }
    // 2) 仅存在旧版 BREP 缓存时回退到 BREP 读取（随后补写预览缓存）。
    if (!cache_hit && !cache_brep.empty()) {
      std::error_code exists_error;
      if (fs::is_regular_file(cache_brep, exists_error)) {
        try {
          auto cached = meshflow::load_geometry(cache_brep, "mm");
          if (!cached.faces.empty()) {
            cached.source = meshflow::utf8(nativePath(file));
            model = std::move(cached);
            cache_hit = true;
            cache_brep_path = QString::fromStdString(cache_brep.string());
          }
        } catch (...) {
          std::error_code remove_error;
          fs::remove(cache_brep, remove_error);
        }
      }
    }
    if (cache_hit) {
      notify(tessellation.triangles.empty()
                 ? "已命中本地 BREP 缓存，跳过 STEP 解析，正在生成交互预览…"
                 : "已命中本地预览缓存，跳过 STEP 解析（首次导入会自动建立缓存）…");
    } else {
      notify("正在读取几何（大型模型快速导入，期间界面可正常操作，可能需要稍候）…");
      model = meshflow::load_geometry(nativePath(file),units,solid,bounded);
      if (!cache_brep.empty()) {
        const fs::path temp_brep = cache_brep.string() + ".tmp";
        if (model.write_brep(temp_brep)) {
          std::error_code rename_error;
          fs::rename(temp_brep, cache_brep, rename_error);
          if (rename_error) {
            std::error_code remove_error;
            fs::remove(temp_brep, remove_error);
          } else {
            cache_brep_path = QString::fromStdString(cache_brep.string());
          }
        }
      }
    }
    notify(QString("几何读取完成：%1 个面，正在生成交互预览三角片…").arg(model.faces.size()));
    const QFileInfo after(file);
    if (stamp!=after.lastModified() || bytes!=after.size())
      throw std::runtime_error("导入期间文件发生变化，请重新导入。");
    if (!expectedLayout.isEmpty() && expectedLayout!=cad_hint::layout(model))
      throw std::runtime_error("该实体的面序或周期面与已验证配置不符。请重新导入，关闭周期面配置并手动核对。");
    if (tessellation.triangles.empty()) tessellation = meshflow::tessellate_geometry(model);
    if (tessellation.triangles.empty()) throw std::runtime_error("几何中没有可显示的面");
    if (!cache_preview.empty() && !preview_cache_ready) {
      // 写入/补写“元数据+预览”缓存（原子替换，损坏时下次自动重建）。
      const fs::path temp_preview = cache_preview.string() + ".tmp";
      if (meshflow::write_geometry_cache(temp_preview, model, tessellation)) {
        std::error_code rename_error;
        fs::rename(temp_preview, cache_preview, rename_error);
        if (rename_error) {
          std::error_code remove_error;
          fs::remove(temp_preview, remove_error);
        }
      }
    }
    if (model.faces.size() > 4000)
      notify(QString("大型模型：已启用快速导入与自适应预览（%1 面 / %2 三角片）")
                 .arg(model.faces.size()).arg(tessellation.triangles.size()));
    const auto hints=model.promoted_shells>1 && !solid ? cad_hint::read(model,sourceHash) : cad_hint::Regions{};
    return [this, sourceHash, hints, cache_brep_path, model = std::move(model),
            tessellation = std::move(tessellation)]() mutable {
      if (model.solids.size()>1 && !model.selected_solid) {
        QDialog dialog(this); dialog.setWindowTitle("导入多实体几何");
        dialog.setObjectName("regionPicker");
        auto* layout=new QVBoxLayout(&dialog);
        layout->addWidget(new QLabel(QString("检测到 %1 个封闭实体。可将其作为多区域自动配对，或仅导入单个流体区。").arg(model.solids.size())));
        auto* multi=new QCheckBox("多区域：导入全部实体，预览并选择参与的区域");
        multi->setObjectName("multiRegionImport");
        multi->setChecked(true);
        layout->addWidget(multi);
        auto* multi_note=new QLabel("先分割公共面并核对剩余壁面，可调整区域名、转静类型、尺寸及边界层。");
        multi_note->setObjectName("multiRegionNote");
        multi_note->setWordWrap(true);
        layout->addWidget(multi_note);
        auto* choices=new QComboBox;choices->setObjectName("regionChoices");
        for (const auto& region:model.solids) {
          const auto& b=region.bbox;
          const auto it=hints.find(region.id);
          auto label=QString("实体 %1").arg(region.id);
          if(it!=hints.end() && !it->second.name.isEmpty())label+="  ·  "+it->second.name;
          label+=QString("    |    Y = %1 … %2 %3").arg(b[1],0,'g',6).arg(b[4],0,'g',6).arg(q(model.unit_name).toLower());
          choices->addItem(label,region.id);
          choices->setItemData(choices->count()-1,QString("体积 %1 %2³").arg(region.volume,0,'g',7).arg(q(model.unit_name).toLower()),Qt::ToolTipRole);
        }
        layout->addWidget(choices);
        auto* useHints=new QCheckBox;useHints->setObjectName("useGeometryHints");
        auto* custom=new QCheckBox("手动设置周期面");custom->setObjectName("customSupports");
        auto* faces=new QLineEdit;faces->setObjectName("supportFaces");
        faces->setPlaceholderText("面编号用逗号分隔；留空不处理");
        auto update=[&]{
          const auto it=hints.find(choices->currentData().toInt());
          const auto list=it==hints.end()?QStringList{}:it->second.faces;
          custom->setChecked(false);faces->setText(list.join(", "));faces->hide();
          useHints->setText(QString("使用已核对的周期面配置（%1 个面）").arg(list.size()));
          useHints->setToolTip(list.join(", "));useHints->setVisible(!list.isEmpty());
          useHints->setChecked(!list.isEmpty());
        };
        layout->addWidget(useHints);layout->addWidget(custom);layout->addWidget(faces);
        connect(custom,&QCheckBox::toggled,faces,&QWidget::setVisible);
        connect(custom,&QCheckBox::toggled,&dialog,[=](bool manual){
          if (manual) useHints->setChecked(false);
        });
        connect(useHints,&QCheckBox::toggled,&dialog,[=](bool automatic){
          if (automatic) custom->setChecked(false);
        });
        connect(choices,&QComboBox::currentIndexChanged,&dialog,update);
        update();
        auto* buttons=new QDialogButtonBox(QDialogButtonBox::Ok|QDialogButtonBox::Cancel);
        buttons->button(QDialogButtonBox::Cancel)->setText("取消");
        connect(buttons,&QDialogButtonBox::accepted,&dialog,&QDialog::accept);
        connect(buttons,&QDialogButtonBox::rejected,&dialog,&QDialog::reject);
        layout->addWidget(buttons);
        auto refresh_mode=[&]{
          const bool multi_selected=multi->isChecked();
          choices->setEnabled(!multi_selected);
          multi_note->setVisible(multi_selected);
          useHints->setEnabled(!multi_selected && useHints->isVisible());
          custom->setEnabled(!multi_selected);
          faces->setEnabled(!multi_selected);
          buttons->button(QDialogButtonBox::Ok)->setText(
              multi_selected ? "预览区域和接口" : "导入所选区域");
        };
        connect(multi,&QCheckBox::toggled,&dialog,[&](bool){ update(); refresh_mode(); });
        refresh_mode();
        if (dialog.exec()!=QDialog::Accepted) return;
        if (multi->isChecked()) {
          const QString source=q(model.source);
          const QString parent=QFileDialog::getExistingDirectory(
              this,"选择多区域输出父目录",QFileInfo(source).absolutePath());
          if (parent.isEmpty()) return;
          if (!model.shape && !cache_brep_path.isEmpty()) model.attach_brep_shape(nativePath(cache_brep_path));
          QTimer::singleShot(0,this,[this,source,parent,model=std::move(model)]() mutable {
            const QString units=q(model.unit_name);
            importMultiRegion(source,parent,units,true,std::move(model));
          });
          return;
        }
        std::vector<int> ids;
        QString expected;
        if (useHints->isChecked()) {
          const auto& region=hints.at(choices->currentData().toInt());
          expected=region.layout;
          for (const auto& token:region.faces) ids.push_back(token.toInt());
        } else if (custom->isChecked()) {
          for (const auto& token:faces->text().split(QRegularExpression("[,，\\s]+"),Qt::SkipEmptyParts)) {
            bool ok=false; const int id=token.toInt(&ok);
            if (!ok || id<1) throw std::invalid_argument("请填写所选实体内的正整数面编号");
            ids.push_back(id);
          }
        }
        importRegion(q(model.source),choices->currentData().toInt(),ids,sourceHash,expected);
        return;
      }
      if (model.selected_solid) appendLog(QString("独立实体 %1 · 局部处理 %2 个周期面")
          .arg(model.selected_solid).arg(model.bounded_faces.size()));
      current_geometry_ = std::move(model);
      cad_ = std::move(tessellation);
      surface_ = {};
      surface_diagnostics_.reset();
      cached_brep_path_ = cache_brep_path;
      showGeometry(false);
      workflow_->imported(*current_geometry_,sourceHash);
      side_->setCurrentIndex(0);
    };
  });
  return true;
}

void MainWindow::generateSurface(const QString& recipe) {
  if (running_ || !current_geometry_) return;
  background("正在生成面网格…", [this, recipe, brep_path = cached_brep_path_,
                                 model = *current_geometry_]() mutable {
    // 预览缓存命中时 GeometryModel.shape 为空；进入面网格生成前按需从 BREP 恢复实体。
    if (!model.shape) {
      if (brep_path.isEmpty() || !model.attach_brep_shape(nativePath(brep_path))) {
        throw std::runtime_error("几何实体缓存缺失或损坏，请重新导入模型");
      }
    }
    auto surface = meshflow::generate_surface_mesh(model, meshflow::parse_recipe(recipe.toStdString()));
    auto diagnostics = meshflow::diagnose_surface(surface);
    return [this, surface = std::move(surface), diagnostics = std::move(diagnostics)]() mutable {
      surface_ = std::move(surface);
      surface_diagnostics_ = std::move(diagnostics);
      showGeometry(true);
      workflow_->surfaced(surface_);
      const auto& d = *surface_diagnostics_;
      appendLog(QString("表面诊断：%1 三角形 · 自由边 %2 · 多重边 %3 · 退化 %4 · 重复 %5 · %6")
                    .arg(d.triangles)
                    .arg(d.free_edges)
                    .arg(d.multi_edges)
                    .arg(d.degenerate_triangles)
                    .arg(d.duplicate_triangles)
                    .arg(d.watertight ? "水密" : "存在需修复项"));
    };
  });
}

void MainWindow::generateVolume(const QString& recipe, const QString& parent) {
  if (running_ || !current_geometry_) return;
  QDir directory(parent);
  if (!directory.exists()) { workflow_->fail("请选择存在的输出父目录。"); return; }
  const auto prefix = QFileInfo(q(current_geometry_->source)).completeBaseName() + "_case_";
  QTemporaryDir output(directory.absoluteFilePath(prefix + "XXXXXX"));
  if (!output.isValid()) { workflow_->fail("无法在所选位置新建案例目录。"); return; }
  QFile file(output.filePath("workflow.json"));
  const auto bytes = recipe.toUtf8();
  if (!file.open(QIODevice::WriteOnly | QIODevice::NewOnly) || file.write(bytes) != bytes.size() || !file.flush()) {
    workflow_->fail("无法保存配方。"); return;
  }
  file.close();
  output.setAutoRemove(false);
  runRecipeFile(file.fileName(), output.path(), true);
}

void MainWindow::onOpenGeometry() {
  const QString path = QFileDialog::getOpenFileName(
      this, "打开 STEP / BREP 几何", browse_directory_,
      "Geometry (*.step *.stp *.brep);;All files (*.*)");
  if (!path.isEmpty()) {
    browse_directory_ = QFileInfo(path).absolutePath();
    loadGeometryFile(path);
  }
}

void MainWindow::onOpenMesh() {
  const QString directory =
      QFileDialog::getExistingDirectory(this, "选择 polyMesh 或多区网格目录（含 meshflow-zones.json）", browse_directory_);
  if (!directory.isEmpty()) {
    loadMeshDirectory(directory);
  }
}

void MainWindow::onRunRecipe() {
  const QString recipe_path = QFileDialog::getOpenFileName(
      this, "选择 meshflow 配方", browse_directory_, "Recipe (*.json);;All files (*.*)");
  if (recipe_path.isEmpty()) {
    return;
  }
  const fs::path recipe_file = nativePath(recipe_path);
  const fs::path suggested = recipe_file.parent_path() / meshflow::from_utf8(meshflow::utf8(recipe_file.stem()) + "_case");
  const QString output_directory = QFileDialog::getExistingDirectory(
      this, "选择输出案例目录", QString::fromStdString(meshflow::utf8(suggested)));
  if (output_directory.isEmpty()) {
    return;
  }
  runRecipeFile(recipe_path, output_directory);
}

void MainWindow::runRecipeFile(const QString& recipe_path, const QString& output_directory, bool guided) {
  if (running_) return;
  const fs::path recipe = nativePath(recipe_path);
  const fs::path output = nativePath(output_directory);
  appendLog(QString("运行配方：%1 → %2").arg(recipe_path, output_directory));
  background("正在后台生成体网格…", [this, recipe, output, guided] {
    auto result = meshflow::run_recipe(recipe, output);
    auto directory = fs::is_regular_file(output/"regions"/"meshflow-zones.json")
        ? output/"regions" : result.polymesh.empty() ? first_region_mesh(output) : result.polymesh;
    return [this, result = std::move(result), directory, output, guided] {
      appendLog(QString("完成：%1 单元 / %2 面，质量状态 %3")
                    .arg(result.cells).arg(result.faces).arg(q(result.quality.status)));
      appendLog("成品检查：" + q(result.product_status) + (result.exports_complete ? " · 请求的导出已完成" : " · 导出不完整，不可交付"));
      for (const auto& warning : result.warnings) appendLog("警告：" + q(warning));
      if (directory.empty()) throw std::runtime_error("未找到可显示的 polyMesh 目录。");
      if (loadMeshDirectory(q(meshflow::utf8(directory)), guided)) {
        QStringList warnings;
        for (const auto& warning : result.warnings) warnings << q(warning);
        workflow_->setGenerationWarnings(warnings);
        if (!zones_.empty() && result.product_status=="failed") {
          onCheckQuality();
        } else if (zones_.empty() && result.quality.topology.cells > 0) {
          displayQualityReport(meshflow::product_report(*current_mesh_,result.quality), q(meshflow::utf8(output)));
        } else if (zones_.empty()) {
          appendLog("多区域：当前仅显示一个网格，请单独检查当前区域质量。");
        }
      }
    };
  });
}

void MainWindow::onCheckQuality() {
  if (running_ || !current_mesh_) return;
  const auto& directory = current_mesh_directory_;
  auto checking = directory;
  try {
    const auto report = meshflow::product_report(*current_mesh_,meshflow::check_mesh(*current_mesh_));
    if (!report.pass) recordFailedZone(directory);
    appendLog(q(report.format_text()));
    // Only the visible zone owns entity IDs for the viewport. The wizard and
    // the CGNS gate, in contrast, must account for every exported region.
    auto summary = report;
    auto& worst = summary.metrics;
    for (const auto& [name,dir] : zones_) {
      if (dir==directory) { appendLog(q(name)+" · "+q(report.status)); continue; }
      checking = dir;
      auto other = loadZone(dir);
      auto part = meshflow::product_report(other,meshflow::check_mesh(other));
      appendLog(q(name)+" · "+q(part.status)+"\n"+q(part.format_text()));
      if (!part.pass) recordFailedZone(dir);
      summary.pass &= part.pass;
      if (!summary.pass) summary.status="failed";
      else if (part.status=="warning") summary.status="warning";
      worst.max_non_orthogonality = std::max(worst.max_non_orthogonality,part.metrics.max_non_orthogonality);
      worst.max_skewness = std::max(worst.max_skewness,part.metrics.max_skewness);
      worst.negative_volumes += part.metrics.negative_volumes;
      worst.min_face_weight = std::min(worst.min_face_weight,part.metrics.min_face_weight);
      for (auto& v : part.violations) {
        v.sample.clear();
        summary.violations.push_back(std::move(v));
      }
    }
    side_->setCurrentIndex(0);
    workflow_->checked(summary,int(zones_.size()));
    displayQualityReport(report,q(meshflow::utf8(directory)));
    if (bottom_tabs_) bottom_tabs_->setCurrentWidget(quality_tree_);
    const QString message=QString("成品检查 %1 区：%2。面板为当前区，逐区结果见日志。")
        .arg(zones_.empty()?1:zones_.size()).arg(!summary.pass?"失败":summary.status=="warning"?"有警告":"通过");
    appendLog(message);
    statusBar()->showMessage(message,10000);
  } catch (const std::exception& error) {
    recordFailedZone(checking);
    QMessageBox::warning(this, "质量检查失败", QString::fromUtf8(error.what()));
  }
}

void MainWindow::onExportCgns() { exportMesh(false); }

void MainWindow::clearExportReceipt() {
  receipt_->hide();
  export_info_->clear();
  export_info_->setToolTip({});
  export_path_.clear();
}

void MainWindow::showExportReceipt(const QString& path, bool vtk, bool diagnostic) {
  receipt_vtk_ = vtk;
  receipt_flagged_ = diagnostic;
  export_path_ = QDir::toNativeSeparators(QFileInfo(path).absoluteFilePath());
  QString title = vtk ? "已导出 · VTK" : "已导出 · CGNS";
  if (diagnostic) title += " · 质检未通过，仅供诊断，不可用于求解";
  else if (!vtk && !zones_.empty()) title += " · 已写出全部区域，不代表整机质检通过";
  else if (last_quality_json_.empty()) title += " · 导出时未质检";
  export_info_->setText(title + "\n" + export_path_);
  export_info_->setToolTip(export_path_);
  export_info_->setStyleSheet(diagnostic ? "color:#a32121;" : "");
  receipt_->show();
}

bool MainWindow::confirmFailedExport(bool vtk) {
  QMessageBox warning(QMessageBox::Warning, "质检未通过",
      vtk ? "当前网格未通过质量硬阈值。VTK 仅用于诊断，不可用于求解。"
          : "网格未通过质量硬阈值，已阻止导出求解用 CGNS。请先修正网格并重新质检。",
      QMessageBox::NoButton, this);
  if (!vtk) {
    QStringList failedNames;
    for (const auto& [name, path] : zones_)
      if (failed_zones_.contains(path)) failedNames << q(name);
    warning.setTextFormat(Qt::PlainText);
    warning.setInformativeText(failedNames.isEmpty() ? "需要排查时，可选择「导出 VTK」。"
        : "未通过区域：" + failedNames.join("、") + "。请切换到对应区域排查。所有区域将一起写出，不能跳过失败区。");
  }
  auto* cancel = warning.addButton("取消", QMessageBox::RejectRole);
  auto* action = warning.addButton(vtk ? "仅导出诊断 VTK" : "返回质检", QMessageBox::ActionRole);
  warning.setDefaultButton(cancel);
  warning.setEscapeButton(cancel);
  warning.exec();
  if (warning.clickedButton() != action) return false;
  if (vtk) return true;
  side_->setCurrentIndex(0);
  workflow_->goTo(Workflow::Quality);
  bottom_tabs_->setCurrentWidget(quality_tree_);
  return false;
}

void MainWindow::exportMesh(bool vtk) {
  if (running_ || !current_mesh_) return;
  clearExportReceipt();
  const bool failed = vtk ? failed_zones_.contains(current_mesh_directory_) : !failed_zones_.empty();
  if (failed && !confirmFailedExport(vtk)) {
    statusBar()->showMessage("质检未通过，本次未导出文件。", 5000);
    return;
  }
  const bool all = !vtk && !zones_.empty();
  const QString format = all ? QString("CGNS（QFlux 全部 %1 区）").arg(zones_.size()) :
                         vtk ? "VTK（当前区）" : "CGNS (QFlux 分区边界)";
  const QString filename = failed ? "diagnostic-only.vtk" : vtk ? "mesh.vtk" : "mesh.cgns";
  const QString path = QFileDialog::getSaveFileName(this, failed ? "质检未通过 · 仅导出诊断 VTK" : "导出 " + format,
      QDir(browse_directory_).filePath(filename), vtk ? "VTK (*.vtk)" : "CGNS (*.cgns)");
  if (path.isEmpty()) {
    statusBar()->showMessage("已取消导出，未写入文件。", 5000);
    return;
  }
  background("正在导出 " + format + "…", [this, path, vtk, all, failed] {
    if (all) {
      std::map<std::string, meshflow::PolyMesh> others;
      meshflow::MeshZones views;
      for (const auto& [name, dir] : zones_) {
        if (dir == current_mesh_directory_) views.emplace(name, &*current_mesh_);
        else views.emplace(name, &others.emplace(name, loadZone(dir)).first->second);
      }
      meshflow::write_qflux_cgns(views, nativePath(path));
    } else if (vtk) meshflow::export_vtk(*current_mesh_, nativePath(path));
    else meshflow::write_cgns(*current_mesh_, nativePath(path), meshflow::CgnsMode::qflux);
    return [this, path, vtk, failed] {
      if (!failed) workflow_->exported();
      showExportReceipt(path, vtk, failed);
      appendLog((failed ? "质检未通过，仅导出诊断 VTK：" : "已导出：") + path);
      statusBar()->showMessage(failed ? "质检未通过，已导出诊断 VTK，不可用于求解" : "网格导出完成", 5000);
    };
  });
}

void MainWindow::syncVisibility() {
  const QSignalBlocker guard(tree_);
  for (int i=0; i<static_cast<int>(group_items_.size()); ++i) {
    if (group_items_[i]) group_items_[i]->setCheckState(0, viewport_->isGroupHidden(i) ? Qt::Unchecked : Qt::Checked);
  }
}

void MainWindow::updateProperties() {
  const auto groups = selectedTreeGroups();
  if (groups.empty()) { properties_->setText("选中面或边界查看属性"); return; }
  double area = 0,poly_area = 0;
  int faces = 0,poly_faces = 0;
  QString name = QString("已选 %1 组").arg(groups.size());
  QString units = "m";
  for (int group : groups) {
    if (current_mesh_) {
      if (group < 0 || group >= static_cast<int>(current_mesh_->patches.size())) continue;
      const auto& patch = current_mesh_->patches[group];
      if (groups.size() == 1) name = q(patch.name) + "  ·  " + q(patch.type) + (patch.bc.empty() ? "" : " / " + q(patch.bc));
      for (int i=patch.start; i<patch.start+patch.count; ++i) {
        if (i < 0 || i >= static_cast<int>(current_mesh_->faces.size())) continue;
        const auto& ring=current_mesh_->faces[i].nodes;
        const auto size=meshflow::face_geometry(current_mesh_->points,ring).area;
        area+=size;
        if (ring.size()>=5) {poly_area+=size;++poly_faces;}
        ++faces;
      }
    } else if (current_geometry_) {
      const auto* face = current_geometry_->face_by_id(group+1);
      if (!face) continue;
      units = q(current_geometry_->unit_name).toLower();
      if (groups.size() == 1) name = QString("%1  ·  %2\n质心 (%3, %4, %5) %6")
          .arg(q(face->name),q(face->surface_type)).arg(face->centroid.x,0,'g',5)
          .arg(face->centroid.y,0,'g',5).arg(face->centroid.z,0,'g',5).arg(units);
      area += face->area; ++faces;
    }
  }
  auto text=name + QString("\n%1 个面  ·  面积 %2 %3²").arg(faces).arg(area,0,'g',7).arg(units);
  if (current_mesh_ && area>0) text+=QString("\n五边及以上 %1 面  ·  面积占比 %2%")
      .arg(poly_faces).arg(100*poly_area/area,0,'f',2);
  properties_->setText(text);
}

void MainWindow::onTreeSelectionChanged() {
  const std::vector<int> groups = selectedTreeGroups();
  updateProperties();
  if (!current_mesh_) workflow_->pickedGroups(groups);
  viewport_->setSelectedGroups(groups);
}

std::vector<int> MainWindow::selectedTreeGroups() const {
  std::vector<int> groups;
  if (tree_ == nullptr) {
    return groups;
  }
  for (QTreeWidgetItem* item : tree_->selectedItems()) {
    const QVariant groups_data = item->data(0, kGroupsRole);
    if (groups_data.isValid()) {
      for (const QVariant& value : groups_data.toList()) {
        const int group = value.toInt();
        if (std::find(groups.begin(), groups.end(), group) == groups.end()) {
          groups.push_back(group);
        }
      }
      continue;
    }
    const QVariant group_data = item->data(0, Qt::UserRole);
    if (group_data.isValid()) {
      const int group = group_data.toInt();
      if (group >= 0 && std::find(groups.begin(), groups.end(), group) == groups.end()) {
        groups.push_back(group);
      }
    }
  }
  std::sort(groups.begin(), groups.end());
  return groups;
}

void MainWindow::isolateTreeSelection() {
  const std::vector<int> visible = selectedTreeGroups();
  if (visible.empty()) {
    statusBar()->showMessage("请先在模型树选择一个 Patch 或命名选择", 4000);
    return;
  }

  std::vector<int> hidden;
  hidden.reserve(group_items_.size());
  for (int group = 0; group < static_cast<int>(group_items_.size()); ++group) {
    if (!std::binary_search(visible.begin(), visible.end(), group)) {
      hidden.push_back(group);
    }
  }
  viewport_->setHiddenGroups(hidden);
  syncVisibility();
  viewport_->setSelectedGroups(visible);
  if (current_mesh_ && display_mode_->checkedId()==Exterior) {
    viewport_->fitView(visible.size()==1);
    viewport_->update();
    updateProperties();
  }
  statusBar()->showMessage(
      QString("已隔离 %1 个组；可在“视图”页点击“显示全部”恢复").arg(visible.size()), 6000);
}

void MainWindow::showAllGroups() {
  viewport_->showAllGroups();
  if (current_mesh_ && display_mode_->checkedId()==Exterior) {viewport_->fitView();viewport_->update();}
  syncVisibility();
  statusBar()->showMessage("已显示全部 Patch", 3000);
}

void MainWindow::selectTreeGroup(int group) {
  selectTreeGroups(group >= 0 ? std::vector<int>{group} : std::vector<int>{});
}

void MainWindow::selectTreeGroups(const std::vector<int>& groups) {
  if (tree_ == nullptr) return;
  const QSignalBlocker guard(tree_);
  // 框选可能一次选中上万个面，批量更新树选择时关闭重绘避免卡顿。
  const bool bulk = groups.size() > 32;
  if (bulk) tree_->setUpdatesEnabled(false);
  tree_->clearSelection();
  QTreeWidgetItem* first = nullptr;
  for (int group : groups) {
    if (group < 0 || group >= static_cast<int>(group_items_.size())) continue;
    QTreeWidgetItem* item = group_items_[static_cast<std::size_t>(group)];
    if (item == nullptr) continue;
    item->setSelected(true);
    if (first == nullptr) first = item;
  }
  if (bulk) tree_->setUpdatesEnabled(true);
  if (first != nullptr) tree_->scrollToItem(first);
}

void MainWindow::onViewportSelectionChanged(const std::vector<int>& groups) {
  selectTreeGroups(groups);
  updateProperties();
  if (!current_mesh_) workflow_->pickedGroups(groups);
  if (groups.empty()) {
    statusBar()->showMessage("已取消选择", 2000);
  } else {
    statusBar()->showMessage(QString("已选择 %1 个面").arg(groups.size()), 3000);
  }
}

void MainWindow::onViewportContextMenu(const QPoint& global_pos, int group) {
  std::vector<int> groups = viewport_->selectedGroups();
  if (groups.empty() && group >= 0) groups.push_back(group);
  QMenu menu(this);
  QAction* hide = nullptr;
  QAction* rename = nullptr;
  if (!groups.empty()) {
    hide = menu.addAction(QString("隐藏所选面 (%1)").arg(groups.size()));
    if (current_geometry_ && !current_mesh_) {
      rename = menu.addAction(QString("重命名所选面… (%1)").arg(groups.size()));
    }
    menu.addSeparator();
  }
  QAction* show_all = menu.addAction("显示全部");
  QAction* fit = menu.addAction("适配窗口");
  QAction* chosen = menu.exec(global_pos);
  if (chosen == hide) hideSelectedGroups();
  else if (chosen == rename) renameSelectedFaces();
  else if (chosen == show_all) showAllGroups();
  else if (chosen == fit) { viewport_->fitView(); viewport_->update(); }
}

void MainWindow::hideSelectedGroups() {
  std::vector<int> groups = viewport_->selectedGroups();
  if (groups.empty()) groups = selectedTreeGroups();
  if (groups.empty()) return;
  std::vector<int> hidden = viewport_->hiddenGroups();
  for (int group : groups) {
    if (group >= 0 && std::find(hidden.begin(), hidden.end(), group) == hidden.end()) {
      hidden.push_back(group);
    }
  }
  viewport_->setHiddenGroups(hidden);
  syncVisibility();
  selectTreeGroups(viewport_->selectedGroups());
  if (!current_mesh_) workflow_->pickedGroups(viewport_->selectedGroups());
  updateProperties();
  appendLog(QString("已隐藏 %1 个所选面；可右键“显示全部”恢复").arg(groups.size()));
  statusBar()->showMessage(QString("已隐藏 %1 个所选面").arg(groups.size()), 4000);
}

void MainWindow::renameSelectedFaces() {
  if (!current_geometry_ || current_mesh_) return;
  std::vector<int> groups = viewport_->selectedGroups();
  if (groups.empty()) groups = selectedTreeGroups();
  if (groups.empty()) return;
  std::sort(groups.begin(), groups.end());
  groups.erase(std::unique(groups.begin(), groups.end()), groups.end());
  groups.erase(std::remove_if(groups.begin(), groups.end(), [this](int group) {
    return group < 0 || group >= static_cast<int>(current_geometry_->faces.size());
  }), groups.end());
  if (groups.empty()) return;

  bool ok = false;
  QString input;
  if (groups.size() == 1) {
    const auto& face = current_geometry_->faces[static_cast<std::size_t>(groups.front())];
    input = QInputDialog::getText(this, "重命名 CAD 面", "面名称：", QLineEdit::Normal,
                                  q(face.name), &ok);
  } else {
    input = QInputDialog::getText(
        this, "批量重命名 CAD 面",
        QString("已选 %1 个面\n请输入名称前缀（将命名为 前缀_1、前缀_2…）：").arg(groups.size()),
        QLineEdit::Normal, "wall", &ok);
  }
  if (!ok) return;
  input = input.trimmed();
  if (input.isEmpty()) return;

  auto valid_patch=[](const QString& s) {
    return QRegularExpression("^[A-Za-z_][A-Za-z0-9_.-]{0,31}$").match(s).hasMatch();
  };
  const auto last=groups.size()==1 ? input : QString("%1_%2").arg(input).arg(groups.size());
  if (!valid_patch(last)) {
    QMessageBox::warning(this,"边界名称","为保留 CGNS / QFlux 边界名，请使用英文字母或下划线开头的字母、数字、点、横线、下划线，含编号最多 32 字符。");
    return;
  }
  QString summary;
  std::vector<std::pair<int, QString>> renames;
  renames.reserve(groups.size());
  {
    const QSignalBlocker guard(tree_);
    const bool bulk = groups.size() > 32;
    if (bulk) tree_->setUpdatesEnabled(false);
    int ordinal = 0;
    for (int group : groups) {
      auto& face = current_geometry_->faces[static_cast<std::size_t>(group)];
      const QString name = groups.size() == 1 ? input
                                              : QString("%1_%2").arg(input).arg(++ordinal);
      face.name = name.toStdString();
      if (group < static_cast<int>(group_items_.size()) && group_items_[static_cast<std::size_t>(group)] != nullptr) {
        group_items_[static_cast<std::size_t>(group)]->setText(0, name);
      }
      renames.emplace_back(face.id, name);
      if (summary.isEmpty()) summary = name;
    }
    if (bulk) tree_->setUpdatesEnabled(true);
  }
  // 批量更新 Workflow 的模型面名、尺寸表与边界表，避免逐面线性扫描卡顿。
  workflow_->renameFaces(renames);
  updateProperties();
  viewport_->update();
  appendLog(groups.size() == 1
                ? QString("已重命名面：%1").arg(summary)
                : QString("已批量重命名 %1 个面：%2_1 … %2_%1").arg(groups.size()).arg(input));
  statusBar()->showMessage(QString("已重命名 %1 个面").arg(groups.size()), 4000);
}

void MainWindow::onEntityPicked(int group, int entity) {
  if (current_mesh_ && display_mode_->checkedId()==FlatSection && entity>=0 &&
      entity<static_cast<int>(current_mesh_->cells.size())) {
    const auto& cell=current_mesh_->cells[entity];
    const auto info=QString("截面单元 #%1   ·   %2   ·   %3 个面   ·   %4 个顶点")
      .arg(entity).arg(type_name(cell.type)).arg(current_mesh_->cell_faces[entity].size()).arg(cell.nodes.size());
    properties_->setText(info); statusBar()->showMessage(info,7000); return;
  }
  if (current_mesh_ && group>=static_cast<int>(group_items_.size()) && entity>=0 &&
      entity<static_cast<int>(current_mesh_->faces.size())) {
    const auto& face=current_mesh_->faces[entity];
    const QString info=QString("面 #%1   ·   %2 个顶点   ·   owner %3%4")
        .arg(entity).arg(face.nodes.size()).arg(face.owner)
        .arg(face.neighbour<0 ? QString() : QString("   /   neighbour %1").arg(face.neighbour));
    properties_->setText(info); statusBar()->showMessage(info,7000);
    return;
  }
  selectTreeGroup(group);
  updateProperties();
  if (!current_mesh_) workflow_->picked(group);
  QString name;
  if (group >= 0 && group < static_cast<int>(group_items_.size()) &&
      group_items_[static_cast<std::size_t>(group)] != nullptr) {
    name = group_items_[static_cast<std::size_t>(group)]->text(0);
  }
  appendLog(QString("拾取自 %1（group=%2, entity=%3）")
                .arg(name.isEmpty() ? QStringLiteral("未知") : name)
                .arg(group)
                .arg(entity));
  if (current_mesh_ && entity>=0 && entity<int(current_mesh_->faces.size())) {
    const auto& f=current_mesh_->faces[entity];
    auto msg=QString("面 #%1  ·  %2 边形  ·  owner %3").arg(entity).arg(f.nodes.size()).arg(f.owner);
    if (current_mesh_->layer_depths.contains(entity))
      msg+=QString("  ·  %1 层").arg(current_mesh_->layer_depths.at(entity));
    statusBar()->showMessage(msg,7000);
  } else statusBar()->showMessage(QString("已拾取 entity %1").arg(entity), 4000);
}

void MainWindow::onNothingPicked() {
  workflow_->pickedGroups({});
  tree_->clearSelection();
  statusBar()->showMessage("未拾取到面", 3000);
}
