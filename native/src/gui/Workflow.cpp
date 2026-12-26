#include <QCheckBox>
#include <QWheelEvent>
#include "meshflow/checks.hpp"
#include "GeometryHints.hpp"
#include <QSettings>
#include "Workflow.hpp"
#include "meshflow/surface_check.hpp"
#include "meshflow/providers.hpp"
#include "Icons.hpp"
#include "meshflow/meshing.hpp"

#include <QAbstractItemView>
#include <QComboBox>
#include <QDir>
#include <QDoubleSpinBox>
#include <QFileDialog>
#include <QFileInfo>
#include <QFormLayout>
#include <QHeaderView>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QLabel>
#include <QLocale>
#include <QLineEdit>
#include <QListWidget>
#include <QSpinBox>
#include <QPainter>
#include <QStyledItemDelegate>
#include <QPushButton>
#include <QScrollArea>
#include <QScrollBar>
#include <QSignalBlocker>
#include <QSplitter>
#include <QStackedWidget>
#include <QTableWidget>
#include <QTimer>
#include <QTreeWidget>
#include <QVBoxLayout>

#include <algorithm>
#include <cmath>
#include <map>

namespace {
const QStringList names{"导入几何", "网格尺寸", "生成面网格", "描述几何", "更新边界",
                        "更新区域", "添加边界层", "生成体网格", "检查网格质量", "导出网格"};
const Tool icons[]{Tool::Import, Tool::Size, Tool::Surface, Tool::Cube, Tool::Bounds,
                   Tool::Solid, Tool::Layers, Tool::Mesh, Tool::Check, Tool::Save};
const QStringList codes{"wall", "inflow", "outflow", "symmetry", "farfield", "generic"};
const QStringList labels{"壁面", "入口", "出口", "对称面", "远场", "普通边界"};

// 大模型边界类型列使用延迟创建的编辑委托，避免为数万行各建一个 QComboBox
// （实测 2.4 万行每行一个 QComboBox 会占用约 29 秒 UI 线程）。
class BoundaryTypeDelegate final : public QStyledItemDelegate {
 public:
  using QStyledItemDelegate::QStyledItemDelegate;
  QWidget* createEditor(QWidget* parent, const QStyleOptionViewItem&,
                        const QModelIndex&) const override {
    auto* combo = new QComboBox(parent);
    combo->addItems(labels);
    return combo;
  }
  void setEditorData(QWidget* editor, const QModelIndex& index) const override {
    auto* combo = static_cast<QComboBox*>(editor);
    combo->setCurrentIndex(std::clamp(index.data(Qt::UserRole).toInt(), 0, combo->count() - 1));
  }
  void setModelData(QWidget* editor, QAbstractItemModel* model,
                    const QModelIndex& index) const override {
    auto* combo = static_cast<QComboBox*>(editor);
    const int type = std::clamp(combo->currentIndex(), 0, static_cast<int>(labels.size()) - 1);
    model->setData(index, labels.value(type), Qt::DisplayRole);
    model->setData(index, type, Qt::UserRole);
    model->setData(index, "双击选择边界类型", Qt::ToolTipRole);
  }
  void updateEditorGeometry(QWidget* editor, const QStyleOptionViewItem& option,
                            const QModelIndex&) const override {
    editor->setGeometry(option.rect);
  }
};

QLabel* note(const QString& text) {
  auto* label = new QLabel(text);
  label->setTextFormat(Qt::PlainText);
  label->setWordWrap(true);
  label->setSizePolicy(QSizePolicy::Ignored, QSizePolicy::Preferred);
  return label;
}

// Preserve edit precision without forcing seven decimal places into every field.
class LengthBox final : public QDoubleSpinBox {
 protected:
  QString textFromValue(double value) const override {
    auto s=QDoubleSpinBox::textFromValue(value);
    const auto point=locale().decimalPoint();
    if(s.contains(point)) {
      while(s.endsWith('0'))s.chop(1);
      if(s.endsWith(point))s.chop(point.size());
    }
    return s;
  }
};
// A collapsed backend picker must not turn page scrolling into a recipe edit.
class EngineCombo final : public QComboBox {
 protected:
  void wheelEvent(QWheelEvent* event) override {
    if (!view()->isVisible()) { event->ignore(); return; }
    QComboBox::wheelEvent(event);
  }
};

QDoubleSpinBox* lengthInput(const char* name) {
  auto* box = new LengthBox;
  box->setObjectName(name);
  box->setDecimals(7);
  box->setRange(0.0000001, 1e9);
  box->setSizePolicy(QSizePolicy::Ignored, QSizePolicy::Fixed);
  box->setKeyboardTracking(false);
  return box;
}

QTableWidget* faceTable(const char* name, const QString& heading) {
  auto* table = new QTableWidget(0, 2);
  table->setObjectName(name);
  table->setHorizontalHeaderLabels({"面区域", heading});
  table->verticalHeader()->hide();
  table->verticalHeader()->setDefaultSectionSize(26);
  table->horizontalHeader()->setSectionResizeMode(0, QHeaderView::Stretch);
  table->setColumnWidth(1, 132);
  table->setSelectionBehavior(QAbstractItemView::SelectRows);
  table->setSelectionMode(QAbstractItemView::SingleSelection);
  table->setAlternatingRowColors(true);
  table->setMinimumHeight(104);
  table->setSizePolicy(QSizePolicy::Ignored, QSizePolicy::Expanding);
  return table;
}

QIcon stateIcon(bool done, bool active, bool warning) {
  QPixmap image(32,32);
  image.fill(Qt::transparent);
  QPainter p(&image);
  p.scale(2,2);
  p.setRenderHint(QPainter::Antialiasing);
  if (warning) {
    p.setPen(QPen(QColor("#b15c03"),1.9));
    p.drawLine(8,2,8,10); p.drawPoint(8,13);
  } else if (done) {
    p.setPen(QPen(QColor("#118035"),2.3));
    p.drawPolyline(QPolygonF{{2,8},{6,12},{14,3}});
  } else if (active) {
    p.setPen(QColor("#a46b00")); p.setBrush(QColor("#ffcc35"));
    p.drawPolygon(QPolygonF{{7,1},{13,1},{9,7},{13,7},{4,15},{6,9},{3,9}});
  } else {
    p.setPen(QPen(QColor("#96a3b0"),1.3)); p.drawEllipse(QPoint(8,8),4,4);
  }
  return QIcon(image);
}
}  // namespace

Workflow::Workflow(QWidget* parent) : QWidget(parent) {
  setObjectName("workflow");
  auto* layout = new QVBoxLayout(this);
  layout->setContentsMargins(5,5,5,5);
  layout->setSpacing(4);
  auto* split = new QSplitter(Qt::Vertical);
  split->setChildrenCollapsible(false);
  layout->addWidget(split);
  auto* top = new QWidget;
  auto* nav = new QVBoxLayout(top);
  nav->setContentsMargins(0,0,0,0);
  nav->setSpacing(3);
  auto* mode = new QLabel("  水密几何  /  Watertight Geometry");
  mode->setObjectName("workflowMode");
  nav->addWidget(mode);
  tasks_ = new QTreeWidget;
  tasks_->setObjectName("workflowTree");
  tasks_->setColumnCount(3);
  tasks_->setHeaderHidden(true);
  tasks_->setRootIsDecorated(false);
  tasks_->setUniformRowHeights(true);
  tasks_->header()->setStretchLastSection(false);
  tasks_->header()->setSectionResizeMode(1, QHeaderView::Stretch);
  tasks_->header()->setMinimumSectionSize(20);
  tasks_->setColumnWidth(0, 27);
  tasks_->setColumnWidth(2, 68);
  tasks_->setMinimumHeight(100);
  for (int i=0; i<Count; ++i) {
    auto* item = new QTreeWidgetItem(tasks_, {QString(), names[i], {}});
    item->setIcon(1, toolIcon(icons[i]));
    item->setTextAlignment(2, Qt::AlignCenter);
    items_[i] = item;
  }
  nav->addWidget(tasks_);
  split->addWidget(top);
  auto* bottom = new QWidget;
  auto* detail = new QVBoxLayout(bottom);
  detail->setContentsMargins(0,0,0,0);
  detail->setSpacing(4);
  auto* header = new QHBoxLayout;
  header->setContentsMargins(0,0,0,0);
  header->setSpacing(6);
  title_ = new QLabel;
  title_->setObjectName("taskTitle");
  auto_ = new QPushButton("一键完成");
  auto_->setObjectName("autoRun");
  auto_->setToolTip("按当前尺寸、边界和边界层设置自动执行剩余步骤：生成面网格 → 确认几何/边界/区域 → 边界层（未启用则跳过）→ 生成体网格 → 质量检查，最后停在导出步骤。");
  header->addWidget(title_, 1);
  header->addWidget(auto_);
  detail->addLayout(header);
  // The minimum height and scroll position of a long form must not leak to other steps.
  panels_ = new QStackedWidget;
  panels_->setMinimumHeight(100);
  connect(panels_, &QStackedWidget::currentChanged, this, [this](int step) {
    if (step < 0) return;
    auto* page = static_cast<QScrollArea*>(panels_->widget(step));
    page->verticalScrollBar()->setValue(0);
    page->horizontalScrollBar()->setValue(0);
  });
  // Stay above the scrolling form, including after auto-advance to Export.
  quality_card_=new QWidget;
  auto* summary=new QVBoxLayout(quality_card_);
  summary->setContentsMargins(6,2,6,2); summary->setSpacing(3);
  quality_=note({}); quality_->setObjectName("qualitySummary");
  summary->addWidget(quality_);
  generation_warnings_=note({}); generation_warnings_->setObjectName("generationWarnings");
  generation_warnings_->setStyleSheet("color:#975400;"); generation_warnings_->hide();
  summary->addWidget(generation_warnings_);
  auto* links=new QHBoxLayout;
  violations_=new QPushButton; violations_->setObjectName("locateViolations");
  worst_=new QPushButton; worst_->setObjectName("locateWorstFaces");
  worst_->setToolTip("按非正交角排序，仅为最差样本，不代表超限数量。");
  links->addWidget(violations_); links->addWidget(worst_); summary->addLayout(links);
  connect(violations_,&QPushButton::clicked,this,[this]{emit locateQualityRequested(false);});
  connect(worst_,&QPushButton::clicked,this,[this]{emit locateQualityRequested(true);});
  quality_card_->hide(); detail->addWidget(quality_card_);
  detail->addWidget(panels_, 1);
  auto page = [&] {
    auto* scroll = new QScrollArea;
    scroll->setWidgetResizable(true);
    scroll->setFrameShape(QFrame::NoFrame);
    auto* pane = new QWidget;
    auto* form = new QFormLayout(pane);
    scroll->setWidget(pane);
    panels_->addWidget(scroll);
    form->setContentsMargins(7,6,7,6);
    form->setSpacing(7);
    form->setFieldGrowthPolicy(QFormLayout::AllNonFixedFieldsGrow);
    return form;
  };
  auto browse = [&](QLineEdit*& input, bool file) {
    auto* row = new QHBoxLayout;
    input = new QLineEdit;
    input->setObjectName(file ? "geometryPath" : "caseParent");
    input->setPlaceholderText(file ? "选择 STEP / BREP 文件" : "选择输出父目录");
    auto* button = new QPushButton(toolIcon(Tool::Folder), "");
    button->setToolTip(file ? "浏览几何文件" : "选择输出父目录");
    button->setFixedWidth(32);
    row->addWidget(input,1); row->addWidget(button);
    connect(button, &QPushButton::clicked, this, [this, input, file] {
      const auto initial = input->text().isEmpty() ? QDir::homePath() : input->text();
      const auto chosen = file ? QFileDialog::getOpenFileName(this, "导入几何", initial,
                                                            "CAD (*.step *.stp *.brep)")
                               : QFileDialog::getExistingDirectory(this, "输出父目录", initial);
      if (!chosen.isEmpty()) input->setText(chosen);
    });
    return row;
  };
  auto* form = page();
  form->addRow("文件名称", browse(path_, true));
  units_ = new QComboBox;
  units_->setObjectName("geometryUnits");
  units_->addItems({"mm", "cm", "m", "in"});
  form->addRow("长度单位", units_);
  form->addRow(note("导入封闭流体体积。STEP 自动换算为 mm，BREP 按所选单位读取。多实体可预览接触面并分区设定。"));
  connect(path_, &QLineEdit::textChanged, this, [this](const QString& path) {
    const bool step = path.endsWith(".step", Qt::CaseInsensitive) || path.endsWith(".stp", Qt::CaseInsensitive);
    if (step) units_->setCurrentIndex(0);
    units_->setEnabled(!step);
  });
  connect(path_, &QLineEdit::returnPressed, this, &Workflow::execute);
  form = page();
  dimensions_ = note({}); dimensions_->setObjectName("cadDimensions");
  dimensions_->setStyleSheet("color:#486579;");
  form->addRow(dimensions_);
  auto* density = new QHBoxLayout; density->setSpacing(3);
  const QStringList presetLabels{"粗略","标准","精细"};
  const QStringList presetNames{"densityCoarse","densityStandard","densityFine"};
  for(int i=0;i<3;++i){
    auto* b=presets_[i]=new QPushButton(presetLabels[i]);
    b->setCheckable(true); b->setObjectName(presetNames[i]);
    b->setStyleSheet("QPushButton { padding:5px 3px; } QPushButton:checked {background:#deeffd;border:1px solid #1876af;color:#124f7d;font-weight:600;}");
    density->addWidget(b,1);
    connect(b,&QPushButton::clicked,this,[this,i]{selectDensity(i);});
  }
  form->addRow(density);
  local_maximum_ = lengthInput("localGlobalSize");
  local_minimum_ = lengthInput("localMinSize");
  form->addRow("全局尺寸", local_maximum_);
  form->addRow("最小尺寸", local_minimum_);
  size_origin_=note({});size_origin_->setObjectName("sizeOrigin");form->addRow(size_origin_);
  toggle_faces_=new QPushButton;toggle_faces_->setObjectName("toggleFaceSizes");
  toggle_faces_->setCheckable(true);
  toggle_faces_->setStyleSheet("QPushButton{text-align:left;padding:4px 6px;}");
  form->addRow(toggle_faces_);
  face_tools_=new QWidget;
  auto* tools=new QVBoxLayout(face_tools_);tools->setContentsMargins(0,0,0,0); tools->setSpacing(4);
  sizing_=faceTable("localSizes","目标尺寸");
  sizing_->setSelectionMode(QAbstractItemView::ExtendedSelection);
  selection_note_ = note({}); selection_note_->setObjectName("localSelectionCount");
  tools->addWidget(selection_note_);
  auto* faceActions=new QHBoxLayout;
  apply_face_=new QPushButton("选面后使用推荐值");apply_face_->setObjectName("applyFaceHint");
  clear_face_=new QPushButton("跟随全局");clear_face_->setObjectName("clearFaceSize");
  faceActions->addWidget(apply_face_,1);faceActions->addWidget(clear_face_);
  tools->addLayout(faceActions);tools->addWidget(sizing_);
  form->addRow(face_tools_); face_tools_->hide();
  remember_=new QCheckBox("下次沿用此模型的尺寸");remember_->setObjectName("rememberSizing");remember_->setChecked(true);
  remember_->setToolTip("面网格闭合后记录全局、最小和手填的局部尺寸。只用于同一几何、实体和单位。取消后下次成功生成会清除该记录。");
  form->addRow(remember_);
  connect(toggle_faces_,&QPushButton::toggled,this,[this](bool yes){face_tools_->setVisible(yes);updateSizeSummary();});
  connect(sizing_, &QTableWidget::itemSelectionChanged, this, [this]{
    updateFaceHint();
    if (currentStep()==Local && next_==Local) emit localFacesSelected(selectedSizeRows());
  });
  connect(sizing_,&QTableWidget::itemChanged,this,[this](QTableWidgetItem* cell){
    if(cell->column()==1){reused_=false;updateSizeSummary();}
  });
  connect(clear_face_, &QPushButton::clicked, this, [this]{ setSelectedSizes(true); });
  connect(apply_face_, &QPushButton::clicked, this, [this]{ setSelectedSizes(false); });
  form = page();
  range_note_=note({});range_note_->setObjectName("recommendedRange");form->addRow(range_note_);
  maximum_ = lengthInput("globalSize");
  minimum_ = lengthInput("minSize");
  connect(local_maximum_, &QDoubleSpinBox::valueChanged, maximum_, &QDoubleSpinBox::setValue);
  connect(local_minimum_, &QDoubleSpinBox::valueChanged, minimum_, &QDoubleSpinBox::setValue);
  form->addRow("全局尺寸", maximum_);
  form->addRow("最小尺寸", minimum_);
  auto* resetRange=new QPushButton("恢复标准尺寸");resetRange->setObjectName("resetSizeRange");
  resetRange->setToolTip("仅恢复全局与最小尺寸，保留手填的局部值和内核设置。");
  form->addRow(resetRange);
  connect(resetRange,&QPushButton::clicked,this,[this]{selectDensity(1);});
  for(auto* box:{maximum_,minimum_})connect(box,&QDoubleSpinBox::valueChanged,this,[this]{
    density_=-1;reused_=false;updateSizeSummary();
  });
  grade_size_ = new QCheckBox("限制尺寸增长率");
  grade_size_->setObjectName("gradeSizing");
  size_growth_ = new QDoubleSpinBox;
  size_growth_->setObjectName("sizeGrowth");
  size_growth_->setRange(1.01,2.00); size_growth_->setSingleStep(.01);
  size_growth_->setDecimals(2); size_growth_->setValue(1.10); size_growth_->setEnabled(false);
  connect(grade_size_, &QCheckBox::toggled, size_growth_, &QDoubleSpinBox::setEnabled);
  engine_ = new EngineCombo;
  engine_->setObjectName("meshBackend");
  for(const auto& route:meshflow::providers::routes()){
    QJsonObject request{{"surface",QString::fromStdString(route.surface)},
                        {"volume",QString::fromStdString(route.volume)},
                        {"dual",QString::fromStdString(route.dual)}};
    if(!route.parameters.empty()){
      QJsonObject parameters;
      for(const auto& [key,value]:route.parameters)
        parameters[QString::fromStdString(key)]=value;
      request["parameters"]=parameters;
    }
    auto label=QString::fromStdString(route.title);
    if(!route.unavailable.empty())label+="（未配置）";
    engine_->addItem(label,request.toVariantMap());
    engine_->setItemData(engine_->count()-1,route.layers,Qt::UserRole+1);
    engine_->setItemData(engine_->count()-1,QString::fromStdString(route.unavailable),Qt::UserRole+2);
  }
  engine_->setToolTip("外部后端需要配置独立运行环境。不可用时将报错，不会静默切换。专用扫掠请选择自动。");
  form->addRow("网格内核",engine_);
  form->addRow(grade_size_, size_growth_);
  form->addRow(note("增长率仅适用于不铺边界层的区域。选择其他内核不会自动回退。"));
  form = page();
  description_ = note({});
  form->addRow(description_);
  form->addRow("几何类型", note("仅流体域，已封闭，无需封盖"));
  form = page();
  form->addRow(note("单击图形中的面定位边界。边界类型和面编号写入命名选择，保留各自 Patch。"));
  boundaries_ = faceTable("boundaryTypes", "边界类型");
  boundaries_->setItemDelegateForColumn(1, new BoundaryTypeDelegate(boundaries_));
  form->addRow(boundaries_);
  connect(boundaries_, &QTableWidget::currentCellChanged, this, [this](int row, int, int, int) {
    if (row >= 0) emit faceSelected(row);
  });
  form = page();
  region_ = note({});
  form->addRow("区域名称", note("region0"));
  form->addRow("区域类型", note("流体  /  Fluid"));
  form->addRow(region_);
  form = page();
  layers_ = new QComboBox;
  layers_->setObjectName("addLayers"); layers_->addItems({"否", "是"});
  form->addRow("添加边界层？", layers_);
  layer_controls_ = new QWidget;
  auto* inputs = new QFormLayout(layer_controls_);
  inputs->setContentsMargins(0,0,0,0); inputs->setSpacing(5);
  inputs->setFieldGrowthPolicy(QFormLayout::AllNonFixedFieldsGrow);
  grow_ = new QComboBox;
  grow_->setObjectName("growOn"); grow_->addItems({"所有壁面", "指定壁面"});
  inputs->addRow("生长面", grow_);
  walls_ = new QListWidget;
  walls_->setObjectName("layerWalls"); walls_->setFixedHeight(85);
  walls_->setAlternatingRowColors(true);
  inputs->addRow(walls_);
  grow_->setToolTip("在流体区域内沿选定壁面的法向生成边界层。");
  layer_count_ = new QSpinBox;
  layer_count_->setObjectName("layerCount"); layer_count_->setRange(1,100); layer_count_->setValue(5);
  inputs->addRow("层数", layer_count_);
  height_mode_ = new QComboBox;
  height_mode_->setObjectName("heightMode"); height_mode_->addItems({"首层高度", "总厚度"});
  height_ = lengthInput("layerHeight");
  height_->setMinimum(0.0);
  height_->setSpecialValueText("请按工况输入");
  height_->setToolTip("尺寸推荐不推断首层高度或总厚度。请按流速、流体性质及近壁处理要求输入。");
  inputs->addRow(height_mode_, height_);
  ratio_ = new QDoubleSpinBox;
  ratio_->setObjectName("growthRate"); ratio_->setDecimals(3); ratio_->setRange(1,3);
  ratio_->setSingleStep(0.05); ratio_->setValue(1.2);
  inputs->addRow("增长率", ratio_);
  collision_=new QComboBox; collision_->setObjectName("collisionMode");
  collision_->addItems({"严格 · 相撞即停止","保首层 · 压缩外层","保首层 · 压缩后阶梯减层"});
  collision_->setToolTip("压缩只降低增长率；阶梯模式还允许局部减少外层，以金字塔和四面体共形衔接。无法保留首层与最少层数时停止。");
  more_layers_=new QPushButton;
  more_layers_->setObjectName("toggleLayerDetails");
  more_layers_->setCheckable(true);
  more_layers_->setStyleSheet("QPushButton{text-align:left;padding:4px 6px;}");
  inputs->addRow(more_layers_);
  layer_details_=new QWidget;
  auto* options=new QFormLayout(layer_details_);
  options->setContentsMargins(0,0,0,0);options->setSpacing(5);
  options->setFieldGrowthPolicy(QFormLayout::AllNonFixedFieldsGrow);
  options->addRow("狭缝处理",collision_);
  stair_controls_=new QWidget;
  auto* stair=new QHBoxLayout(stair_controls_);
  stair->setContentsMargins(0,0,0,0); stair->setSpacing(5);
  min_layers_=new QSpinBox; min_layers_->setObjectName("minLayers");
  min_layers_->setRange(1,layer_count_->value()); min_layers_->setValue(2);
  gap_factor_=new QDoubleSpinBox; gap_factor_->setObjectName("gapFactor");
  gap_factor_->setRange(0,5); gap_factor_->setDecimals(2); gap_factor_->setSingleStep(.1); gap_factor_->setValue(1);
  gap_factor_->setToolTip("预留核心间隙取局部最长基边 × 系数与射线间隙 20% 中的较大值。");
  stair->addWidget(new QLabel("最少层数")); stair->addWidget(min_layers_,1);
  stair->addWidget(new QLabel("间隙系数")); stair->addWidget(gap_factor_,1);
  options->addRow(stair_controls_);
  terminate_=new QCheckBox("在选区边缘、锐边收口");
  terminate_->setObjectName("terminateAtFeatures");
  terminate_->setToolTip("固定轮廓，不移动相邻 CAD 面。收口带允许零层，并在报告中单独列出面积。");
  options->addRow(terminate_);
  connect(terminate_, &QCheckBox::toggled, this, &Workflow::updateLayers);
  honeycomb_=new QCheckBox("蜂窝多面体核心与多边形壁面");
  honeycomb_->setObjectName("honeycombCore");
  honeycomb_->setToolTip("平滑壁面合并整列，核心按层顶多边形局部重构。质量不达标时保留共形分面或三角棱柱，不删层。");
  options->addRow(honeycomb_);
  inputs->addRow(layer_details_);
  connect(more_layers_,&QPushButton::toggled,this,&Workflow::updateLayers);
  connect(honeycomb_, &QCheckBox::toggled, this, &Workflow::updateLayers);
  form->addRow(layer_controls_);
  layer_info_ = note({}); layer_info_->setObjectName("layerInfo"); form->addRow(layer_info_);
  connect(walls_, &QListWidget::currentRowChanged, this, [this](int row) {
    if (row>=0) emit faceSelected(walls_->item(row)->data(Qt::UserRole).toInt());
  });
  connect(walls_, &QListWidget::itemChanged, this, &Workflow::updateLayers);
  connect(layers_, &QComboBox::currentIndexChanged, this, [this]{ updateLayers(); refresh(); });
  connect(grow_, &QComboBox::currentIndexChanged, this, &Workflow::updateLayers);
  connect(collision_, &QComboBox::currentIndexChanged, this, &Workflow::updateLayers);
  connect(height_mode_, &QComboBox::currentIndexChanged, this, &Workflow::updateLayers);
  connect(layer_count_, &QSpinBox::valueChanged, this, &Workflow::updateLayers);
  connect(layer_count_, &QSpinBox::valueChanged, min_layers_, &QSpinBox::setMaximum);
  connect(min_layers_, &QSpinBox::valueChanged, this, &Workflow::updateLayers);
  for (auto* control : {height_,ratio_,gap_factor_})
    connect(control, &QDoubleSpinBox::valueChanged, this, &Workflow::updateLayers);
  updateLayers();
  form = page();
  fill_ = new QComboBox;
  fill_->setObjectName("volumeFill");
  fill_->addItems({"四面体  /  Tetrahedral", "多面体  /  Polyhedra", "四面体成对聚合  /  Agglomerate"});
  fill_->setCurrentIndex(1);
  form->addRow("填充方式", fill_);
  auto* requested = note(engine_->currentText());
  requested->setObjectName("requestedBackend");
  connect(engine_, &QComboBox::currentTextChanged, requested, &QLabel::setText);
  form->addRow("所选内核", requested);
  max_faces_ = new QSpinBox;
  max_faces_->setRange(6, 64);
  max_faces_->setValue(16);
  form->addRow("聚合面数上限", max_faces_);
  form->setRowVisible(max_faces_,false);
  volume_form_ = form;
  form->addRow("输出位置", browse(output_, false));
  volume_layers_ = note({}); volume_layers_->setObjectName("volumeLayerInfo"); form->addRow(volume_layers_); volume_layers_->hide();
  fill_note_ = note({});
  fill_note_->setObjectName("volumeFillNote");
  form->addRow(fill_note_);
  connect(fill_, &QComboBox::currentIndexChanged, this, &Workflow::updateFillUi);
  updateFillUi();
  connect(engine_, &QComboBox::currentIndexChanged, this, [this] {
    if (gmshDualLayers()) {
      if (layers_->currentIndex()==0) {
        const QSignalBlocker guard(layers_);
        layers_->setCurrentIndex(1);
      }
      if (fill_->currentIndex()!=1) fill_->setCurrentIndex(1);
    }
    if (gmshHexMesh()) {
      if (layers_->currentIndex()!=0) {
        const QSignalBlocker guard(layers_);
        layers_->setCurrentIndex(0);
      }
      if (fill_->currentIndex()!=0) fill_->setCurrentIndex(0);
      fill_->setEnabled(false);
    } else {
      fill_->setEnabled(true);
    }
    updateFillUi();
    updateLayers();
    refresh();
  });
  form = page();
  mesh_summary_ = note({});
  form->addRow(mesh_summary_);
  form = page();
  format_ = new QComboBox; format_->setObjectName("exportFormat");
  format_->addItems({"CGNS  /  QFlux 分区边界", "VTK  /  Unstructured Grid"});
  form->addRow("文件格式", format_);
  form->addRow(note("CGNS 供求解器使用，VTK 用于后处理，坐标单位 m。再次查看请用「重开原生网格」选择 polyMesh 或多区目录。"));
  notice_ = note({});
  notice_->setObjectName("taskNotice");
  detail->addWidget(notice_);
  fix_engine_=new QPushButton("返回修改内核（保留参数）");
  fix_engine_->setObjectName("editLayerBackend");
  detail->addWidget(fix_engine_); fix_engine_->hide();
  connect(fix_engine_, &QPushButton::clicked, this, [this]{
    goTo(Surface); revert(); revealField(engine_);
  });
  guide_ = new QLabel("提示：点击下方按钮逐步执行；也可点击右上角「一键完成」自动完成剩余步骤，并在导出前暂停。");
  guide_->setObjectName("workflowGuide");
  guide_->setWordWrap(true);
  guide_->setStyleSheet("color:#5d6f7c;");
  detail->addWidget(guide_);
  auto* buttons = new QHBoxLayout;
  back_ = new QPushButton("上一步");back_->setObjectName("previousStep");
  edit_ = new QPushButton("回退并编辑");
  edit_->setObjectName("revertTask");
  primary_ = new QPushButton;
  primary_->setObjectName("runTask");
  buttons->addWidget(back_); buttons->addWidget(edit_); buttons->addStretch();
  buttons->addWidget(primary_);
  quick_=new QPushButton("快速生成");quick_->setObjectName("quickSurface");
  quick_->setToolTip("跳过第 03 步的确认，直接按当前尺寸和内核生成面网格。");
  quick_->setStyleSheet("QPushButton{padding:5px 6px;background:#fafbfd;color:#1b496a;border:1px solid #aab9c7;} QPushButton:disabled{color:#788b9a;}");
  buttons->addWidget(quick_);
  connect(auto_,&QPushButton::clicked,this,[this]{
    if(standalone_)return;
    auto_run_=true;
    autoContinue();
  });
  connect(quick_,&QPushButton::clicked,this,[this]{
    if(currentStep()!=Local || next_!=Local || standalone_)return;
    execute(); // validate per-face entries and enter the regular Surface step
    if(currentStep()==Surface && next_==Surface)execute();
  });
  detail->addLayout(buttons);
  split->addWidget(bottom);
  split->setSizes({320,300});
  // Give the selected-zones list room without permanently changing a user's split.
  auto adjust = [this,split] {
    auto& previous=previous_split_;
    const bool showLocal=currentStep()==Local && toggle_faces_->isChecked();
    const bool expanded=showLocal || (currentStep()==Layers && layers_->currentIndex());
    if (expanded) {
      if (previous.isEmpty()) previous=split->sizes();
      const int needed=showLocal?475:(grow_->currentIndex()?400:315)+(curved_walls_?26:0)+
          (more_layers_->isChecked()?(collision_->currentIndex()==2?122:43):0);
      const int extra=std::max(0,std::min(previous[0]-125,needed-previous[1]));
      split->setSizes({previous[0]-extra, previous[1]+extra});
      tasks_->scrollToItem(items_[currentStep()]);
    } else if (!expanded && !previous.isEmpty()) {
      split->setSizes(previous); previous.clear();
    }
  };
  connect(toggle_faces_,&QPushButton::toggled,this,adjust);
  connect(more_layers_,&QPushButton::toggled,this,adjust);
  for (auto* control : {layers_,grow_,collision_})
    connect(control, &QComboBox::currentIndexChanged, this, adjust);
  connect(tasks_, &QTreeWidget::currentItemChanged, this, [this,adjust](QTreeWidgetItem*,QTreeWidgetItem* previous) {
    refresh(); adjust();
    if (currentStep()==Layers) updateLayers();
    else if (previous==items_[Layers]) emit previewWalls({});
  });
  connect(primary_, &QPushButton::clicked, this, &Workflow::execute);
  connect(edit_, &QPushButton::clicked, this, &Workflow::revert);
  connect(back_, &QPushButton::clicked, this, [this]{
    // Before generation, advanced and basic sizing edit a single pending request.
    if(currentStep()==Surface && next_==Surface && !standalone_)advance(Local);
    else goTo(currentStep()-1);
  });
  goTo(Import);
}

int Workflow::currentStep() const { return tasks_->indexOfTopLevelItem(tasks_->currentItem()); }
QString Workflow::units() const { return units_->currentText(); }

bool Workflow::gmshDualLayers() const {
  if (!engine_) return false;
  const QVariantMap backend = engine_->currentData().toMap();
  if (backend.value("volume").toString() != "gmsh-dual") return false;
  return backend.value("parameters").toMap().value("boundary_layer").toDouble() == 1.0;
}

bool Workflow::gmshHexMesh() const {
  if (!engine_) return false;
  const QString volume = engine_->currentData().toMap().value("volume").toString();
  return volume == "gmsh-hybrid" || volume == "gmsh-hex";
}

void Workflow::updateFillUi() {
  if (!fill_ || !fill_note_) return;
  const bool hex = gmshHexMesh();
  const int index = fill_->currentIndex();
  if (volume_form_) volume_form_->setRowVisible(max_faces_, !hex && index != 0);
  fill_note_->setText(hex
      ? "Gmsh 5 六面体/混合内核直接控制输出单元类型：六面体主导模式输出混合单元，全六面体模式输出纯六面体。"
      : index == 1 ? "蜂窝模式在核心构造顶点对偶，面数上限只用于过渡区聚合。未能安全聚合的四面体会单列提示。"
      : index == 2 ? "合并相邻四面体，保留原三角边界和未合并单元。" : "生成四面体体网格。案例保存到新建子目录。");
}

void Workflow::goTo(int step) {
  if (step < Import || step >= Count) return;
  tasks_->setCurrentItem(items_[step]);
  tasks_->scrollToItem(items_[step]);
  refresh();
}

void Workflow::advance(int next) {
  next_ = next;
  reached_ = std::max(reached_, next);
  goTo(std::min<int>(next, Export));
}

void Workflow::refresh() {
  const int step = currentStep();
  if (step < 0) return;
  const QSignalBlocker guard(tasks_);
  for (int i = 0; i < Count; ++i) {
    const bool external = standalone_ && i < Quality;
    const bool skipped = i == Layers && i < next_ && !layers_->currentIndex();
    const bool stale = !external && i > next_ && i < reached_;
    const bool done = !external && i < next_ && !skipped;
    const bool active = i == next_;
    auto* item = items_[i];
    item->setIcon(0, stateIcon(done, active, stale && !active));
    item->setText(2, external ? (i == Volume ? "已载入" : "—") : skipped ? "已跳过" :
                       done ? "已完成" : stale ? "待更新" : active ? "当前" : "待处理");
    item->setForeground(2, QBrush(QColor(done ? "#237345" : active ? "#855300" : "#5d6f7c")));
    item->setForeground(1, QBrush(QColor(external || i > next_ ? "#697c8a" : "#102d46")));
  }
  for (int i=0; i<Count; ++i) panels_->widget(i)->setSizePolicy(QSizePolicy::Ignored,
      i==step ? QSizePolicy::Preferred : QSizePolicy::Ignored);
  panels_->setCurrentIndex(step);
  fix_engine_->hide();
  quality_card_->setVisible(step>=Quality && next_>=Quality && !quality_->text().isEmpty());
  title_->setText(QString("  %1   %2").arg(step + 1, 2, 10, QChar('0')).arg(names[step]));
  const bool available = step == next_ || step == Import || (step >= Quality && step < next_);
  const bool reviewLayers = step == Layers && step < next_ && !standalone_;
  panels_->setEnabled(available || reviewLayers);
  if (step == Layers) {
    // Leave both scroll areas live. Lock the editors and item flags, not the
    // QListWidget or its viewport. Flag changes must not trigger a layer preview.
    for (auto* field : std::array<QWidget*,8>{layers_, grow_, layer_count_, height_mode_,
                                              height_, ratio_, more_layers_, layer_details_})
      field->setEnabled(!reviewLayers);
    const QSignalBlocker guard(walls_);
    for (int i=0; i<walls_->count(); ++i) {
      auto* item = walls_->item(i);
      auto flags = item->flags();
      flags.setFlag(Qt::ItemIsEnabled, !reviewLayers);
      flags.setFlag(Qt::ItemIsUserCheckable, !reviewLayers);
      if (flags != item->flags()) item->setFlags(flags);
    }
  }
  if (step == Import && !input_.isEmpty() && path_->text() != input_) path_->setText(input_);
  edit_->setVisible(!standalone_ && step > Import && step < Quality && step < next_);
  back_->setEnabled(step > (standalone_ ? Quality : Import));
  primary_->setEnabled(available || (step < next_ && !standalone_));
  primary_->setText(!available && step < next_ ? "继续" : step == Layers && !layers_->currentIndex() ? "跳过边界层" :
                    step == Local ? "下一步：生成面网格" : step == Describe ? "确认几何" : names[step]);
  primary_->setToolTip(step == Import ? "导入 CAD 几何并进入尺寸设置" :
                       step == Local ? "进入第 03 步，可确认内核后再生成面网格" :
                       step == Describe ? "确认几何为单个封闭流体域" :
                       step == Layers && !layers_->currentIndex() ? "不添加边界层，直接进入体网格" :
                       QString());
  const bool fast=step==Local && next_==Local && !standalone_;
  quick_->setVisible(fast);
  primary_->setStyleSheet(fast?"QPushButton#runTask {padding:5px 6px;}":"");
  if(fast)updateSizeSummary();
  if(auto_){
    const bool canAuto=!standalone_ && next_<Export;
    auto_->setVisible(canAuto);
    auto_->setEnabled(canAuto && !reviewLayers);
    auto_->setText(auto_run_?"自动进行中…":"一键完成");
  }
  QString reason;
  if (!available && standalone_ && step < Quality) reason = "已载入外部网格。要重新划分，请从导入几何开始。";
  else if (step > next_) reason = "请先完成：" + names.at(next_);
  else if (reviewLayers) reason = "只读查看。回退编辑后需重做后续步骤。";
  else if (!available) reason = "回退后，下游任务需重新执行。";
  else if (step == Describe && !closed_) reason = "检测到开放边或非流形边，无法作为水密流体域。";
  else if (step == Describe && solids_ != 1) reason = "此流程需要单个封闭实体。多区域请从「多区域网格」预览接口。";
  else if (step == Quality && !passed_ && !quality_->text().isEmpty()) reason = "未通过硬阈值，请检查质量报告。";
  notice_->setText(reason);
  notice_->setVisible(!reason.isEmpty());
  guide_->setVisible(step < Quality && reason.isEmpty());
}

// A validation notice can shrink the viewport. Reveal the field after Qt lays it out,
// not on ordinary edits or each refresh of the same step. These fields live with the form.
void Workflow::revealField(QWidget* field) {
  auto* page = static_cast<QScrollArea*>(panels_->currentWidget());
  if (!page->isAncestorOf(field)) return;
  field->setFocus();
  QTimer::singleShot(0, field, [this, page, field] {
    if (panels_->currentWidget() == page && field->isVisible())
      page->ensureWidgetVisible(field, 4, std::max(8,(page->viewport()->height()-field->height())/2));
  });
}

void Workflow::fail(const QString& message) {
  auto_run_=false;
  // Give the actionable notice the guide's space instead of stacking both over a short form.
  guide_->hide();
  notice_->setText(message.left(180));
  notice_->setToolTip(message);
  notice_->show();
}

namespace {
QString sizeNumber(double value){return QString::number(value,'g',8);}
QSettings sizeStore() {
  // No automatic migration of development profiles, no changes to window settings.
  return QSettings(QSettings::IniFormat,QSettings::UserScope,"MeshFlow","SurfaceSizing");
}
}

namespace size_hint = meshflow::size_hint;

void Workflow::selectDensity(int mode){
  if(mode<0 || mode>2 || !plan_.valid())return;
  density_=mode;reused_=false;
  const auto r=size_hint::range(plan_,mode);
  const QSignalBlocker guard1(maximum_),guard2(minimum_);
  maximum_->setValue(r.maximum);minimum_->setValue(r.minimum);
  maximum_->setSingleStep(size_hint::neat(r.maximum*.1));minimum_->setSingleStep(size_hint::neat(r.minimum*.1));
  updateSizeSummary();
}

std::vector<int> Workflow::selectedSizeRows() const {
  std::vector<int> rows;
  // Current index is only the keyboard cursor. It can survive deselection.
  for (const auto& index : sizing_->selectionModel()->selectedRows(0)) {
    const int row=index.row();
    if (row>=0 && row<int(layer_model_.faces.size()) && sizing_->item(row,1)) rows.push_back(row);
  }
  return rows;
}

void Workflow::setSelectedSizes(bool followGlobal) {
  if (currentStep()!=Local || next_!=Local) return;
  const auto rows=selectedSizeRows();
  if (rows.empty()) return;
  QStringList values;
  for (int row : rows) {
    const double h=followGlobal ? 0. : size_hint::faceSize(layer_model_.faces[row],{maximum_->value(),minimum_->value()});
    if (!followGlobal && !(h>0)) return; // no partial batch writes
    values << (followGlobal ? QString{} : QString::number(h,'g',15));
  }
  const QSignalBlocker guard(sizing_);
  for (int row : rows) sizing_->item(row,1)->setText(values.takeFirst());
  reused_=false;
  updateSizeSummary();
}

void Workflow::updateFaceHint(){
  const auto rows=selectedSizeRows();
  selection_note_->setText(rows.empty() ? "已选 0 面 · 点选模型或表格，Ctrl / Shift 多选" :
      rows.size()==1 ? "已选 1 面 · " + sizing_->item(rows.front(),0)->text() : QString("已选 %1 面 · 逐面计算推荐尺寸").arg(rows.size()));
  bool available=!rows.empty(), configured=false;
  double h=0.;
  for (int row : rows) {
    h=size_hint::faceSize(layer_model_.faces[row],{maximum_->value(),minimum_->value()});
    available &= h>0;
    configured |= !sizing_->item(row,1)->text().trimmed().isEmpty();
  }
  apply_face_->setEnabled(available);
  apply_face_->setText(!available ? QString("选面后使用推荐值") : rows.size()>1 ? QString("逐面应用推荐") :
      QString("应用推荐  %1 %2").arg(sizeNumber(h),model_units_));
  clear_face_->setEnabled(configured);
}

void Workflow::updateSizeSummary(){
  const QSignalBlocker syncMax(local_maximum_), syncMin(local_minimum_);
  local_maximum_->setValue(maximum_->value());
  local_minimum_->setValue(minimum_->value());
  local_maximum_->setSingleStep(maximum_->singleStep());
  local_minimum_->setSingleStep(minimum_->singleStep());
  int count=0; bool conflict=false;
  for(int row=0;row<sizing_->rowCount();++row){
    const auto* item=sizing_->item(row,1); if(!item || item->text().trimmed().isEmpty())continue;
    ++count;bool ok=false; const auto h=item->text().trimmed().toDouble(&ok);
    if(!ok || !std::isfinite(h) || h<minimum_->value() || h>maximum_->value())conflict=true;
  }
  for(int i=0;i<3;++i){presets_[i]->setChecked(density_==i);presets_[i]->setEnabled(plan_.valid());}
  toggle_faces_->setText((toggle_faces_->isChecked()?QString("−  "):QString("+  "))+
     (count?QString("局部加密  ·  已设 %1 个面").arg(count):QString("局部加密  ·  可选")));
  QString why=reused_?QString("已沿用上次尺寸。选择密度可重新推荐。"):
    density_<0?QString("使用手动尺寸。选择密度可重新推荐。"):
    !plan_.volumeBased?QString("按外形估算。请核对流体域及尺寸。"):
    plan_.limited?QString("薄向尺寸受预算限制，请对薄区局部加密。"):
    QString("按当前实体推荐。可直接生成，或点选面加密。");
  if(engine_->currentIndex()>0 || grade_size_->isChecked())why="已修改内核或增长率，详见第 03 步。";
  if(!plan_.valid())why="超出自动推荐范围，请手动输入尺寸。";
  if(conflict)why="局部尺寸与当前范围不符，请展开检查或调整全局尺寸。";
  size_origin_->setText(why);
  size_origin_->setStyleSheet(conflict || plan_.limited || !plan_.valid()?"color:#9c5008;":"color:#415f72;");
  auto r=size_hint::range(plan_,1);
  range_note_->setText(plan_.valid()?QString("标准推荐：全局 %1，最小 %2 %3").arg(sizeNumber(r.maximum),sizeNumber(r.minimum),model_units_):QString("请手动检查尺寸范围。"));
  quick_->setEnabled((plan_.valid() || density_<0) && !conflict && minimum_->value()<=maximum_->value());
  updateFaceHint();
}

void Workflow::initSizing(const meshflow::GeometryModel& model,const QString& sourceHash){
  plan_=size_hint::analyze(model);
  sizing_key_=sourceHash.size()==64 ? "v1/"+sourceHash+"/"+cad_hint::layout(model) : QString{};
  const auto& a=plan_.span;
  dimensions_->setText(QString("模型  %1 × %2 × %3 %4").arg(QString::number(a[0],'g',4),QString::number(a[1],'g',4),QString::number(a[2],'g',4),model_units_));
  dimensions_->setToolTip("当前实体的 X、Y、Z 外形尺寸。推荐仅用于起步，不保证局部间隙、首层高度或网格质量。");
  toggle_faces_->setChecked(false);
  remember_->setEnabled(!sizing_key_.isEmpty());
  density_=1;reused_=false;
  if(plan_.valid())selectDensity(1);
  else {const QSignalBlocker a1(maximum_),a2(minimum_);maximum_->setValue(1);minimum_->setValue(.1);}
  if(!sizing_key_.isEmpty() && remember_->isChecked()){
    const auto saved=QJsonDocument::fromJson(sizeStore().value(sizing_key_).toByteArray()).object();
    const auto hi=saved["max"].toDouble(),lo=saved["min"].toDouble();
    const auto faces=saved["local"].toObject();
    bool valid=hi>=lo && lo>=minimum_->minimum() && hi<=maximum_->maximum() && saved["local"].isObject();
    for(auto it=faces.begin();it!=faces.end();++it){
      bool ok=false;int row=it.key().toInt(&ok);
      if(!ok || row<0 || row>=sizing_->rowCount() || !it.value().isDouble() || it.value().toDouble()<lo || it.value().toDouble()>hi)valid=false;
    }
    if(valid){
      const QSignalBlocker g1(maximum_),g2(minimum_),g3(sizing_);
      maximum_->setValue(hi); minimum_->setValue(lo);
      maximum_->setSingleStep(size_hint::neat(hi*.1));minimum_->setSingleStep(size_hint::neat(lo*.1));
      for(auto it=faces.begin();it!=faces.end();++it)sizing_->item(it.key().toInt(),1)->setText(QString::number(it.value().toDouble(),'g',QLocale::FloatingPointShortest));
      density_=-1;
      if(plan_.valid())for(int idx=0;idx<3;++idx){auto p=size_hint::range(plan_,idx);if(p.maximum==hi && p.minimum==lo)density_=idx;}
      reused_=true;
    }
  }
  updateSizeSummary();
}

bool Workflow::storeSizing(){
  if(sizing_key_.isEmpty())return true;
  auto settings=sizeStore();
  if(!remember_->isChecked())settings.remove(sizing_key_);
  else {
    QJsonObject locals;
    for(int r=0;r<sizing_->rowCount();++r){
      const auto s=sizing_->item(r,1)->text().trimmed();if(!s.isEmpty())locals[QString::number(r)]=s.toDouble();
    }
    const QJsonObject data{{"max",maximum_->value()},{"min",minimum_->value()},{"local",locals}};
    settings.setValue(sizing_key_,QJsonDocument(data).toJson(QJsonDocument::Compact));
  }
  settings.sync(); return settings.status()==QSettings::NoError;
}

void Workflow::imported(const meshflow::GeometryModel& model,const QString& sourceHash) {
  clearResults();
  engine_->setCurrentIndex(0);
  auto_run_=auto_run_ && !standalone_;
  standalone_ = false;
  reached_ = Import;
  input_ = QString::fromStdString(model.source);
  model_units_ = QString::fromStdString(model.unit_name).toLower();
  path_->setText(input_);
  path_->setCursorPosition(0);
  units_->setCurrentText(QString::fromStdString(model.unit_name).toLower());
  output_->setText(QFileInfo(input_).absolutePath());
  solids_ = static_cast<int>(model.solids.size());
  for(auto* field:{maximum_,minimum_,local_maximum_,local_minimum_})field->setSuffix(" "+model_units_);
  grade_size_->setChecked(false); size_growth_->setValue(1.10);
  walls_->clear(); layers_->setCurrentIndex(0); grow_->setCurrentIndex(0);
  patch_names_.clear();
  layer_surface_={}; layer_model_=model; layer_model_.shape.reset();
  curved_walls_=std::any_of(model.faces.begin(),model.faces.end(),[](const auto& f){return f.surface_type!="plane";});
  if (curved_walls_) grow_->setCurrentIndex(1);
  more_layers_->setChecked(false);
  collision_->setCurrentIndex(0); terminate_->setChecked(false); honeycomb_->setChecked(false);
  height_mode_->setCurrentIndex(0); layer_count_->setValue(5); ratio_->setValue(1.2);
  min_layers_->setValue(2); gap_factor_->setValue(1);
  height_->setSuffix(" " + model_units_); volume_layers_->hide();
  sizing_->horizontalHeaderItem(1)->setText("目标尺寸 (" + units() + ")");
  // 大模型（万级面）边界表不再为每行创建常驻 QComboBox，改用可编辑文本项 +
  // BoundaryTypeDelegate（双击时才创建下拉框），把导入末尾 UI 阻塞从约 29 秒降到毫秒级。
  const bool light_boundaries = model.faces.size() > 1000;
  for (auto* table : {sizing_, boundaries_}) {
    const QSignalBlocker guard(table);
    const bool updates = table->updatesEnabled();
    if (updates) table->setUpdatesEnabled(false);
    table->setRowCount(0);
    table->setRowCount(static_cast<int>(model.faces.size()));
    int row = 0;
    for (const auto& face : model.faces) {
      auto* name = new QTableWidgetItem(QString::fromStdString(face.name));
      name->setFlags(Qt::ItemIsSelectable | Qt::ItemIsEnabled);
      name->setData(Qt::UserRole, face.id);
      if (face.radius>0) name->setText(name->text()+QString("  ·  R%1").arg(face.radius,0,'g',6));
      name->setToolTip(QString("%1 · %2 %3²").arg(QString::fromStdString(face.surface_type))
                          .arg(face.area,0,'g',6).arg(units()));
      table->setItem(row, 0, name);
      if (table == boundaries_) {
        if (light_boundaries) {
          auto* type = new QTableWidgetItem(labels.value(0));
          type->setData(Qt::UserRole, 0);
          type->setFlags(Qt::ItemIsSelectable | Qt::ItemIsEnabled | Qt::ItemIsEditable);
          type->setToolTip("双击选择边界类型");
          table->setItem(row, 1, type);
        } else {
          auto* bc = new QComboBox;
          bc->addItems(labels);
          table->setCellWidget(row, 1, bc);
          connect(bc, &QComboBox::activated, this, [this, row]{ boundaries_->selectRow(row); });
        }
      } else {
        table->setItem(row, 1, new QTableWidgetItem);
      }
      ++row;
    }
    if (updates) table->setUpdatesEnabled(true);
  }
  initSizing(model,sourceHash);
  height_->setSingleStep(std::max(1e-7,maximum_->value()/100));
  height_->setValue(0);
  region_->setText(solids_ == 1 ? QString("CAD 体积：%1 %2³").arg(model.solids.front().volume,0,'g',8).arg(units()) : QString());
  closed_ = false;
  description_->clear(); mesh_summary_->clear();
  advance(Local);
  scheduleAuto();
}

void Workflow::surfaced(const meshflow::TessellatedGeometry& surface) {
  layer_surface_=surface;
  // 使用统一表面诊断统计自由边/多重边/退化与重复三角形，替代只数“坏边”的旧逻辑。
  const meshflow::SurfaceDiagnostics diagnostics = meshflow::diagnose_surface(surface);
  closed_ = diagnostics.watertight;
  description_->setText(
      QString("%1 个实体  ·  %2 个三角形\n自由边 %3 · 多重边 %4 · 退化 %5 · 重复 %6")
          .arg(solids_).arg(surface.triangles.size()).arg(diagnostics.free_edges)
          .arg(diagnostics.multi_edges).arg(diagnostics.degenerate_triangles)
          .arg(diagnostics.duplicate_triangles));
  const bool stored=!closed_ || solids_!=1 || storeSizing();
  advance(Describe);
  if(!stored)fail("面网格已生成，但本机未能保存尺寸偏好。");
  scheduleAuto();
}

void Workflow::loadedMesh(bool guided, long long cells, long long faces, long long polyhedra, long long prisms) {
  standalone_ = !guided;
  if(!guided)auto_run_=false;
  if (!guided) {
    layer_model_={}; layer_surface_={}; curved_walls_=false;
    input_.clear(); path_->clear(); output_->clear();
    walls_->clear(); sizing_->setRowCount(0); boundaries_->setRowCount(0);
    region_->clear(); description_->clear(); reached_ = Quality;
  }
  mesh_summary_->setText(QString("%1 个体单元  ·  %2 个面\n多面体：%3  (%4%)").arg(cells).arg(faces).arg(polyhedra).arg(100.0*polyhedra/cells,0,'f',1));
  if (prisms) mesh_summary_->setText(mesh_summary_->text()+QString("   ·   棱柱：%1").arg(prisms));
  clearResults();
  advance(Quality);
  scheduleAuto();
}

void Workflow::clearResults() {
  passed_=false; quality_->clear(); quality_card_->hide();
  setGenerationWarnings({});
}

void Workflow::setGenerationWarnings(const QStringList& warnings) {
  generation_warnings_->setVisible(!warnings.isEmpty());
  generation_warnings_->setText(warnings.isEmpty() ? QString{} : QString("另有 %1 条生成警告 · 详见日志").arg(warnings.size()));
  generation_warnings_->setToolTip(warnings.join('\n'));
}

void Workflow::checked(const meshflow::CheckReport& report, int zones) {
  passed_=report.pass;
  int errors=0, warnings=0;
  bool sample=false;
  for (const auto& v : report.violations) {
    if (v.severity=="warning") ++warnings; else ++errors;
    sample |= !v.sample.empty();
  }
  const auto& m=report.metrics;
  const auto scope = zones>1 ? QString("全部 %1 区 · ").arg(zones) : QString();
  quality_->setText(scope + QString("%1 · 错误 %2 项 / 警告 %3 项\n最大非正交 %4°   最大偏斜 %5\n最小权重 %6   负体积 %7")
      .arg(passed_ ? "硬阈值通过" : "质检未通过").arg(errors).arg(warnings)
      .arg(m.max_non_orthogonality,0,'f',2).arg(m.max_skewness,0,'g',5)
      .arg(m.min_face_weight,0,'g',5).arg(m.negative_volumes));
  quality_->setStyleSheet(!passed_ ? "color:#a32121;" : warnings ? "color:#8c5000;" : "color:#116348;");
  violations_->setText(sample ? "定位超限" : errors+warnings ? "无定位样本" : "无超限");
  violations_->setEnabled(sample);
  violations_->setToolTip("定位首个带样本的超限项（错误优先）；其他项目可在质量报告中双击查看。");
  const auto it=report.worst.find("non_orthogonality");
  const int count=it==report.worst.end() ? 0 : int(it->second.size());
  worst_->setEnabled(count>0);
  worst_->setText(count ? QString("查看最差 %1 面").arg(count) : QString("无角度样本"));
  advance(passed_ ? Export : Quality);
  scheduleAuto();
}

void Workflow::scheduleAuto() {
  if (!auto_run_) return;
  QTimer::singleShot(0, this, [this]{ autoContinue(); });
}

void Workflow::autoContinue() {
  if (!auto_run_) return;
  for (int guard = 0; guard < 32 && auto_run_; ++guard) {
    const int step = currentStep();
    if (step < 0) { auto_run_ = false; return; }
    if (step == Export || next_ >= Export) {
      auto_run_ = false;
      refresh();
      if (passed_) {
        notice_->setText("自动完成：网格已生成并通过质量检查。请点击“导出网格”选择保存位置。");
        notice_->setToolTip({});
        notice_->show();
      }
      return;
    }
    if (step == Import && path_->text().trimmed().isEmpty()) {
      auto_run_ = false;
      fail("请先选择 STEP / BREP 几何文件，再点击“一键完成”。");
      return;
    }
    if (step == Layers && layers_->currentIndex() && !(height_->value() > 0)) {
      auto_run_ = false;
      fail("自动完成已暂停：请填写边界层首层高度或总厚度，再点击“生成体网格”继续。");
      revealField(height_);
      return;
    }
    const int before_step = currentStep();
    const int before_next = next_;
    execute();
    const bool progressed = next_ != before_next || currentStep() != before_step;
    if (progressed) continue;
    // Quality is synchronous: pass advances to Export, failure stays here.
    if (step == Quality) {
      auto_run_ = false;
      notice_->setText(passed_
          ? "自动完成：网格已生成并通过质量检查。请点击“导出网格”选择保存位置。"
          : "自动完成已暂停：质量检查存在未通过项，请查看质量报告并回退修改。");
      notice_->show();
    } else if (notice_->isVisible() && !notice_->text().isEmpty()) {
      auto_run_ = false;
    }
    // Otherwise an asynchronous step was started; its completion callback resumes auto.
    return;
  }
  refresh();
}

void Workflow::exported() {
  if (next_ < Export) return; // Toolbar export must not imply quality approval.
  advance(Count);
}

void Workflow::pickedGroups(const std::vector<int>& groups) {
  if (currentStep()!=Local && !groups.empty()) {
    if (groups.size()==1) picked(groups.front());
    return;
  }
  const QSignalBlocker guard(sizing_);
  QItemSelection selected;
  for (int row : groups) {
    if (row<0 || row>=sizing_->rowCount()) continue;
    selected.select(sizing_->model()->index(row,0),sizing_->model()->index(row,1));
  }
  auto* model=sizing_->selectionModel();
  model->select(selected,QItemSelectionModel::ClearAndSelect);
  const auto first=selected.empty() ? QModelIndex{} : QModelIndex(selected.first().topLeft());
  model->setCurrentIndex(first,QItemSelectionModel::NoUpdate);
  if (first.isValid()) {
    if (next_==Local) toggle_faces_->setChecked(true);
    sizing_->scrollTo(first);
  }
  updateFaceHint();
}

void Workflow::picked(int group) {
  if (currentStep()==Local) { pickedGroups({group}); return; }
  if (currentStep()==Layers && layers_->currentIndex() && grow_->currentIndex()) {
    const QSignalBlocker guard(walls_);
    walls_->clearSelection();
    for (int i=0; i<walls_->count(); ++i) {
      if (walls_->item(i)->data(Qt::UserRole).toInt()!=group) continue;
      walls_->setCurrentRow(i); walls_->scrollToItem(walls_->item(i)); break;
    }
  }
  auto* table = currentStep() == Boundaries ? boundaries_ : nullptr;
  if (table && group >= 0 && group < table->rowCount()) {
    const QSignalBlocker guard(table);
    table->selectRow(group);
    table->scrollToItem(table->item(group,0));
  }
}

void Workflow::revert() {
  auto_run_=false;
  const int step = currentStep();
  if (standalone_ || step <= Import || step >= next_ || step >= Quality) return;
  clearResults(); mesh_summary_->clear();
  if (step <= Surface) { description_->clear(); closed_ = false; }
  advance(step);
  emit revertRequested(step > Surface);
  if (step==Layers) updateLayers();
}

QString Workflow::recipeText() const {
  QJsonArray selections, local;
  const bool volume = currentStep() == Volume;
  const bool gmsh_dual = engine_ &&
      engine_->currentData().toMap().value("volume").toString() == "gmsh-dual";
  const bool gmsh_hex = gmshHexMesh();
  const bool poly = gmsh_dual || (!gmsh_hex && volume && fill_->currentIndex() != 0);
  for (int row = 0; row < sizing_->rowCount(); ++row) {
    const int id = sizing_->item(row,0)->data(Qt::UserRole).toInt();
    const QString text = sizing_->item(row,1)->text().trimmed();
    if (!volume && text.isEmpty()) continue;
    const int type = volume ? boundaryType(row) : 0;
    const QString bc = codes[type];
    const QString patch = bc == "wall" || bc == "symmetry" ? bc : QString("patch");
    const auto name = bc + "_" + QString::number(id);
    QJsonObject selection{{"name", name}, {"selector", QJsonObject{{"kind","cad_face"},{"face_id",id}}},
                          {"patch_type",patch},{"bc_type",bc}};
    if (auto it=patch_names_.find(id); it!=patch_names_.end()) selection["patch_name"]=it->second;
    selections.append(selection);
    if (!text.isEmpty()) local.append(QJsonObject{{"selection",name},{"size",text.toDouble()}});
  }
  QJsonObject geometry{{"path",input_}};
  if (layer_model_.selected_solid) geometry["solid_id"]=layer_model_.selected_solid;
  QJsonArray bounded;
  for (int id:layer_model_.bounded_faces) bounded.append(id);
  if (!bounded.isEmpty()) geometry["bounded_faces"]=bounded;
  QJsonObject recipe{
    {"schema_version","1.0"}, {"units",model_units_}, {"geometry",geometry},
    {"algorithm",poly ? "polyhedral" : "netgen"}, {"polyhedral",QJsonObject{{"enabled",poly},{"strategy",gmsh_dual ? "native" : !poly ? "none" : fill_->currentIndex()==1 ? "native" : "agglomerate"},
                                                      {"max_faces",max_faces_->value()}}},
    {"sizing",QJsonObject{{"global_size",maximum_->value()},{"min_size",minimum_->value()},{"local",local}}},
    {"selections",selections}, {"export",QJsonArray{QJsonObject{{"format","polymesh"},{"path","constant/polyMesh"}}}}
  };
  if(engine_->currentIndex()>0){
    auto backend=engine_->currentData().toMap();
    // 面网格阶段还没有 boundary_layer 段，不能提前写入实验层开关。
    if(!volume && backend.contains("parameters")){
      auto parameters=backend.value("parameters").toMap();
      parameters.remove("boundary_layer");
      if(parameters.isEmpty())backend.remove("parameters");
      else backend["parameters"]=parameters;
    }
    recipe["backend"]=QJsonObject::fromVariantMap(backend);
  }
  if (grade_size_->isChecked()) {
    auto sizing = recipe["sizing"].toObject();
    sizing["growth"] = size_growth_->value();
    recipe["sizing"] = sizing;
  }
  // 并行核心数随每条配方下发到后端（Gmsh / 外部 worker）。
  if (parallel_threads_ && parallel_threads_->value() > 0) {
    recipe["parallel"] = QJsonObject{{"threads", parallel_threads_->value()}};
  }
  if (volume && layers_->currentIndex()) {
    QJsonArray faces;
    for (int id : layerFaces()) faces.append(id);
    selections.append(QJsonObject{{"name","prism_walls"},{"patch_type","wall"},{"bc_type","wall"},
                                 {"selector",QJsonObject{{"kind","cad_face"},{"face_ids",faces}}}});
    recipe["selections"]=selections;
    if(gmshDualLayers()){
      recipe["boundary_layer"]=QJsonObject{{"selection","prism_walls"},{"layers",layer_count_->value()},
          {"growth_ratio",ratio_->value()},
          {height_mode_->currentIndex()?"total_thickness":"first_layer_height",height_->value()},
          {"collision_mode","strict"}};
    } else {
      recipe["boundary_layer"]=QJsonObject{{"selection","prism_walls"},{"layers",layer_count_->value()},
          {"collision_mode",collision_->currentIndex()==2?"stair":collision_->currentIndex()?"compress":"strict"},
          {"terminate_at_features",collision_->currentIndex()==2 && terminate_->isChecked()},
          {"polygon_walls",collision_->currentIndex()==2 && terminate_->isChecked() && honeycomb_->isChecked()},
          {"honeycomb",collision_->currentIndex()==2 && terminate_->isChecked() && honeycomb_->isChecked()},
          {"min_layers",min_layers_->value()},{"gap_factor",gap_factor_->value()},
          {"growth_ratio",ratio_->value()},{height_mode_->currentIndex()?"total_thickness":"first_layer_height",height_->value()}};
    }
  }
  return QString::fromUtf8(QJsonDocument(recipe).toJson());
}

void Workflow::execute() {
  fix_engine_->hide();
  const int step = currentStep();
  if (step == Import) { emit importRequested(path_->text().trimmed()); return; }
  if (step < next_ && step < Quality) { goTo(std::min<int>(next_,Export)); return; }
  if (step > next_) return;
  if (step == Local || step == Surface) {
    for (int i=0; i<sizing_->rowCount(); ++i) {
      const auto value = sizing_->item(i,1)->text().trimmed();
      if (value.isEmpty()) continue;
      bool ok = false;
      const double size = value.toDouble(&ok);
      if (!ok || !std::isfinite(size) || size <= 0) {
        sizing_->setCurrentCell(i,1); fail("局部尺寸必须为正数：" + sizing_->item(i,0)->text()); return;
      }
      if (step == Surface && (size > maximum_->value() || size < minimum_->value())) {
        fail(sizing_->item(i,0)->text() + " 的局部尺寸超出最小 / 最大尺寸范围。"); return;
      }
    }
  }
  if (step == Surface) {
    if (!plan_.valid() && density_>=0) { fail("模型超出推荐范围，请手动确认全局尺寸。"); return; }
    if (minimum_->value() > maximum_->value()) { fail("最小尺寸不能大于最大尺寸。"); revealField(minimum_); return; }
    if(!engine_->currentData(Qt::UserRole+2).toString().isEmpty()){fail(engine_->currentData(Qt::UserRole+2).toString());return;}
    emit surfaceRequested(recipeText());
  } else if (step == Describe && (!closed_ || solids_ != 1)) {
    fail("请检查几何；该流程仅支持一个封闭流体实体。");
  } else if (step == Regions) {
    refreshWalls(); advance(Layers);
  } else if (step == Layers) {
    const bool dual_layers = gmshDualLayers();
    if (dual_layers && !layers_->currentIndex()) {
      fail("所选内核是 Gmsh 5 DualMesh 实验边界层；请添加边界层，或回到表面网格选择无层内核。"); return;
    }
    if (layers_->currentIndex() && !engine_->currentData(Qt::UserRole+1).toBool()) {
      fail("所选内核不接收棱柱层。请返回第 03 步选择支持铺层的内核。"); fix_engine_->show(); return;
    }
    if (layers_->currentIndex() && grade_size_->isChecked()) {
      fail("该区需要铺层时，请回到生成表面网格，取消「限制尺寸增长率」后重新划分。"); return;
    }
    if (layers_->currentIndex() && layerFaces().empty()) {
      fail("请勾选至少一个壁面，或回退至更新边界设置壁面。"); revealField(walls_); return;
    }
    if (layers_->currentIndex() && !(height_->value()>0)) {
      fail("请按工况输入首层高度或总厚度。网格密度不会自动设置边界层厚度。");
      revealField(height_); return;
    }
    if (dual_layers && (collision_->currentIndex()!=0 || terminate_->isChecked() || honeycomb_->isChecked())) {
      fail("Gmsh 5 实验边界层仅支持严格相撞策略，不能使用压缩/阶梯或蜂窝选项。"); return;
    }
    if (dual_layers && fill_->currentIndex()!=1) {
      fail("Gmsh 5 DualMesh 实验边界层需要多面体填充。请将填充方式改为多面体。"); return;
    }
    volume_layers_->setVisible(layers_->currentIndex()!=0);
    if (layers_->currentIndex()) {
      if (dual_layers) {
        double sum=0; for (int i=0;i<layer_count_->value();++i) sum=sum*ratio_->value()+1;
        const double first=height_->value()/(height_mode_->currentIndex()?sum:1);
        volume_layers_->setText(QString("Gmsh 5 实验边界层：BoundaryLayer → DualMesh\n首层 %1 %4 · 总厚 %2 %4 · %3 层 · 增长率 %5\n输出纯多面体（不生成棱柱），仅支持严格相撞策略。")
            .arg(first,0,'g',6).arg(first*sum,0,'g',6).arg(layer_count_->value())
            .arg(model_units_).arg(ratio_->value(),0,'g',4));
      } else {
      meshflow::BoundaryLayer cfg;
      cfg.layers=layer_count_->value(); cfg.growth_ratio=ratio_->value();
      cfg.collision_mode=collision_->currentIndex()==2?"stair":collision_->currentIndex()?"compress":"strict";
      cfg.terminate_at_features=collision_->currentIndex()==2 && terminate_->isChecked();
      cfg.polygon_walls=cfg.honeycomb=cfg.terminate_at_features && honeycomb_->isChecked();
      cfg.min_layers=min_layers_->value(); cfg.gap_factor=gap_factor_->value();
      if (height_mode_->currentIndex()) cfg.total_thickness=height_->value();
      else cfg.first_layer_height=height_->value();
      std::set<std::string> names;
      for (int id:layerFaces()) if (const auto* f=layer_model_.face_by_id(id)) names.insert(f->name);
      try {
        const auto p=meshflow::preview_layers(layer_model_,names,cfg,&layer_surface_);
        // Match the dedicated-path restriction in generate_mesh. Freeform can use external fill.
        const auto volume=engine_->currentData().toMap().value("volume").toString();
        if (!p.freeform && volume!="auto" && !volume.isEmpty()) {
          fail(QString("此扫掠或平面边界层不支持 %1 体内核。请返回第 03 步手动选择自动内核，再生成面网格。尺寸、选壁和层参数将保留。").arg(engine_->currentText()));
          notice_->setToolTip(notice_->text()+"\ndedicated swept/planar layer path: external volume engine unsupported");
          fix_engine_->show();
          return;
        }
        const auto unit=layer_model_.length_unit;
        QString text=QString("棱柱边界层  ·  %1 层  ·  首层 %2 %3\n单侧总厚 %4 %3  ·  增长率 %5")
            .arg(cfg.layers).arg(p.heights_m.front()/unit,0,'g',6).arg(model_units_)
            .arg(p.thickness_m/unit,0,'g',6).arg(p.actual_growth,0,'g',6);
        if (p.fronts) text+=QString("\n%1 %2 → 剩余 %3 %2").arg(p.gap_m/unit,0,'g',6)
            .arg(model_units_).arg(p.remaining_gap_m/unit,0,'g',6);
        if (p.freeform) {
          text=QString("曲面预估 · %1–%2 层 · 首层 %3 %4\n减层 %5 / %6 列 · 金字塔 %7 · 四面体 %8\n总厚 %9–%10 %4")
              .arg(p.depth_histogram.begin()->first).arg(p.depth_histogram.rbegin()->first)
              .arg(p.heights_m.front()/unit).arg(model_units_).arg(p.reduced_columns).arg(p.columns)
              .arg(p.transition_pyramids).arg(p.transition_tets).arg(p.minimum_total_m/unit,0,'g',4).arg(p.max_thickness_m/unit,0,'g',4);
          if (p.depth_histogram.contains(0)) text+=QString("\n收口带 %1 面无棱柱，其中 %2 面直接接核心")
              .arg(p.depth_histogram.at(0)).arg(p.bare_facets);
        } else if (p.local_profile && p.compressed) {
          text=QString("%1 层 · 首层 %2 %3 · 局部压缩外层\n%4 ↔ %5：净隙 %6 → 预留 %7 %3\n受限处总厚 %8 %3 · 增长率 %9")
              .arg(cfg.layers).arg(p.heights_m.front()/unit).arg(model_units_)
              .arg(QString::fromStdString(p.limiting_walls.front())).arg(QString::fromStdString(p.limiting_walls.back()))
              .arg(p.gap_m/unit).arg(p.remaining_gap_m/unit).arg(p.thickness_m/unit).arg(p.actual_growth);
        } else if (p.compressed) text+="\n已保留首层、压缩外层。";
        if (cfg.honeycomb) text+="\n蜂窝核心 · 平滑区整列合并，界面共形";
        volume_layers_->setText(text);
        if (p.curved) fill_->setCurrentIndex(1);
      } catch (const meshflow::LayerCollision& e) {
        std::vector<int> groups;
        for (const auto& f:layer_model_.faces)
          if (std::find(e.walls.begin(),e.walls.end(),f.name)!=e.walls.end()) groups.push_back(f.id-1);
        more_layers_->setChecked(true);
        emit previewWalls(groups); fail(QString::fromUtf8(e.what())); return;
      } catch (const std::exception& e) {fail(QString::fromUtf8(e.what()));return;}
      }
    }
    advance(Volume);
  } else if (step == Volume) {
    const auto backend_data=engine_->currentData().toMap();
    if (backend_data.value("dual").toString()=="foam14" && fill_->currentIndex()!=1) {
      fail("OF14 对偶需要无层多面体填充。请将填充方式改为多面体。"); return;
    }
    if (backend_data.value("volume").toString()=="gmsh-dual" && fill_->currentIndex()!=1) {
      fail("Gmsh 5 DualMesh 需要多面体填充。请将填充方式改为多面体。"); return;
    }
    if (layers_->currentIndex() && honeycomb_->isChecked() && fill_->currentIndex()!=1) {
      fail("已选蜂窝核心，请使用多面体填充，或回到边界层取消蜂窝选项。");return;
    }
    if (output_->text().trimmed().isEmpty()) { fail("请选择输出父目录。"); revealField(output_); return; }
    emit volumeRequested(recipeText(), output_->text().trimmed());
  } else if (step == Quality) {
    emit qualityRequested();
  } else if (step == Export) {
    emit exportRequested(format_->currentIndex() == 1);
  } else {
    advance(step+1);
  }
}

void Workflow::renameFace(int face_id, const QString& name) {
  renameFaces({{face_id, name}});
}

void Workflow::renameFaces(const std::vector<std::pair<int, QString>>& renames) {
  if (renames.empty()) return;
  // 框选上万个面批量重命名时，逐个面扫描模型与表格是 O(N×K) 会卡死界面；
  // 这里先建 face_id → 新名称 映射，再各做一次线性扫描完成同步。
  std::map<int, QString> names;
  for (const auto& [face_id, name] : renames) names[face_id] = name;
  std::map<int, QString> labels;  // face_id → 表格显示文本（含圆柱半径后缀）
  for (auto& face : layer_model_.faces) {
    const auto found = names.find(face.id);
    if (found == names.end()) continue;
    patch_names_[face.id]=found->second;
    face.name = found->second.toStdString();
    QString text = found->second;
    if (face.radius > 0) text += QString("  ·  R%1").arg(face.radius, 0, 'g', 6);
    labels[face.id] = text;
  }
  if (labels.empty()) return;
  for (auto* table : {sizing_, boundaries_}) {
    for (int row = 0; row < table->rowCount(); ++row) {
      auto* item = table->item(row, 0);
      if (item == nullptr) continue;
      const auto found = labels.find(item->data(Qt::UserRole).toInt());
      if (found != labels.end()) item->setText(found->second);
    }
  }
  for (int index = 0; index < walls_->count(); ++index) {
    auto* item = walls_->item(index);
    const int row = item->data(Qt::UserRole).toInt();
    if (row < 0 || row >= boundaries_->rowCount()) continue;
    auto* boundary_item = boundaries_->item(row, 0);
    if (boundary_item == nullptr) continue;
    const int face_id = boundary_item->data(Qt::UserRole).toInt();
    const auto found = labels.find(face_id);
    if (found == labels.end()) continue;
    item->setText(found->second);
    const auto plain = names.find(face_id);
    if (plain != names.end()) item->setData(Qt::UserRole + 1, plain->second);
  }
}

int Workflow::boundaryType(int row) const {
  if (row < 0 || row >= boundaries_->rowCount()) return 0;
  if (auto* combo = qobject_cast<QComboBox*>(boundaries_->cellWidget(row, 1))) {
    return combo->currentIndex();
  }
  if (auto* item = boundaries_->item(row, 1)) {
    return std::clamp(item->data(Qt::UserRole).toInt(), 0, static_cast<int>(labels.size()) - 1);
  }
  return 0;
}

void Workflow::refreshWalls() {
  const QSignalBlocker guard(walls_);
  std::map<int,Qt::CheckState> checked;
  for (int i=0; i<walls_->count(); ++i) {
    auto* item=walls_->item(i);
    checked[item->data(Qt::UserRole).toInt()]=item->checkState();
  }
  const bool updates = walls_->updatesEnabled();
  if (updates) walls_->setUpdatesEnabled(false);
  walls_->clear();
  for (int row=0; row<boundaries_->rowCount(); ++row) {
    if (boundaryType(row)!=0) continue;
    auto* item=new QListWidgetItem(boundaries_->item(row,0)->text(),walls_);
    item->setData(Qt::UserRole,row);
    const auto* face=layer_model_.face_by_id(boundaries_->item(row,0)->data(Qt::UserRole).toInt());
    const auto initial=face && face->surface_type!="plane" ? Qt::Checked : Qt::Unchecked;
    item->setCheckState(checked.contains(row)?checked.at(row):initial);
  }
  if (updates) walls_->setUpdatesEnabled(true);
  updateLayers();
}

std::vector<int> Workflow::layerFaces() const {
  std::vector<int> ids;
  for (int i=0; i<walls_->count(); ++i) {
    const auto* item=walls_->item(i);
    if (grow_->currentIndex() && item->checkState()!=Qt::Checked) continue;
    const int row=item->data(Qt::UserRole).toInt();
    ids.push_back(boundaries_->item(row,0)->data(Qt::UserRole).toInt());
  }
  return ids;
}

void Workflow::updateLayers() {
  const bool enabled=layers_->currentIndex()!=0;
  if (currentStep()==Layers && next_==Layers) {
    std::vector<int> selected;
    if (enabled) {
      for (int i=0; i<walls_->count(); ++i) {
        const auto* item=walls_->item(i);
        if (!grow_->currentIndex() || item->checkState()==Qt::Checked)
          selected.push_back(item->data(Qt::UserRole).toInt());
      }
    }
    if (!enabled || !selected.empty()) notice_->hide();
    emit previewWalls(selected);
  }
  layer_controls_->setVisible(enabled);
  const bool dual_layers=gmshDualLayers();
  if (dual_layers) {
    if (collision_->currentIndex()!=0) {
      const QSignalBlocker guard(collision_);
      collision_->setCurrentIndex(0);
    }
    if (terminate_->isChecked()) {
      const QSignalBlocker guard(terminate_);
      terminate_->setChecked(false);
    }
    if (honeycomb_->isChecked()) {
      const QSignalBlocker guard(honeycomb_);
      honeycomb_->setChecked(false);
    }
  }
  collision_->setEnabled(!dual_layers);
  const auto policy=collision_->currentIndex()==0?QString("相撞即停止"):
                    collision_->currentIndex()==1?QString("压缩外层"):QString("阶梯减层");
  more_layers_->setText((more_layers_->isChecked()?QString("−  "):QString("+  "))+
                        "狭缝与收口  ·  "+policy+(honeycomb_->isChecked() && collision_->currentIndex()==2?"  ·  蜂窝":""));
  more_layers_->setVisible(!dual_layers);
  layer_details_->setVisible(!dual_layers && more_layers_->isChecked());
  stair_controls_->setVisible(!dual_layers && collision_->currentIndex()==2);
  terminate_->setVisible(!dual_layers && collision_->currentIndex()==2);
  const bool can_dual=!dual_layers && enabled && collision_->currentIndex()==2 && terminate_->isChecked() && layer_count_->value()>=2;
  honeycomb_->setVisible(can_dual);
  if (!can_dual) honeycomb_->setChecked(false);
  walls_->setVisible(grow_->currentIndex()!=0);
  if (!enabled) {
    layer_info_->setText("默认不铺层。需要解析近壁流动时，开启并确认壁面及首层高度。"); return;
  }
  if (!(height_->value()>0)) {
    layer_info_->setText(dual_layers
        ? "请输入首层高度或总厚度；Gmsh 5 实验边界层仅支持严格相撞策略并输出纯多面体。"
        : "请输入首层高度或总厚度，确认后再预检狭缝。"); return;
  }
  double sum=0;
  for (int i=0; i<layer_count_->value(); ++i) sum=sum*ratio_->value()+1;
  const double first=height_->value()/(height_mode_->currentIndex()?sum:1);
  QString text=QString("%1 个壁面   ·   首层 %2 %4   ·   总厚 %3 %4")
      .arg(layerFaces().size()).arg(first,0,'g',5).arg(first*sum,0,'g',6).arg(model_units_);
  if (dual_layers) {
    text+="\nGmsh 5 实验边界层 · 输出纯多面体 · 仅支持严格相撞策略";
  } else {
    if (collision_->currentIndex()==2 && terminate_->isChecked())
      text+="\n选区边缘允许零层收口，内部保持指定最少层数。";
    else if (curved_walls_) text+="\n选择连续光滑曲壁，边缘终止在平面。";
    if (collision_->currentIndex()==2 && !terminate_->isChecked()) text+="\n先压缩，最少保留 "+QString::number(min_layers_->value())+" 层；不足则停止。";
    else if (collision_->currentIndex()==1) text+="\n相撞时仅降低增长率，预留 20% 核心间隙。";
  }
  layer_info_->setText(text);
}
