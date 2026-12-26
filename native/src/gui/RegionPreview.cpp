#include "RegionPreview.hpp"
#include "meshflow/providers.hpp"
#include <QCheckBox>
#include <QComboBox>
#include <QDialog>
#include <QDialogButtonBox>
#include <QHeaderView>
#include <QLabel>
#include <QLineEdit>
#include <QMessageBox>
#include <QPlainTextEdit>
#include <QPushButton>
#include <QRegularExpression>
#include <QSpinBox>
#include <QSplitter>
#include <QTableWidget>
#include <QVBoxLayout>
#include <nlohmann/json.hpp>
#include <cmath>
#include <map>
#include <set>

using Json = nlohmann::json;

ViewportContent regionPreviewMesh(const meshflow::GeometryModel& geometry) {
  ViewportContent view;
  for (const auto& region : meshflow::split_solid_models(geometry)) {
    auto surface = meshflow::tessellate_geometry(region);
    const int first = static_cast<int>(view.points.size());
    const int group = static_cast<int>(view.groups.size());
    view.groups.push_back(QString("region_%1").arg(group + 1));
    view.points.insert(view.points.end(), surface.vertices.begin(), surface.vertices.end());
    for (const auto& t : surface.triangles)
      view.triangles.push_back({{first + t.nodes[0], first + t.nodes[1], first + t.nodes[2]}, group, t.face_id});
  }
  return view;
}

namespace {
Json vectorInput(const QLineEdit* field, bool axis) {
  Json values = Json::array();
  double norm2 = 0;
  for (const auto& word : field->text().split(QRegularExpression("[,，\\s]+"), Qt::SkipEmptyParts)) {
    bool ok = false;
    double x = word.toDouble(&ok);
    if (!ok || !std::isfinite(x)) throw std::invalid_argument("转轴与原点必须是有限数字");
    values.push_back(x);
    norm2 += x*x;
  }
  if (values.size()!=3 || (axis && !(norm2>0)))
    throw std::invalid_argument("请填写三维原点和非零旋转轴，例如 0,1,0");
  return values;
}

struct RegionRow {
  QTableWidgetItem *enabled, *name, *maximum, *minimum, *height;
  QComboBox *role, *engine;
  QSpinBox* layers;
};

double positive(const QTableWidgetItem* cell) {
  bool ok = false;
  auto x = cell->text().toDouble(&ok);
  if (!ok || !(x>0) || !std::isfinite(x)) throw std::invalid_argument("尺寸及启用的首层高度必须大于零");
  return x;
}

// Keep the original partition and solid indices. A deselected partner leaves
// a named wall, never a dangling interface. New walls are not silently layered.
Json configured(const Json& source, const std::vector<RegionRow>& rows,
                const std::vector<meshflow::providers::Route>& routes, bool allowSeparated,
                const QLineEdit* axis, const QLineEdit* origin, const std::string& motion) {
  Json recipe = source;
  recipe["regions"] = Json::array();
  recipe["interfaces"] = Json::array();
  std::map<std::string,std::string> rename;
  std::set<std::string> rotating, used;
  std::set<std::pair<std::string,std::string>> live;
  for (size_t i=0; i<rows.size(); ++i) {
    const auto& r = rows[i];
    if (r.enabled->checkState()!=Qt::Checked) continue;
    const QString label = r.name->text().trimmed();
    if (!QRegularExpression("^[A-Za-z][A-Za-z0-9_]{0,31}$").match(label).hasMatch() ||
        !used.insert(label.toLower().toStdString()).second)
      throw std::invalid_argument("区域名须唯一，以英文字母开头，仅用字母、数字或下划线，最多 32 位");
    auto zone = source.at("regions").at(i);
    const auto id = zone.at("name").get<std::string>();
    rename[id] = label.toStdString();
    zone["name"] = rename[id];
    if (r.role->currentIndex()==1) rotating.insert(id);
    double h = positive(r.maximum), min = positive(r.minimum);
    if (min>h) throw std::invalid_argument("最小尺寸不能大于全局尺寸");
    zone["sizing"] = {{"global_size",h},{"min_size",min}};
    int route = r.engine->currentData().toInt();
    if (route>=0) {
      const auto& driver = routes.at(route);
      if (!driver.unavailable.empty()) throw std::runtime_error(driver.unavailable);
      if (!driver.layers && r.layers->value()) throw std::invalid_argument("当前引擎不支持边界层");
      zone["backend"] = {{"surface",driver.surface},{"volume",driver.volume},{"dual",driver.dual}};
      if (!driver.parameters.empty()) zone["backend"]["parameters"] = driver.parameters;
    }
    if (int layers = r.layers->value()) {
      bool hasWalls = false;
      for (const auto& s : zone["selections"]) hasWalls |= s.at("name")=="walls";
      if (!hasWalls) throw std::invalid_argument("该区域没有可铺层的原始剩余壁面");
      zone["boundary_layer"] = {{"selection","walls"},{"layers",layers},
                                {"first_layer_height",positive(r.height)},{"growth_ratio",1.2}};
    }
    recipe["regions"].push_back(std::move(zone));
  }
  if (rename.empty()) throw std::invalid_argument("至少选择一个流体区");
  std::set<std::string> reached{rename.begin()->first};
  std::set<std::string> rotorPairs;
  for (auto edge : source.at("interfaces")) {
    const auto a = edge.at("side_a").at("region").get<std::string>();
    const auto b = edge.at("side_b").at("region").get<std::string>();
    if (!rename.contains(a) || !rename.contains(b)) continue;
    live.emplace(rename[a],edge["side_a"]["selection"].get<std::string>());
    live.emplace(rename[b],edge["side_b"]["selection"].get<std::string>());
    if (rotating.contains(a)!=rotating.contains(b)) {
      edge["motion"] = motion;
      edge["conformity"] = "nonconformal";
      edge["axis"] = vectorInput(axis,true);
      edge["origin"] = vectorInput(origin,false);
      rotorPairs.insert(rotating.contains(a)?a:b);
    }
    edge["side_a"]["region"] = rename[a];
    edge["side_b"]["region"] = rename[b];
    recipe["interfaces"].push_back(std::move(edge));
  }
  if (rotorPairs!=rotating) throw std::invalid_argument("旋转区必须有选中的转静接口；请检查区域角色");
  for (size_t i=1;i<rename.size();++i) for (const auto& edge:source.at("interfaces")) {
    const auto a = edge["side_a"]["region"].get<std::string>();
    const auto b = edge["side_b"]["region"].get<std::string>();
    if (!rename.contains(a) || !rename.contains(b)) continue;
    if (reached.contains(a)) reached.insert(b);
    if (reached.contains(b)) reached.insert(a);
  }
  if (reached.size()!=rename.size() && !allowSeparated)
    throw std::invalid_argument("所选区域不连通。检查漏配，或明确确认需要独立流体域");
  for (auto& zone : recipe["regions"]) for (auto& sel : zone["selections"]) {
    if (sel["bc_type"]=="interface" && !live.contains({zone["name"].get<std::string>(),sel["name"].get<std::string>()})) {
      sel["bc_type"] = "wall";
      sel["patch_type"] = "wall";
    }
  }
  meshflow::parse_recipe(recipe.dump());
  return recipe;
}
}  // namespace

RegionChoice editRegionPlan(QWidget* parent, const meshflow::MultiRegionPlan& plan,
                            ViewportContent preview, const QString& blocked) {
  QDialog dialog(parent);
  dialog.setObjectName("regionPreview");
  dialog.setWindowTitle("多区域 · 检查公共面与尺寸");
  dialog.resize(1080, 710);
  auto* layout = new QVBoxLayout(&dialog);
  auto* split = new QSplitter(&dialog);
  auto* view = new Viewport(split);
  view->setContent(std::move(preview));
  auto* summary = new QPlainTextEdit(split);
  summary->setReadOnly(true);
  split->addWidget(view); split->addWidget(summary);
  split->setSizes({630,420});
  layout->addWidget(split,1);
  if (!blocked.isEmpty()) {
    summary->setPlainText("无法安全分割，禁止生成。以下仅为候选，不是已配对接口。\n"+blocked);
    auto* close = new QDialogButtonBox(QDialogButtonBox::Close);
    layout->addWidget(close);
    QObject::connect(close,&QDialogButtonBox::rejected,&dialog,&QDialog::reject);
    dialog.exec();
    return {};
  }
  const auto source = Json::parse(plan.recipe_json);
  const auto contacts = Json::parse(plan.contacts_json);
  const auto routes = meshflow::providers::routes();
  const auto units = QString::fromStdString(source.at("units").get<std::string>());
  layout->addWidget(new QLabel("勾选参与生成的区域。取消一侧后接触面保留为独立壁面。层仅铺设在原始剩余壁面，增长率 1.2。"));
  auto* table = new QTableWidget(static_cast<int>(plan.region_names.size()),8);
  table->setObjectName("regionSettings");
  table->setHorizontalHeaderLabels({"选用","区域名","角色","全局 / "+units,"最小 / "+units,"壁面层数","首高 / "+units,"引擎"});
  table->horizontalHeader()->setSectionResizeMode(QHeaderView::Stretch);
  table->horizontalHeader()->setSectionResizeMode(0,QHeaderView::ResizeToContents);
  table->horizontalHeader()->setSectionResizeMode(7,QHeaderView::ResizeToContents);
  table->setMaximumHeight(195);
  layout->addWidget(table);
  std::vector<RegionRow> rows;
  for (int i=0; i<table->rowCount(); ++i) {
    const auto& region = source.at("regions").at(i);
    auto item = [&](int j, QString s){ auto* x = new QTableWidgetItem(s); table->setItem(i,j,x); return x; };
    auto* active = item(0,QString::number(i+1));
    active->setFlags(Qt::ItemIsEnabled|Qt::ItemIsUserCheckable);
    active->setCheckState(Qt::Checked);
    auto* role = new QComboBox; role->addItems({"静止","旋转"}); table->setCellWidget(i,2,role);
    auto* engine = new QComboBox; engine->addItem("沿用默认",-1);
    for (size_t j=0;j<routes.size();++j) if (routes[j].unavailable.empty())
      engine->addItem(QString::fromStdString(routes[j].title),static_cast<int>(j));
    engine->setMaximumWidth(210); table->setCellWidget(i,7,engine);
    auto* layers = new QSpinBox; layers->setRange(0,100); table->setCellWidget(i,5,layers);
    rows.push_back({active,item(1,QString::fromStdString(plan.region_names[i])),
       item(3,QString::fromStdString(region["sizing"]["global_size"].dump())),
       item(4,QString::fromStdString(region["sizing"]["min_size"].dump())),item(6,{}),role,engine,layers});
  }
  auto update = [&] {
    std::vector<int> hidden;
    std::map<std::string,QString> selected;
    for (int i=0; i<table->rowCount(); ++i) {
      if (rows[i].enabled->checkState()!=Qt::Checked) hidden.push_back(i);
      else selected[plan.region_names[i]]=rows[i].name->text();
    }
    view->setHiddenGroups(hidden);
    QStringList info{"公共面 · "+units+"²"};
    for (const auto& x:plan.interfaces) if (selected.contains(x.region_a) && selected.contains(x.region_b))
      info << QString("%1 ↔ %2    %3   (%4 对)").arg(selected[x.region_a],selected[x.region_b]).arg(x.area,0,'g',9).arg(x.faces_a.size());
    if (info.size()==1) info << "未找到选中区域之间的公共面";
    info << "" << "剩余壁面 · 分割后的局部 CAD 面号";
    if (contacts.contains("unmatched_walls")) for (const auto& [id,faces] : contacts.at("unmatched_walls").items())
      if (selected.contains(id)) info << selected[id]+"  "+QString::fromStdString(faces.dump());
    for (const auto& x:plan.interfaces) if (selected.contains(x.region_a)!=selected.contains(x.region_b)) {
      const bool a=selected.contains(x.region_a);
      info << selected[a?x.region_a:x.region_b]+"  取消对侧 → 壁面 "+QString::fromStdString(Json(a?x.faces_a:x.faces_b).dump());
    }
    summary->setPlainText(info.join('\n'));
  };
  QObject::connect(table,&QTableWidget::itemChanged,&dialog,update);
  QObject::connect(table,&QTableWidget::currentCellChanged,&dialog,[view](int row){view->setSelectedGroup(row);});
  update();
  auto* controls = new QHBoxLayout;
  auto* motion = new QComboBox; motion->addItems({"mrf","sliding"});
  auto* axis = new QLineEdit; axis->setPlaceholderText("旋转轴 x,y,z");
  auto* origin = new QLineEdit; origin->setPlaceholderText("原点 x,y,z · "+units);
  auto* isolation = new QCheckBox("确认有意隔离未连通区域");
  controls->addWidget(new QLabel("转静接口"));controls->addWidget(motion);controls->addWidget(axis);
  controls->addWidget(origin);controls->addWidget(isolation);layout->addLayout(controls);
  auto* buttons = new QDialogButtonBox(QDialogButtonBox::Cancel);
  auto* save = buttons->addButton("只保存配方",QDialogButtonBox::ActionRole);
  auto* run = buttons->addButton("确认并生成",QDialogButtonBox::AcceptRole);
  save->setObjectName("saveRegionPlan");run->setObjectName("generateRegions");
  layout->addWidget(buttons);
  RegionChoice choice;
  auto submit = [&](bool generate) {
    try {
      auto recipe = configured(source,rows,routes,isolation->isChecked(),axis,origin,motion->currentText().toStdString());
      choice = {recipe.dump(2), generate};
      dialog.accept();
    } catch (const std::exception& e) { QMessageBox::warning(&dialog,"区域设置",QString::fromUtf8(e.what())); }
  };
  QObject::connect(buttons,&QDialogButtonBox::rejected,&dialog,&QDialog::reject);
  QObject::connect(save,&QPushButton::clicked,&dialog,[&]{submit(false);});
  QObject::connect(run,&QPushButton::clicked,&dialog,[&]{submit(true);});
  dialog.exec();
  return choice;
}
