#include <QAction>
#include <QDialog>
#include <QTimer>
#include <QTableWidget>
#include "RegionPreview.hpp"
#include <QComboBox>
#include <QApplication>
#include <QEventLoop>
#include <QPushButton>
#include <QString>
#include <QTreeWidget>
#include <QTreeWidgetItem>

#include <nlohmann/json.hpp>

#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Shape.hxx>

#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <thread>

#include "MainWindow.hpp"
#include "Viewport.hpp"
#include "meshflow/recipe.hpp"

namespace fs = std::filesystem;

namespace {

int failures = 0;

void expect(bool condition, const char* message) {
  if (!condition) {
    std::cerr << "FAIL: " << message << '\n';
    ++failures;
  }
}

bool tree_contains_text(QTreeWidget* tree, const QString& text) {
  if (tree == nullptr) {
    return false;
  }
  QList<QTreeWidgetItem*> pending{tree->findItems(text, Qt::MatchExactly | Qt::MatchRecursive, 0)};
  return !pending.isEmpty();
}

fs::path prepare_case() {
  const fs::path directory = fs::temp_directory_path() / "meshflow_gui_run";
  fs::remove_all(directory);
  fs::create_directories(directory);

  const TopoDS_Shape box = BRepPrimAPI_MakeBox(10.0, 10.0, 10.0).Shape();
  BRepTools::Write(box, (directory / "box.brep").string().c_str());

  const std::string recipe = R"json({
    "schema_version": "1.0",
    "units": "m",
    "geometry": {"path": "box.brep", "format": "brep"},
    "selections": [
      {"name": "walls", "selector": {"kind": "predicate", "surface_type": "plane"},
       "patch_type": "wall", "bc_type": "wall"}
    ],
    "sizing": {"global_size": 2.5, "min_size": 0.8},
    "export": [
      {"format": "polymesh", "path": "constant/polyMesh"},
      {"format": "cgns", "path": "mesh.cgns"}
    ]
  })json";
  std::ofstream stream(directory / "recipe.json", std::ios::binary);
  stream << recipe;
  return directory;
}

}  // namespace

int main(int argc, char** argv) {
  QApplication application(argc, argv);

  const fs::path directory = prepare_case();
  const fs::path output = directory / "case";

  MainWindow window;
  window.show();
  QApplication::processEvents();

  window.runRecipeFile(
      QString::fromStdString((directory / "recipe.json").string()),
      QString::fromStdString(output.string()));

  QTreeWidget* tree = window.findChild<QTreeWidget*>(QStringLiteral("modelTree"));
  const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(120);
  bool loaded = false;

  while (std::chrono::steady_clock::now() < deadline) {
    QApplication::processEvents(QEventLoop::AllEvents, 50);
    std::this_thread::sleep_for(std::chrono::milliseconds(100));
    if (tree != nullptr && tree->topLevelItemCount() > 0) {
      const QString title = tree->topLevelItem(0)->text(0);
      if (title.contains("polyMesh") && tree_contains_text(tree, "命名选择") &&
          tree_contains_text(tree, "walls")) {
        loaded = true;
        break;
      }
    }
  }

  expect(loaded, "recipe completed and mesh tree with named selection loaded");
  expect(fs::exists(output / "manifest.json"), "manifest.json exists");
  expect(fs::exists(output / "names.json"), "names.json exists");
  expect(fs::exists(output / "constant" / "polyMesh" / "faces"), "polyMesh exists");

  QTreeWidget* quality_tree =
      window.findChild<QTreeWidget*>(QStringLiteral("qualityTree"));
  expect(quality_tree != nullptr && quality_tree->topLevelItemCount() > 0,
         "recipe result populates quality panel");
  expect(tree_contains_text(quality_tree, "关键质量指标"),
         "quality panel contains metrics section");

  // 显式触发质量检查；结果应直接进入面板而不是弹模态框阻塞测试。
  const QList<QAction*> actions = window.findChildren<QAction*>();
  for (QAction* action : actions) {
    if (action->text() == QStringLiteral("质量检查")) {
      action->trigger();
      break;
    }
  }
  QApplication::processEvents();
  expect(tree_contains_text(quality_tree, "最大非正交角"),
         "manual quality check fills metric rows");

  QPushButton* save_button =
      window.findChild<QPushButton*>(QStringLiteral("saveQualityButton"));
  expect(save_button != nullptr && save_button->isEnabled(),
         "quality JSON save action is enabled after report");

  // 切换四个标准视角，覆盖相机 up 向量和重绘路径。
  for (const QString& view_name : {QStringLiteral("轴测"), QStringLiteral("前视"),
                                    QStringLiteral("右视"), QStringLiteral("顶视")}) {
    for (QAction* action : actions) {
      if (action->text() == view_name) {
        action->trigger();
        QApplication::processEvents();
        break;
      }
    }
  }

  // 选中一个具体 patch 并隔离：其它 group 应进入隐藏集合。
  QList<QTreeWidgetItem*> patches =
      tree->findItems(QStringLiteral("face_"), Qt::MatchContains | Qt::MatchRecursive, 0);
  Viewport* viewport = window.findChild<Viewport*>(QStringLiteral("viewport"));
  if (!patches.isEmpty() && viewport != nullptr) {
    tree->setCurrentItem(patches.first());
    QApplication::processEvents();
    for (QAction* action : actions) {
      if (action->text() == QStringLiteral("隔离选中")) {
        action->trigger();
        break;
      }
    }
    QApplication::processEvents();
    const int selected_group = patches.first()->data(0, Qt::UserRole).toInt();
    const int other_group = selected_group == 0 ? 1 : 0;
    expect(viewport->isGroupHidden(other_group), "isolate hides non-selected group");

    for (QAction* action : actions) {
      if (action->text() == QStringLiteral("显示全部")) {
        action->trigger();
        break;
      }
    }
    QApplication::processEvents();
    expect(!viewport->isGroupHidden(other_group), "show all restores groups");
  }

  QApplication::processEvents();

  // An explicitly listed multi-zone job is navigable. A neighbouring case
  // directory must not be swept up just because it contains a polyMesh.
  const auto collection = directory/"collection";
  for (const auto* name : {"first", "second", "unrelated"}) {
    fs::create_directories(collection/name);
    fs::copy(output/"constant", collection/name/"constant", fs::copy_options::recursive);
  }
  std::ofstream(collection/"meshflow-zones.json") << R"({"zones":[{"name":"A","folder":"first"},{"name":"B","folder":"second"}]})";
  expect(window.loadMeshDirectory(QString::fromStdString(collection.string())), "load explicitly listed zones");
  auto* picker = window.findChild<QComboBox*>("meshZonePicker");
  expect(picker && picker->count()==2 && !picker->isHidden(), "listed zones only");
  if (picker) {
    picker->setCurrentIndex(1);
    picker->activated(1);
    const auto end = std::chrono::steady_clock::now()+std::chrono::seconds(15);
    while (window.busy() && std::chrono::steady_clock::now()<end) {
      QApplication::processEvents();
      std::this_thread::sleep_for(std::chrono::milliseconds(10));
    }
    expect(window.windowTitle().contains("second/polyMesh") && picker->currentIndex()==1, "switch displayed zone");
    expect(window.loadMeshDirectory(QString::fromStdString((output/"constant/polyMesh").string())) &&
           picker->isHidden() && picker->count()==0, "opening single mesh clears collection");
  }
  // 多区域 GUI 导入：同一 BREP 中两个贴合立方体自动配对 1 个交界面并生成两个网格区。
  {
    const fs::path multi_input = directory / "two_boxes.brep";
    const TopoDS_Shape left = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), 10.0, 10.0, 10.0).Shape();
    const TopoDS_Shape right = BRepPrimAPI_MakeBox(gp_Pnt(10, 0, 0), 10.0, 10.0, 10.0).Shape();
    TopoDS_Compound compound;
    BRep_Builder builder;
    builder.MakeCompound(compound);
    builder.Add(compound, left);
    builder.Add(compound, right);
    BRepTools::Write(compound, multi_input.string().c_str());
    // The dialog is exercised as an actual modal widget. Saving an edited
    // subset must not mesh it, nor leave an interface pointing to a hidden body.
    const auto previewPath = directory / "preview";
    const auto bodies = meshflow::load_geometry(multi_input,"m");
    const auto plan = meshflow::prepare_multi_region(bodies,previewPath,"m");
    QTimer::singleShot(0, &window, [&] {
      auto* widget = QApplication::activeModalWidget();
      if (!widget) widget = window.findChild<QDialog*>("regionPreview");
      auto* settings = widget ? widget->findChild<QTableWidget*>("regionSettings") : nullptr;
      auto* save = widget ? widget->findChild<QPushButton*>("saveRegionPlan") : nullptr;
      expect(settings && save,"region preview opens before running");
      if (settings && save) {
        settings->item(1,0)->setCheckState(Qt::Unchecked);
        settings->item(0,1)->setText("fluid_a");
        save->click();
      } else if (widget) widget->close();
    });
    const auto choice=editRegionPlan(&window,plan,regionPreviewMesh(bodies),{});
    expect(!choice.generate && !choice.recipe.empty() && !fs::exists(previewPath/"manifest.json"),
           "save region settings without meshing");
    if (!choice.recipe.empty()) {
      const auto selected=meshflow::parse_recipe(choice.recipe);
      expect(selected.regions.size()==1 && selected.regions.front().name=="fluid_a" &&
             selected.interfaces.empty(),"subset retains name but removes dropped contact");
      for (const auto& sel:selected.regions.front().selections)
        expect(sel.bc_type=="wall","orphan interface converted to named wall");
    }
    const fs::path multi_parent = directory / "multi_out";
    fs::create_directories(multi_parent);
    expect(window.importMultiRegion(QString::fromStdString(multi_input.string()),
                                    QString::fromStdString(multi_parent.string()), "m", false),
           "multi-region import starts");
    const auto multi_deadline = std::chrono::steady_clock::now() + std::chrono::seconds(120);
    while (window.busy() && std::chrono::steady_clock::now() < multi_deadline) {
      QApplication::processEvents(QEventLoop::AllEvents, 50);
      std::this_thread::sleep_for(std::chrono::milliseconds(50));
    }
    QApplication::processEvents();
    expect(!window.busy(), "multi-region import finishes");
    fs::path multi_case;
    for (const auto& entry : fs::directory_iterator(multi_parent))
      if (entry.is_directory()) multi_case = entry.path();
    expect(!multi_case.empty(), "multi-region case created");
    if (!multi_case.empty()) {
      expect(fs::exists(multi_case / "manifest.json") &&
             fs::exists(multi_case / "interfaces.json") &&
             fs::exists(multi_case / "regions" / "meshflow-zones.json"),
             "multi-region artifacts written");
      const auto multi_recipe = meshflow::load_recipe(multi_case / "recipe.json");
      expect(multi_recipe.regions.size() == 2 && multi_recipe.interfaces.size() == 1,
             "multi-region recipe regions and interface");
      if (multi_recipe.regions.size() == 2) {
        expect(multi_recipe.regions[0].geometry.solid_id == 1 &&
               multi_recipe.regions[1].geometry.solid_id == 2 &&
               !multi_recipe.regions[0].selections.empty() &&
               !multi_recipe.regions[1].selections.empty(),
               "multi-region solid ids and selections");
      }
      if (!multi_recipe.interfaces.empty()) {
        expect(multi_recipe.interfaces[0].motion == "fixed" &&
               multi_recipe.interfaces[0].conformity == "auto",
               "multi-region interface defaults fixed+auto");
      }
      const auto multi_manifest = nlohmann::json::parse(std::ifstream(multi_case / "manifest.json"));
      expect(multi_manifest["status"] == "ok" && multi_manifest["stats"]["mode"] == "multiregion",
             "multi-region manifest status");
      auto* multi_picker = window.findChild<QComboBox*>("meshZonePicker");
      expect(multi_picker && multi_picker->count() == 2 && !multi_picker->isHidden(),
             "multi-region zones loaded in GUI");
    }
  }

  if (failures == 0) {
    std::error_code error;
    fs::remove_all(directory, error);
    std::cout << "gui run integration checks passed\n";
    return 0;
  }

  std::cerr << "case retained at " << directory.string() << '\n';
  return 1;
}
