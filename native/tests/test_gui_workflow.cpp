#include <QApplication>
#include "meshflow/providers.hpp"
#include <QAction>
#include <QComboBox>
#include <QCheckBox>
#include <QToolButton>
#include <QSlider>
#include <QWheelEvent>
#include <QSpinBox>
#include <QDoubleSpinBox>
#include <QDir>
#include <QElapsedTimer>
#include <QFile>
#include <QJsonDocument>
#include <QJsonObject>
#include <QLabel>
#include <QLineEdit>
#include <QListWidget>
#include <QPlainTextEdit>
#include <QPushButton>
#include <QTableWidget>
#include <QTemporaryDir>
#include <QSettings>
#include <QThread>
#include <QTreeWidget>
#include <QTabWidget>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepTools.hxx>
#include <iostream>

#include "MainWindow.hpp"
#include "Workflow.hpp"
#include "Viewport.hpp"
#include "Section.hpp"
#include <cmath>
#include "meshflow/parallel.hpp"
#include "meshflow/recipe.hpp"

namespace {
void require(bool condition, const char* reason) {
  if (!condition) throw std::runtime_error(reason);
}

void waitFor(MainWindow& window) {
  QElapsedTimer timer;
  timer.start();
  while (window.busy() && timer.elapsed() < 60000) {
    QApplication::processEvents(); QThread::msleep(10);
  }
  QApplication::processEvents();
  require(!window.busy(), "workflow timed out");
}
}  // namespace

int main(int argc, char** argv) {
  QApplication app(argc,argv);
  QTemporaryDir folder;
  QSettings::setPath(QSettings::IniFormat,QSettings::UserScope,folder.path());
  MainWindow window;
  window.show();
  try {
    require(folder.isValid(), "cannot create temporary case");
    const auto input = folder.filePath("box.brep");
    BRepTools::Write(BRepPrimAPI_MakeBox(10,10,10).Shape(), input.toStdString().c_str());
    auto* workflow = window.findChild<Workflow*>();
    auto* tasks = window.findChild<QTreeWidget*>("workflowTree");
    auto* run = window.findChild<QPushButton*>("runTask");
    auto* local = window.findChild<QTableWidget*>("localSizes");
    auto* threads = window.findChild<QSpinBox*>("parallelThreads");
    require(threads != nullptr && threads->minimum() == 1 &&
            threads->maximum() == meshflow::hardware_threads() &&
            threads->value() == meshflow::parallel_threads(),
            "top ribbon parallel thread control missing");
    auto* view = window.findChild<Viewport*>();
    auto* tree = window.findChild<QTreeWidget*>("modelTree");
    auto* bounds = window.findChild<QTableWidget*>("boundaryTypes");
    auto step = [&](int expected) {
      run->click(); waitFor(window);
      require(workflow->currentStep() == expected, "did not advance to expected step");
    };
    auto grab = [&](const QString& name) {
      if (argc != 2) return;
      QApplication::processEvents();
      window.grab().save(QDir(argv[1]).filePath(name + ".png"));
    };
    workflow->goTo(Workflow::Volume);
    require(!run->isEnabled(), "future task must be blocked");
    workflow->goTo(Workflow::Import);
    window.findChild<QLineEdit*>("geometryPath")->setText(input);
    step(Workflow::Local);
    require(local->rowCount()==6, "CAD faces are missing");
    workflow->renameFaces({{2, "Inlet"}, {3, "Outlet"}});
    require(local->item(1,0)->text().startsWith("Inlet") &&
            local->item(2,0)->text().startsWith("Outlet"),
            "renameFaces did not update sizing table");
    auto* firstFace = tree->findItems("face_1", Qt::MatchExactly | Qt::MatchRecursive).value(0);
    require(firstFace != nullptr, "geometry tree has face_1");
    tree->setCurrentItem(firstFace);
    require(view->selectedGroups() == std::vector<int>({0}), "tree selection syncs viewport");
    firstFace->setCheckState(0, Qt::Unchecked);
    require(view->isGroupHidden(0), "tree checkbox hides face");
    require(view->selectedGroups().empty() && tree->selectedItems().isEmpty(),
            "hiding a selected face clears tree and viewport selection");
    require(window.findChild<QLabel*>("properties")->text().contains("选中"),
            "properties clears after hidden face selection");
    firstFace->setCheckState(0, Qt::Checked);
    require(!view->isGroupHidden(0), "rechecking tree item restores face");
    view->entityPicked(2,3);
    require(local->currentRow()==2, "pick did not select sizing row");
    local->item(2,1)->setText("-1");
    step(Workflow::Local);
    local->item(2,1)->setText("1.2");
    step(Workflow::Surface);
    window.findChild<QDoubleSpinBox*>("globalSize")->setValue(2);
    window.findChild<QDoubleSpinBox*>("minSize")->setValue(0.4);
    auto* provider=window.findChild<QComboBox*>("meshBackend");
    const auto routes=meshflow::providers::routes();
    require(provider && routes.size()>=7 && provider->count()==int(routes.size()) && provider->currentIndex()==0 && provider->isVisible(),
            "choose the backend before generating the surface");
    int dualLayersIndex=-1;
    for(int i=0;i<provider->count();++i){
      auto data=provider->itemData(i).toMap();const auto& route=routes[i];
      require(data["surface"].toString().toStdString()==route.surface && data["volume"].toString().toStdString()==route.volume &&
              data["dual"].toString().toStdString()==route.dual && provider->itemData(i,Qt::UserRole+1).toBool()==route.layers &&
              provider->itemData(i,Qt::UserRole+2).toString().toStdString()==route.unavailable,"GUI capability drift");
      const auto params=data.value("parameters").toMap();
      require(params.size()==int(route.parameters.size()),"GUI parameter count drift");
      for(const auto& [key,value]:route.parameters)
        require(params.contains(QString::fromStdString(key)) &&
                params.value(QString::fromStdString(key)).toDouble()==value,"GUI parameter value drift");
      if(data["volume"].toString()=="gmsh-dual" && params.value("boundary_layer").toDouble()==1.0)
        dualLayersIndex=i;
    }
    require(dualLayersIndex>=0 && provider->itemData(dualLayersIndex,Qt::UserRole+1).toBool(),
            "missing experimental gmsh-dual boundary layer route");
    provider->setCurrentIndex(2);
    auto* grade=window.findChild<QCheckBox*>("gradeSizing");
    auto* growth=window.findChild<QDoubleSpinBox*>("sizeGrowth");
    require(grade && growth && !grade->isChecked() && !growth->isEnabled(), "legacy grading must be opt-in");
    grade->setChecked(true);
    require(growth->isEnabled() && growth->value()==1.10,"growth control not active");
    grade->setChecked(false);
    // Observe the real transition after importing the CAD and validating local sizes.
    const int selected = std::min(3, meshflow::hardware_threads());
    threads->setValue(selected);
    require(meshflow::parallel_threads() == selected, "thread selection not applied");
    QString emitted;
    const auto capture = QObject::connect(workflow, &Workflow::surfaceRequested, &window,
        [&](const QString& text) { emitted = text; });
    step(Workflow::Describe);
    QObject::disconnect(capture);
    require(!emitted.isEmpty() && meshflow::parse_recipe(emitted.toStdString()).threads == selected,
            "surface recipe does not carry parallel thread count");
    threads->setValue(1);
    {
      auto* diagnose = window.findChild<QAction*>("surfaceDiagnose");
      require(diagnose != nullptr && diagnose->isEnabled(),
              "surface diagnose action missing or disabled");
      diagnose->trigger();
      require(window.findChild<QPlainTextEdit*>("runLog")->toPlainText().contains("表面诊断："),
              "surface diagnostics not logged");
      require(window.findChild<QPlainTextEdit*>("runLog")->toPlainText().contains("水密"),
              "watertight surface not reported as watertight");
    }
    step(Workflow::Boundaries);
    require(bounds->item(1,0)->text().startsWith("Inlet"), "renameFace did not update boundary table");
    view->entityPicked(1,2);
    require(bounds->currentRow()==1, "pick did not select boundary row");
    static_cast<QComboBox*>(bounds->cellWidget(0,1))->setCurrentIndex(1);
    static_cast<QComboBox*>(bounds->cellWidget(1,1))->setCurrentIndex(2);
    grab("boundaries");
    step(Workflow::Regions);
    step(Workflow::Layers);
    step(Workflow::Volume);
    require(window.findChild<QComboBox*>("volumeFill")->currentIndex()==1,"expected dual as GUI default");
    require(tasks->topLevelItem(Workflow::Layers)->text(2)=="已跳过", "layer step should be skipped");
    view->nothingPicked();
    grab("volume");
    step(Workflow::Quality);
    const auto cases = QDir(folder.path()).entryList({"box_case_*"}, QDir::Dirs);
    require(cases.size()==1, "expected new case directory");
    const QDir output(folder.filePath(cases.first()));
    auto recipe = meshflow::load_recipe(output.filePath("recipe.json").toStdString());
    require(recipe.selections.at(1).patch_name=="Inlet" && recipe.selections.at(2).patch_name=="Outlet",
            "renamed inlet/outlet must survive recipe serialization");
    require(recipe.sizing.local.size()==1 && recipe.sizing.local[0].size==1.2 &&
            recipe.selections[0].bc_type=="inflow" && recipe.selections[1].bc_type=="outflow" &&
            recipe.polyhedral.enabled && !recipe.boundary_layer, "recipe differs from form");
    QFile manifest(output.filePath("manifest.json"));
    require(manifest.open(QFile::ReadOnly), "manifest missing");
    const auto doc = QJsonDocument::fromJson(manifest.readAll()).object();
    require(doc["stats"]["cell_types"]["polyhedron"].toInt() > 0, "missing polyhedra");
    require(recipe.polyhedral.strategy=="native", "expected vertex dual");
    require(recipe.backend.volume=="gmsh-frontal", "backend lost from GUI recipe");
    require(doc["stats"]["meshing"]["backend"]["volume"].toString()=="gmsh-frontal", "wrong GUI backend");
    provider->setCurrentIndex(0);
    auto* scene=window.findChild<QLabel*>("sceneTitle");
    require(scene->text().contains("多面体"), "missing volume type summary");
    auto switchTo=[&](const QString& label) {
      for (auto* tool : window.findChildren<QToolButton*>()) {
        if (tool->text()==label) { require(tool->isEnabled(),"display mode disabled"); tool->click(); return; }
      }
      throw std::runtime_error("missing display tool");
    };
    grab("exterior");
    switchTo("剖切 X");
    window.findChild<QSlider*>("cutPosition")->setValue(48);
    require(scene->text().contains("48%"), "cut plane did not move");
    grab("cutaway");
    switchTo("单个多面体");
    require(scene->text().contains("个顶点"), "single polyhedron not displayed");
    grab("poly-cell");
    window.findChild<QSpinBox*>("polyIndex")->setValue(1);
    switchTo("外表面");
    auto* patch = tree->findItems("face_1",Qt::MatchExactly|Qt::MatchRecursive).value(0);
    require(patch, "model tree has no face_1");
    patch->setCheckState(0,Qt::Unchecked);
    require(view->isGroupHidden(patch->data(0,Qt::UserRole).toInt()), "visibility not applied");
    patch->setCheckState(0,Qt::Checked);
    tree->setCurrentItem(patch);
    require(window.findChild<QLabel*>("properties")->text().contains("面积"), "patch properties missing");
    tree->clearSelection();
    step(Workflow::Export);
    workflow->goTo(Workflow::Quality);
    grab("quality");
    auto* quality=window.findChild<QTreeWidget*>("qualityTree");
    for (const auto& metric : {"non_orthogonality","cell_volume"}) {
      auto* row=quality->findItems(metric,Qt::MatchExactly|Qt::MatchRecursive).value(0);
      require(row,"missing quality locations");
      quality->setCurrentItem(row);
      quality->scrollToItem(row);
      quality->itemDoubleClicked(row,0);
      require(view->hasHighlights(),"quality highlight not applied");
      if (QString(metric)=="non_orthogonality") {
        grab("locate");
        if (argc==2) {
          const QImage image=view->grabFramebuffer().convertToFormat(QImage::Format_RGB32);
          int marked=0;
          for (int y=0; y<image.height(); ++y) {
            const auto* pixels=reinterpret_cast<const QRgb*>(image.constScanLine(y));
            for (int x=0; x<image.width(); ++x)
              if (qRed(pixels[x])>210 && qGreen(pixels[x])<65 && qBlue(pixels[x])<45) ++marked;
          }
          require(marked>30,"quality overlay missing from rendered framebuffer");
        }
        view->setHighlights({});
      }
    }
    workflow->goTo(Workflow::Layers);
    window.findChild<QPushButton*>("revertTask")->click();
    window.findChild<QComboBox*>("addLayers")->setCurrentIndex(1);
    auto* walls=window.findChild<QListWidget*>("layerWalls");
    require(walls->count()==4,"inlet/outlet must not be presented as walls");
    window.findChild<QDoubleSpinBox*>("layerHeight")->setValue(.14);
    require(window.findChild<QLabel*>("layerInfo")->text().contains("1.04182"),"layer sum");
    grab("layer-settings");
    window.findChild<QDoubleSpinBox*>("layerHeight")->setValue(.8);
    step(Workflow::Layers);
    require(window.findChild<QLabel*>("taskNotice")->text().contains("相撞"),"layer task did not block colliding walls");
    grab("layer-conflict");
    window.findChild<QDoubleSpinBox*>("layerHeight")->setValue(.14);
    window.findChild<QComboBox*>("growOn")->setCurrentIndex(1);
    step(Workflow::Layers); // empty explicit selection must not be accepted
    view->entityPicked(4,5);
    require(walls->currentRow()==2,"picked wall not located");
    walls->item(2)->setCheckState(Qt::Checked); walls->item(3)->setCheckState(Qt::Checked);
    window.findChild<QComboBox*>("heightMode")->setCurrentIndex(1);
    window.findChild<QDoubleSpinBox*>("layerHeight")->setValue(.75);
    window.findChild<QSpinBox*>("layerCount")->setValue(3);
    window.findChild<QDoubleSpinBox*>("growthRate")->setValue(1.15);
    window.findChild<QComboBox*>("collisionMode")->setCurrentIndex(1);
    require(window.findChild<QLabel*>("taskNotice")->isHidden(),"stale wall-selection error");
    grab("selected-walls"); step(Workflow::Volume);
    require(tasks->topLevelItem(Workflow::Layers)->text(2)=="已完成", "active layer task marked skipped");
    step(Workflow::Quality);
    require(scene->text().contains("截面") && scene->text().contains("棱柱"),"guided section missing");
    auto nextCases=QDir(folder.path()).entryList({"box_case_*"},QDir::Dirs);
    nextCases.removeAll(cases.first()); require(nextCases.size()==1,"revert must write new case");
    const QDir layered(folder.filePath(nextCases.first()));
    const auto active=meshflow::load_recipe(layered.filePath("recipe.json").toStdString());
    require(active.boundary_layer && active.boundary_layer->layers==3 &&
            active.boundary_layer->growth_ratio==1.15 && active.boundary_layer->collision_mode=="compress" && active.boundary_layer->total_thickness==.75 &&
            !active.boundary_layer->first_layer_height &&
            active.selections.back().selector.face_ids==std::vector<int>{5,6},"layer form not persisted");
    QFile layerManifest(layered.filePath("manifest.json"));
    require(layerManifest.open(QFile::ReadOnly),"missing hybrid manifest");
    const auto stats=QJsonDocument::fromJson(layerManifest.readAll()).object().value("stats").toObject();
    require(stats["cell_types"]["prism"].toInt()>0 && stats["meshing"]["boundary_layer"].toBool(),"no generated prism cells");
    auto mesh=meshflow::read_polymesh(layered.filePath("constant/polyMesh").toStdString());
    meshflow::build_cells(mesh);
    for (int percent : {15, 50, 87}) {
      const auto section=section_x(mesh,percent);
      double total=0, layerArea=0;
      for (const auto& t : section.triangles) {
        const auto &a=section.points[t.nodes[0]], &b=section.points[t.nodes[1]], &c=section.points[t.nodes[2]];
        const double area=cross(b-a,c-a).x/2;
        require(t.entity>=0 && area>0 && std::abs(a.x-.0001*percent)<1e-10, "invalid section triangle");
        total+=area;
        if (t.material==ViewportContent::Prism) layerArea+=area;
      }
      std::cout.precision(15);
      std::cout << "section " << percent << "%: area=" << total << " layer_area=" << layerArea << " loops=" << section.boundary_loops.size() << '\n';
      require(std::abs(total-1e-4)<1e-12 && std::abs(layerArea-1.5e-5)<1e-12,"incomplete section coverage");
    }
    for (int axis : {1,2}) {
      const auto slice=section_at(mesh,axis,.00425);
      double area=0;
      for (const auto& t:slice.triangles) {
        const auto &a=slice.points[t.nodes[0]], &b=slice.points[t.nodes[1]], &c=slice.points[t.nodes[2]];
        const auto value=component(cross(b-a,c-a),axis)*.5;
        require(value>0 && std::abs(component(a,axis)-.00425)<1e-10,"wrong section plane");
        area+=value;
      }
      require(std::abs(area-1e-4)<1e-12,"incomplete Y/Z section");
    }
    require(window.showSection(true,1,4.25) && scene->text().contains("Y 截面 42.50%"),"Y section location");
    window.findChild<QComboBox*>("cutAxis")->setCurrentIndex(2);
    window.findChild<QDoubleSpinBox*>("cutMillimeters")->setValue(5.25);
    require(scene->text().contains("Z 截面 52.50%"),"Z section location");
    window.showSection(true,0,5.);
    grab("guided-section");
    workflow->goTo(Workflow::Local);
    require(!local->isEnabled(), "completed sizing should be locked");
    window.findChild<QPushButton*>("revertTask")->click();
    require(!view->hasHighlights(),"stale highlights");
    require(local->isEnabled() && tasks->topLevelItem(Workflow::Volume)->text(2)=="待更新", "downstream not invalidated");
    require(window.findChild<QTreeWidget*>("qualityTree")->topLevelItemCount()==0, "stale quality report");
    for (auto* action : window.findChildren<QAction*>()) {
      if (action->text()=="导出 CGNS") require(!action->isEnabled(), "stale mesh export");
    }
    require(output.exists("manifest.json"), "revert modified old case");
    window.findChild<QAction*>("polyDemo")->trigger();
    waitFor(window);
    require(scene->text().contains("剖切") && scene->text().contains("多面体"),"demo did not load");
    grab("demo");
    switchTo("单个多面体"); grab("demo-cell");
    switchTo("外表面"); grab("demo-exterior");
    window.findChild<QAction*>("prismDemo")->trigger(); waitFor(window);
    require(scene->text().contains("截面") && scene->text().contains("多面体") && scene->text().contains("棱柱"),"no prism demo");
    grab("layers-section");
    if (argc==2) {
      auto image=view->grabFramebuffer().convertToFormat(QImage::Format_RGB32);
      require(image.save(QDir(argv[1]).filePath("channel-section.png")),"could not save section");
      int orange=0,blue=0;
      for (int y=0; y<image.height(); ++y) {
        const auto* row=reinterpret_cast<const QRgb*>(image.constScanLine(y));
        for (int x=0; x<image.width(); ++x) {
          if (qRed(row[x])>235 && qBlue(row[x])<100) ++orange;
          if (qBlue(row[x])>210 && qRed(row[x])<160) ++blue;
        }
      }
      require(orange>5000 && blue>5000,"section does not render both core and layers");
      int group=-1,cell=-1;
      require(view->pickAtPoint(view->rect().center(),&group,&cell) && cell>=0,"section pick failed");
      view->entityPicked(group,cell);
      require(window.findChild<QLabel*>("properties")->text().contains("截面单元"),"wrong section properties");
    }
    window.findChild<QSlider*>("cutPosition")->setValue(37);
    require(scene->text().contains("37%"),"section slider did not update");
    window.findChild<QSlider*>("cutPosition")->setValue(50);
    switchTo("剖切 X"); grab("layers-cutaway");
    if (argc==2) view->grabFramebuffer().save(QDir(argv[1]).filePath("channel-cutaway.png"));
    switchTo("单个多面体"); grab("layers-one-poly");
    for (QString id:{QString("pipe"),QString("annulus"),QString("elbow"),QString("pins"),QString("freeform")}) {
      auto* action=window.findChild<QAction*>(id+"DemoMenu");
      require(action!=nullptr,"missing circular example"); action->trigger(); waitFor(window);
      const QString title=id=="pipe"?"直圆管":id=="annulus"?"同轴环隙":id=="elbow"?"弯管":id=="freeform"?"自由曲面":"针柱阵列";
      require(scene->text().contains("截面") && scene->text().contains("棱柱") &&
              window.windowTitle().contains(title),"curved example missing");
      grab(id+"-window");
      if (argc==2) {
        const auto frame=view->grabFramebuffer();
        require(frame.save(QDir(argv[1]).filePath(id+"-section.png")),"cannot save section");
        if (id=="freeform") {
          int purple=0;
          for (int y=0;y<frame.height();++y) for (int x=frame.width()/5;x<4*frame.width()/5;++x) {
            const auto color=frame.pixelColor(x,y);
            if (color.red()>163 && color.red()<211 && color.green()<140 && color.blue()>190) ++purple;
          }
          require(purple>500,"missing transition material in the section");
        }
        if (id=="annulus") {
          const auto mid=frame.pixelColor(frame.width()/2,frame.height()/2);
          const auto bg=frame.pixelColor(4,frame.height()/2);
          require(std::abs(mid.red()-bg.red())<=2 && std::abs(mid.green()-bg.green())<=2 &&
                  std::abs(mid.blue()-bg.blue())<=2,"stale content in the annular hole");
        }
        int g=-1,c=-1;
        const bool picked=view->pickAtPoint(view->rect().center(),&g,&c);
        require(picked==(id!="annulus"),"flow region or annular hole rendered incorrectly");
        if (id=="pins" || id=="elbow" || id=="freeform") {
          const auto shift=id=="pins"?0.:-.116*view->height();
          const QPointF pos=id=="freeform"?QPointF(view->width()*.31,view->height()*.5):QPointF(view->width()*.5+shift,view->height()*.5+shift);
          QWheelEvent zoom(pos,view->mapToGlobal(pos),{},QPoint(0,id=="freeform"?1460:id=="pins"?2550:2350),
                           Qt::NoButton,Qt::NoModifier,Qt::NoScrollPhase,false);
          QApplication::sendEvent(view,&zoom); QApplication::processEvents();
          require(view->grabFramebuffer().save(QDir(argv[1]).filePath(id+"-detail.png")),"cannot save zoom");
          view->fitView();
        }
      }
      if (id=="annulus") {
        step(Workflow::Export);
        const auto rows=quality->findItems("首层法向整厚",Qt::MatchContains|Qt::MatchRecursive);
        require(rows.size()==2 && rows.front()->text(1).contains("79.859"),"wall height missing");
        const auto poly=quality->findItems("polyhedron",Qt::MatchContains|Qt::MatchRecursive);
        bool na=false;
        for (auto* row:poly) if (row->text(1).contains("N/A")) na=true;
        require(na,"no N/A for polyhedral SJ");
        quality->scrollToItem(rows.back(),QAbstractItemView::PositionAtCenter);
        grab("annulus-quality");
      }
      if (id=="freeform") {
        step(Workflow::Export);
        const auto plans=quality->findItems("局部计划覆盖率",Qt::MatchContains|Qt::MatchRecursive);
        require(plans.size()==2 && plans.first()->text(1).contains("100.00%"),"wrong local layer coverage");
        quality->scrollToItem(plans.first(),QAbstractItemView::PositionAtCenter);
        grab("freeform-quality");
        quality->itemDoubleClicked(plans.first(),0);
        require(view->hasHighlights(),"reduced columns not highlighted");
      }
      if (id=="elbow" || id=="pins") {
        step(Workflow::Export);
        const auto transitions=quality->findItems("核心 / 末层",Qt::MatchContains|Qt::MatchRecursive);
        require(transitions.size()==(id=="pins"?6:1),"missing interface distance ratios");
        quality->scrollToItem(transitions.front(),QAbstractItemView::PositionAtCenter);
        grab(id+"-quality");
        quality->itemDoubleClicked(transitions.front(),0);
        require(view->hasHighlights(),"worst interface not highlighted");
      }
      switchTo("剖切 X"); grab(id+"-3d");
      if (argc==2) view->grabFramebuffer().save(QDir(argv[1]).filePath(id+"-cutaway.png"));
    }
    const QString source=QCoreApplication::applicationDirPath()+"/examples/polyhedra/pins.step";
    window.loadGeometryFile(source); waitFor(window);
    step(Workflow::Surface);
    window.findChild<QDoubleSpinBox*>("globalSize")->setValue(.46);
    window.findChild<QDoubleSpinBox*>("minSize")->setValue(.08);
    step(Workflow::Describe); step(Workflow::Boundaries);
    static_cast<QComboBox*>(bounds->cellWidget(1,1))->setCurrentIndex(1);
    static_cast<QComboBox*>(bounds->cellWidget(4,1))->setCurrentIndex(2);
    step(Workflow::Regions); step(Workflow::Layers);
    window.findChild<QComboBox*>("addLayers")->setCurrentIndex(1);
    window.findChild<QDoubleSpinBox*>("layerHeight")->setValue(.04);
    window.findChild<QDoubleSpinBox*>("growthRate")->setValue(1.3);
    require(window.findChild<QLabel*>("layerInfo")->text().contains("6 个壁面"),"pin wall preselection");
    step(Workflow::Layers);
    const auto conflict=window.findChild<QLabel*>("taskNotice")->text();
    require(conflict.contains("face_8") && conflict.contains("face_10"),"wrong limiting pair");
    grab("pins-strict");
    window.findChild<QComboBox*>("collisionMode")->setCurrentIndex(1);
    step(Workflow::Volume); grab("pins-compress");
    const auto testStep=folder.filePath("freeform.step");
    require(QFile::copy(QCoreApplication::applicationDirPath()+"/examples/polyhedra/freeform.step",testStep),"STEP copy");
    window.loadGeometryFile(testStep); waitFor(window);
    step(Workflow::Surface);
    window.findChild<QDoubleSpinBox*>("globalSize")->setValue(.235);
    window.findChild<QDoubleSpinBox*>("minSize")->setValue(.09);
    step(Workflow::Describe); step(Workflow::Boundaries);
    static_cast<QComboBox*>(bounds->cellWidget(1,1))->setCurrentIndex(1);
    static_cast<QComboBox*>(bounds->cellWidget(3,1))->setCurrentIndex(2);
    step(Workflow::Regions); step(Workflow::Layers);
    window.findChild<QComboBox*>("addLayers")->setCurrentIndex(1);
    window.findChild<QDoubleSpinBox*>("layerHeight")->setValue(.085);
    window.findChild<QDoubleSpinBox*>("growthRate")->setValue(1.17);
    window.findChild<QSpinBox*>("layerCount")->setValue(6);
    require(window.findChild<QLabel*>("layerInfo")->text().contains("2 个壁面"),"B-spline preselection");
    step(Workflow::Layers);
    require(window.findChild<QLabel*>("taskNotice")->text().contains("相撞"),"strict gap check missing");
    window.findChild<QComboBox*>("collisionMode")->setCurrentIndex(2);
    window.findChild<QSpinBox*>("minLayers")->setValue(2);
    window.findChild<QDoubleSpinBox*>("gapFactor")->setValue(1.0);
    auto* pin=window.findChild<QCheckBox*>("terminateAtFeatures");
    auto* honey=window.findChild<QCheckBox*>("honeycombCore");
    require(pin && honey && honey->isHidden(),"dual only on terminated walls");
    pin->setChecked(true);honey->setChecked(true);
    require(!honey->isHidden(),"missing graded vertex-dual option");
    pin->setChecked(false);
    require(honey->isHidden() && !honey->isChecked(),"stale dual flag after unpin");
    grab("freeform-settings"); step(Workflow::Volume); grab("freeform-preview");
    step(Workflow::Quality);
    auto dirs=QDir(folder.path()).entryList({"freeform_case_*"},QDir::Dirs);
    require(dirs.size()==1,"missing guided freeform result");
    auto localPlan=meshflow::load_recipe(folder.filePath(dirs.first()+"/recipe.json").toStdString()).boundary_layer;
    require(localPlan && localPlan->collision_mode=="stair" && localPlan->min_layers==2 && localPlan->gap_factor==1.0,
            "stair controls did not persist");

    // gmsh 5 DualMesh 实验边界层：独立内核项，输出纯多面体。
    const auto priorDualCases=QDir(folder.path()).entryList({"box_case_*"},QDir::Dirs);
    window.loadGeometryFile(input); waitFor(window);
    for(int row=0;row<local->rowCount();++row) local->item(row,1)->setText({});
    step(Workflow::Surface);
    window.findChild<QDoubleSpinBox*>("globalSize")->setValue(2.0);
    window.findChild<QDoubleSpinBox*>("minSize")->setValue(0.5);
    provider->setCurrentIndex(dualLayersIndex);
    require(window.findChild<QComboBox*>("addLayers")->currentIndex()==1,
            "experimental route should enable boundary layers");
    require(window.findChild<QComboBox*>("volumeFill")->currentIndex()==1,
            "experimental route should force polyhedral fill");
    step(Workflow::Describe);
    step(Workflow::Boundaries);
    step(Workflow::Regions);
    step(Workflow::Layers);
    window.findChild<QDoubleSpinBox*>("layerHeight")->setValue(0.1);
    window.findChild<QSpinBox*>("layerCount")->setValue(5);
    window.findChild<QDoubleSpinBox*>("growthRate")->setValue(1.2);
    auto* collision=window.findChild<QComboBox*>("collisionMode");
    require(collision && !collision->isEnabled() && collision->currentIndex()==0,
            "experimental layer route must force strict collision mode");
    require(window.findChild<QPushButton*>("toggleLayerDetails")->isHidden(),
            "experimental layer route must hide native collision/cutback options");
    const QString layerInfo=window.findChild<QLabel*>("layerInfo")->text();
    require(layerInfo.contains("实验边界层") && layerInfo.contains("纯多面体"),
            "missing experimental layer hint");
    step(Workflow::Volume);
    require(tasks->topLevelItem(Workflow::Layers)->text(2)=="已完成",
            "experimental layer task marked skipped");
    require(window.findChild<QLabel*>("volumeLayerInfo")->text().contains("DualMesh"),
            "missing experimental preview hint");
    step(Workflow::Quality);
    const auto afterDualCases=QDir(folder.path()).entryList({"box_case_*"},QDir::Dirs);
    QString dualCase;
    for(const auto& name:afterDualCases) if(!priorDualCases.contains(name)) dualCase=name;
    require(!dualCase.isEmpty(),"missing experimental dual case");
    const QDir dualDir(folder.filePath(dualCase));
    const auto dualRecipe=meshflow::load_recipe(dualDir.filePath("recipe.json").toStdString());
    require(dualRecipe.backend.volume=="gmsh-dual" &&
            dualRecipe.backend.parameters.contains("boundary_layer") &&
            dualRecipe.backend.parameters.at("boundary_layer")==1.0 &&
            dualRecipe.boundary_layer && dualRecipe.boundary_layer->layers==5 &&
            dualRecipe.boundary_layer->growth_ratio==1.2 &&
            dualRecipe.boundary_layer->first_layer_height &&
            std::abs(*dualRecipe.boundary_layer->first_layer_height-0.1)<1e-12 &&
            dualRecipe.boundary_layer->collision_mode=="strict" &&
            !dualRecipe.boundary_layer->honeycomb && !dualRecipe.boundary_layer->terminate_at_features &&
            !dualRecipe.boundary_layer->polygon_walls,"experimental GUI recipe not persisted");
    QFile dualManifest(dualDir.filePath("manifest.json"));
    require(dualManifest.open(QFile::ReadOnly),"missing experimental manifest");
    const auto dualDoc=QJsonDocument::fromJson(dualManifest.readAll()).object();
    require(dualDoc["status"].toString()=="ok" &&
            dualDoc["stats"]["meshing"]["boundary_layer"].toBool() &&
            dualDoc["stats"]["meshing"]["layer_mode"].toString()=="dualized-polyhedra" &&
            !dualDoc["stats"]["meshing"].toObject().contains("prism_layers") &&
            dualDoc["stats"]["cell_types"].toObject().contains("polyhedron") &&
            !dualDoc["stats"]["cell_types"].toObject().contains("prism") &&
            dualDoc["quality"].toObject().value("layer_mode").toString()=="dualized-polyhedra",
            "experimental GUI manifest not marked as dualized-polyhedra");

    // Gmsh 5 六面体主导混合网格：GUI 禁用填充选择并强制 netgen 配方。
    int hybridIndex=-1, hexIndex=-1;
    for(int i=0;i<provider->count();++i){
      const auto data=provider->itemData(i).toMap();
      if(data["volume"].toString()=="gmsh-hybrid") hybridIndex=i;
      if(data["volume"].toString()=="gmsh-hex") hexIndex=i;
    }
    require(hybridIndex>=0 && hexIndex>=0,"missing gmsh hex/hybrid GUI routes");
    const auto priorHexCases=QDir(folder.path()).entryList({"box_case_*"},QDir::Dirs);
    window.loadGeometryFile(input); waitFor(window);
    for(int row=0;row<local->rowCount();++row) local->item(row,1)->setText({});
    step(Workflow::Surface);
    window.findChild<QDoubleSpinBox*>("globalSize")->setValue(2.0);
    window.findChild<QDoubleSpinBox*>("minSize")->setValue(0.5);
    provider->setCurrentIndex(hybridIndex);
    auto* hybridFill=window.findChild<QComboBox*>("volumeFill");
    require(hybridFill && !hybridFill->isEnabled() && hybridFill->currentIndex()==0,
            "gmsh-hybrid must disable fill selection");
    require(window.findChild<QLabel*>("volumeFillNote")->text().contains("六面体"),
            "gmsh-hybrid fill note missing");
    provider->setCurrentIndex(hexIndex);
    require(!hybridFill->isEnabled() && hybridFill->currentIndex()==0,
            "gmsh-hex must disable fill selection");
    provider->setCurrentIndex(hybridIndex);
    step(Workflow::Describe);
    step(Workflow::Boundaries);
    step(Workflow::Regions);
    step(Workflow::Layers);
    step(Workflow::Volume);
    step(Workflow::Quality);
    const auto afterHexCases=QDir(folder.path()).entryList({"box_case_*"},QDir::Dirs);
    QString hexCase;
    for(const auto& name:afterHexCases) if(!priorHexCases.contains(name)) hexCase=name;
    require(!hexCase.isEmpty(),"missing gmsh-hybrid GUI case");
    const QDir hexDir(folder.filePath(hexCase));
    const auto hexRecipe=meshflow::load_recipe(hexDir.filePath("recipe.json").toStdString());
    require(hexRecipe.backend.volume=="gmsh-hybrid" && hexRecipe.algorithm=="netgen" &&
            !hexRecipe.polyhedral.enabled && hexRecipe.polyhedral.strategy=="none",
            "gmsh-hybrid GUI recipe must use direct netgen mode");
    QFile hexManifest(hexDir.filePath("manifest.json"));
    require(hexManifest.open(QFile::ReadOnly),"missing gmsh-hybrid manifest");
    const auto hexDoc=QJsonDocument::fromJson(hexManifest.readAll()).object();
    require(hexDoc["status"].toString()=="ok" &&
            hexDoc["stats"]["cell_types"].toObject().contains("hex") &&
            hexDoc["stats"]["cell_types"].toObject()["hex"].toInt()>0,
            "gmsh-hybrid GUI output is hex-dominant mixed mesh");
    // 一键完成：按当前尺寸/边界/边界层设置自动走到质量检查并停在导出。
    window.loadGeometryFile(input); waitFor(window);
    for(int row=0;row<local->rowCount();++row) local->item(row,1)->setText({});
    provider->setCurrentIndex(0);
    window.findChild<QComboBox*>("addLayers")->setCurrentIndex(0);
    auto* autoRun=window.findChild<QPushButton*>("autoRun");
    require(autoRun && autoRun->isVisible(),"missing one-click workflow button");
    autoRun->click();
    QElapsedTimer autoTimer; autoTimer.start();
    while(workflow->currentStep()!=Workflow::Export && autoTimer.elapsed()<60000){
      QApplication::processEvents(); QThread::msleep(10);
    }
    require(workflow->currentStep()==Workflow::Export,"one-click workflow did not reach export");
    require(tasks->topLevelItem(Workflow::Quality)->text(2)=="已完成","one-click workflow skipped quality check");
    require(window.findChild<QLabel*>("taskNotice")->text().contains("自动完成"),"missing one-click completion notice");
    // 大面数模型：边界表不得为每行创建常驻 QComboBox（否则万级面导入会冻结数十秒）。
    meshflow::GeometryModel big;
    big.source = "big.stp";
    big.unit_name = "MM";
    big.length_unit = 0.001;
    big.faces.reserve(1001);
    for (int id = 1; id <= 1001; ++id) {
      meshflow::FaceRecord face;
      face.id = id;
      face.name = "face_" + std::to_string(id);
      face.surface_type = "plane";
      face.area = 1.0;
      face.centroid = {0.0, 0.0, 0.0};
      face.bbox = {0.0, 0.0, 0.0, 1.0, 1.0, 1.0};
      big.faces.push_back(std::move(face));
    }
    workflow->imported(big, {});
    require(bounds->rowCount() == 1001, "large model boundary table rows missing");
    require(bounds->cellWidget(0, 1) == nullptr,
            "large model must not create a QComboBox for every boundary row");
    require(bounds->item(0, 1) != nullptr && bounds->item(0, 1)->text() == QString::fromUtf8("壁面"),
            "large model boundary defaults to lightweight wall item");
    std::cout << "guided mesh workflow passed\n";
    return 0;
  } catch (const std::exception& e) {
    std::cerr << e.what() << "\n" << window.findChild<QPlainTextEdit*>("runLog")->toPlainText().toStdString()
              << "\n" << window.findChild<QLabel*>("taskNotice")->text().toStdString() << '\n';
    return 1;
  }
}
