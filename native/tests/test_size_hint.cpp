// Offscreen exercise of the actual controls and emitted recipe. Optional paths enable a local CAD matrix.
#include "Workflow.hpp"
#include "GeometryHints.hpp"
#include "MainWindow.hpp"
#include <QElapsedTimer>
#include <QThread>
#include <QLineEdit>
#include <QTimer>
#include <QDialog>
#include <QComboBox>
#include "meshflow/paths.hpp"
#include "meshflow/meshing.hpp"
#include <QApplication>
#include <QCheckBox>
#include <QDoubleSpinBox>
#include <QLabel>
#include <QPushButton>
#include <QSettings>
#include <QTableWidget>
#include <QTemporaryDir>
#include <QTreeWidget>
#include <QFile>
#include <QDir>
#include <fstream>
#include <iostream>
#include <map>
namespace fs=std::filesystem;
namespace size_hint=meshflow::size_hint;
static void require(bool b,const std::string& reason){if(!b)throw std::runtime_error(reason);}
static bool closed(const meshflow::TessellatedGeometry& t){
  std::map<std::pair<int,int>,int> edges;
  for(const auto& tri:t.triangles) for(int i=0;i<3;++i)++edges[std::minmax(tri.nodes[i],tri.nodes[(i+1)%3])];
  return !edges.empty() && std::all_of(edges.begin(),edges.end(),[](auto& x){return x.second==2;});
}
// Offline deployment step. Only seal a reviewed, content-addressed mapping when
// every solid and every face list agrees with an independent reference recipe.
// Never call this to refresh an existing signature during GUI import.
static void sealHints(const fs::path& recipes, const QString& input, const QString& output) {
  QFile file(input); require(file.open(QIODevice::ReadOnly),"cannot read reference mapping");
  auto catalog=QJsonDocument::fromJson(file.readAll()).object();
  const auto blades=meshflow::load_recipe(recipes/"blades.recipe.json");
  const auto path=meshflow::from_utf8(blades.geometry->path);
  const auto hash=cad_hint::fingerprint(QString::fromStdWString(path.wstring()));
  require(!hash.isEmpty() && catalog.size()==1 && catalog.contains(hash),"unknown source SHA-256");
  const auto assembly=meshflow::load_geometry(path,blades.units);
  auto item=catalog.value(hash).toObject();auto regions=item["regions"].toObject();
  require(item["unit"].toString()==QString::fromStdString(assembly.unit_name),"wrong CAD unit");
  item["layout"]=cad_hint::layout(assembly);
  std::set<int> verified;
  for (const std::string name:{"blades","stator","inlet","outlet"}) {
    auto cfg=meshflow::load_recipe(recipes/((name=="blades"?"":"run/")+name+".recipe.json"));
    const auto& g=*cfg.geometry;
    require(g.path==blades.geometry->path && cfg.units==blades.units && verified.insert(g.solid_id).second,"duplicate or foreign solid");
    const auto id=QString::number(g.solid_id);
    auto reg=regions[id].toObject();QJsonArray ids;
    for (const int face:g.bounded_faces) ids.append(face);
    require(reg["faces"].isArray() && reg["faces"].toArray()==ids,"reference face list mismatch");
    const auto part=meshflow::load_geometry(path,cfg.units,g.solid_id,g.bounded_faces);
    require(part.solids.size()==1 && part.selected_solid==g.solid_id,"selection mismatch");
    reg["layout"]=cad_hint::layout(part);reg["faceCount"]=int(part.faces.size());regions[id]=reg;
    std::cout<<name<<" | solid "<<g.solid_id<<" | CAD faces "<<part.faces.size()<<" | bounded "<<ids.size()<<std::endl;
  }
  item["regions"]=regions;catalog[hash]=item;
  require(cad_hint::decode(assembly,hash,catalog).size()==verified.size(),"catalog incomplete");
  require(cad_hint::decode(assembly,hash,{}).empty() && cad_hint::decode(assembly,QString(64,'0'),catalog).empty(),"unknown catalog or bytes applied");
  auto changed=assembly;std::swap(changed.faces.front(),changed.faces.back());
  require(cad_hint::decode(changed,hash,catalog).empty(),"face order guard");
  changed=assembly;changed.unit_name="CM";
  require(cad_hint::decode(changed,hash,catalog).empty(),"unit guard");
  changed=assembly;changed.solids.pop_back();
  require(cad_hint::decode(changed,hash,catalog).empty(),"solid guard");
  const auto bytes=QJsonDocument(catalog).toJson();
  QFile result(output);
  require(result.open(QIODevice::NewOnly|QIODevice::WriteOnly) && result.write(bytes)==bytes.size() && result.flush(),"cannot write fresh catalog");
  std::cout<<"PASS: mapped assembly, regions, units, content and face-order guards"<<std::endl;
}
int main(int argc,char** argv)try{
  QApplication app(argc,argv);QTemporaryDir tmp;require(tmp.isValid(),"temp");
  QSettings::setPath(QSettings::IniFormat,QSettings::UserScope,tmp.path());
  QCoreApplication::setApplicationName("sizing-matrix");
  const auto args=QCoreApplication::arguments();
  if (args.size()==5 && args.at(1)=="--seal-hints") {
    sealHints(fs::path(args.at(2).toStdWString()),args.at(3),args.at(4));return 0;
  }
  MainWindow shell;require(shell.windowTitle()=="MeshFlow","unexpected edition");
  Workflow w;w.resize(352,620);w.setStyleSheet(shell.styleSheet());w.show();
  auto button=[&](const char* n){auto* b=w.findChild<QPushButton*>(n);require(b,n);return b;};
  auto* hi=w.findChild<QDoubleSpinBox*>("globalSize");auto* lo=w.findChild<QDoubleSpinBox*>("minSize");
  auto* tbl=w.findChild<QTableWidget*>("localSizes");auto* keep=w.findChild<QCheckBox*>("rememberSizing");
  auto* quick=button("quickSurface");auto* standard=button("densityStandard");auto* coarse=button("densityCoarse");auto* fine=button("densityFine");
  auto* run=button("runTask");auto* status=w.findChild<QLabel*>("sizeOrigin");
  QString recipe; QObject::connect(&w,&Workflow::surfaceRequested,&w,[&](const QString& text){recipe=text;});
  const auto demo=fs::path(QCoreApplication::applicationDirPath().toStdWString())/"examples/polyhedra/box.step";
  auto model=meshflow::load_geometry(demo);
  const auto sha=cad_hint::fingerprint(QString::fromStdWString(demo.wstring()));require(sha.size()==64,"missing digest");
  w.imported(model,sha);QApplication::processEvents();
  require(w.currentStep()==Workflow::Local && quick->isVisible() && quick->isEnabled() && standard->isChecked() && !tbl->isVisible(),"default panel");
  const auto original=hi->value();w.picked(0);require(tbl->isVisible() && tbl->currentRow()==0,"pick opens table");
  button("applyFaceHint")->click(); const auto face=tbl->item(0,1)->text();require(!face.isEmpty() && face.toDouble()>=lo->value() && face.toDouble()<hi->value(),"face suggestion");
  coarse->click();require(hi->value()>original && tbl->item(0,1)->text()==face,"override lost");
  fine->click();require(hi->value()<original,"fine");standard->click();
  tbl->item(0,1)->setText("-1");quick->click();require(recipe.isEmpty() && !quick->isEnabled(),"invalid override accepted");
  button("clearFaceSize")->click();require(tbl->item(0,1)->text().isEmpty() && quick->isEnabled(),"clear");
  button("applyFaceHint")->click();run->click();require(w.currentStep()==Workflow::Surface,"advanced");
  hi->setValue(original*1.3);button("resetSizeRange")->click();require(hi->value()==original && tbl->item(0,1)->text()==face,"reset should retain local size");
  hi->setValue(original*1.25);double manual=hi->value();
  button("previousStep")->click();require(quick->isEnabled() && quick->isVisible() && hi->value()==manual && tbl->item(0,1)->text()==face,"back lost edits");
  run->click();run->click();auto p=meshflow::parse_recipe(recipe.toStdString());
  require(p.sizing.global_size==manual && p.sizing.local.size()==1 && p.sizing.local[0].size==face.toDouble(),"manual recipe drift");
  const auto skin=meshflow::generate_surface_mesh(model,p);require(closed(skin),"box skin");w.surfaced(skin);
  Workflow reopened;reopened.imported(model,sha);require(reopened.findChild<QDoubleSpinBox*>("globalSize")->value()==manual,"persist across widgets");
  w.imported(model,sha);require(status->text().contains("沿用") && hi->value()==manual && tbl->item(0,1)->text().toDouble()==face.toDouble(),"remember manual values");
  w.imported(model,QString(64,'f'));require(hi->value()==original,"wrong file scope");
  w.imported(model);require(hi->value()==original && !keep->isEnabled(),"missing hash must disable preferences");
  auto changed=model;std::swap(changed.faces.front(),changed.faces.back());
  w.imported(changed,sha);require(hi->value()==original,"face order scope");
  changed=model;changed.bounded_faces={1};w.imported(changed,sha);require(hi->value()==original,"bounded face scope");
  changed=model; changed.selected_solid=99;w.imported(changed,sha);require(hi->value()==original && tbl->item(0,1)->text().isEmpty(),"solid scope");
  changed=model;changed.unit_name="cm";w.imported(changed,sha);require(hi->value()==original,"unit scope");
  changed=model;changed.faces.front().digest="other";w.imported(changed,sha);require(hi->value()==original,"changed face");
  w.imported(model,sha);coarse->click();quick->click();w.surfaced({});w.imported(model,sha);require(hi->value()==manual,"failed surface replaced history");
  keep->setChecked(false);quick->click();w.surfaced(skin);keep->setChecked(true);w.imported(model,sha);require(hi->value()==original,"forget");
  // Real main window: no size entry, real importer, real button, real background mesher.
  auto waitForShell=[&](int idleLimitMs=60000){
    QElapsedTimer timer;timer.start();
    while(shell.busy() && timer.elapsed()<idleLimitMs) { QApplication::processEvents();QThread::msleep(10); }
    QApplication::processEvents();require(!shell.busy(),"GUI timeout");
  };
  require(shell.loadGeometryFile(QString::fromStdWString(demo.wstring())),"GUI import");waitForShell();
  auto* flow=shell.findChild<Workflow*>();auto* start=shell.findChild<QPushButton*>("quickSurface");
  require(flow && flow->currentStep()==Workflow::Local && start && start->isEnabled(),"GUI setup");
  start->click();waitForShell();require(flow->currentStep()==Workflow::Describe,"GUI quick surface");
  for(int step=Workflow::Boundaries;step<=Workflow::Layers;++step){
    flow->findChild<QPushButton*>("runTask")->click();require(flow->currentStep()==step,"GUI following steps");
  }
  flow->findChild<QComboBox*>("addLayers")->setCurrentIndex(1);
  auto* more=flow->findChild<QPushButton*>("toggleLayerDetails");
  require(more && !more->isChecked(),"initial advanced layers");
  require(flow->findChild<QDoubleSpinBox*>("layerHeight")->value()==0,"height inferred from density");
  flow->findChild<QPushButton*>("runTask")->click();
  require(flow->currentStep()==Workflow::Layers && !more->isChecked(),"unset height allowed or reported as collision");
  flow->findChild<QDoubleSpinBox*>("layerHeight")->setValue(1000.);
  flow->findChild<QPushButton*>("runTask")->click();
  require(more->isChecked() && flow->currentStep()==Workflow::Layers,"collision did not reveal options");
  require(!size_hint::analyze({}).valid(),"empty model");
  auto scaled=model;for(auto& f:scaled.faces){for(auto& x:f.bbox)x*=1000.;f.radius*=1000.;f.area*=1.e6;}
  scaled.solids[0].volume*=1.e9;require(std::abs(size_hint::analyze(scaled).base/size_hint::analyze(model).base-1000)<1e-6,"unit scaling");
  std::cout<<"PASS: main window import to surface, collision disclosure, back, presets, local selection, restore, invalid input, actual recipe, fresh widget, unit/solid/face isolation, failed surface, forget, scaling"<<std::endl;
  if(argc!=4 && argc!=5)return 0;
  const fs::path cases=args.at(1).toStdWString(),fan=args.at(2).toStdWString(),out=args.at(3).toStdWString();
  fs::create_directories(out);
  if (argc==5 && (args.at(4)=="--without-hints" || args.at(4)=="--disable-hints")) {
    // Inspect the actual recipe before sending it to a mesher. This exercises the
    // opt-out path without asking the mesher to process an uncorrected support.
    const bool missing=args.at(4)=="--without-hints";
    QObject::disconnect(flow,&Workflow::surfaceRequested,&shell,nullptr);
    QString actual;
    QObject::connect(flow,&Workflow::surfaceRequested,&shell,[&](const QString& text){actual=text;});
    const auto cfg=meshflow::load_recipe(fan/"blades.recipe.json");const auto& g=*cfg.geometry;
    for (const bool manual:{false,true}) {
      actual.clear();bool seen=false;
      QTimer choose;choose.setInterval(25);
      QObject::connect(&choose,&QTimer::timeout,&shell,[&]{
        auto* dialog=qobject_cast<QDialog*>(QApplication::activeModalWidget());
        if(!dialog)return;
        auto* list=dialog->findChild<QComboBox*>("regionChoices");
        if(!list || list->findData(g.solid_id)<0){dialog->reject();return;}
        list->setCurrentIndex(list->findData(g.solid_id));
        auto* opt=dialog->findChild<QCheckBox*>("useGeometryHints");
        auto* custom=dialog->findChild<QCheckBox*>("customSupports");
        auto* field=dialog->findChild<QLineEdit*>("supportFaces");
        if(!opt || !custom || !field || opt->isVisible()==missing || opt->isChecked()==missing){dialog->reject();return;}
        if (manual) {
          custom->click();QStringList ids;for(const int face:g.bounded_faces)ids<<QString::number(face);
          field->setText(ids.join(", "));
        } else if (!missing) opt->click();
        seen=!opt->isChecked() && field->isVisible()==manual;
        choose.stop();dialog->accept();
      });
      choose.start();require(shell.loadGeometryFile(QString::fromStdString(g.path)),"picker import");waitForShell(180000);choose.stop();
      require(seen && start->isEnabled() && flow->currentStep()==Workflow::Local,"picker state");
      start->click();require(!actual.isEmpty(),"empty recipe");
      auto spec=meshflow::parse_recipe(actual.toStdString());
      require(spec.geometry && spec.geometry->solid_id==g.solid_id &&
              spec.geometry->bounded_faces==(manual?g.bounded_faces:std::vector<int>{}),"hint opt-out or override ignored");
      std::cout<<"PASS: "<<(missing?"missing catalog":"disabled catalog")<<" | manual "<<manual<<" | bounded "<<spec.geometry->bounded_faces.size()<<std::endl;
    }
    return 0;
  }
  std::vector<fs::path> dirs;
  for(auto& item:fs::directory_iterator(cases))if(fs::exists(item.path()/"prism/fluid.step"))dirs.push_back(item.path());
  std::sort(dirs.begin(),dirs.end());require(dirs.size()==13,"case count");
  if(argc==5){
    require(std::string(argv[4])=="--window","test mode");
    // Only supply the same STEP file and the region chosen by the user. The original
    // recipe is read for expectations and is never passed to the production UI.
    QString actual;
    QObject::connect(flow,&Workflow::surfaceRequested,&shell,[&](const QString& text){actual=text;});
    std::ofstream report(out/"window.csv");
    report<<"model,solid,auto_supports,global,min,passed,import_ms,surface_ms\n";
    int pass=0;
    auto openAndRun=[&](const std::string& name,const fs::path& path,int solid,const std::vector<int>& expected){
      actual.clear();bool selected=false,manual=false;
      QTimer choose;choose.setInterval(25);
      QObject::connect(&choose,&QTimer::timeout,&shell,[&]{
        auto* dialog=qobject_cast<QDialog*>(QApplication::activeModalWidget());
        if(!dialog)return;
        if(dialog->objectName()!="regionPicker"){dialog->reject();return;}
        auto* list=dialog->findChild<QComboBox*>("regionChoices");
        if(!list || list->findData(solid)<0){dialog->reject();return;}
        list->setCurrentIndex(list->findData(solid));
        auto* custom=dialog->findChild<QCheckBox*>("customSupports");
        manual=custom->isChecked() || dialog->findChild<QLineEdit*>("supportFaces")->isVisible();
        auto* opt=dialog->findChild<QCheckBox*>("useGeometryHints");
        if(!opt || opt->isChecked()!=!expected.empty() || opt->isVisible()!=!expected.empty()){dialog->reject();return;}
        selected=true;choose.stop();
        if(name=="8025-blades")dialog->grab().save(QString::fromStdWString((out/"region.png").wstring()));
        dialog->accept();
      });
      // A region pick performs two full CAD loads, then tessellation, before the
      // mesher is invoked. Time it separately from actual surface generation.
      QElapsedTimer elapsed;elapsed.start();choose.start();
      require(shell.loadGeometryFile(QString::fromStdWString(path.wstring())),"import: "+name);
      waitForShell(solid?180000:60000);choose.stop();const auto importMs=elapsed.elapsed();
      require(selected==(solid!=0) && !manual && flow->currentStep()==Workflow::Local && start->isEnabled(),"import UI: "+name);
      require(flow->findChild<QPushButton*>("densityStandard")->isChecked(),"not standard: "+name);
      elapsed.restart();start->click();waitForShell();const auto surfaceMs=elapsed.elapsed();
      require(!actual.isEmpty(),"no actual recipe");
      auto spec=meshflow::parse_recipe(actual.toStdString());
      std::ofstream(out/(name+".surface.recipe.json"))<<actual.toStdString();
      require(spec.geometry && spec.geometry->solid_id==solid && spec.geometry->bounded_faces==expected && spec.sizing.local.empty(),"auto supports: "+name);
      if(flow->currentStep()==Workflow::Describe)flow->findChild<QPushButton*>("runTask")->click();
      const bool ok=flow->currentStep()==Workflow::Boundaries; // real closed-edge check in Describe
      pass+=ok;
      report<<name<<','<<solid<<','<<expected.size()<<','<<spec.sizing.global_size.value()<<','<<spec.sizing.min_size.value()<<','<<ok<<','<<importMs<<','<<surfaceMs<<std::endl;
      std::cout<<name<<" | solid "<<solid<<" | auto supports "<<expected.size()<<" | global "<<spec.sizing.global_size.value()<<" | min "<<spec.sizing.min_size.value()<<" | closed "<<ok<<std::endl;
      if(!ok)std::cerr<<flow->findChild<QLabel*>("taskNotice")->text().toStdString()<<std::endl;
    };
    for(const std::string name:{"blades","stator","inlet","outlet"}){
      const auto cfg=meshflow::load_recipe(fan/((name=="blades"?"":"run/")+name+".recipe.json"));
      const auto& spec=*cfg.geometry;
      openAndRun("8025-"+name,meshflow::from_utf8(spec.path),spec.solid_id,spec.bounded_faces);
    }
    for(const auto& entry:dirs)openAndRun(entry.filename().string(),entry/"prism/fluid.step",0,{});
    std::cout<<"MAIN WINDOW closed surfaces "<<pass<<"/17"<<std::endl;
    require(pass==17,"window matrix");return 0;
  }
  std::ofstream stream(out/"profiles.csv");
  stream<<"model,solid,x,y,z,unit,legacy_max,coarse,standard,fine,min_standard,faces,triangles,closed,guard\n";
  auto snapshot=[&](const std::string& id){
    QApplication::processEvents();
    require(w.grab().save(QString::fromStdWString((out/(id+".png")).wstring())),"screenshot");
    auto* panel=w.findChild<QLabel*>("taskTitle")->parentWidget();
    require(panel->grab().save(QString::fromStdWString((out/(id+"-panel.png")).wstring())),"panel");
  };
  int passed=0,tested=0;
  auto evaluate=[&](std::string id,meshflow::GeometryModel m){
    ++tested;w.imported(m);QApplication::processEvents();const auto plan=size_hint::analyze(m);
    require(plan.valid() && plan.volumeBased && standard->isChecked(),"bad auto mode: "+id);
    const auto base=hi->value(),floor=lo->value();double coarseValue=0,fineValue=0;
    coarse->click();coarseValue=hi->value();fine->click();fineValue=hi->value();standard->click();
    require(coarseValue>base && base>fineValue && floor<=base && floor>0 && hi->value()==base,"range: "+id);
    if(id=="8025-blades" || id=="10-stefan"){snapshot(id);w.picked(id=="8025-blades"?27:0);snapshot(id+"-local");button("toggleFaceSizes")->click();}
    recipe.clear();quick->click();require(!recipe.isEmpty() && w.currentStep()==Workflow::Surface,"quick did not produce recipe");
    const auto cfg=meshflow::parse_recipe(recipe.toStdString());require(cfg.sizing.global_size==base && cfg.sizing.min_size==floor && cfg.sizing.local.empty() && cfg.geometry->solid_id==m.selected_solid && cfg.geometry->bounded_faces==m.bounded_faces,"preview and recipe differ");
    if(id=="8025-blades")snapshot(id+"-advanced");
    const auto& a=plan.span;stream<<id<<','<<m.selected_solid<<','<<a[0]<<','<<a[1]<<','<<a[2]<<','<<m.unit_name<<','<<std::hypot(a[0],a[1],a[2])/12<<','<<coarseValue<<','<<base<<','<<fineValue<<','<<floor<<','<<m.faces.size()<<',';
    std::size_t n=0;bool ok=false;
    try {auto surf=meshflow::generate_surface_mesh(m,cfg);n=surf.triangles.size();ok=closed(surf);w.surfaced(surf);}
    catch(const std::exception& e){std::cerr<<id<<" error: "<<e.what()<<std::endl;}
    stream<<n<<','<<ok<<','<<plan.limited<<std::endl;passed+=ok;
    std::cout<<id<<" | suggested "<<base<<" / "<<floor<<" | triangles "<<n<<" | closed "<<ok<<std::endl;
  };
  for(const auto& entry:dirs)evaluate(entry.filename().string(),meshflow::load_geometry(entry/"prism/fluid.step"));
  for(const std::string name:{"blades","stator","inlet","outlet"}){
    const auto cfg=meshflow::load_recipe(fan/((name=="blades"?"":"run/")+name+".recipe.json"));
    const auto& spec=*cfg.geometry;
    evaluate("8025-"+name,meshflow::load_geometry(meshflow::from_utf8(spec.path),cfg.units,spec.solid_id,spec.bounded_faces));
  }
  std::cout<<"closed surfaces "<<passed<<"/"<<tested<<std::endl;require(passed==17,"open surfaces");
  return 0;
}catch(const std::exception& e){std::cerr<<"FAIL: "<<e.what()<<std::endl;return 1;}
