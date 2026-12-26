#include "MainWindow.hpp"
#include "Viewport.hpp"
#include "Workflow.hpp"
#include "meshflow/checks.hpp"
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepTools.hxx>
#include <QAction>
#include <QApplication>
#include <QCheckBox>
#include <QClipboard>
#include <QComboBox>
#include <QDir>
#include <QDoubleSpinBox>
#include <QElapsedTimer>
#include <QFileDialog>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QLabel>
#include <QListWidget>
#include <QLineEdit>
#include "meshflow/polymesh.hpp"
#include <QPushButton>
#include <QSettings>
#include <QStyleOptionSlider>
#include <QMouseEvent>
#include <QSignalBlocker>
#include <QDesktopServices>
#include <QMessageBox>
#include <QScrollArea>
#include <QScrollBar>
#include <QTabWidget>
#include <QUrl>
#include <QSpinBox>
#include <QSplitter>
#include <QStatusBar>
#include <QTableWidget>
#include <QTemporaryDir>
#include <QThread>
#include <QTimer>
#include <QToolButton>
#include <QTreeWidget>
#include <QWheelEvent>
#include <iostream>

class FolderProbe : public QObject {
  Q_OBJECT
 public:
  QUrl url;
 public slots:
  void opened(const QUrl& value) { url=value; }
};

namespace {
void require(bool ok, const char* reason) {
  if (!ok) throw std::runtime_error(reason);
}
void waitFor(MainWindow& window) {
  QElapsedTimer clock; clock.start();
  do {
    QApplication::processEvents();
    QThread::msleep(10);
  } while (window.busy() && clock.elapsed()<150000);
  require(!window.busy(),"timeout");
  QApplication::processEvents();
}
// Drive the two actual scroll surfaces, including the slider hit test. Do not
// mistake setValue() on a disabled scroll bar for a real scroll.
void wheelDown(QWidget* viewport) {
  const QPoint pt(15,12);
  for (int tick=0; tick<3; ++tick) {
    QWheelEvent event(pt,viewport->mapToGlobal(pt),{},QPoint(0,-120),Qt::NoButton,Qt::NoModifier,Qt::NoScrollPhase,false);
    QApplication::sendEvent(viewport,&event);
  }
  QApplication::processEvents();
}
void mouse(QWidget* target,QEvent::Type kind,const QPoint& pt) {
  QMouseEvent event(kind,pt,target->mapToGlobal(pt),kind==QEvent::MouseMove?Qt::NoButton:Qt::LeftButton,
                    kind==QEvent::MouseButtonRelease?Qt::NoButton:Qt::LeftButton,Qt::NoModifier);
  QApplication::sendEvent(target,&event);
}
void dragThumb(QScrollBar* bar,int destination) {
  bar->setValue(0); QApplication::processEvents();
  QStyleOptionSlider opt; opt.initFrom(bar); opt.orientation=Qt::Vertical;
  opt.minimum=bar->minimum(); opt.maximum=bar->maximum(); opt.pageStep=bar->pageStep();
  opt.singleStep=bar->singleStep(); opt.sliderPosition=opt.sliderValue=bar->value();
  auto part=[&](QStyle::SubControl key) {return bar->style()->subControlRect(QStyle::CC_ScrollBar,&opt,key,bar);};
  const auto thumb=part(QStyle::SC_ScrollBarSlider);
  const int span=part(QStyle::SC_ScrollBarGroove).height()-thumb.height();
  const QPoint start=thumb.center();
  const QPoint end=start+QPoint(0,QStyle::sliderPositionFromValue(opt.minimum,opt.maximum,destination,span));
  mouse(bar,QEvent::MouseButtonPress,start); mouse(bar,QEvent::MouseMove,end); mouse(bar,QEvent::MouseButtonRelease,end);
  QApplication::processEvents();
}
// For the optional external STEP probe, drive Qt's non-native save dialog in this test only.
void chooseExport(const QString& path) {
  QTimer::singleShot(100,qApp,[path]{
    auto* dialog=qobject_cast<QFileDialog*>(QApplication::activeModalWidget());
    if (!dialog) return;
    if (path.isEmpty()) { dialog->reject(); return; }
    dialog->setDirectory(QFileInfo(path).absolutePath());
    if (auto* edit=dialog->findChild<QLineEdit*>("fileNameEdit")) edit->setText(QFileInfo(path).fileName());
    else dialog->selectFile(path);
    static_cast<QDialog*>(dialog)->accept();
  });
}
}

int main(int argc,char** argv) {
  QApplication::setAttribute(Qt::AA_DontUseNativeDialogs);
  QApplication app(argc,argv);
  QTemporaryDir tmp;
  QSettings::setPath(QSettings::IniFormat,QSettings::UserScope,tmp.path());
  try {
    require(tmp.isValid(),"temporary folder");
    // Optional full-size probe: STEP, new result directory, [valid and failed polyMesh].
    const bool external=app.arguments().size()==5;
    const bool stepProbe=external || app.arguments().size()==3;
    QDir dir(stepProbe ? app.arguments().at(2) : tmp.path());
    const auto input=dir.filePath(stepProbe ? QString("B02 选择测试.step") : QString("ux.brep"));
    if (stepProbe) {
      require(!dir.exists() && dir.mkpath(".") && QFile::copy(app.arguments().at(1),input),"new probe directory required");
    } else BRepTools::Write(BRepPrimAPI_MakeBox(30,30,30).Shape(),input.toStdString().c_str());
    MainWindow win;
    win.resize(stepProbe ? QSize(1502,823) : QSize(1366,768)); win.show();
    auto* w=win.findChild<Workflow*>(); auto* view=win.findChild<Viewport*>();
    auto* table=w->findChild<QTableWidget*>("localSizes");
    auto* engine=w->findChild<QComboBox*>("meshBackend");
    auto* notice=w->findChild<QLabel*>("taskNotice");
    auto button=[&](const char* name) {auto* b=win.findChild<QPushButton*>(name); require(b!=nullptr,name); return b;};
    auto length=[&](const char* name) {auto* b=w->findChild<QDoubleSpinBox*>(name);require(b!=nullptr,name);return b;};
    auto advance=[&](int expected) {
      button("runTask")->click();waitFor(win);
      if (w->currentStep()!=expected) {
        std::cerr<<"expected "<<expected<<" got "<<w->currentStep()<<" "<<notice->text().toStdString()<<"\n";
        throw std::runtime_error("unexpected workflow state");
      }
    };
    auto grab=[&](const QString& id) {
      if (stepProbe) {QApplication::processEvents();require(w->grab().save(dir.filePath(id+".png")),"panel capture");}
    };
    auto* receipt=win.findChild<QLabel*>("exportReceipt");
    auto* tabs=win.findChild<QTabWidget*>("navigator");
    require(tabs && receipt,"export UI missing");
    auto trigger=[&](const QString& caption) {
      for (auto* action:win.findChildren<QAction*>()) if (action->text()==caption && action->isEnabled()) {
        action->trigger(); waitFor(win); return;
      }
      throw std::runtime_error("missing toolbar export");
    };
    auto capture=[&](const QString& id) {
      if (stepProbe) require(win.grab().save(dir.filePath(id+".png")),"window capture");
    };
    auto scroll=[&]() -> QScrollArea* {
      for (auto* area:w->findChildren<QScrollArea*>()) if (area->isVisible()) return area;
      throw std::runtime_error("no active scroll area");
    };
    auto down=[&] {
      auto* vp=scroll()->viewport(); const auto pos=vp->rect().center();
      for (int i=0;i<3;++i) {
        QWheelEvent e(pos,vp->mapToGlobal(pos),{},QPoint(0,-120),Qt::NoButton,Qt::NoModifier,Qt::NoScrollPhase,false);
        QApplication::sendEvent(vp,&e);
      }
      waitFor(win);
    };
    win.findChild<QSpinBox*>("parallelThreads")->setValue(1);
    require(win.loadGeometryFile(input),"import");waitFor(win);
    require(w->currentStep()==Workflow::Local && table->rowCount()>=4,"missing faces");
    w->findChild<QCheckBox*>("rememberSizing")->setChecked(false);
    auto* hi=length("localGlobalSize");auto* lo=length("localMinSize");
    require(hi->isVisible() && lo->isVisible(),"editable local range");
    hi->setValue(4.5);lo->setValue(.72);
    auto* apply=button("applyFaceHint");auto* follow=button("clearFaceSize");
    auto* clear=win.findChild<QAction*>("clearSelectionAction");
    QList<QToolButton*> links;
    for (auto* b:win.findChildren<QToolButton*>()) if (clear && b->defaultAction()==clear) links.push_back(b);
    require(links.size()==2,"expected both clear controls");
    auto noTarget=[&]{
      require(!apply->isEnabled() && !follow->isEnabled() && table->selectionModel()->selectedRows().empty() &&
              w->findChild<QLabel*>("localSelectionCount")->text().contains("已选 0 面"),"stale selection after clear");
      apply->click();follow->click();
    };
    for (auto* clearButton:links) {
      view->entityPicked(3,4);require(apply->isEnabled(),"single face was not selected");
      clearButton->click();noTarget();require(table->item(3,1)->text().isEmpty(),"implicit wall_4");
      view->selectionChanged({0,3});require(table->selectionModel()->selectedRows().size()==2,"two faces");
      apply->click();const auto a=table->item(0,1)->text(), b=table->item(3,1)->text();
      require(!a.isEmpty() && !b.isEmpty(),"batch recommendation");
      clearButton->click();noTarget();require(table->item(0,1)->text()==a && table->item(3,1)->text()==b,"lost existing sizes");
      view->entityPicked(0,1);follow->click();require(table->item(0,1)->text().isEmpty() && table->item(3,1)->text()==b,"wrong edit target");
      table->selectAll();require(view->selectedGroups().size()==size_t(table->rowCount()),"table selection to viewport");
      follow->click();table->clearSelection();noTarget();
    }
    view->entityPicked(3,4);view->nothingPicked();noTarget();
    std::cout<<"UX01: both buttons, multi-select, clear without mutation, explicit retarget, empty pick OK\n"<<std::flush;
    grab("02-clear");advance(Workflow::Surface);
    require(length("globalSize")->value()==4.5 && length("minSize")->value()==.72,"range sync");
    button("previousStep")->click();require(hi->value()==4.5 && lo->value()==.72,"range back");advance(Workflow::Surface);
    require(engine->currentIndex()==0,"unexpected default");
    for (auto* target:std::vector<QWidget*>{nullptr,engine,length("minSize"),length("globalSize")}) {
      if (target) target->setFocus(); else engine->clearFocus();
      if (target==engine) {engine->showPopup();engine->hidePopup();engine->setFocus();}
      QApplication::processEvents();
      for (int ticks:{-120,120}) {
        const QPoint pos=engine->rect().center();
        QWheelEvent e(pos,engine->mapToGlobal(pos),{},QPoint(0,ticks),Qt::NoButton,Qt::NoModifier,Qt::NoScrollPhase,false);
        QApplication::sendEvent(engine,&e);
        require(engine->currentIndex()==0,"wheel edited backend");
      }
    }
    int delaunay=-1;
    for (int i=0;i<engine->count();++i) if (engine->itemData(i).toMap().value("volume").toString()=="gmsh-delaunay") {delaunay=i;break;}
    require(delaunay>0,"missing Delaunay route");
    QList<QJsonObject> surfaces;
    QObject::connect(w,&Workflow::surfaceRequested,&win,[&](const QString& text){
      surfaces.append(QJsonDocument::fromJson(text.toUtf8()).object());
      if (stepProbe) {QFile f(dir.filePath(QString("surface-%1.json").arg(surfaces.size())));require(f.open(QFile::WriteOnly|QFile::NewOnly),"recipe trace");f.write(text.toUtf8());}
    });
    int submissions=0;
    QObject::connect(w,&Workflow::volumeRequested,&win,[&]{++submissions;});
    advance(Workflow::Describe);
    require(!surfaces.back().contains("backend") && surfaces.back()["sizing"].toObject()["local"].toArray().empty(),"wheel/selection in actual recipe");
    w->goTo(Workflow::Surface);button("revertTask")->click();
    engine->setCurrentIndex(delaunay);
    auto toLayers=[&] {
      waitFor(win); down();
      advance(Workflow::Describe);
      require(scroll()->verticalScrollBar()->value()==0,"03 offset leaked to 04");
      down(); grab("04-down");
      const int end=scroll()->verticalScrollBar()->value();
      if (stepProbe) require(end==0,"short form has another page's range");
      advance(Workflow::Boundaries);
      auto* table=w->findChild<QTableWidget*>("boundaryTypes");
      auto* vp=scroll()->viewport();
      require(scroll()->verticalScrollBar()->value()==0 && table->rowCount()>=4 &&
              vp->rect().contains(table->viewport()->mapTo(vp,QPoint(8,8))),"05 first row out of view");
      if (stepProbe) require(table->rowCount()==4 && vp->rect().contains(table->viewport()->mapTo(vp,
          table->visualItemRect(table->item(3,0)).center())),"05 fourth face out of view");
      std::cout<<"UX07: after 3 ticks 04="<<end<<", 05="<<scroll()->verticalScrollBar()->value()<<", rows="<<table->rowCount()<<std::endl;
      grab("05-rows"); advance(Workflow::Regions);advance(Workflow::Layers);
    };
    toLayers();
    require(surfaces.back()["backend"].toObject()["volume"].toString()=="gmsh-delaunay","explicit choice ignored");
    auto* enabled=w->findChild<QComboBox*>("addLayers");enabled->setCurrentIndex(1);
    auto* walls=w->findChild<QListWidget*>("layerWalls");
    auto checked=[&]{int n=0;for(int i=0;i<walls->count();++i) n+=walls->item(i)->checkState()==Qt::Checked;return n;};
    if (stepProbe) require(checked()==2,"annulus walls");
    const int before=checked();clear->trigger();require(checked()==before,"clear removed growth walls");
    auto* height=length("layerHeight");
    waitFor(win);
    auto* splitter=w->findChild<QSplitter*>();const auto sizes=splitter->sizes();
    splitter->setSizes({510,180}); waitFor(win);
    scroll()->verticalScrollBar()->setValue(0);
    height->setValue(0);advance(Workflow::Layers);
    auto* vp=scroll()->viewport();
    require(notice->isVisible() && notice->text().contains("首层") &&
            vp->rect().contains(QRect(height->mapTo(vp,QPoint()),height->size())),"07 validation field clipped");
    waitFor(win); grab("07-height");
    // Viewport geometry alone can still pass if a growing notice covers the lower rows.
    const QRect row(height->mapTo(w,QPoint()),height->size());
    const int noticeY=notice->mapTo(w,QPoint()).y();
    std::cout<<"UX07: field ["<<row.top()<<","<<row.bottom()<<"], notice at "<<noticeY
             <<", viewport height "<<vp->height()<<", offset "<<scroll()->verticalScrollBar()->value()<<std::endl;
    const auto* hit=w->childAt(row.center());
    require(row.bottom()<noticeY && hit && (hit==height || height->isAncestorOf(hit)),"07 field covered by notice");
    const int offset=scroll()->verticalScrollBar()->value();
    require(offset>0,"07 did not exercise scroll-to-field");
    height->setValue(.23); waitFor(win);
    require(scroll()->verticalScrollBar()->value()==offset,"edit scrolled the current form");
    splitter->setSizes(sizes);waitFor(win);
    advance(Workflow::Layers);
    auto* fix=button("editLayerBackend");
    require(fix->isVisible() && notice->text().contains("不支持") && notice->toolTip().contains("dedicated swept") &&
            submissions==0 && engine->currentIndex()==delaunay,"incompatible request passed or silently changed");
    grab("07-block");fix->click();
    require(w->currentStep()==Workflow::Surface && engine->isEnabled() && engine->currentIndex()==delaunay,"recovery navigation");
    engine->setCurrentIndex(0);toLayers();
    require(checked()==before && enabled->currentIndex()==1 && length("layerHeight")->value()==.23 &&
            length("globalSize")->value()==4.5 && length("minSize")->value()==.72,"recovery lost parameters");
    // The offscreen style can fit four rows where Windows shows three. Exercise an
    // overflowing list without changing the application style, wall data or recipe.
    if (stepProbe && walls->verticalScrollBar()->maximum()==0) {
      const QSignalBlocker guard(walls);
      for (int i=0; i<walls->count(); ++i) walls->item(i)->setSizeHint(QSize(120,28));
      walls->doItemsLayout();
    }
    auto states=[&] {
      QList<Qt::CheckState> mask;
      for (int i=0;i<walls->count();++i) mask << walls->item(i)->checkState();
      return mask;
    };
    const auto original=states();
    int reverts=0;
    QObject::connect(w,&Workflow::revertRequested,&win,[&]{++reverts;});
    down();advance(Workflow::Volume);down();
    button("previousStep")->click();waitFor(win);
    require(w->currentStep()==Workflow::Layers && scroll()->verticalScrollBar()->value()==0,"return to 07 scrolled away");
    auto* growth=length("growthRate");
    auto* count=w->findChild<QSpinBox*>("layerCount");
    if (stepProbe) {
      auto* bar=walls->verticalScrollBar();
      require(bar->maximum()>0 && original.size()==4 && original[3]==Qt::Checked,"expected hidden checked face_4");
      bar->setValue(0);wheelDown(walls->viewport());
      const int byWheel=bar->value();
      dragThumb(bar,bar->maximum());
      const auto row=walls->visualItemRect(walls->item(3));
      std::cout<<"UX10: walls enabled="<<bar->isEnabled()<<" wheel="<<byWheel<<" drag="<<bar->value()<<" max="<<bar->maximum()<<std::endl;
      grab("07-review-walls");
      require(byWheel>0 && bar->value()>0 && walls->viewport()->rect().contains(row.center()),"cannot scroll to face_4");
      const QPoint check(9,row.center().y());
      mouse(walls->viewport(),QEvent::MouseButtonPress,check); mouse(walls->viewport(),QEvent::MouseButtonRelease,check);
      QKeyEvent space(QEvent::KeyPress,Qt::Key_Space,Qt::NoModifier);
      QApplication::sendEvent(walls,&space);
      require(states()==original,"review toggled a wall");
      require(!(walls->item(3)->flags() & Qt::ItemIsUserCheckable),"review allowed checkbox edits");
      const auto normal=splitter->sizes();splitter->setSizes({510,180});waitFor(win);
      auto* page=scroll();auto* outer=page->verticalScrollBar();auto* vp=page->viewport();
      outer->setValue(0);wheelDown(vp);const int wheel=outer->value();
      const int destination=height->mapTo(page->widget(),QPoint()).y()-10;
      dragThumb(outer,destination);waitFor(win);
      std::cout<<"UX10: form enabled="<<outer->isEnabled()<<" wheel="<<wheel<<" drag="<<outer->value()<<" max="<<outer->maximum()<<" viewport="<<vp->height()<<std::endl;
      grab("07-review-short");
      auto visible=[&](QWidget* field){return vp->rect().contains(QRect(field->mapTo(vp,QPoint()),field->size())) &&
        field->mapTo(w,QPoint(0,field->height())).y()<=notice->mapTo(w,QPoint()).y();};
      require(wheel>0 && outer->value()>0 && visible(height) && visible(growth),"short review hides inputs");
      splitter->setSizes(normal);waitFor(win);
    }
    require(!height->isEnabled() && !count->isEnabled() && !growth->isEnabled() && !enabled->isEnabled() &&
            !w->findChild<QComboBox*>("growOn")->isEnabled() && !button("autoRun")->isEnabled(),"review editor or submit unlocked");
    advance(Workflow::Volume);
    require(states()==original && reverts==0 && submissions==0 && count->value()==5 && height->value()==.23 &&
            growth->value()==1.2,"review altered downstream state or layer settings");
    button("previousStep")->click();waitFor(win);
    button("revertTask")->click();waitFor(win);grab("07-back");
    require(reverts==1 && states()==original && growth->isEnabled() && count->isEnabled() &&
            (walls->item(0)->flags() & Qt::ItemIsUserCheckable) && (walls->item(0)->flags() & Qt::ItemIsEnabled),"editing did not unlock");
    if (stepProbe) {
      walls->scrollToBottom();waitFor(win);
      const QPoint check(9,walls->visualItemRect(walls->item(3)).center().y());
      auto toggle=[&]{mouse(walls->viewport(),QEvent::MouseButtonPress,check);mouse(walls->viewport(),QEvent::MouseButtonRelease,check);};
      toggle(); require(states()!=original,"edit checkbox unresponsive"); toggle();require(states()==original,"restore edited wall");
    }
    std::cout<<"UX10: review preserved mask, counts, height, growth and pending 08; explicit edit restored controls\n";
    require(height->value()==.23 && enabled->isEnabled() && scroll()->verticalScrollBar()->value()==0,"07 edit state");
    advance(Workflow::Volume);
    std::cout<<"UX07: height visible on validation, edit stable, back and edit start at top OK\n";
    std::cout<<"UX02/04/06: 8 wheel events, auto -> explicit Delaunay -> blocked before submit -> explicit auto, retained sizes and layers OK\n"<<std::flush;
    QString valid;
    require(dir.mkdir("direct"),"export directory");
    if (stepProbe) {
      advance(Workflow::Quality);require(submissions==1,"more than one volume request");
      advance(Workflow::Export);
      auto* summary=w->findChild<QLabel*>("qualitySummary");
      require(summary->isVisible() && summary->text().contains("最小权重") && summary->text().contains("最大非正交"),"summary missing");
      require(!button("locateViolations")->isEnabled() && button("locateViolations")->text()=="无超限","false violations");
      button("locateWorstFaces")->click();
      auto* quality=win.findChild<QTreeWidget*>("qualityTree");
      require(quality->currentItem() && quality->currentItem()->text(0)=="non_orthogonality","wrong worst metric");
      grab("10-check");std::cout<<summary->text().toStdString()<<"\n"<<std::flush;
      chooseExport({});advance(Workflow::Export);
      require(receipt->text().isEmpty(),"cancel generated receipt");
      const auto file=dir.absoluteFilePath("中文 空格网格.cgns");
      chooseExport(file);advance(Workflow::Export);button("copyExportPath")->click();
      require(QFileInfo(file).size()>0 && receipt->text().contains("CGNS") && receipt->isVisible() &&
              QApplication::clipboard()->text()==QDir::toNativeSeparators(file),"real export receipt");
      capture("10-cgns");
      const auto vfile=dir.absoluteFilePath("验证 输出文件.vtk");
      w->findChild<QComboBox*>("exportFormat")->setCurrentIndex(1);
      chooseExport(vfile);advance(Workflow::Export);button("copyExportPath")->click();
      require(QFileInfo(vfile).size()>0 && receipt->text().contains("VTK") &&
              QApplication::clipboard()->text()==QDir::toNativeSeparators(vfile),"VTK receipt");
      capture("10-vtk");
      const auto cases=dir.entryList({"*_case_*"},QDir::Dirs);
      require(cases.size()==1 && win.loadMeshDirectory(dir.filePath(cases.front()+"/constant/polyMesh")),"reopen original directory");
      require(receipt->text().isEmpty(),"stale receipt");
      valid=external ? app.arguments().at(3) : dir.filePath(cases.front()+"/constant/polyMesh");
      if (external) require(win.loadMeshDirectory(valid),"external positive input");
      require(tabs->currentIndex()==1 && w->currentStep()==Workflow::Quality,"unexpected initial tab");
      FolderProbe folders;
      for (int tab:{1,0}) {
        tabs->setCurrentIndex(tab);
        const auto out=dir.absoluteFilePath(tab ? "direct/大纲 直导.vtk" : "direct/检查页 直导.cgns");
        chooseExport(out);trigger(tab ? "导出 VTK" : "导出 CGNS");
        button("copyExportPath")->click();
        QDesktopServices::setUrlHandler("file",&folders,"opened");
        button("openExportFolder")->click();
        QDesktopServices::unsetUrlHandler("file");
        require(tabs->currentIndex()==tab && w->currentStep()==Workflow::Quality && QFileInfo(out).size()>0 &&
                receipt->isVisible() && receipt->text().contains(QDir::toNativeSeparators(out)) &&
                receipt->text().contains("未质检") && QApplication::clipboard()->text()==QDir::toNativeSeparators(out) &&
                folders.url==QUrl::fromLocalFile(QFileInfo(out).absolutePath()),"direct receipt / folder / workflow changed");
        capture(tab ? "outline-vtk" : "09-cgns");
        tabs->setCurrentIndex(0);waitFor(win);
        require(receipt->isVisible(),"receipt lost on tab switch");
        if (tab) {
          chooseExport({});trigger("导出 VTK");
          require(receipt->text().isEmpty() && !receipt->isVisible() &&
                  win.statusBar()->currentMessage().contains("取消"),"cancel reused a prior receipt");
        }
      }
      const auto unverified=receipt->text();
      trigger("质量检查");button("copyExportPath")->click();
      capture("09-history-pass");
      std::cout<<"UX09: subsequent pass / "<<receipt->text().section('\n',0,0).toStdString()<<std::endl;
      require(w->currentStep()==Workflow::Export && summary->text().contains("硬阈值通过") &&
              receipt->isVisible() && receipt->text()==unverified && unverified.contains("导出时未质检") &&
              !unverified.contains("当前网格未质检") && QApplication::clipboard()->text()==QDir::toNativeSeparators(dir.absoluteFilePath("direct/检查页 直导.cgns")),
              "historical direct export was relabelled by later check");
      std::cout<<"UX05: native outline VTK and 09 CGNS, cancel after success, folder URL and path OK\n";
      std::cout<<"UX03/05: real summary, worst faces, cancelled save, Chinese CGNS and VTK exports and native reopen OK\n";
    }
    // One real shared face with a small but strictly positive dual support.
    const auto pair=meshflow::from_cells({{0,0,0},{1,0,0},{0,1,0},{1./3,1./3,1},{1./3,1./3,-.03}},
                                        {{"tet",{0,1,2,3},{}},{"tet",{0,2,1,4},{}}});
    const auto broken=dir.filePath("low-weight/polyMesh");
    meshflow::write_polymesh(pair,std::filesystem::path(broken.toStdWString()));
    require(win.loadMeshDirectory(external ? app.arguments().at(4) : broken),"low-weight directory");
    require(!receipt->isVisible() && receipt->text().isEmpty(),"receipt carried over to a different mesh");
    const auto beforeFailure=dir.absoluteFilePath("direct/诊断-质检前.vtk");
    chooseExport(beforeFailure);trigger("导出 VTK");
    require(receipt->isVisible() && receipt->text().contains("未质检"),"unchecked receipt missing");
    trigger("质量检查");require(w->currentStep()==Workflow::Quality,"low weight passed");
    std::cout<<"UX09: subsequent failure / "<<receipt->text().section('\n',0,0).toStdString()<<std::endl;
    capture("09-history-fail");
    require(receipt->isVisible() && receipt->text().contains("导出时未质检") && receipt->text().contains("后续质检未通过") &&
            receipt->text().contains(QDir::toNativeSeparators(beforeFailure)),"failed check lost export history");
    const auto history=receipt->text();trigger("质量检查");button("copyExportPath")->click();
    require(receipt->text()==history && QApplication::clipboard()->text()==QDir::toNativeSeparators(beforeFailure),
            "repeated failure duplicated notice or lost the path");
    auto* faults=button("locateViolations");
    require(faults->isEnabled(),"missing actual failed face");
    faults->click();
    const auto* flagged=win.findChild<QTreeWidget*>("qualityTree")->currentItem();
    require(flagged && flagged->text(0).contains("face_weight") && view->hasHighlights() &&
            flagged->data(0,Qt::UserRole+2).toList()==QVariantList{0},"wrong violation sample");
    grab("09-failure");clear->trigger();require(!view->hasHighlights(),"stale highlight");
    std::cout<<"UX03: actual face_weight violation -> face #0 highlighted, cleared OK\n";
    w->goTo(Workflow::Export);
    require(!button("runTask")->isEnabled(),"unapproved workflow export enabled");
    w->goTo(Workflow::Quality);
    // Both entry points must use the same guard, even if an export signal is emitted directly.
    auto risk=[&](bool vtk,bool workflow,bool proceed,bool multi=false) {
      bool seen=false, unsafe=false;
      QTimer modal; modal.setInterval(50);
      QObject::connect(&modal,&QTimer::timeout,&win,[&]{
        auto* dialog=qobject_cast<QDialog*>(QApplication::activeModalWidget());
        if (!dialog) return;
        auto* box=qobject_cast<QMessageBox*>(dialog);
        if (!box || seen) {unsafe=true;dialog->reject();return;}
        seen=box->windowTitle().contains("质检未通过") && box->text().contains(vtk ? "诊断" : "CGNS") &&
             box->defaultButton() && box->defaultButton()->text()=="取消";
        if (multi) seen &= box->informativeText().contains("failed-zone");
        if (stepProbe) box->grab().save(dir.filePath(multi ? "08-zones.png" : vtk ? "08-vtk.png" : "08-cgns.png"));
        if (seen && !proceed) { box->defaultButton()->click(); return; }
        for (auto* b:box->buttons()) if (b->text()==(vtk ? "仅导出诊断 VTK" : "返回质检")) {
          if (vtk && proceed) { modal.stop();chooseExport(dir.absoluteFilePath("direct/仅诊断.vtk")); }
          b->click();return;
        }
        dialog->reject();unsafe=true;
      });
      modal.start();
      if (workflow) w->exportRequested(vtk); else trigger(multi ? "导出全部 2 区" : vtk ? "导出 VTK" : "导出 CGNS");
      modal.stop();waitFor(win);
      require(seen && !unsafe && w->currentStep()==Workflow::Quality,"risk dialog absent or unsafe");
      if (!vtk || !proceed) require(!receipt->isVisible(),"failed export falsely confirmed");
    };
    risk(false,false,false);risk(false,true,true);risk(true,false,false);risk(true,false,true);
    require(receipt->isVisible() && receipt->text().contains("质检未通过") && receipt->text().contains("仅供诊断") &&
            QFileInfo(dir.filePath("direct/仅诊断.vtk")).size()>0,"missing diagnostic receipt");
    capture("08-diagnostic");
    std::cout<<"UX08: failed face #0, CGNS cancel + return to checks, VTK cancel + explicit diagnostic OK\n";
    // A displayed-zone switch clears the local report, not a known failure in the export set.
    const auto multi=dir.filePath("collection");
    const auto good=meshflow::from_cells({{0,0,0},{1,0,0},{0,1,0},{1./3,1./3,1},{1./3,1./3,-1}},
                                         {{"tet",{0,1,2,3},{}},{"tet",{0,2,1,4},{}}});
    meshflow::write_polymesh(pair,std::filesystem::path((multi+"/A/constant/polyMesh").toStdWString()));
    meshflow::write_polymesh(good,std::filesystem::path((multi+"/B/constant/polyMesh").toStdWString()));
    QFile index(multi+"/meshflow-zones.json");require(index.open(QFile::WriteOnly|QFile::NewOnly),"collection manifest");
    index.write(R"({"zones":[{"name":"failed-zone","folder":"A"},{"name":"other-zone","folder":"B"}]})");index.close();
    require(win.loadMeshDirectory(multi),"load zone set");trigger("质量检查");
    auto* picker=win.findChild<QComboBox*>("meshZonePicker");picker->activated(1);waitFor(win);
    require(picker->currentIndex()==1 && !receipt->isVisible(),"switch zone");
    risk(false,false,false,true);
    // Reopen to discard cached failures. Start on the GOOD zone: the other
    // region must block the collection but never supply viewport face IDs.
    require(win.loadMeshDirectory(multi),"reopen zone set");
    picker->activated(1);waitFor(win);trigger("质量检查");
    const auto text=w->findChild<QLabel*>("qualitySummary")->text();
    require(w->currentStep()==Workflow::Quality && text.contains("全部 2 区") && text.contains("0.02912"),
            "unseen failed zone did not contribute to quality summary");
    require(!faults->isEnabled(),"another zone's face IDs leaked into this view");
    risk(false,false,false,true);
    std::cout<<"UX08: failed zone blocks CGNS even when only the good zone was checked visually OK\n";
    if (stepProbe) {
      require(win.loadMeshDirectory(valid) && !receipt->isVisible(),"failed state carried over");
      trigger("质量检查"); require(w->currentStep()==Workflow::Export,"positive B02 check");
      const auto out=dir.absoluteFilePath("direct/恢复 通过.cgns");
      chooseExport(out);trigger("导出 CGNS");
      require(QFileInfo(out).size()>0 && receipt->isVisible() && !receipt->text().contains("未通过"),"blocked valid mesh");
      std::cout<<"UX08: new B02 check and toolbar CGNS after failure OK\n";
    }
    meshflow::CheckReport bad;bad.pass=false;bad.status="failed";
    bad.violations.push_back({"face_weight","error",.05,.01,"-",1,{7}});
    w->checked(bad);require(w->currentStep()==Workflow::Quality && button("locateViolations")->isEnabled() && !button("locateWorstFaces")->isEnabled(),"sample not enabled");
    bad.violations.front().sample.clear();bad.worst["non_orthogonality"]={{60.,11}};
    w->checked(bad);require(!button("locateViolations")->isEnabled() && button("locateWorstFaces")->isEnabled(),"worst substituted for missing violation");
    return 0;
  } catch (const std::exception& e) {std::cerr<<"FAIL: "<<e.what()<<'\n';return 1;}
}

#include "test_gui_ux.moc"
