#include <QAction>
#include <QApplication>
#include <QFileInfo>
#include <QOpenGLWidget>
#include <QTabWidget>
#include <QTimer>
#include <QWidget>

#include <cstring>

#include "MainWindow.hpp"

int main(int argc, char** argv) {
  QApplication application(argc, argv);
  QApplication::setApplicationName("meshflow-native");
  QApplication::setOrganizationName("meshflow");

  MainWindow window;
  QString initial_path;
  QString grab_path;
  QString widget_name = QStringLiteral("ribbon");
  int tab_index = -1;
  bool run_check = false;
  bool smoke = false;
  QString cut,patch;
  int axis=0;
  std::optional<double> at_mm;
  for (int index = 1; index < argc; ++index) {
    const QString arg = QString::fromLocal8Bit(argv[index]);
    if (arg == "--smoke") {
      smoke = true;
    } else if (arg == "--patch") {
      if (index+1>=argc) return 2;
      patch=QString::fromLocal8Bit(argv[++index]);
    } else if (arg == "--section" || arg == "--cutaway") {
      cut = arg;
    } else if (arg == "--axis" && index+1<argc) {
      const QString name=QString::fromLocal8Bit(argv[++index]).toUpper();
      if (name.size()!=1 || (axis=QString("XYZ").indexOf(name))<0) return 2;
    } else if (arg == "--at-mm" && index+1<argc) {
      bool ok=false;at_mm=QString::fromLocal8Bit(argv[++index]).toDouble(&ok);
      if (!ok) return 2;
    } else if (arg == "--check") {
      run_check = true;
    } else if (arg == "--grab" && index + 1 < argc) {
      grab_path = QString::fromLocal8Bit(argv[++index]);
    } else if (arg.startsWith("--grab=")) {
      grab_path = arg.mid(QStringLiteral("--grab=").size());
    } else if (arg == "--tab" && index + 1 < argc) {
      tab_index = QString::fromLocal8Bit(argv[++index]).toInt();
    } else if (arg == "--widget" && index + 1 < argc) {
      widget_name = QString::fromLocal8Bit(argv[++index]);
    } else if (initial_path.isEmpty()) {
      initial_path = arg;
    }
  }
  if (!initial_path.isEmpty()) {
    const QFileInfo info(initial_path);
    const QString suffix = info.suffix().toLower();
    if (suffix == "step" || suffix == "stp" || suffix == "brep") {
      window.loadGeometryFile(initial_path);
    } else {
      window.loadMeshDirectory(initial_path);
    }
  }
  // The first OpenGL frame should already be the requested view.
  if (!patch.isEmpty() && (!cut.isEmpty() || !window.showPatch(patch))) return 2;
  if (!cut.isEmpty() && !window.showSection(cut == "--section",axis,at_mm)) return 2;

  window.show();
  if (tab_index >= 0) {
    if (auto* tabs = window.findChild<QTabWidget*>(QStringLiteral("ribbon"))) {
      tabs->setCurrentIndex(tab_index);
    }
  }

  if (run_check) {
    QTimer::singleShot(400, &application, [&window] {
      const QList<QAction*> actions = window.findChildren<QAction*>();
      for (QAction* action : actions) {
        if (action->text() == QStringLiteral("质量检查")) {
          action->trigger();
          break;
        }
      }
    });
  }

  if (!grab_path.isEmpty()) {
    const int grab_delay = run_check ? 3500 : 1000;
    QTimer::singleShot(grab_delay, &application, [&] {
      QWidget* target = window.findChild<QWidget*>(widget_name);
      if (widget_name == "window") target = &window;
      if (target == nullptr) {
        target = window.findChild<QWidget*>(QStringLiteral("ribbon"));
      }
      // QWidget::grab may reuse the previous backing store under a GL
      // viewport (notably visible through a hollow section). Read its FBO.
      auto* gl=qobject_cast<QOpenGLWidget*>(target);
      const bool saved=gl ? gl->grabFramebuffer().save(grab_path)
                          : (target ? target->grab() : window.grab()).save(grab_path);
      QCoreApplication::exit(saved ? 0 : 2);
    });
  } else if (smoke) {
    // CTest/离屏冒烟：事件循环跑一小段后正常退出。
    QTimer::singleShot(800, &application, &QCoreApplication::quit);
  }
  return application.exec();
}
