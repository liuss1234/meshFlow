#pragma once
#include <map>

#include <QWidget>
#include <array>
#include <utility>
#include <vector>
#include "meshflow/geometry.hpp"
#include "meshflow/size_hint.hpp"

namespace meshflow { struct CheckReport; }
class QComboBox;
class QCheckBox;
class QDoubleSpinBox;
class QFormLayout;
class QLabel;
class QLineEdit;
class QListWidget;
class QPushButton;
class QSpinBox;
class QStackedWidget;
class QTableWidget;
class QTreeWidget;
class QTreeWidgetItem;

class Workflow : public QWidget {
  Q_OBJECT
 public:
  enum Step { Import, Local, Surface, Describe, Boundaries, Regions, Layers, Volume, Quality, Export, Count };
  explicit Workflow(QWidget* parent = nullptr);
  void imported(const meshflow::GeometryModel& model, const QString& sourceHash = {});
  void surfaced(const meshflow::TessellatedGeometry& surface);
  void loadedMesh(bool guided, long long cells, long long faces, long long polyhedra, long long prisms);
  void checked(const meshflow::CheckReport& report, int zones=1);
  void setGenerationWarnings(const QStringList& warnings);
  void exported();
  void pickedGroups(const std::vector<int>& groups);
  void picked(int group);
  void renameFace(int face_id, const QString& name);
  // 批量重命名 CAD 面：一次建立索引后同步更新模型、尺寸表与边界表。
  void renameFaces(const std::vector<std::pair<int, QString>>& renames);
  void fail(const QString& error);
  void goTo(int step);
  QString units() const;
  // 绑定顶部工具栏的“并行核心数”控件；为空则配方不写 parallel 字段。
  void setParallelThreadsSpinBox(QSpinBox* spin) { parallel_threads_ = spin; }
  bool guided() const { return !standalone_; }
  int currentStep() const;

 signals:
  void importRequested(const QString& path);
  void surfaceRequested(const QString& recipe);
  void volumeRequested(const QString& recipe, const QString& output);
  void qualityRequested();
  void exportRequested(bool vtk);
  void revertRequested(bool showSurface);
  void faceSelected(int group);
  void localFacesSelected(const std::vector<int>& groups);
  void locateQualityRequested(bool worst);
  void previewWalls(const std::vector<int>& groups);

 private:
  void advance(int next);
  void refresh();
  void execute();
  void autoContinue();
  void scheduleAuto();
  void revert();
  QString recipeText() const;
  bool gmshDualLayers() const;
  bool gmshHexMesh() const;
  void updateFillUi();
  void updateLayers();
  void selectDensity(int mode);
  void updateSizeSummary();
  void updateFaceHint();
  std::vector<int> selectedSizeRows() const;
  void setSelectedSizes(bool followGlobal);
  void clearResults();
  void revealField(QWidget* field);
  void initSizing(const meshflow::GeometryModel& model, const QString& sourceHash);
  bool storeSizing();
  meshflow::size_hint::Plan plan_;
  QString sizing_key_;
  int density_ = 1;
  bool reused_ = false;
  std::array<QPushButton*,3> presets_{};
  QLabel *dimensions_{}, *size_origin_{}, *range_note_{};
  QPushButton *quick_{}, *toggle_faces_{}, *apply_face_{}, *clear_face_{};
  QCheckBox *remember_{};
  QWidget* face_tools_{};
  QLabel *selection_note_{}, *generation_warnings_{};
  QWidget *quality_card_{};
  QPushButton *violations_{}, *worst_{}, *fix_engine_{};
  QDoubleSpinBox *local_maximum_{}, *local_minimum_{};
  void refreshWalls();
  int boundaryType(int row) const;
  std::vector<int> layerFaces() const;
  QComboBox *layers_{}, *grow_{}, *height_mode_{}, *collision_{};
  QSpinBox *layer_count_{}, *min_layers_{};
  QDoubleSpinBox* gap_factor_{};
  QPushButton* more_layers_{};
  QWidget *layer_details_{}, *stair_controls_{};
  QCheckBox *terminate_{}, *honeycomb_{};
  QDoubleSpinBox *height_{}, *ratio_{};
  QListWidget* walls_{};
  QWidget* layer_controls_{};
  QLabel *layer_info_{}, *volume_layers_{}, *fill_note_{};
  QFormLayout* volume_form_ = nullptr;
  QTreeWidget* tasks_{};
  QList<int> previous_split_;
  std::array<QTreeWidgetItem*, Count> items_{};
  QStackedWidget* panels_{};
  QLabel *title_{}, *notice_{}, *guide_{}, *description_{}, *region_{}, *quality_{}, *mesh_summary_{};
  QPushButton *primary_{}, *edit_{}, *back_{}, *auto_{};
  QLineEdit *path_{}, *output_{};
  QComboBox *units_{}, *fill_{}, *engine_{}, *format_{};
  QDoubleSpinBox *maximum_{}, *minimum_{}, *size_growth_{};
  QCheckBox* grade_size_{};
  QSpinBox* max_faces_{};
  QSpinBox* parallel_threads_ = nullptr;  // 由 MainWindow 工具栏“并行核心数”注入，随配方序列化
  QTableWidget *sizing_{}, *boundaries_{};
  int next_ = Import;
  int reached_ = Import;
  bool standalone_ = false;
  bool auto_run_ = false;
  bool closed_ = false;
  bool passed_ = false;
  meshflow::GeometryModel layer_model_;
  std::map<int,QString> patch_names_;
  meshflow::TessellatedGeometry layer_surface_;
  bool curved_walls_=false;
  int solids_ = 0;
  QString input_, model_units_;
};
