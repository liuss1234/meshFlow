#pragma once

#include <QElapsedTimer>
#include <QMainWindow>
#include <QPoint>
#include <QString>

#include <filesystem>
#include <optional>
#include <set>
#include <functional>
#include <thread>
#include <vector>
#include <utility>

#include "meshflow/geometry.hpp"
#include "meshflow/polymesh.hpp"
#include "meshflow/runner.hpp"
#include "meshflow/surface_check.hpp"

class QTreeWidget;
class QTreeWidgetItem;
class QPlainTextEdit;
class QPushButton;
class QAction;
class QTabWidget;
class QProgressBar;
class Viewport;
class Workflow;
class QLabel;
class QLineEdit;
class QButtonGroup;
class QSlider;
class QComboBox;
class QDoubleSpinBox;
class QSpinBox;

class MainWindow : public QMainWindow {
  Q_OBJECT

 public:
  explicit MainWindow(QWidget* parent = nullptr);

  bool loadMeshDirectory(const QString& directory, bool guided = false);
  bool loadGeometryFile(const QString& path);
  // Interactive imports always pause at the editor. The programmatic shortcut requires a connected plan.
  bool importMultiRegion(const QString& path, const QString& output_parent,
                         const QString& units = {}, bool preview = true,
                         std::optional<meshflow::GeometryModel> loaded = std::nullopt);
  void runRecipeFile(const QString& recipe_path, const QString& output_directory, bool guided = false);
  bool showPatch(const QString& name);
  bool showSection(bool flat, int axis=0, std::optional<double> at_mm=std::nullopt);
  bool busy() const { return running_; }
 protected:
  void closeEvent(QCloseEvent* event) override;

 private slots:
  void onOpenGeometry();
  void onOpenMesh();
  void onRunRecipe();
  void onCheckQuality();
  void onExportCgns();
  void onTreeSelectionChanged();
  void onEntityPicked(int group, int entity);
  void onNothingPicked();
  void onViewportSelectionChanged(const std::vector<int>& groups);
  void onViewportContextMenu(const QPoint& global_pos, int group);

 private:
  bool importRegion(const QString& path, int solid, const std::vector<int>& bounded,
                    const QString& expectedHash = {}, const QString& expectedLayout = {});
  void buildUi();
  void setBusy(bool busy, const QString& status);
  using Zones = std::vector<std::pair<std::string, std::filesystem::path>>;
  void setZones(Zones zones);
  void displayMesh(meshflow::PolyMesh mesh, const std::filesystem::path& path, bool guided);
  void showMesh(meshflow::PolyMesh mesh, const QString& title);
  void showGeometry(bool surface);
  void refreshMeshView(bool fit);
  void setPlaneRange();
  void locateQuality(QTreeWidgetItem* item);
  void diagnoseSurface();
  void generateSurface(const QString& recipe);
  void generateVolume(const QString& recipe, const QString& parent);
  void exportMesh(bool vtk);
  bool confirmFailedExport(bool vtk);
  void clearExportReceipt();
  void showExportReceipt(const QString& path, bool vtk, bool diagnostic);
  void syncVisibility();
  void updateProperties();
  using Completion = std::function<void()>;
  void background(const QString& label, std::function<Completion()> work);
  void displayQualityReport(const meshflow::CheckReport& report, const QString& source);
  void appendLog(const QString& text);
  void selectTreeGroup(int group);
  void selectTreeGroups(const std::vector<int>& groups);
  std::vector<int> selectedTreeGroups() const;
  void isolateTreeSelection();
  void showAllGroups();
  void hideSelectedGroups();
  void renameSelectedFaces();

  Workflow* workflow_ = nullptr;
  QTabWidget* side_ = nullptr;
  QLabel* properties_ = nullptr;
  QLabel* scene_ = nullptr;
  QString mesh_caption_;
  QString browse_directory_;
  QWidget* mesh_views_ = nullptr;
  QButtonGroup* display_mode_ = nullptr;
  QSlider* cut_position_ = nullptr;
  Zones zones_;
  QComboBox* zone_picker_ = nullptr;
  QComboBox* cut_axis_ = nullptr;
  QDoubleSpinBox* cut_mm_ = nullptr;
  QSpinBox* poly_index_ = nullptr;
  QSpinBox* parallel_threads_ = nullptr;  // 顶部工具栏“并行核心数”
  std::vector<int> poly_cells_;
  QLineEdit* filter_ = nullptr;
  QAction* demo_action_ = nullptr;
  QAction* prism_demo_ = nullptr;
  int prism_count_ = 0;
  void loadExample(bool layers,QString example={});
  QAction* geometry_action_ = nullptr;
  QAction* mesh_action_ = nullptr;
  QAction* multi_action_ = nullptr;
  QAction* vtk_action_ = nullptr;
  Viewport* viewport_ = nullptr;
  QTreeWidget* tree_ = nullptr;
  QTreeWidget* quality_tree_ = nullptr;
  QTabWidget* bottom_tabs_ = nullptr;
  QPushButton* save_quality_button_ = nullptr;
  QPlainTextEdit* log_ = nullptr;
  QAction* run_action_ = nullptr;
  QAction* quality_action_ = nullptr;
  QAction* diagnose_action_ = nullptr;
  QAction* export_action_ = nullptr;
  QWidget* receipt_ = nullptr;
  QLabel* export_info_ = nullptr;
  QString export_path_;
  bool receipt_vtk_ = false, receipt_flagged_ = false;
  void recordFailedZone(const std::filesystem::path& dir);
  std::set<std::filesystem::path> failed_zones_;
  QProgressBar* progress_ = nullptr;
  QLabel* busy_elapsed_ = nullptr;
  QTimer* busy_timer_ = nullptr;
  QElapsedTimer busy_clock_;

  std::vector<QTreeWidgetItem*> group_items_;
  std::optional<meshflow::PolyMesh> current_mesh_;
  std::filesystem::path current_mesh_directory_;
  std::optional<meshflow::GeometryModel> current_geometry_;
  std::string last_quality_json_;
  meshflow::TessellatedGeometry cad_, surface_;
  std::optional<meshflow::SurfaceDiagnostics> surface_diagnostics_;
  QString cached_brep_path_;
  bool running_ = false;
  std::jthread worker_;
};
