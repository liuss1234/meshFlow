"""基于 PySide6 的多区域网格生成桌面工作流。"""

from __future__ import annotations

import json
import sys
from pathlib import Path

from PySide6.QtCore import QProcess, QSize, Qt, QTimer, QUrl, Signal
from PySide6.QtGui import QAction, QDesktopServices, QFont
from PySide6.QtWidgets import (
    QApplication,
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QFrame,
    QGroupBox,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QListWidget,
    QMainWindow,
    QMessageBox,
    QPlainTextEdit,
    QProgressBar,
    QPushButton,
    QScrollArea,
    QSizePolicy,
    QSpinBox,
    QSplitter,
    QStyle,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QToolButton,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .geometry import load_geometry
from .models import Recipe
from .preview import PreviewView

STEP_NAMES = ("导入几何", "描述几何与命名", "定义交界面", "设置网格尺寸", "生成网格", "检查网格质量", "导出求解器案例")
EVENT_PREFIX = "MESHFLOW_EVENT "

# Ribbon 按钮借用 Qt 内置标准图标，避免额外资源依赖。
_RIBBON_ICONS = {
    "新建": QStyle.StandardPixmap.SP_FileIcon,
    "打开": QStyle.StandardPixmap.SP_DirOpenIcon,
    "保存": QStyle.StandardPixmap.SP_DialogSaveButton,
    "添加几何": QStyle.StandardPixmap.SP_FileDialogNewFolder,
    "导入预览": QStyle.StandardPixmap.SP_BrowserReload,
    "生成网格": QStyle.StandardPixmap.SP_MediaPlay,
    "取消任务": QStyle.StandardPixmap.SP_MediaStop,
    "运行校验": QStyle.StandardPixmap.SP_DialogApplyButton,
    "导出网格": QStyle.StandardPixmap.SP_DialogSaveButton,
    "输出目录": QStyle.StandardPixmap.SP_DirIcon,
    "刷新场景": QStyle.StandardPixmap.SP_BrowserReload,
}

# Fluent Meshing 的视觉语言：浅灰蓝面板、细边框、Ribbon 渐变与蓝色强调色。
_QSS = """
QWidget { font-family: "Microsoft YaHei UI", "Segoe UI", sans-serif; font-size: 12px; color: #22303c; }
QMainWindow, QWidget#Body { background: #e9edf2; }
QMenuBar { background: #f6f8fa; border-bottom: 1px solid #cdd5de; }
QMenuBar::item { padding: 4px 10px; background: transparent; }
QMenuBar::item:selected { background: #dbe8f6; border-radius: 3px; }
QMenu { background: #fbfcfd; border: 1px solid #c3ccd6; }
QMenu::item { padding: 5px 22px; }
QMenu::item:selected { background: #d9e7f7; }

QTabWidget#Ribbon::pane { border: none; border-bottom: 1px solid #c4cdd7;
    background: qlineargradient(x1:0, y1:0, x2:0, y2:1, stop:0 #fbfcfd, stop:1 #e6ebf1); }
QTabWidget#Ribbon QTabBar::tab { background: #dfe6ee; color: #33475b; padding: 6px 18px; margin-right: 2px;
    border: 1px solid #c4cdd7; border-bottom: none; border-top-left-radius: 3px; border-top-right-radius: 3px; }
QTabWidget#Ribbon QTabBar::tab:selected { background: #fbfcfd; color: #0f4c81; font-weight: 600; }
QTabWidget#Ribbon QTabBar::tab:hover:!selected { background: #eaf1f8; }
QWidget#RibbonPage { background: transparent; }
QToolButton#RibbonButton { min-width: 64px; min-height: 48px; padding: 2px 8px;
    border: 1px solid transparent; border-radius: 4px; background: transparent; color: #1f3242; }
QToolButton#RibbonButton:hover { background: #e3edf9; border: 1px solid #a9c6e4; }
QToolButton#RibbonButton:pressed { background: #cfe0f2; }
QLabel#RibbonGroupTitle { color: #5d6d7e; font-size: 10px; padding-top: 1px; }
QFrame#RibbonSeparator { color: #ccd5de; }

QWidget#Panel, QWidget#GraphicsPanel, QWidget#Workflow { background: #f7f9fb; border: 1px solid #c4cdd7; }
QLabel#PanelTitle { background: #dde5ee; color: #1f3d5c; font-weight: 600; padding: 5px 8px;
    border-bottom: 1px solid #c4cdd7; }
QTreeWidget#OutlineTree { background: #ffffff; border: none; outline: 0; }
QTreeWidget#OutlineTree::item { padding: 3px 2px; }
QTreeWidget#OutlineTree::item:selected { background: #cfe3f8; color: #102a43; }

QScrollArea#WorkflowScroll { background: #f7f9fb; border: none; }
QWidget#WorkflowContainer { background: #f7f9fb; }
QPushButton#WorkflowHeader { text-align: left; padding: 7px 10px; background: #eef2f7; color: #22405c;
    border: none; border-top: 1px solid #d8e0e8; border-left: 3px solid transparent; font-weight: 600; }
QPushButton#WorkflowHeader:hover { background: #e5eef8; }
QPushButton#WorkflowHeader:checked { background: #daeafa; color: #0b4f8a; border-left: 3px solid #1a73c9; }
QWidget#WorkflowBody { background: #ffffff; border-top: 1px solid #dbe3eb; }

QWidget#ViewBar { background: qlineargradient(x1:0, y1:0, x2:0, y2:1, stop:0 #f2f5f9, stop:1 #e4eaf0);
    border-bottom: 1px solid #c4cdd7; }
QToolButton#ViewButton { padding: 3px 10px; border: 1px solid transparent; border-radius: 3px; color: #2b435a; }
QToolButton#ViewButton:hover { background: #dceaf8; border: 1px solid #a9c6e4; }
QLabel#SceneLabel { color: #5d6d7e; }

QTableWidget, QListWidget, QPlainTextEdit, QLineEdit, QComboBox, QSpinBox, QDoubleSpinBox { background: #ffffff;
    border: 1px solid #c4cdd7; selection-background-color: #cfe3f8; selection-color: #102a43; }
QTableWidget { gridline-color: #e6ebf1; alternate-background-color: #f6f9fc; }
QHeaderView::section { background: #e6ecf3; color: #33475b; border: none; border-right: 1px solid #d3dbe4;
    border-bottom: 1px solid #c4cdd7; padding: 4px 6px; font-weight: 600; }
QTableWidget::item { padding: 2px 4px; }
QTableWidget::item:selected { background: #cfe3f8; color: #102a43; }

QPushButton { background: qlineargradient(x1:0, y1:0, x2:0, y2:1, stop:0 #fdfefe, stop:1 #e6ecf3);
    border: 1px solid #b7c3cf; border-radius: 3px; padding: 4px 12px; color: #22303c; }
QPushButton:hover { background: #e8f1fb; border-color: #7fa9d6; }
QPushButton:pressed { background: #cfe0f2; }
QPushButton:disabled { color: #97a4b1; background: #eff2f5; }

QCheckBox { spacing: 6px; }
QProgressBar { border: 1px solid #c4cdd7; border-radius: 3px; background: #f2f5f8; text-align: center; }
QProgressBar::chunk { background: #4a90d9; border-radius: 2px; }

QTabWidget#Console::pane { border: 1px solid #c4cdd7; border-top: none; background: #ffffff; }
QTabWidget#Console QTabBar::tab { background: #e2e8ef; padding: 5px 14px; margin-right: 2px;
    border: 1px solid #c4cdd7; border-bottom: none; border-top-left-radius: 3px; border-top-right-radius: 3px; }
QTabWidget#Console QTabBar::tab:selected { background: #ffffff; color: #0f4c81; font-weight: 600; }
QPlainTextEdit#Transcript { font-family: "Cascadia Mono", "Consolas", monospace; font-size: 11px; border: none; }

QSplitter::handle { background: #d3dbe4; }
QSplitter::handle:horizontal { width: 3px; }
QSplitter::handle:vertical { height: 3px; }
QStatusBar { background: #eef2f6; border-top: 1px solid #cdd5de; }
QLabel#StatusChip { color: #33475b; padding: 0 10px; border-left: 1px solid #d3dbe4; }
QGroupBox { border: 1px solid #ccd5de; border-radius: 3px; margin-top: 10px; padding-top: 6px; }
QGroupBox::title { subcontrol-origin: margin; left: 8px; padding: 0 4px; color: #33475b; }
"""



def _line(value="") -> QLineEdit:
    return QLineEdit(str(value))


def _table(columns) -> QTableWidget:
    table = QTableWidget(0, len(columns))
    table.setHorizontalHeaderLabels(columns)
    table.setSelectionBehavior(QTableWidget.SelectRows)
    table.setAlternatingRowColors(True)
    return table


def _button(text, callback) -> QPushButton:
    button = QPushButton(text)
    button.clicked.connect(callback)
    return button


class WorkflowPanel(QWidget):
    """Fluent Meshing 右侧工作流：编号步骤 + 可展开任务面板。"""

    currentChanged = Signal(int)
    _MARKS = {"done": "✓", "active": "●", "pending": "○"}

    def __init__(self, titles, parent=None):
        super().__init__(parent)
        self.setObjectName("Workflow")
        self._titles = list(titles)
        self._index = -1
        self._states = ["pending"] * len(self._titles)
        self.headers: list[QPushButton] = []
        self.bodies: list[QWidget] = []

        container = QWidget()
        container.setObjectName("WorkflowContainer")
        stack = QVBoxLayout(container)
        stack.setContentsMargins(0, 0, 0, 0)
        stack.setSpacing(0)
        for index, title in enumerate(self._titles):
            header = QPushButton()
            header.setObjectName("WorkflowHeader")
            header.setCheckable(True)
            header.setAutoDefault(False)
            header.setCursor(Qt.PointingHandCursor)
            header.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
            header.clicked.connect(lambda _=False, value=index: self.setCurrentIndex(value))
            body = QWidget()
            body.setObjectName("WorkflowBody")
            body.hide()
            stack.addWidget(header)
            stack.addWidget(body)
            self.headers.append(header)
            self.bodies.append(body)
        stack.addStretch(1)

        scroll = QScrollArea()
        scroll.setObjectName("WorkflowScroll")
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.NoFrame)
        scroll.setWidget(container)

        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.setSpacing(0)
        caption = QLabel("工作流")
        caption.setObjectName("PanelTitle")
        outer.addWidget(caption)
        outer.addWidget(scroll, 1)

        self.setCurrentIndex(0)

    def count(self) -> int:
        return len(self._titles)

    def body(self, index: int) -> QWidget:
        return self.bodies[index]

    def currentIndex(self) -> int:
        return self._index

    def state(self, index: int) -> str:
        return self._states[index]

    def set_state(self, index: int, state: str) -> None:
        self._states[index] = state
        self._refresh_headers()

    def set_states(self, states: dict[int, str]) -> None:
        for index, state in states.items():
            self._states[index] = state
        self._refresh_headers()

    def setCurrentIndex(self, index: int) -> None:
        if not 0 <= index < len(self._titles):
            return
        self._index = index
        for position, body in enumerate(self.bodies):
            body.setVisible(position == index)
        self._refresh_headers()
        self.currentChanged.emit(index)

    def _refresh_headers(self) -> None:
        for index, header in enumerate(self.headers):
            state = self._states[index]
            if state == "pending" and index == self._index:
                state = "active"
            header.setText(f"{self._MARKS[state]}  {index + 1}. {self._titles[index]}")
            header.setChecked(index == self._index)



class SelectionDialog(QDialog):
    def __init__(self, regions, parent=None):
        super().__init__(parent)
        self.setWindowTitle("添加命名选择")
        layout = QFormLayout(self)
        self.region = QComboBox()
        self.region.addItems([region["name"] for region in regions])
        self.name = _line("selection")
        self.face_id = QSpinBox()
        self.face_id.setRange(0, 1_000_000)
        self.face_id.setSpecialValueText("全部面（谓词选择）")
        self.patch_type = QComboBox()
        self.patch_type.addItems(["wall", "patch", "symmetry", "empty", "cyclic"])
        self.bc_type = QComboBox()
        self.bc_type.addItems(["wall", "inflow", "outflow", "symmetry", "farfield", "interface", "generic"])
        layout.addRow("区域", self.region)
        layout.addRow("名称", self.name)
        layout.addRow("CAD 面 ID", self.face_id)
        layout.addRow("Patch 类型", self.patch_type)
        layout.addRow("边界类型", self.bc_type)
        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout.addRow(buttons)

    def value(self) -> tuple[str, dict]:
        selector = {"kind": "predicate"}
        if self.face_id.value() > 0:
            selector = {"kind": "cad_face", "face_id": self.face_id.value()}
        return self.region.currentText(), {
            "name": self.name.text().strip(),
            "selector": selector,
            "patch_type": self.patch_type.currentText(),
            "bc_type": self.bc_type.currentText(),
        }


class InterfaceDialog(QDialog):
    def __init__(self, regions, initial=None, parent=None):
        super().__init__(parent)
        self.setWindowTitle("交界面设置")
        self.regions = {region["name"]: region for region in regions}
        initial = initial or {}
        layout = QFormLayout(self)
        self.name = _line(initial.get("name", "interface"))
        self.region_a, self.selection_a = self._side_widgets("a")
        self.region_b, self.selection_b = self._side_widgets("b")
        self.motion = QComboBox()
        self.motion.addItems(["fixed", "mrf", "sliding"])
        self.conformity = QComboBox()
        self.conformity.addItems(["auto", "nonconformal", "conformal"])
        self.axis = _line("1, 0, 0")
        self.origin = _line("0, 0, 0")
        self.omega = QDoubleSpinBox()
        self.omega.setRange(-1e9, 1e9)
        self.omega.setDecimals(6)
        layout.addRow("名称", self.name)
        layout.addRow("A 侧区域", self.region_a)
        layout.addRow("A 侧选择", self.selection_a)
        layout.addRow("B 侧区域", self.region_b)
        layout.addRow("B 侧选择", self.selection_b)
        layout.addRow("运动", self.motion)
        layout.addRow("共形策略", self.conformity)
        layout.addRow("旋转轴", self.axis)
        layout.addRow("旋转原点", self.origin)
        layout.addRow("角速度 rad/s", self.omega)
        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout.addRow(buttons)
        if initial:
            self.name.setText(initial["name"])
            self.motion.setCurrentText(initial.get("motion", "fixed"))
            self.conformity.setCurrentText(initial.get("conformity", "auto"))
            self.axis.setText(", ".join(str(x) for x in initial.get("axis") or [1, 0, 0]))
            self.origin.setText(", ".join(str(x) for x in initial.get("origin") or [0, 0, 0]))
            self.omega.setValue(float(initial.get("angular_velocity", 0)))
            for key, region_widget, selection_widget in (
                ("side_a", self.region_a, self.selection_a),
                ("side_b", self.region_b, self.selection_b),
            ):
                region_widget.setCurrentText(initial[key]["region"])
                self._update_selections(region_widget, selection_widget)
                selection_widget.setCurrentText(initial[key]["selection"])

    def _side_widgets(self, suffix):
        region = QComboBox()
        selection = QComboBox()
        region.addItems(list(self.regions))
        region.currentTextChanged.connect(lambda _: self._update_selections(region, selection))
        self._update_selections(region, selection)
        return region, selection

    def _update_selections(self, region_widget, selection_widget) -> None:
        selection_widget.clear()
        region = self.regions.get(region_widget.currentText())
        if region:
            selection_widget.addItems([item["name"] for item in region.get("selections", [])])

    @staticmethod
    def _vector(text: str) -> list[float]:
        return [float(value.strip()) for value in text.split(",")]

    def value(self) -> dict:
        return {
            "name": self.name.text().strip(),
            "side_a": {"region": self.region_a.currentText(), "selection": self.selection_a.currentText()},
            "side_b": {"region": self.region_b.currentText(), "selection": self.selection_b.currentText()},
            "motion": self.motion.currentText(),
            "conformity": self.conformity.currentText(),
            "axis": self._vector(self.axis.text()),
            "origin": self._vector(self.origin.text()),
            "angular_velocity": self.omega.value(),
        }


class FaceSelectionDialog(QDialog):
    """把视口里选中的几何面保存成命名选择。"""

    def __init__(self, count: int, parent=None):
        super().__init__(parent)
        self.setWindowTitle("由选中面创建命名选择")
        layout = QFormLayout(self)
        self.name = _line("picked_faces")
        self.patch_type = QComboBox()
        self.patch_type.addItems(["wall", "patch", "symmetry", "empty", "cyclic"])
        self.bc_type = QComboBox()
        self.bc_type.addItems(["wall", "inflow", "outflow", "symmetry", "farfield", "interface", "generic"])
        layout.addRow("面数", QLabel(str(count)))
        layout.addRow("名称", self.name)
        layout.addRow("Patch 类型", self.patch_type)
        layout.addRow("边界类型", self.bc_type)
        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout.addRow(buttons)

    def value(self) -> tuple[str, str, str]:
        return self.name.text().strip(), self.patch_type.currentText(), self.bc_type.currentText()


class MeshMainWindow(QMainWindow):
    job_finished = Signal(bool)

    def __init__(self):
        super().__init__()
        self.setWindowTitle("MeshFlow Meshing — 多区域网格工作台")
        self.setMinimumSize(1024, 640)
        self._fit_to_screen()
        self.data = self._empty_project()
        self.project_path: Path | None = None
        self.current_case: Path | None = None
        self.stale = False
        self.geometry_cache = {}
        self.process: QProcess | None = None
        self.last_args: list[str] | None = None
        self.current_operation = ""
        self.completed_payload = {}
        self.output_buffer = ""
        self._build_ui()
        self._refresh_all()

    def _fit_to_screen(self) -> None:
        """按可用桌面区域取窗口尺寸，避免高 DPI 下窗口超出屏幕。"""
        screen = QApplication.primaryScreen()
        available = screen.availableGeometry() if screen is not None else None
        if available is None or available.width() <= 0 or available.height() <= 0:
            self.resize(1440, 900)
            return
        # 预留标题栏与边框，否则 resize 只设置客户区，整窗仍会超出工作区。
        width = min(1600, max(self.minimumWidth(), int(available.width() * 0.90)))
        height = min(1000, max(self.minimumHeight(), int(available.height() * 0.88)))
        self.resize(width, height)
        self.move(
            available.x() + max(0, (available.width() - width) // 2),
            available.y() + max(0, (available.height() - height) // 2),
        )

    @staticmethod
    def _empty_project() -> dict:
        return {
            "schema_version": "1.0",
            "units": "mm",
            "regions": [],
            "interfaces": [],
            "export": [{"format": "cgns", "path": "mesh.cgns"}, {"format": "solver", "path": "solver"}],
        }

    def _build_ui(self) -> None:
        self._build_menus()

        central = QWidget()
        central.setObjectName("Body")
        root = QVBoxLayout(central)
        root.setContentsMargins(0, 0, 0, 0)
        root.setSpacing(0)
        root.addWidget(self._build_ribbon())

        vertical = QSplitter(Qt.Vertical)
        root.addWidget(vertical, 1)
        workspace = QSplitter(Qt.Horizontal)
        vertical.addWidget(workspace)

        workspace.addWidget(self._build_outline())
        workspace.addWidget(self._build_graphics())
        self.workflow = WorkflowPanel(STEP_NAMES)
        self.workflow.setFixedWidth(400)
        workspace.addWidget(self.workflow)
        workspace.setStretchFactor(0, 0)
        workspace.setStretchFactor(1, 1)
        workspace.setStretchFactor(2, 0)
        self.workspace = workspace

        vertical.addWidget(self._build_console())
        vertical.setSizes([770, 170])

        self.setCentralWidget(central)
        self._build_status_bar()

        self._build_geometry_page(0)
        self._build_naming_page(1)
        self._build_interface_page(2)
        self._build_mesh_page(3)
        self._build_generate_page(4)
        self._build_quality_page(5)
        self._build_export_page(6)

    def _build_menus(self) -> None:
        file_menu = self.menuBar().addMenu("文件")
        for text, callback in (
            ("新建项目", self.new_project),
            ("打开项目", self.open_project),
            ("保存项目", self.save_project),
            ("导出已生成网格", self.export_existing),
        ):
            action = QAction(text, self)
            action.triggered.connect(callback)
            file_menu.addAction(action)
        view_menu = self.menuBar().addMenu("视图")
        for text, preset in (("等轴测", "iso"), ("前视", "front"), ("俯视", "top"), ("右视", "right")):
            action = QAction(text, self)
            action.triggered.connect(lambda _=False, name=preset: self.preview.set_view(name))
            view_menu.addAction(action)
        help_menu = self.menuBar().addMenu("帮助")
        about = QAction("关于 MeshFlow", self)
        about.triggered.connect(self.show_about)
        help_menu.addAction(about)

    def _build_ribbon(self) -> QTabWidget:
        ribbon = QTabWidget()
        ribbon.setObjectName("Ribbon")
        ribbon.setDocumentMode(True)
        ribbon.setFixedHeight(114)
        ribbon.addTab(
            self._ribbon_page(
                [
                    ("项目", (("新建", self.new_project), ("打开", self.open_project), ("保存", self.save_project))),
                    ("几何", (("添加几何", self.add_regions), ("导入预览", self.inspect_geometry))),
                    ("网格", (("生成网格", self.generate), ("取消任务", self.cancel_job))),
                    ("检查", (("运行校验", self.run_checks), ("导出网格", self.export_existing))),
                    ("输出", (("输出目录", self.open_output),)),
                ]
            ),
            "主页",
        )
        ribbon.addTab(
            self._ribbon_page(
                [
                    (
                        "视角",
                        (
                            ("适应窗口", lambda _=False: self.preview.reset_camera()),
                            ("等轴测", lambda _=False: self.preview.set_view("iso")),
                            ("前视", lambda _=False: self.preview.set_view("front")),
                            ("俯视", lambda _=False: self.preview.set_view("top")),
                        ),
                    ),
                    ("显示", (("刷新场景", self.refresh_view),)),
                ]
            ),
            "视图",
        )
        return ribbon

    def _ribbon_page(self, groups) -> QWidget:
        page = QWidget()
        page.setObjectName("RibbonPage")
        layout = QHBoxLayout(page)
        layout.setContentsMargins(8, 4, 8, 2)
        layout.setSpacing(8)
        for title, buttons in groups:
            group = QWidget()
            group_layout = QVBoxLayout(group)
            group_layout.setContentsMargins(0, 0, 0, 0)
            group_layout.setSpacing(1)
            row = QHBoxLayout()
            row.setSpacing(2)
            for text, callback in buttons:
                button = QToolButton()
                button.setObjectName("RibbonButton")
                button.setText(text)
                button.setToolButtonStyle(Qt.ToolButtonTextOnly)
                button.setMinimumWidth(66)
                pixmap = _RIBBON_ICONS.get(text)
                if pixmap is not None:
                    button.setIcon(self.style().standardIcon(pixmap))
                    button.setIconSize(QSize(20, 20))
                    button.setToolButtonStyle(Qt.ToolButtonTextUnderIcon)
                button.clicked.connect(callback)
                row.addWidget(button)
            group_layout.addLayout(row, 1)
            caption = QLabel(title)
            caption.setObjectName("RibbonGroupTitle")
            caption.setAlignment(Qt.AlignHCenter)
            group_layout.addWidget(caption)
            layout.addWidget(group)
            separator = QFrame()
            separator.setObjectName("RibbonSeparator")
            separator.setFrameShape(QFrame.VLine)
            layout.addWidget(separator)
        layout.addStretch(1)
        return page

    def _build_outline(self) -> QWidget:
        panel = QWidget()
        panel.setObjectName("Panel")
        layout = QVBoxLayout(panel)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        caption = QLabel("模型树")
        caption.setObjectName("PanelTitle")
        layout.addWidget(caption)
        self.tree = QTreeWidget()
        self.tree.setObjectName("OutlineTree")
        self.tree.setHeaderHidden(True)
        self.tree.setMinimumWidth(200)
        self.tree.setFixedWidth(240)
        self.tree.currentItemChanged.connect(self._show_properties)
        layout.addWidget(self.tree, 1)
        return panel

    def _build_graphics(self) -> QWidget:
        panel = QWidget()
        panel.setObjectName("GraphicsPanel")
        layout = QVBoxLayout(panel)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)

        self.preview = PreviewView()
        self.preview.setObjectName("Viewport")
        self.preview.selection_changed.connect(self._on_selection)
        self.preview.preview_changed.connect(self._on_preview)
        self.preview.hover_changed.connect(self._on_hover)

        bar = QWidget()
        bar.setObjectName("ViewBar")
        row = QHBoxLayout(bar)
        row.setContentsMargins(6, 3, 6, 3)
        row.setSpacing(4)
        for text, callback in (
            ("适应窗口", self.preview.reset_camera),
            ("等轴测", lambda _=False: self.preview.set_view("iso")),
            ("前视", lambda _=False: self.preview.set_view("front")),
            ("俯视", lambda _=False: self.preview.set_view("top")),
            ("右视", lambda _=False: self.preview.set_view("right")),
        ):
            button = QToolButton()
            button.setObjectName("ViewButton")
            button.setText(text)
            button.clicked.connect(callback)
            row.addWidget(button)
        self.wireframe_button = QToolButton()
        self.wireframe_button.setObjectName("ViewButton")
        self.wireframe_button.setText("线框")
        self.wireframe_button.setCheckable(True)
        self.wireframe_button.toggled.connect(self._set_wireframe)
        self.wireframe_button.setVisible(hasattr(self.preview, "set_wireframe"))
        row.addWidget(self.wireframe_button)
        self.visible_button = QToolButton()
        self.visible_button.setObjectName("ViewButton")
        self.visible_button.setText("仅可见面")
        self.visible_button.setCheckable(True)
        self.visible_button.setChecked(False)
        self.visible_button.setToolTip("框选时剔除被其它面遮挡的面（薄壁面可能被误判）")
        self.visible_button.toggled.connect(self._set_visible_filter)
        row.addWidget(self.visible_button)
        row.addStretch(1)
        self.scene_label = QLabel("未载入几何")
        self.scene_label.setObjectName("SceneLabel")
        row.addWidget(self.scene_label)
        layout.addWidget(bar)
        layout.addWidget(self.preview, 1)
        return panel

    def _build_console(self) -> QTabWidget:
        console = QTabWidget()
        console.setObjectName("Console")
        self.logs = QPlainTextEdit()
        self.logs.setObjectName("Transcript")
        self.logs.setReadOnly(True)
        self.problems = QListWidget()
        self.property_edit = QPlainTextEdit()
        console.addTab(self.logs, "消息")
        console.addTab(self.problems, "问题")
        properties = QWidget()
        property_layout = QVBoxLayout(properties)
        property_layout.setContentsMargins(6, 6, 6, 6)
        property_layout.addWidget(self.property_edit, 1)
        property_layout.addWidget(_button("应用属性", self.apply_properties), 0, Qt.AlignRight)
        console.addTab(properties, "属性 (JSON)")
        return console

    def _build_status_bar(self) -> None:
        self.status_units = QLabel()
        self.status_regions = QLabel()
        self.status_case = QLabel()
        self.status_task = QLabel("就绪")
        for widget in (self.status_task, self.status_units, self.status_regions, self.status_case):
            widget.setObjectName("StatusChip")
        self.statusBar().addWidget(self.status_task, 1)
        self.statusBar().addPermanentWidget(self.status_units)
        self.statusBar().addPermanentWidget(self.status_regions)
        self.statusBar().addPermanentWidget(self.status_case)

    def _refresh_status(self) -> None:
        self.status_units.setText(f"单位 {self.data.get('units', 'mm')}")
        self.status_regions.setText(f"区域 {len(self.data['regions'])} · 交界面 {len(self.data['interfaces'])}")
        if self.current_case is not None and (self.current_case / "manifest.json").exists():
            suffix = "（配置已修改）" if self.stale else ""
            self.status_case.setText(f"案例 {self.current_case.name}{suffix}")
        else:
            self.status_case.setText("案例 未生成")

    def _apply_workspace_sizes(self) -> None:
        """左右两栏固定宽度，中间视口吃掉剩余空间，避免窄屏或高 DPI 下被裁。"""
        width = self.workspace.width()
        if width <= 0:
            return
        self.workspace.setSizes([240, max(200, width - 240 - 400 - 6), 400])

    def _page(self, index: int) -> QWidget:
        return self.workflow.body(index)

    def _set_wireframe(self, enabled: bool) -> None:
        setter = getattr(self.preview, "set_wireframe", None)
        if setter is not None:
            setter(enabled)

    def _set_visible_filter(self, enabled: bool) -> None:
        self.preview.visible_filter = bool(enabled)

    def _on_hover(self, info: dict) -> None:
        """悬停只更新状态栏提示，不写消息面板。"""
        if not info:
            if not self.preview.has_selection():
                self.statusBar().showMessage("就绪")
            return
        if info.get("kind") == "geometry":
            label = f"几何 {info['region']} · 面 {info.get('name') or '#' + str(info['face_id'])}"
        else:
            label = f"网格 {info['region']} · patch {info.get('name') or 'default'}"
        self.statusBar().showMessage(f"悬停 {label}（左键选中，Ctrl 多选）")

    def _on_preview(self, count: int) -> None:
        """框选拖动过程中只更新状态栏提示，不改动已确认的选择。"""
        self.statusBar().showMessage(f"框选预览：{count} 个面（松手确认，Ctrl 追加）")

    def _on_selection(self, payload: dict) -> None:
        """把视口选择结果写进状态栏与消息面板，支持多选汇总。"""
        items = payload.get("items") or []
        if not items:
            self.status_task.setText("拾取 无")
            self.statusBar().showMessage("已清除选择")
            return
        if len(items) == 1:
            item = items[0]
            if item.get("kind") == "geometry":
                label = f"几何 {item['region']} · 面 {item.get('name') or '#' + str(item['face_id'])}"
            else:
                label = f"网格 {item['region']} · patch {item.get('name') or 'default'} · 面 #{item['face_id']}"
            text = f"拾取 {label}"
        else:
            preview = "、".join(
                f"{item['region']}/{item.get('name') or '#' + str(item['face_id'])}" for item in items[:4]
            )
            suffix = " 等" if len(items) > 4 else ""
            label = f"已选 {len(items)} 个面"
            text = f"已选 {len(items)} 个面：{preview}{suffix}"
        self.statusBar().showMessage(text)
        self.status_task.setText(label)
        self.log(text)

    def refresh_view(self) -> None:
        if self.current_case is not None and (self.current_case / "manifest.json").exists():
            self.preview.show_case(self.current_case)
            self.scene_label.setText(f"网格 {self.current_case.name}")
            self.statusBar().showMessage("已载入网格预览")
        else:
            self.inspect_geometry()

    def show_about(self) -> None:
        QMessageBox.about(
            self,
            "关于 MeshFlow",
            "MeshFlow 多区域网格工作台\n非共形多区域网格生成、交界面诊断与求解器案例导出。",
        )

    def _build_geometry_page(self, index) -> None:
        page = self._page(index)
        layout = QVBoxLayout(page)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(6)
        row = QHBoxLayout()
        row.setSpacing(4)
        row.addWidget(QLabel("单位"))
        self.units = QComboBox()
        self.units.addItems(["mm", "cm", "m", "in"])
        self.units.setMaximumWidth(80)
        self.units.currentTextChanged.connect(lambda value: self._set_value("units", value))
        row.addWidget(self.units)
        row.addStretch()
        layout.addLayout(row)
        buttons = QHBoxLayout()
        buttons.setSpacing(4)
        for text, callback in (
            ("添加几何", self.add_regions),
            ("导入预览", self.inspect_geometry),
            ("移除", self.remove_region),
        ):
            button = QPushButton(text)
            button.setMinimumWidth(0)
            button.clicked.connect(callback)
            buttons.addWidget(button)
        layout.addLayout(buttons)
        self.geometry_table = _table(["区域", "几何文件"])
        header = self.geometry_table.horizontalHeader()
        header.setSectionResizeMode(0, QHeaderView.ResizeToContents)
        header.setSectionResizeMode(1, QHeaderView.Stretch)
        self.geometry_table.cellChanged.connect(self._geometry_changed)
        layout.addWidget(self.geometry_table, 1)

    def _build_naming_page(self, index) -> None:
        layout = QVBoxLayout(self._page(index))
        row = QHBoxLayout()
        row.addWidget(_button("添加选择", self.add_selection))
        row.addWidget(_button("移除选择", self.remove_selection))
        row.addStretch()
        layout.addLayout(row)
        layout.addWidget(_button("由选中面创建选择", self.add_selection_from_view))
        self.selection_table = _table(["区域", "选择", "选择器", "Patch", "边界"])
        self.selection_table.cellChanged.connect(self._selection_changed)
        layout.addWidget(self.selection_table, 1)

    def _build_interface_page(self, index) -> None:
        layout = QVBoxLayout(self._page(index))
        row = QHBoxLayout()
        row.addWidget(_button("添加交界面", self.add_interface))
        row.addWidget(_button("编辑交界面", self.edit_interface))
        row.addWidget(_button("移除交界面", self.remove_interface))
        row.addStretch()
        layout.addLayout(row)
        self.interface_table = _table(["名称", "A 侧", "B 侧", "运动", "共形"])
        layout.addWidget(self.interface_table)

    def _build_mesh_page(self, index) -> None:
        layout = QVBoxLayout(self._page(index))
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(6)
        group = QGroupBox("多面体")
        grid = QFormLayout(group)
        self.polyhedral_mode = QComboBox()
        self.polyhedral_mode.addItems(["关闭", "合并单元 (agglomerate)", "原生 (native)"])
        self.polyhedral_mode.currentIndexChanged.connect(self._polyhedral_changed)
        self.polyhedral_max_faces = QSpinBox()
        self.polyhedral_max_faces.setRange(4, 64)
        self.polyhedral_max_faces.setValue(16)
        self.polyhedral_max_faces.valueChanged.connect(self._polyhedral_changed)
        grid.addRow("策略", self.polyhedral_mode)
        grid.addRow("最大面数", self.polyhedral_max_faces)
        layout.addWidget(group)
        hint = QLabel("合并策略受最大面数限制（六面体合并后为 10 面）；原生策略生成节点对偶多面体，要求纯四面体网格，不要加棱柱层。")
        hint.setWordWrap(True)
        layout.addWidget(hint)
        self.mesh_table = _table(["区域", "算法", "全局尺寸", "最小尺寸", "多面体", "层选择", "层数", "首层", "总厚", "增长率"])
        self.mesh_table.cellChanged.connect(self._mesh_changed)
        layout.addWidget(self.mesh_table, 1)

    def _polyhedral_changed(self) -> None:
        strategy = ("none", "agglomerate", "native")[self.polyhedral_mode.currentIndex()]
        max_faces = self.polyhedral_max_faces.value()
        for region in self.data["regions"]:
            region["polyhedral"] = {
                "enabled": strategy != "none",
                "strategy": strategy,
                "max_faces": max_faces,
            }
        self._refresh_mesh()
        self._mark_dirty()

    def _sync_polyhedral_controls(self) -> None:
        """把当前区域配置回填到多面体控件，刷新时屏蔽信号避免误触发。"""
        regions = self.data.get("regions") or []
        polyhedral = regions[0].get("polyhedral", {}) if regions else {}
        strategy = polyhedral.get("strategy", "none")
        self.polyhedral_mode.blockSignals(True)
        self.polyhedral_max_faces.blockSignals(True)
        try:
            self.polyhedral_mode.setCurrentIndex({"none": 0, "agglomerate": 1, "native": 2}.get(strategy, 0))
            self.polyhedral_max_faces.setValue(int(polyhedral.get("max_faces", 16)))
        finally:
            self.polyhedral_mode.blockSignals(False)
            self.polyhedral_max_faces.blockSignals(False)

    def _build_generate_page(self, index) -> None:
        layout = QVBoxLayout(self._page(index))
        row = QHBoxLayout()
        row.addWidget(QLabel("输出目录"))
        self.output_edit = _line(str(Path.cwd() / "case"))
        row.addWidget(self.output_edit, 1)
        row.addWidget(_button("浏览", self.choose_output))
        layout.addLayout(row)
        controls = QHBoxLayout()
        self.generate_button = _button("生成网格", self.generate)
        self.cancel_button = _button("取消", self.cancel_job)
        self.retry_button = _button("重试", self.retry_job)
        self.cancel_button.setEnabled(False)
        self.retry_button.setEnabled(False)
        controls.addWidget(self.generate_button)
        controls.addWidget(self.cancel_button)
        controls.addWidget(self.retry_button)
        self.progress = QProgressBar()
        self.progress.setRange(0, 1)
        self.progress.setValue(0)
        controls.addWidget(self.progress, 1)
        layout.addLayout(controls)
        self.recipe_preview = QPlainTextEdit()
        self.recipe_preview.setReadOnly(True)
        layout.addWidget(self.recipe_preview)

    def _build_quality_page(self, index) -> None:
        layout = QVBoxLayout(self._page(index))
        row = QHBoxLayout()
        self.check_button = _button("运行校验（checkMesh 判据）", self.run_checks)
        self.check_button.setEnabled(False)
        row.addWidget(self.check_button)
        row.addStretch()
        layout.addLayout(row)
        self.quality_table = _table(["对象", "类型", "主要指标"])
        layout.addWidget(self.quality_table)

    def _build_export_page(self, index) -> None:
        layout = QVBoxLayout(self._page(index))
        group = QGroupBox("导出格式（生成时生效，也可对现有结果重新导出）")
        form = QFormLayout(group)
        self.export_checks = {}
        for key, text in (("solver", "自研求解器元数据"), ("polymesh", "OpenFOAM polyMesh"), ("cgns", "CGNS NGON/NFACE"), ("cgns_compat", "CGNS 固定单元")):
            check = QCheckBox(text)
            check.setChecked(key in {"solver", "cgns"})
            self.export_checks[key] = check
            form.addRow(check)
        layout.addWidget(group)
        self.export_button = _button("导出已生成网格", self.export_existing)
        layout.addWidget(self.export_button)
        layout.addWidget(_button("打开输出目录", self.open_output))
        layout.addStretch()

    def log(self, text: str) -> None:
        self.logs.appendPlainText(text)

    def _mark_dirty(self) -> None:
        if self.current_case is not None:
            self.stale = True
        self._refresh_preview()
        self._refresh_status()

    def _set_value(self, key, value) -> None:
        self.data[key] = value
        self._mark_dirty()

    def add_regions(self) -> None:
        paths, _ = QFileDialog.getOpenFileNames(self, "添加几何", "", "CAD (*.step *.stp *.brep)")
        for path in paths:
            number = len(self.data["regions"]) + 1
            name = f"region_{number}"
            while any(region["name"] == name for region in self.data["regions"]):
                number += 1
                name = f"region_{number}"
            self.data["regions"].append({
                "name": name,
                "geometry": {"path": path},
                "algorithm": "cartesian",
                "selections": [{"name": "walls", "selector": {"kind": "predicate"}, "patch_type": "wall", "bc_type": "wall"}],
                "sizing": {"global_size": 1.0, "min_size": 0.1},
                "polyhedral": {"enabled": False, "strategy": "none", "max_faces": 16},
            })
        self._after_edit()

    def remove_region(self) -> None:
        row = self.geometry_table.currentRow()
        if row < 0:
            return
        name = self.data["regions"][row]["name"]
        del self.data["regions"][row]
        self.data["interfaces"] = [item for item in self.data["interfaces"] if item["side_a"]["region"] != name and item["side_b"]["region"] != name]
        self.geometry_cache.pop(name, None)
        self._after_edit()

    def inspect_geometry(self) -> None:
        previews = {}
        face_names = {}
        self.problems.clear()
        for region in self.data["regions"]:
            try:
                path = Path(region["geometry"]["path"])
                if not path.is_absolute() and self.project_path is not None:
                    path = self.project_path.parent / path
                model = load_geometry(path, self.data["units"])
                if path.suffix.lower() in {".step", ".stp"}:
                    import pysmesh

                    brep = pysmesh.read_step_xde(str(path)).brep
                else:
                    brep = path.read_bytes()
                self.geometry_cache[region["name"]] = model
                previews[region["name"]] = (brep, model.length_unit)
                face_names[region["name"]] = {face.id: face.name for face in model.faces}
                self.log(f"导入 {region['name']}: {len(model.faces)} faces, bbox={model.bbox()}")
            except Exception as exc:
                self.problems.addItem(f"{region['name']}: {exc}")
        if previews:
            self.preview.show_geometry(previews, face_names)
            self.scene_label.setText(f"几何 {len(previews)} 个区域")
        else:
            self.scene_label.setText("几何未载入")
        self.statusBar().showMessage(f"已导入 {len(previews)} 个区域")

    def add_selection_from_view(self) -> None:
        """把视口里选中的几何面保存成命名选择，直接用于边界条件。"""
        faces = self.preview.selected_geometry_faces() if hasattr(self.preview, "selected_geometry_faces") else []
        if not faces:
            QMessageBox.information(self, "命名选择", "请先在视口里点选或框选几何面。")
            return
        regions = sorted({name for name, _ in faces})
        if len(regions) > 1:
            QMessageBox.warning(self, "命名选择", "选中的面跨越多个区域，请只选择同一区域的面。")
            return
        dialog = FaceSelectionDialog(len(faces), self)
        if dialog.exec() != QDialog.Accepted:
            return
        name, patch_type, bc_type = dialog.value()
        self._append_face_selection(regions[0], [face_id for _, face_id in faces], name, patch_type, bc_type)

    def _append_face_selection(
        self,
        region_name: str,
        face_ids: list[int],
        name: str,
        patch_type: str,
        bc_type: str,
    ) -> dict:
        region = next((item for item in self.data["regions"] if item["name"] == region_name), None)
        if region is None:
            raise ValueError(f"unknown region: {region_name}")
        base = name.strip() or "picked_faces"
        existing = {item["name"] for item in region.get("selections", [])}
        final = base
        suffix = 2
        while final in existing:
            final = f"{base}_{suffix}"
            suffix += 1
        selection = {
            "name": final,
            "selector": {"kind": "cad_face", "face_ids": sorted({int(face_id) for face_id in face_ids})},
            "patch_type": patch_type,
            "bc_type": bc_type,
        }
        region.setdefault("selections", []).append(selection)
        self._after_edit()
        self.log(f"由拾取创建命名选择 {region_name}/{final}: {len(selection['selector']['face_ids'])} 个面")
        return selection

    def add_selection(self) -> None:
        if not self.data["regions"]:
            return
        dialog = SelectionDialog(self.data["regions"], self)
        if dialog.exec() != QDialog.Accepted:
            return
        region_name, selection = dialog.value()
        region = next(item for item in self.data["regions"] if item["name"] == region_name)
        region["selections"].append(selection)
        self._after_edit()

    def remove_selection(self) -> None:
        row = self.selection_table.currentRow()
        if row < 0:
            return
        region_name = self.selection_table.item(row, 0).text()
        selection_name = self.selection_table.item(row, 1).text()
        region = next(item for item in self.data["regions"] if item["name"] == region_name)
        region["selections"] = [item for item in region["selections"] if item["name"] != selection_name]
        self.data["interfaces"] = [item for item in self.data["interfaces"] if not ((item["side_a"]["region"] == region_name and item["side_a"]["selection"] == selection_name) or (item["side_b"]["region"] == region_name and item["side_b"]["selection"] == selection_name))]
        self._after_edit()

    def add_interface(self) -> None:
        if len(self.data["regions"]) < 2:
            QMessageBox.information(self, "交界面", "至少需要两个区域。")
            return
        dialog = InterfaceDialog(self.data["regions"], parent=self)
        if dialog.exec() == QDialog.Accepted:
            self.data["interfaces"].append(dialog.value())
            self._after_edit()

    def edit_interface(self) -> None:
        row = self.interface_table.currentRow()
        if row < 0:
            return
        dialog = InterfaceDialog(self.data["regions"], self.data["interfaces"][row], self)
        if dialog.exec() == QDialog.Accepted:
            self.data["interfaces"][row] = dialog.value()
            self._after_edit()

    def remove_interface(self) -> None:
        row = self.interface_table.currentRow()
        if row >= 0:
            del self.data["interfaces"][row]
            self._after_edit()

    def _after_edit(self) -> None:
        self._mark_dirty()
        self._refresh_all()

    def _geometry_changed(self, row, column) -> None:
        if row >= len(self.data["regions"]):
            return
        region = self.data["regions"][row]
        if column == 0:
            region["name"] = self.geometry_table.item(row, column).text().strip()
        elif column == 1:
            region["geometry"]["path"] = self.geometry_table.item(row, column).text().strip()
        self._mark_dirty()
        self._refresh_tree()

    def _selection_changed(self, row, column) -> None:
        if row >= self.selection_table.rowCount():
            return
        region_name = self.selection_table.item(row, 0).text()
        old_name = self.selection_table.item(row, 1).data(Qt.UserRole)
        region = next((item for item in self.data["regions"] if item["name"] == region_name), None)
        if region is None or old_name is None:
            return
        selection = next((item for item in region["selections"] if item["name"] == old_name), None)
        if selection is None:
            return
        value = self.selection_table.item(row, column).text().strip()
        try:
            if column == 1:
                selection["name"] = value
            elif column == 2:
                selection["selector"] = json.loads(value)
            elif column == 3:
                selection["patch_type"] = value
            elif column == 4:
                selection["bc_type"] = value
        except ValueError as exc:
            self.problems.addItem(f"选择器无效: {exc}")
            return
        self._mark_dirty()

    def _mesh_changed(self, row, column) -> None:
        if row >= len(self.data["regions"]) or column == 0:
            return
        region = self.data["regions"][row]
        value = self.mesh_table.item(row, column).text().strip()
        try:
            if column == 1:
                region["algorithm"] = value
            elif column in {2, 3}:
                region["sizing"]["global_size" if column == 2 else "min_size"] = float(value) if value else None
            elif column == 5:
                if value:
                    region["boundary_layer"] = {"selection": value, "layers": 5, "growth_ratio": 1.2}
                else:
                    region["boundary_layer"] = None
            else:
                layer = region.setdefault("boundary_layer", {"selection": "", "layers": 5, "growth_ratio": 1.2})
                if column == 6:
                    layer["layers"] = int(value)
                elif column in {7, 8}:
                    layer["first_layer_height" if column == 7 else "total_thickness"] = float(value) if value else None
                elif column == 9:
                    layer["growth_ratio"] = float(value)
        except ValueError as exc:
            self.problems.addItem(f"网格参数: {exc}")
        self._mark_dirty()

    def _refresh_all(self) -> None:
        self.units.setCurrentText(self.data.get("units", "mm"))
        self._refresh_tree()
        self._refresh_geometry()
        self._refresh_selections()
        self._refresh_interfaces()
        self._refresh_mesh()
        self._refresh_preview()
        self._refresh_status()

    @staticmethod
    def _set_table(table, rows) -> None:
        table.blockSignals(True)
        table.setRowCount(len(rows))
        for row_index, values in enumerate(rows):
            for column, value in enumerate(values):
                item = QTableWidgetItem(str(value))
                table.setItem(row_index, column, item)
        table.blockSignals(False)
        table.resizeColumnsToContents()

    def _refresh_geometry(self) -> None:
        self._set_table(self.geometry_table, [(region["name"], region["geometry"]["path"]) for region in self.data["regions"]])

    def _refresh_selections(self) -> None:
        rows = []
        for region in self.data["regions"]:
            for selection in region.get("selections", []):
                rows.append((region["name"], selection["name"], json.dumps(selection["selector"], ensure_ascii=False), selection["patch_type"], selection["bc_type"]))
        self._set_table(self.selection_table, rows)
        # 写入 UserRole 也会触发 cellChanged，这里必须屏蔽，否则刷新面板会被当成用户编辑。
        self.selection_table.blockSignals(True)
        try:
            for row in range(self.selection_table.rowCount()):
                self.selection_table.item(row, 0).setFlags(self.selection_table.item(row, 0).flags() & ~Qt.ItemIsEditable)
                self.selection_table.item(row, 1).setData(Qt.UserRole, self.selection_table.item(row, 1).text())
        finally:
            self.selection_table.blockSignals(False)

    def _refresh_interfaces(self) -> None:
        self._set_table(self.interface_table, [(item["name"], f"{item['side_a']['region']}/{item['side_a']['selection']}", f"{item['side_b']['region']}/{item['side_b']['selection']}", item["motion"], item["conformity"]) for item in self.data["interfaces"]])

    def _refresh_mesh(self) -> None:
        rows = []
        for region in self.data["regions"]:
            layer = region.get("boundary_layer") or {}
            polyhedral = region.get("polyhedral") or {}
            strategy = polyhedral.get("strategy", "none")
            label = f"{strategy}({polyhedral.get('max_faces', 16)})" if strategy != "none" else "none"
            rows.append((region["name"], region.get("algorithm", "netgen"), region.get("sizing", {}).get("global_size") or "", region.get("sizing", {}).get("min_size") or "", label, layer.get("selection", ""), layer.get("layers", ""), layer.get("first_layer_height") or "", layer.get("total_thickness") or "", layer.get("growth_ratio", "")))
        self._set_table(self.mesh_table, rows)
        # 多面体由上方控件统一控制，表格单元格只做展示，避免两处配置互相覆盖。
        self.mesh_table.blockSignals(True)
        try:
            for row in range(self.mesh_table.rowCount()):
                item = self.mesh_table.item(row, 4)
                if item is not None:
                    item.setFlags(item.flags() & ~Qt.ItemIsEditable)
        finally:
            self.mesh_table.blockSignals(False)
        self._sync_polyhedral_controls()

    def _refresh_tree(self) -> None:
        self.tree.blockSignals(True)
        self.tree.clear()
        bold = QFont()
        bold.setBold(True)

        def group(title: str) -> QTreeWidgetItem:
            item = QTreeWidgetItem([title])
            item.setFont(0, bold)
            item.setFlags(item.flags() & ~Qt.ItemIsSelectable)
            return item

        geometry = group("几何")
        for region in self.data["regions"]:
            path = region.get("geometry", {}).get("path", "")
            child = QTreeWidgetItem([f"{region['name']}   ({Path(path).name})"])
            child.setData(0, Qt.UserRole, ("region", region["name"]))
            child.setToolTip(0, path)
            geometry.addChild(child)

        zones = group("区域 (Cell Zones)")
        for region in self.data["regions"]:
            child = QTreeWidgetItem([region["name"]])
            child.setData(0, Qt.UserRole, ("region", region["name"]))
            zones.addChild(child)

        boundaries = group("边界 (Boundary Zones)")
        for region in self.data["regions"]:
            parent = QTreeWidgetItem([region["name"]])
            parent.setData(0, Qt.UserRole, ("region", region["name"]))
            for selection in region.get("selections", []):
                child = QTreeWidgetItem([f"{selection['name']}   [{selection['patch_type']}]"])
                child.setData(0, Qt.UserRole, ("boundary", region["name"], selection["name"]))
                parent.addChild(child)
            boundaries.addChild(parent)

        interfaces = group("交界面 (Interfaces)")
        for interface in self.data["interfaces"]:
            child = QTreeWidgetItem([interface["name"]])
            child.setData(0, Qt.UserRole, ("interface", interface["name"]))
            interfaces.addChild(child)

        mesh = group("网格")
        if self.current_case is not None and (self.current_case / "manifest.json").exists():
            state = "配置已修改" if self.stale else "当前"
            child = QTreeWidgetItem([f"{self.current_case.name}   [{state}]"])
            child.setData(0, Qt.UserRole, ("case", str(self.current_case)))
            mesh.addChild(child)
        else:
            placeholder = QTreeWidgetItem(["未生成"])
            placeholder.setFlags(placeholder.flags() & ~Qt.ItemIsSelectable)
            mesh.addChild(placeholder)

        self.tree.addTopLevelItems([geometry, zones, boundaries, interfaces, mesh])
        self.tree.expandAll()
        self.tree.blockSignals(False)

    def _refresh_preview(self) -> None:
        if hasattr(self, "recipe_preview"):
            self.recipe_preview.setPlainText(json.dumps(self.data, ensure_ascii=False, indent=2))

    def _show_properties(self, current, previous=None) -> None:
        if current is None:
            return
        data = current.data(0, Qt.UserRole)
        if not data:
            self.property_edit.clear()
            self.property_edit.setProperty("object", None)
            return
        kind = data[0]
        item = None
        if kind == "region":
            item = next((item for item in self.data["regions"] if item["name"] == data[1]), None)
        elif kind == "interface":
            item = next((item for item in self.data["interfaces"] if item["name"] == data[1]), None)
        elif kind == "boundary":
            region = next((item for item in self.data["regions"] if item["name"] == data[1]), None)
            item = next((entry for entry in (region or {}).get("selections", []) if entry["name"] == data[2]), None)
        elif kind == "case":
            item = {"case": data[1], "stale": self.stale}
        self.property_edit.setPlainText(json.dumps(item, ensure_ascii=False, indent=2) if item else "")
        self.property_edit.setProperty("object", data if kind in {"region", "interface"} else None)

    def apply_properties(self) -> None:
        data = self.property_edit.property("object")
        if not data:
            return
        try:
            value = json.loads(self.property_edit.toPlainText())
            kind, old_name = data
            collection = self.data["regions"] if kind == "region" else self.data["interfaces"]
            index = next(index for index, item in enumerate(collection) if item["name"] == old_name)
            collection[index] = value
            self._after_edit()
        except Exception as exc:
            QMessageBox.warning(self, "属性错误", str(exc))

    def recipe(self) -> Recipe:
        return Recipe.model_validate(self.data)

    def load_recipe_dict(self, data: dict) -> None:
        value = json.loads(json.dumps(data))
        value.pop("gui", None)
        if value.get("geometry") and not value.get("regions"):
            value["regions"] = [{
                "name": "region",
                "geometry": value.pop("geometry"),
                "algorithm": value.pop("algorithm", "netgen"),
                "selections": value.pop("selections", []),
                "sizing": value.pop("sizing", {}),
                "boundary_layer": value.pop("boundary_layer", None),
                "polyhedral": value.pop("polyhedral", {"enabled": False, "strategy": "none", "max_faces": 16}),
            }]
        # 单区域 recipe 通常不写 regions/interfaces，界面刷新要求这两个键始终存在。
        value.setdefault("regions", [])
        value.setdefault("interfaces", [])
        self.data = value
        self.current_case = None
        self.stale = False
        self._refresh_all()
        self.preview.clear()
        if self.project_path is not None and any(
            region.get("geometry", {}).get("path") for region in self.data["regions"]
        ):
            self.inspect_geometry()

    def new_project(self) -> None:
        self.data = self._empty_project()
        self.project_path = None
        self.current_case = None
        self.geometry_cache.clear()
        self.preview.clear()
        self._refresh_all()

    def open_project(self) -> None:
        path, _ = QFileDialog.getOpenFileName(self, "打开项目", "", "MeshFlow (*.json)")
        if not path:
            return
        data = json.loads(Path(path).read_text(encoding="utf-8"))
        self.project_path = Path(path)
        self.load_recipe_dict(data)
        if data.get("gui", {}).get("output_dir"):
            self.output_edit.setText(data["gui"]["output_dir"])
        self.log(f"打开项目 {path}")

    def _write_project(self, path: Path) -> None:
        value = dict(self.data)
        value["gui"] = {"output_dir": self.output_edit.text()}
        path.write_text(json.dumps(value, ensure_ascii=False, indent=2), encoding="utf-8")
        self.project_path = path

    def save_project(self) -> None:
        path = str(self.project_path) if self.project_path else ""
        if not path:
            path, _ = QFileDialog.getSaveFileName(self, "保存项目", "project.meshflow.json", "MeshFlow (*.json)")
        if path:
            self._write_project(Path(path))
            self.log(f"保存项目 {path}")

    def choose_output(self) -> None:
        path = QFileDialog.getExistingDirectory(self, "输出父目录")
        if path:
            self.output_edit.setText(str(Path(path) / "case"))

    def _sync_exports(self) -> None:
        formats = [key for key, check in self.export_checks.items() if check.isChecked()]
        exports = []
        for key in formats:
            if key in {"cgns", "cgns_compat"}:
                exports.append({"format": key, "path": "mesh.cgns" if key == "cgns" else "mesh_compat.cgns"})
            elif key == "solver":
                exports.append({"format": key, "path": "solver"})
            elif key == "polymesh":
                exports.append({"format": key, "path": "exports/polyMesh"})
        self.data["export"] = exports

    def generate(self) -> None:
        self._sync_exports()
        try:
            self.recipe()
        except Exception as exc:
            self.problems.addItem(str(exc))
            QMessageBox.warning(self, "配置无效", str(exc))
            return
        out = Path(self.output_edit.text()).resolve()
        out.parent.mkdir(parents=True, exist_ok=True)
        recipe_path = self.project_path or out.parent / f"{out.name}.recipe.json"
        self._write_project(recipe_path)
        self.current_case = out
        self._start_process(["--recipe", str(recipe_path), "--out", str(out)], "generate")

    def export_existing(self) -> None:
        if not self.current_case or not (self.current_case / "manifest.json").exists() or self.stale:
            QMessageBox.warning(self, "导出", "请先生成与当前配置一致的网格。")
            return
        formats = [key for key, check in self.export_checks.items() if check.isChecked()]
        self._start_process(["--case", str(self.current_case), "--formats", ",".join(formats)], "export")

    def _start_process(self, arguments: list[str], operation: str) -> None:
        if self.process is not None:
            return
        self.last_args = arguments
        self.current_operation = operation
        self.completed_payload = {}
        self.output_buffer = ""
        self.process = QProcess(self)
        self.process.setProcessChannelMode(QProcess.MergedChannels)
        self.process.readyReadStandardOutput.connect(self._read_process_output)
        self.process.finished.connect(self._process_finished)
        self.generate_button.setEnabled(False)
        self.export_button.setEnabled(False)
        self.check_button.setEnabled(False)
        self.cancel_button.setEnabled(True)
        self.retry_button.setEnabled(False)
        self.progress.setRange(0, 0)
        self.log(f"启动独立进程: {sys.executable} -m meshflow.gui_worker {' '.join(arguments)}")
        self.process.start(sys.executable, ["-m", "meshflow.gui_worker", *arguments])

    def _read_process_output(self) -> None:
        text = bytes(self.process.readAllStandardOutput()).decode("utf-8", errors="replace")
        self.output_buffer += text
        lines = self.output_buffer.splitlines(keepends=True)
        self.output_buffer = "" if not lines or lines[-1].endswith(("\n", "\r")) else lines.pop()
        for raw in lines:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(EVENT_PREFIX):
                payload = json.loads(line[len(EVENT_PREFIX):])
                self.log(json.dumps(payload, ensure_ascii=False))
                if payload.get("event") == "completed":
                    self.completed_payload = payload
            else:
                self.log(line)

    def _process_finished(self, exit_code, exit_status) -> None:
        self._read_process_output()
        success = exit_code == 0 and self.completed_payload.get("event") == "completed"
        self.process.deleteLater()
        self.process = None
        self.generate_button.setEnabled(True)
        self.export_button.setEnabled(True)
        self.check_button.setEnabled(self.current_case is not None)
        self.cancel_button.setEnabled(False)
        self.retry_button.setEnabled(not success)
        self.progress.setRange(0, 1)
        self.progress.setValue(1 if success else 0)
        if success and self.current_operation == "generate":
            self.current_case = Path(self.completed_payload["case"])
            self.stale = False
            manifest = self.completed_payload["manifest"]
            self._show_quality(manifest.get("quality", {}))
            self.preview.show_case(self.current_case)
            self.scene_label.setText(f"网格 {self.current_case.name}")
            self.check_button.setEnabled(True)
            self._refresh_tree()
            self._refresh_status()
            self.workflow.set_states({index: "done" for index in range(5)})
            self.workflow.set_state(5, "active")
            self.workflow.setCurrentIndex(5)
            self.statusBar().showMessage("网格生成完成")
        elif success and self.current_operation == "check":
            self._show_checks(self.completed_payload.get("check_report", {}))
            self.workflow.set_state(5, "done")
            self.workflow.set_state(6, "active")
            self.statusBar().showMessage("校验完成")
        elif success:
            self.workflow.set_state(6, "done")
            self.statusBar().showMessage("导出完成")
        else:
            self.problems.addItem(f"任务失败，退出码 {exit_code}；可在生成页重试。")
            self.statusBar().showMessage("任务失败或已取消")
        self._refresh_status()
        self.status_task.setText(self.statusBar().currentMessage())
        self.job_finished.emit(success)

    def cancel_job(self) -> None:
        if self.process is not None:
            self.log("用户取消任务")
            self.process.kill()

    def retry_job(self) -> None:
        if self.last_args:
            if "--check" in self.last_args:
                operation = "check"
            elif self.last_args[0] == "--recipe":
                operation = "generate"
            else:
                operation = "export"
            self._start_process(self.last_args, operation)

    def _show_quality(self, quality: dict) -> None:
        self.problems.clear()
        rows = []
        for name, item in quality.get("regions", {}).items():
            rows.append((name, "区域质量", f"cells={item.get('cells')}, minV={item.get('min_volume', 0):.4g}, pass={item.get('pass')}"))
            if not item.get("pass"):
                self.problems.addItem(f"区域 {name} 质量检查失败")
        for name, item in quality.get("interfaces", {}).items():
            rows.append((name, "交界面", f"coverage={item.get('coverage', 0):.3%}, gap={max(item.get('max_gap_a', 0), item.get('max_gap_b', 0)):.4g}, sizeRatio={item.get('size_ratio', 0):.3g}"))
            if item.get("coverage", 0) < 0.98:
                self.problems.addItem(f"交界面 {name} 覆盖不足，请检查几何或选择器")
        self._set_table(self.quality_table, rows)

    def run_checks(self) -> None:
        if not self.current_case or not (self.current_case / "manifest.json").exists() or self.stale:
            QMessageBox.warning(self, "校验", "请先生成与当前配置一致的网格。")
            return
        self._start_process(["--case", str(self.current_case), "--check"], "check")

    def _show_checks(self, report: dict) -> None:
        rows = []
        for name, item in report.get("regions", {}).items():
            metrics = item.get("metrics", {})
            rows.append(
                (
                    name,
                    f"校验 {item.get('status')}",
                    f"nonOrtho={metrics.get('max_non_orthogonality', 0):.2f}°, "
                    f"skew={metrics.get('max_skewness', 0):.3f}, "
                    f"aspect={metrics.get('max_aspect_ratio', 0):.1f}, "
                    f"minV={metrics.get('min_cell_volume', 0):.3g}",
                )
            )
            if item.get("status") == "failed":
                self.problems.addItem(f"{name} 校验失败：存在硬性违规项")
            for violation in item.get("violations", []):
                rows.append(
                    (
                        name,
                        violation["severity"],
                        f"{violation['check']}={violation['value']:.6g} "
                        f"(limit {violation['limit']}) sample={violation.get('sample')}",
                    )
                )
                if violation["severity"] == "error":
                    self.problems.addItem(f"{name}: {violation['check']} 超出阈值")
        for name, item in report.get("interfaces", {}).items():
            rows.append(
                (
                    name,
                    "交界面校验",
                    f"coverage={item.get('coverage', 0):.3%}, gap={item.get('max_gap', 0):.4g}, "
                    f"sizeRatio={item.get('size_ratio', 0):.3g}, "
                    f"motion={item.get('motion')}/{item.get('resolved_conformity')}",
                )
            )
            if item.get("coverage", 0.0) <= 0.0:
                self.problems.addItem(f"交界面 {name} 覆盖为 0，无法耦合")
        self.quality_table.setRowCount(self.quality_table.rowCount() + len(rows))
        start = self.quality_table.rowCount() - len(rows)
        for offset, values in enumerate(rows):
            for column, value in enumerate(values):
                self.quality_table.setItem(start + offset, column, QTableWidgetItem(str(value)))
        self.quality_table.resizeColumnsToContents()

    def open_output(self) -> None:
        if self.current_case:
            QDesktopServices.openUrl(QUrl.fromLocalFile(str(self.current_case)))

    def showEvent(self, event) -> None:
        super().showEvent(event)
        QTimer.singleShot(0, self._apply_workspace_sizes)

    def closeEvent(self, event) -> None:
        if self.process is not None:
            self.process.kill()
            self.process.waitForFinished(3000)
        event.accept()


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv if argv is None else argv)
    app = QApplication(argv)
    app.setStyle("Fusion")
    app.setStyleSheet(_QSS)
    window = MeshMainWindow()
    for candidate in argv[1:]:
        path = Path(candidate)
        if path.exists():
            window.project_path = path
            window.load_recipe_dict(json.loads(path.read_text(encoding="utf-8")))
            break
    window.showMaximized()
    return app.exec()


if __name__ == "__main__":
    raise SystemExit(main())
