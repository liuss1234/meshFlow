# meshflow 原生程序架构

> 范围：`native/` 下的 C++20 核心、CLI 与 Qt6 GUI。
> 配套阅读：[HANDOFF.md](../HANDOFF.md)（构建/测试/运行/踩坑）、[QUICKSIZE.md](QUICKSIZE.md)（自动尺寸边界）。
> 本文只讲结构与契约；具体阈值和构建命令不重复。

---

## 1. 定位

`meshflow` 把 CAD（STEP/BREP）变成 CFD 可用的体网格，并输出 polyMesh / CGNS / VTK：

```
配方(JSON) → 几何导入 → 尺寸场 → 表面/体网格 → 边界层 → 对偶/聚合 → 质量校验 → 导出与清单
```

三个硬性产品约束（贯穿所有模块，改代码前必须遵守）：

1. **多区域以非共形为主**；交界面插值权重归求解器，网格器不算。
2. `sliding + auto` 必须非共形；强制 `conformal` 但拓扑不支持时必须**明确失败**。
3. 不支持的能力必须明确报错或告警，**禁止静默降级**。

---

## 2. 分层架构

```
┌──────────────────────────────────────────────────────────────────┐
│ 前端层                                                            │
│   CLI (src/cli/main.cpp)          Qt GUI (src/gui/*)             │
│   ─ 命令分发、批处理               ─ MainWindow / Workflow /      │
│     文本报告                          Viewport / Section / Icons  │
└───────────────────────────┬──────────────────────────────────────┘
                            │ 只通过 meshflow_core 公共头文件调用
┌───────────────────────────▼──────────────────────────────────────┐
│ 调度层  runner.hpp / runner.cpp                                   │
│   run_recipe()  ── 单区域 / 多区域、交界面诊断、共形装配、清单     │
└───────────────────────────┬──────────────────────────────────────┘
                            │
┌───────────────────────────▼──────────────────────────────────────┐
│ 生成层  meshing.hpp + 内部 backend.hpp + polyhedral.hpp           │
│   ── backend::SizeField（唯一尺寸来源）                            │
│   ── 四条体网格路径（freeform / plate-sweep / round / 无层核心）    │
│   ── 边界层棱柱族（layer_core / prism / round / freeform / ...）    │
│   ── 对偶与聚合（dual* / polyhedral / improve / layer_dual）        │
│   ── 外部后端隔离进程（backend.cpp QProcess → backends/worker.py）  │
└───────────────────────────┬──────────────────────────────────────┘
                            │
┌───────────────────────────▼──────────────────────────────────────┐
│ 存储与几何基础                                                    │
│   mesh.hpp / polymesh.hpp / geometry.hpp                          │
│   ── PolyMesh 容器、OpenFOAM 读写、层记录 sidecar                  │
│   ── OCCT 导入、面记录、三角化（TopoDS 不外泄）                    │
└───────────────────────────┬──────────────────────────────────────┘
                            │
┌───────────────────────────▼──────────────────────────────────────┐
│ 校验与导出                                                        │
│   checks.hpp (15+ 判据、结构化报告)                                │
│   export.hpp (CGNS poly/qflux/compat、VTK)                        │
└──────────────────────────────────────────────────────────────────┘
```

横切模块：

| 模块 | 位置 | 职责 |
| --- | --- | --- |
| 配方契约 | `recipe.hpp/.cpp` | JSON → `Recipe`，校验失败抛异常 |
| 尺寸建议 | `size_hint.hpp`（纯头文件） | CAD 空间启发式推荐，无 Qt/Gmsh 依赖 |
| 后端路由 | `providers.hpp/.cpp` | 路由描述、插件发现与指纹校验、CPU 诊断策略 |
| 路径工具 | `paths.hpp` | UTF-8 ↔ `std::filesystem::path`（Windows 为 UTF-16） |

---

## 3. 模块清单

### 3.1 核心库 `meshflow_core`

| 源文件 | 行数 | 职责 |
| --- | --- | --- |
| `runner.cpp` | 1544 | 配方执行、单/多区域、交界面诊断、共形装配、导出清单 |
| `checks.cpp` | 1183 | 质量判据与报告、阈值 JSON 读取 |
| `freeform.cpp` | 1091 | 自由曲面边界层铺列（楔形单元 + 终止区） |
| `polygon_layers.cpp` | 1070 | 平滑壁面完整棱柱列合并为多边形壁面单元 |
| `polymesh.cpp` | 674 | polyMesh 读写、`from_cells`、`build_cells`、patch 聚合、层 sidecar |
| `geometry.cpp` | 616 | OCCT 导入、面指纹、实体选择、三角化 |
| `recipe.cpp` | 496 | 配方解析与语义校验 |
| `improve.cpp` | 478 | 生成期内点移动与单元对修复（禁止读回/评估时调用） |
| `dual_grading.cpp` | 466 | 对偶网格分级、裁剪修复、patch 平衡、核心改进 |
| `export.cpp` | 427 | CGNS（poly/qflux/compat）与 VTK 写出 |
| `gmsh_adapter.cpp` | 402 | gmsh 表面/体网格适配与面→CAD 映射 |
| `meshing.cpp` | 392 | **体网格总入口**与四条路径分支 |
| `prism.cpp` | 389 | 棱柱边界层间隙预算、列检查、扫掠 |
| `layer_core.cpp` | 381 | 棱柱核心层的图聚合打包 |
| `cli/main.cpp` | 374 | CLI 子命令分发 |
| `backend.cpp` | 371 | 后端进程通信、尺寸场、三角化填充、哈希签名 |
| `pins.cpp` | 328 | 销钉/弯管收口专用铺层 |
| `dual.cpp` | 317 | 顶点对偶、受保护对偶、非结构对偶 |
| `round.cpp` | 314 | 圆管/环隙/弯头棱柱层与 `use_freeform` 判定 |
| `layer_dual.cpp` | 282 | 层残差平衡、壁面列打包、盖面重建 |
| `mesh.cpp` | 201 | 几何基元、体积/质心、面绕向、单元类型推断 |
| `local_balance.cpp` | 173 | 局部平衡残差修正 |
| `providers.cpp` | 149 | 路由表、插件目录发现与签名、运行时选项 |
| `polyhedral.cpp` | 104 | `agglomerate_cells`：相邻单元对凸性/非正交/`max_faces` 检查与聚合 |
| `imprint.cpp` | 78 | 表面网格印记（局部尺寸、disk/site 约束） |
| `dual_joint.cpp` | 1681 | 联合核修复、共享盖面、边界尺寸匹配、内部接口协调 |
| `no_gmsh.cpp` | 10 | `MESHFLOW_WITH_GMSH=OFF` 时的空实现替身 |

> 注：`dual_joint.cpp` 与 `meshing.cpp` 是当前体量最大的两个核心实现；改动它们前先读对应头文件注释。

### 3.2 GUI 库 `meshflow_widgets`

| 文件 | 行数 | 职责 |
| --- | --- | --- |
| `gui/MainWindow.cpp/.hpp` | 1938 | 主窗口：Ribbon、模型树、视口容器、质量面板、属性、区域选择、后台任务 |
| `gui/Workflow.cpp/.hpp` | 1010 | 10 步向导：Import/Local/Surface/Describe/Boundaries/Regions/Layers/Volume/Quality/Export |
| `gui/Viewport.cpp/.hpp` | 657 | OpenGL 渲染、相机、拾取、分组隐藏、剖切显示 |
| `gui/Section.cpp/.hpp` | 109 | 轴向剖切 |
| `gui/Icons.cpp/.hpp` | 72 | 图标资源 |
| `gui/GeometryHints.hpp` | 74 | 可选签名配置（周期面/实体提示） |
| `gui/main_gui.cpp` | 109 | 入口与调试参数 |

视口左键轨道旋转采用模型跟随鼠标（抓取旋转）语义：向右拖动时相机向左绕、模型向右转；向下拖动时相机抬高、模型向下转，与右键平移的内容跟随方向一致。俯仰限制约 ±89°，Top 极点暂不跨越翻转。Top 预设的 yaw/up 与轨道近俯视姿态对齐，避免首次拖动发生 90° 滚转跳变。视口采用正交投影，右键/中键平移只移动 target 并按屏幕像素 1:1 平移，不改变 yaw/pitch/up，因此不存在透视视差导致的轻微旋转；滚轮缩放对任意视图均以鼠标位置为中心，保持指针下的世界点固定。

### 3.3 构建目标

```
meshflow_core (静态库)
 ├─ meshflow      (CLI 可执行)
 ├─ meshflow_widgets (静态库：Qt Widgets + OpenGLWidgets)
 │   ├─ meshflow_gui (WIN32 可执行)
 │   ├─ gui_size_tests
 │   ├─ gui_pick_tests
 │   ├─ gui_workflow_tests
 │   └─ gui_run_tests
 └─ 各核心测试可执行（core/polymesh/recipe/geometry/checks/export/runner/
    bend_pin_layers/round_layers/prism/freeform_layers）
```

`meshflow_core` **PRIVATE** 依赖 `Qt6::Core`（仅用于 `QProcess` / `QCryptographicHash` / `QFileInfo` 与后端进程通信），不依赖 GUI。编译期宏 `MESHFLOW_PROVIDER_FILE` 指向 `backends/worker.py` 绝对路径。

---

## 4. 数据契约

### 4.1 主链路对象

| 对象 | 产生者 | 关键字段 | 消费者 |
| --- | --- | --- | --- |
| `Recipe` | `load_recipe()` | geometry/regions、selections、sizing、boundary_layer、polyhedral、backend、interfaces、export | 全链路 |
| `GeometryModel` | `load_geometry()` | `shape`、`faces[]`（面积/质心/bbox/指纹/半径/轴向）、`solids[]`、`length_unit` | 选面、尺寸场、表面网格 |
| `SizeField` | `backend::sizes()` | 全局/最小、局部面尺寸、`SizingDisk`、`sites`、`portal id`、分级参数 | 表面网格、体填充、 imprint |
| `MeshResult` | `generate_mesh()` | `PolyMesh`、`PrismStats`、`GradingStats`、`agglomeration`、`backend_json`、warnings | runner、GUI |
| `PolyMesh` | 生成 / `read_polymesh()` | points/faces/cells/patches、`boundary_lookup`、`patch_types`、层 sidecar 字段 | 校验、导出、GUI |
| `CheckReport` | `check_mesh()` | status/pass、criteria、topology、metrics、cell_quality、violations、worst | runner 写盘、GUI 质量面板 |
| `RunResult` | `run_recipe()` | ok、job_id、统计、warnings、artifacts、quality | CLI/GUI 收尾 |

### 4.2 单位

- `GeometryModel` 内部保存 CAD 单位，`length_unit` 表示 1 几何单位等于多少米。
- STEP 走 OCCT 默认毫米（`length_unit = 0.001`）；BREP 用配方声明的单位。
- 进入 `PolyMesh` 前统一乘 `model.length_unit` 转成米。
- 边界层厚度在配方里按 CAD 单位给出，插入时由 `insert_prisms(..., unit_m)` 换算。

### 4.3 索引语义（硬约束）

- `Face.nodes` 是全局点索引。
- `Cell.faces` 与 `cell_local_faces(cell)` 返回的节点**已是全局点索引**；`Cell.faces` 非空时直接返回，不得再用 `cell.nodes[...]` 二次映射。
- `boundary_lookup` 的键是**排序后的节点索引**；`patch_types` 映射 patch 名 → `(patch_type, bc_type)`。
- 读回 polyMesh 时 `build_cells` 会把全局面表写进 `cell.faces`，并推断单元类型。

### 4.4 PolyMesh 私有扩展

`PolyMesh` 同时承载生成期元数据，全部绑定最终面/单元编号：

| 字段 | 用途 |
| --- | --- |
| `requested_layers` | 请求层数 |
| `layer_depths` | 边界面 → 计划层数 |
| `transition_cells` | 过渡层单元集合 |
| `polygon_stacks` | 多边形壁面栈（cells/bases/caps） |
| `polygon_layer_cells` | 多边形壁面单元集合 |

这些数据写出到 `constant/polyMesh/meshflowLayers`（非 OpenFOAM 标准文件）。读回旧网格时缺失则保持为空，不参与质量判定。

---

## 5. 生成管线

### 5.1 总流程（`meshing.cpp::generate_impl`）

```
init 校验（尺寸、单实体约束、边界层选择）
  ↓
backend::sizes()  ── 唯一尺寸来源
  ↓
表面三角化（gmsh provider 或 OCCT）
  ↓
按配方分支（见 5.2）
  ↓
单位换算 → providers::capture("parent") → backend::signature
  ↓
对偶 / 聚合 / 插入棱柱层
  ↓
providers::capture("final") → backend::record 诊断
```

### 5.2 四条体网格路径

| 路径 | 判定条件 | 入口 | 特点 |
| --- | --- | --- | --- |
| 自由曲面层 | `use_freeform(model, layer)` | `generate_freeform()` | 楔形单元铺列，允许局部减层；`plan_layers` 生成前沿 |
| 平面扫掠 | 全部 CAD 面为 `plane` 且有边界层 | `preflight_planar` → `plate_core` → `insert_prisms` | 狭缝改用最小局部尺寸；`sweep_strategy = "plate-sweep"` |
| 环隙/圆管 | 曲面 + 边界层 + `use_dual` | `generate_round()`（内部可转 `generate_bend` / `generate_pins`） | 要求 native dual；含弯头/销钉专用分支 |
| 无边界层 | 无 `boundary_layer` | `fill` / `occ` → 对偶或聚合 | 对偶前可做 `improve_interior` / `repair_volume_jumps` |

共同约束：
- 前三条路径要求 `model.solids.size() == 1`。
- 边界层只能长在 `wall` 选择上；非 wall/port 面直接抛 `std::invalid_argument`。
- `engine.volume == "netgen"` 或 `ext-*` 走外部后端进程，否则走 gmsh 或本地 surface 路径。
- `engine.dual == "foam14"` 只支持无层四面体母网 + native 多面体输出。
- `engine.volume == "gmsh-dual"` 是无层多面体引擎路径：要求 polyhedral 请求且 `strategy != "agglomerate"`，由 `GmshAdapter::volume` 调用 gmsh 5 `DualMesh` 插件直接输出多面体（默认重心对偶，`backend.parameters.voronoi=1` 切 Voronoi）。母网必须同时关闭 `Mesh.Optimize` 与 `Mesh.OptimizeNetgen`，否则插件会产生重复顶点/退化多面体；`gmsh_dual_mesh()` 将 `getPolyhedra`/`getPolygons` 转为 `PolyMesh`，棱边处未分类边界对偶面按最近 CAD 面补齐并记录告警计数。
- `gmsh-dual` 的**实验边界层模式**仅由 `backend.parameters.boundary_layer=1` + 配方 `boundary_layer` 同时存在触发（`providers::gmsh_dual_boundary_layer`）；`providers::validate` 在无开关时保持原有“不支持层”拒绝，并在开关与配方层段不一致时明确失败。`meshing.cpp` 对实验模式跳过原生 `use_freeform`/`generate_round`/`plate_core`/`insert_prisms` 分支，由 `GmshAdapter` 在 `generate(3)` 后按 `layer_spacing()` 把首层/总厚、`growth_ratio`、`layers` 计算成 CAD 单位的 `Size`/`Ratio`/`Thickness`，只对 wall 选择映射的 gmsh 表面设置 `BoundaryLayer` 的 `Surfaces`（单体积 `Volumes`，`SmoothingLayers=3`、`HighOrder=1`），随后调用 `DualMesh`。实验模式拒绝 `honeycomb`/`polygon_walls`/`terminate_at_features` 与非 `strict` 碰撞模式；输出纯多面体并设置 `MeshResult.layer_mode="dualized-polyhedra"`，`runner.cpp` 用 `dualized_layer_criteria()` 检查（关闭凹多边形面 `face_twist` 告警、非正交告警 70°、长宽比上限 1e5，其余硬失败不变）且不调用 `check_mesh(..., target_layers, walls)`。

### 5.3 对偶与聚合

| 能力 | 入口 | 调用时机 |
| --- | --- | --- |
| 顶点对偶 | `vertex_dual()` | 有边界层的对偶 |
| 受保护对偶 | `guarded_dual()` | 无层对偶，保护不支持的边界角 |
| 内部优化 | `improve_interior()` / `repair_volume_jumps()` / `repair_pairs()` | **仅生成期**，读回与质量评估禁止调用 |
| 分级 | `grade_dual()` / `repair_clipped_dual()` / `balance_patch_dual()` / `improve_joint_core()` | 无层 native dual 后 |
| 聚合 | `agglomerate_cells()` / `pack_layer_core()` | 默认多面体 / 层核心打包 |
| 尺寸匹配 | `match_boundary_sizes()` | 多区交界面的边界尺寸协调（CLI `match-size`） |

### 5.4 多区域流程（`runner.cpp`）

```
run_recipe
 ├─ 单区域：见 5.1
 └─ run_multiregion_impl
      ├─ 每区域独立 load_geometry → resolve_selections → generate_mesh
      ├─ label_interface_patches()：交界面 selection 对应的边界 patch 重命名 <iface>_a / _b
      ├─ diagnose_interface()：AABB 层次包围盒加速的质心到三角面最近距离，算 coverage / gap / size_ratio
      ├─ naturally_conformal()：量化坐标集合比对（容差 = bbox 对角线 × 1e-8）
      ├─ 强制 conformal 且不匹配 → 明确失败
      ├─ 全部共形 → assemble_conformal() 合并点/单元、校验内部面增量
      └─ 写 regions/、assembly/、interfaces.json、solver/、各区域 CGNS、quality.json、manifest.json
```

交界面语义：`sliding` 恒非共形；`mrf`/`fixed` + `auto` 拓扑允许时共形；`interfaces.json` 中 `exchange.weights_owner = "solver"`、`face_intersection = false`。

gmsh 六面体路径：`backend.volume = "gmsh-hybrid"` 使用 gmsh rtree3d + 3D recombination，`getElementsByType(140)` 的零体积 Trihedron 用于定位四边形-双三角形非共形界面，`split_hybrid_interfaces()` 将四边形侧拆成两个共形三角形面并转为 polyhedron 单元；`backend.volume = "gmsh-hex"` 使用 `Mesh.SubdivisionAlgorithm=2` 输出纯六面体。两条路径在适配器内读取三角形/四边形混合边界面，跳过母网签名和原生对偶/聚合。

GUI 多区域导入入口：`MainWindow::importMultiRegion`（Ribbon「多区域网格」及多实体导入对话框的「多区域」选项）调用 `split_solid_models()` 从已加载几何拆分单实体模型，再由 `plan_multi_region()` 按重合 CAD 面自动配对 `fixed + auto` 交界面、生成接口/壁面命名选择与推荐尺寸的多区域配方，随后复用现有 `run_recipe` 多区域流程并在视口上方按 `meshflow-zones.json` 切换区域。

---

## 6. 后端与 Provider

### 6.1 两条实现路线

| 路线 | 条件 | 机制 |
| --- | --- | --- |
| 进程内 gmsh | `MESHFLOW_WITH_GMSH=ON` 且 `surface == "gmsh"` | `gmsh_adapter.cpp` 直接调用 libgmsh；`volume == "gmsh-dual"` 走内置 `DualMesh` 插件 |
| 外部后端 | `volume == "netgen"` / `ext-*` / `dual == "foam14"` | `backend.cpp` 用 `QProcess` 启动 `MESHFLOW_BACKEND_PYTHON`（必须绝对路径可执行），跑 `backends/worker.py` |

`gmsh-dual` 不走 `backend::signature`（结果不是四面体母网）；manifest 的 backend trace 记录 `volume=gmsh-dual`、`dual=gmsh-dualmesh-voronoi`、`plugin=DualMesh`、`parent_tets`、`polyhedra`、`polygons`、`voronoi`。实验边界层模式另记录 `layer_mode=dualized-polyhedra`、`boundary_layer_plugin=BoundaryLayer`、`boundary_layer_sequence=BoundaryLayer->DualMesh`、`parent_prisms/parent_hexes/parent_pyramids/parent_cells`、`bl_volume`、`bl_surfaces`、`bl_layers`、`bl_size`、`bl_ratio`、`bl_thickness`、`bl_smoothing_layers`；manifest 的 `stats.meshing.layer_mode`、`stats.polyhedral.layer_mode`、`quality.layer_mode` 与 `quality_checks.json.layer_mode` 同步标记。

外部后端协议：
- 输入 `request.json`（`op`、参数、`size` 等），输出 `result.json`。
- 必须带 `ok`、`engine`、`seconds`、`diagnostics` 等回执字段。
- 超时 900 s，失败直接抛异常，**无回退**。
- `MESHFLOW_BACKEND_PYTHON` 必须绝对路径且可执行，否则明确报错。

### 6.2 编译期可选

- `MESHFLOW_WITH_GMSH=OFF` → 编 `no_gmsh.cpp`，`providers::routes()` 把 gmsh 路由标记为不可用。
- 插件目录 `MESHFLOW_TRUSTED_PLUGINS`：只接受 `ext-*` 命名、清单与入口 `.py` SHA-256 匹配的 stage；协议 `meshflow.stage/1`。

### 6.3 可追溯凭证

- `manifest.json` 记录 `parent_sha256`、`skin_sha256`、`protocol`、`backend` 统计。
- 外部后端会校验回执字段，不一致抛 `invalid stage receipt`。
- 改后端或几何映射时，这些字段同步演进。

---

## 7. GUI 架构

### 7.1 分工

| 组件 | 职责 | 不做什么 |
| --- | --- | --- |
| `MainWindow` | 组装 Ribbon/模型树/视口/底部标签页、区域选择、属性面板、后台任务调度、**承接 Workflow 信号** | 不直接跑 OCCT/gmsh |
| `Workflow` | 10 步向导 UI、尺寸推荐、局部加密、边界层控制 | 不调用 runner，只发信号 |
| `Viewport` | OpenGL 渲染、轨道相机、CPU 射线拾取、分组隐藏/隔离、剖切显示 | 不持有网格数据副本之外的业务逻辑 |
| `Section` | 轴向剖切面计算 | — |
| `GeometryHints` | 可选 `geometry-hints.json` 签名校验 | 不提供尺寸/引擎 |

### 7.2 线程模型

- 长任务统一走 `MainWindow::background(label, work)`：`std::jthread` 执行，完成后通过队列回调回 UI 线程；`setBusy()` 禁用相关 action 并显示进度条。
- 关闭窗口时 `closeEvent` 等待/停止后台线程。
- 禁止在 GUI 主线程调用 OCCT / gmsh / 外部后端。

### 7.3 Workflow 信号协议

```
importRequested(path)                      → MainWindow 导入几何
surfaceRequested(recipe)                   → generateSurface()
volumeRequested(recipe, output)            → generateVolume()
qualityRequested()                         → 质量检查
exportRequested(vtk)                       → exportMesh()
revertRequested(showSurface)               → 回退显示
faceSelected(group) / previewWalls(groups)  → 视口联动
```

所有信号由 `MainWindow` 接到后台任务；`Workflow` 自身可独立构造（`standalone_`），便于测试。

### 7.4 模型树与选择

- 模型树两列（名称 / 详情）：网格统计、边界 Patch、命名选择。
- 命名选择来自区域 `names.json` 的 `selections`（`face_ids` / `face_names`）；交界面通过 `interfaces.json` 的 `side_a.patch` / `side_b.patch` 映射到重命名后的 patch。
- 树节点 `data(0, Qt::UserRole)` 存单 group，`kGroupsRole = Qt::UserRole+1` 存多 group 列表；支持一次高亮/隔离多个 patch。
- 视口拾取与树选择双向联动；`isolateTreeSelection()` 隐藏其它组，`showAllGroups()` 恢复。

### 7.5 质量报告

- 底部标签页「运行日志 / 质量报告」。
- 质量报告由 `CheckReport` 结构化生成：总览、拓扑与规模、关键质量指标、按单元类型统计、壁面边界层几何实测、违例明细、最差实体。
- 双击条目 `locateQuality` 定位到对应面/单元；「另存 JSON」直接写 `CheckReport::to_json()`。
- 检查完成后自动切到报告页并更新 statusBar；不再使用模态成功/失败弹窗。

### 7.6 GUI 调试参数

| 参数 | 作用 |
| --- | --- |
| `--smoke` | 离屏冒烟，800 ms 后退出 |
| `--check` | 启动后自动触发质量检查 |
| `--grab <png>` | 截图后退出 |
| `--widget <name>` | 截图目标（ribbon/modelTree/qualityTree/bottomTabs/viewport） |
| `--tab <index>` | 切换 Ribbon 页 |
| `--section` / `--cutaway` | 剖切模式 |
| `--axis <x\|y\|z>`、`--at-mm <位置>` | 剖切轴与位置 |
| `--patch <name>` | 打开指定 patch 视图 |

---

## 8. 错误处理与失败语义

| 场景 | 行为 |
| --- | --- |
| 配方 JSON 语法/类型错误 | `std::runtime_error` |
| 配方语义校验失败 | `std::invalid_argument` |
| 尺寸非法（`min < 0` 或 `min > global`） | `std::invalid_argument` |
| 多实体未指定 `solid_id` | `std::invalid_argument`，不自动拼接接触面 |
| 边界层选择为空或非 wall 面 | `std::invalid_argument` |
| 强制 `conformal` 拓扑不支持 | 明确失败，不降级 |
| 外部后端缺失/超时/回执不匹配 | `std::runtime_error`，无回退 |
| 不支持算法（如 `cartesian`） | 明确 warning 或报错，不静默 |
| 质量不通过 | 仍然落盘报告与 `manifest.json`，`status = failed`，返回 `RunResult` |

`manifest.json` 始终记录 `status`、`warnings`、`versions`、`stats`、`artifacts`（含 SHA-256）。

---

## 9. 构建与测试速查

完整命令见 [HANDOFF.md](../HANDOFF.md)。此处只列结构：

- CMake 选项：`MESHFLOW_BUILD_CLI`、`MESHFLOW_BUILD_GUI`、`MESHFLOW_WITH_GMSH`。
- 依赖：OCCT 7.9、nlohmann-json、Qt6 Core/Widgets/OpenGLWidgets、gmsh 5.0.0（本机 UCRT64 源码构建，路径见 `CMakeLists.txt` 的 `MESHFLOW_GMSH_*`）、CGNS 4.5。
- 测试共 18 项：`gui_smoke`、`gui_size`、`gui_pick`、`gui_pick_hidpi`、`gui_workflow`、`gui_run`、`core`、`polymesh`、`recipe`、`geometry`、`checks`、`export`、`runner`、`bend_pin_layers`、`round_layers`、`prism`、`freeform_layers`、`cli`。测试带 `unit`/`mesh`/`gui`/`cli` 标签，可 `ctest -j 8` 并行运行。
- GUI 测试统一 `QT_QPA_PLATFORM=offscreen`；带几何参数的测试从 `examples/polyhedra/*.recipe.json` 读取。

---

## 10. 扩展指南

### 10.1 新增一种生成策略

1. 若属于体网格分支：在 `meshing.cpp::generate_impl` 增加判定与调用，保持「不支持即报错」语义。
2. 若产生新的 `PrismStats` / `GradingStats` 字段，同步 `runner.cpp` 的 JSON 记录与 `manifest.json`。
3. 新增内部头文件放 `src/`（如 `round.hpp` 风格），不要污染 `include/meshflow/` 公共接口；公共接口只在需要跨模块复用时暴露。
4. 更新 `meshing.hpp` 的 `MeshResult` 或新增结果结构体，并补测试。

### 10.2 新增 CLI 子命令

- 在 `src/cli/main.cpp` 写 `command_xxx()`，在 `main()` 分发链加分支，同步 `usage()`。

### 10.3 新增 GUI 功能

- `MainWindow::buildUi()` 创建 action 并放入对应 Ribbon `QGroupBox`。
- 长任务必须走 `MainWindow::background()`；不要在 GUI 槽里直接调 `run_recipe` / `check_mesh` / `export_*`。
- 在 `test_gui_run.cpp` 或 `test_gui_workflow.cpp` 中按 action 文本触发，防止回归。

### 10.4 新增导出格式

- `export.hpp` 声明，`runner.cpp` 的 `export_specs` 分发处接入。
- 多区域导出注意 zone 名唯一化与多区 CGNS 的 section 校验。

---

## 11. 架构债务（已知，改动时留意）

| 问题 | 位置 | 影响 | 建议 |
| --- | --- | --- | --- |
| `generate_impl` 是单函数分支树 | `meshing.cpp` | 约 160 行、4 条路径、7 处 throw；加第五条路径会继续膨胀 | 抽成策略工厂，每条路径独立实现 |
| `PolyMesh` 职责过载 | `polymesh.hpp` | 同时是网格容器、边界命名表、层记录、对偶栈；通用契约与私有语义混在一起 | 将生成期元数据收进独立的 `MeshGenerationMeta`，`meshflowLayers` 读写解耦 |
| 核心库 PRIVATE 依赖 Qt | `CMakeLists.txt` / `backend.cpp` | 纯 CLI 也拖 Qt6::Core | 抽出进程/哈希薄封装，或用标准库替换 |
| 外部后端协议刚性 | `backend.cpp` / `backends/worker.py` | `protocol`、`parent_sha256`、`skin_sha256` 三方锁定，改一侧需同步演进 | 显式协议版本协商与兼容矩阵 |
| `dual_joint.cpp` 体量大 | `src/dual_joint.cpp` | 1681 行，职责交叉（修复/共享盖面/尺寸匹配/内部接口） | 按职责拆分，先补特征测试再动 |
| 历史案例复现依赖环境变量 | `MESHFLOW_BACKEND_PYTHON` 等 | 换机器或路径变化时外部后端不可用 | 在 CLI/GUI 显式报告不可用原因（已部分具备） |

---

## 12. 与 Python 参考实现的关系

- `meshflow/src/meshflow/` 只作为**行为与阈值基线**（判据阈值、patch 命名、输出字段）。
- 新功能一律加在 `native/`；Python 侧不跟进。
- 对比案例在 `case/`；演示几何在 `meshflow/.demo/`。
- Python 的 `models.py` 仍是配方字段语义的参考来源，但 `native/include/meshflow/recipe.hpp` 为权威实现。
