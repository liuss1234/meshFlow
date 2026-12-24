# meshflow 交接文件

> 最后更新：2026-12-23
> 当前状态：**已接管下游分支并升级到 gmsh 5.0.0**，`native/CMakeLists.txt` 显式指向 `C:/Users/25832/Desktop/gmsh2/gmsh-5.0.0/install-ucrt64`；下游镜像 `D:\MeshFlow-QuickSize01\native` 仍停留在 gmsh 4.15，不再与本仓库逐文件一致
> 验证结果：全量构建通过，`ctest` **18/18 通过**（串行约 80 s；8 核 `ctest -j 8` 约 40 s）

---

## 1. 三十秒了解项目

`meshflow` 是从 CAD 到 CFD 网格的工具链：STEP/BREP → 曲面/体网格 → 边界层 → 多面体聚合 → 质量校验 → polyMesh / CGNS。

| 目录 | 角色 | 状态 |
| --- | --- | --- |
| `native/` | **唯一源码主线**（C++20 核心 + CLI + Qt6 GUI） | 开发目标 |
| `meshflow/src/meshflow/` | Python 参考实现 | 只作行为对照，不再演进 |
| `meshflow/.demo/` | 演示几何与配方 | 回归用 |
| `D:\MeshFlow\` | 发布/回归/评审/归档镜像区 | **只读参照，不在此编辑源码** |
| `D:\MeshFlow-QuickSize01\` 等 | 各批次开发快照 | 历史批次 |

### 接管说明

2026-12-23 核实：本仓库 `native/` 已经是下游分支（QuickSize01）的完整版本，包含多面体聚合、原生棱柱边界层、双网格、后端抽象、自动尺寸向导。此前"未实现"的 P1 清单已全部完成。

**协作规则（重要）**

- `native/` 是唯一编辑源。`D:\MeshFlow-QuickSize01\native` 是从这里拉取的快照。
- 快照用文件哈希校验：`D:\MeshFlow-QuickSize01\applied.json` 记录 `source`、`baseline`、每个变更文件的 before/after 哈希。**单方面改 `native/` 会让下一轮快照校验对不上**，改动前先确认协作方是否在同步。
- 不要反向编辑 `D:\MeshFlow` 下的源码副本。

---

## 2. 仓库结构

```
gmesh2/
├── HANDOFF.md                     本文件
├── native/                        ★ 唯一源码主线
│   ├── CMakeLists.txt
│   ├── ARCHITECTURE.md            分层架构、模块职责、数据契约、架构债务（建议先读）
│   ├── QUICKSIZE.md               自动尺寸的设计边界与复测流程（必读）
│   ├── README.md
│   ├── include/meshflow/          12 个公开头文件
│   ├── src/                       49 个 .cpp/.hpp（核心 26 + GUI 12 + CLI 1）
│   ├── tests/                     16 个测试源 + 3 个 PowerShell/校验脚本
│   ├── backends/                  provider 独立进程（worker.py）+ 构建脚本
│   ├── examples/
│   │   ├── polyhedra/             8 个标准案例（box/pipe/annulus/slit/elbow/pins/freeform/layers）
│   │   └── fan8025/               8025 风扇四区配方 + 40+ 校验/报告脚本 + 8 篇设计笔记
│   └── build/                     构建产物（已加入 .gitignore）
├── meshflow/                      Python 参考实现 + .demo 演示资产
└── case/                          Python 生成的历史对照案例（rotor/stator）
```

规模参考：`MainWindow.cpp` ≈ 1900 行、`Workflow.cpp` ≈ 1010 行、`Viewport.cpp` ≈ 660 行、`runner.cpp` 为核心调度。

---

## 3. 构建 / 测试 / 运行

### 3.1 前置：只用 MSYS2 的 bash

本机裸 `bash` 会解析到 **WSL**，访问不到 `C:\`。

```powershell
& 'C:\msys64\usr\bin\bash.exe' -lc '<命令>'
```

工具链在 **ucrt64**（mingw64 缺 gmsh/OCCT/CGNS）。

### 3.2 配置 + 构建 + 测试

```powershell
& 'C:\msys64\usr\bin\bash.exe' -lc 'export PATH=/ucrt64/bin:$PATH; cd /c/Users/25832/Desktop/gmesh2/gmesh2/native && cmake -S . -B build -G Ninja -DMESHFLOW_BUILD_GUI=ON -DCMAKE_CXX_COMPILER=g++.exe -DCMAKE_MAKE_PROGRAM=ninja.exe && cmake --build build && cd build && ctest --output-on-failure'
```

- `-DMESHFLOW_BUILD_GUI=ON` 必须显式传一次（旧 cache 可能固化成 OFF）。
- 复杂命令写成 `.sh` 放 `%TEMP%` 再执行，避免 PowerShell 引号转义问题。
- 可选 `-DMESHFLOW_WITH_GMSH=OFF`：走 `src/no_gmsh.cpp`，不需要 gmsh 依赖。
- 全量串行 `ctest --output-on-failure`（约 80 s）；8 核机器可并行 `ctest -j 8 --output-on-failure`（约 40 s，各测试临时目录互不冲突）。
- 测试按标签分组：`ctest -L unit`（纯单元测试 core/polymesh/recipe/checks/export，<1 s）、`ctest -L mesh`（几何/多区/边界层）、`ctest -L gui`（Qt 离屏）、`ctest -L cli`（命令行端到端）。所有测试均设置了超时时间。

### 3.3 测试清单（18 项，约 80 s 串行 / 40 s 并行）

| 测试 | 标签 | 覆盖 | 耗时 |
| --- | --- | --- | --- |
| `gui_smoke` | gui | GUI 离屏启动退出 | 2 s |
| `gui_size` | gui | 自动尺寸推荐（纯 C++，`size_hint.hpp`） | 1 s |
| `gui_pick` / `gui_pick_hidpi` | gui | 视口射线拾取 / 2× 缩放拾取 | <1 s |
| `gui_workflow` | gui | **完整工作流**：尺寸向导 → 面网格 → 区域选择 | 24 s |
| `gui_run` | gui | 后台跑配方 → 自动加载 → 质量面板 | 1 s |
| `core` / `polymesh` / `recipe` / `checks` / `export` | unit | 基础类型、polyMesh 往返、配方校验、质量判据、CGNS 导出 | <1 s 合计 |
| `geometry` | mesh | 几何导入、尺寸场、gmsh 5 全局尺寸上限、DualMesh 多面体引擎、BoundaryLayer→DualMesh 实验模式、多边形双网格与聚合 | 3 s |
| `runner` | mesh | 单区域 + 多区域、交界面诊断、conformal/nonconformal 语义、solver 导出契约、gmsh-dual（含实验边界层）运行与 manifest | 3 s |
| `bend_pin_layers` | mesh | 弯管 + 销钉区棱柱层 | 5 s |
| `round_layers` | mesh | 圆管/环隙棱柱层 | 6 s |
| `prism` | mesh | 显式边界层配方 | 4 s |
| `freeform_layers` | mesh | 自由曲面棱柱层 | 13 s |
| `cli` | cli | CLI 全子命令（providers/inspect/mesh/check/quality/export/vtk/export-zones/match-size/run）及错误退出 | 5 s |

GUI 测试统一 `QT_QPA_PLATFORM=offscreen`。

### 3.4 CLI

```text
meshflow providers
meshflow inspect <polyMesh 目录 | STEP/BREP>
meshflow check   <polyMesh 目录>
meshflow quality <polyMesh 目录> [--criteria 阈值.json] [--json 报告.json] [--product]
meshflow export  <polyMesh 目录> <out.cgns> [--mode qflux|poly|compat]
meshflow export-zones <out.cgns> <区名> <polyMesh> [<区名> <polyMesh> ...]
meshflow match-size <polyMesh> <contacts.tsv> <new-polyMesh> <max-faces>
meshflow run     <recipe.json> <输出目录> [--port-front FILE] [--trace-stages DIR] [--no-optional-repair]
meshflow mesh    <STEP/BREP> <输出目录> [网格尺寸] [单位]
```

`qflux` 是面向 QFlux 求解器的 CGNS 模式；`export-zones` 用于多区合并导出。

### 3.5 GUI 启动与调试参数

```powershell
$env:PATH = 'C:\msys64\ucrt64\bin;' + $env:PATH
native\build\meshflow_gui.exe <polyMesh目录 或 STEP/BREP>
```

| 参数 | 作用 |
| --- | --- |
| `--smoke` | 离屏冒烟，800 ms 后退出 |
| `--check` | 启动后自动触发质量检查 |
| `--grab <png>` | 截图后退出 |
| `--widget <name>` | 截图目标（`ribbon`/`modelTree`/`qualityTree`/`bottomTabs`/`viewport`） |
| `--tab <index>` | 切换 Ribbon 页（0=主页，1=视图） |
| `--section` / `--cutaway` | 剖切视图 |
| `--axis <x\|y\|z>`、`--at-mm <位置>` | 剖切轴与位置 |
| `--patch` | 补丁式导出视图 |

### 3.6 可分发目录

`native/build/dist/` 含 `meshflow.exe`、`meshflow_gui.exe`、170 个 DLL、`platforms/qwindows.dll`，可在 `PATH=C:\Windows\System32` 下直接运行（已验证 `--smoke` 退出码 0）。

重建逻辑：

```bash
cd native/build
cp meshflow.exe meshflow_gui.exe dist/
cd dist
windeployqt --release --no-translations --no-system-d3d-compiler --no-opengl-sw meshflow_gui.exe
for exe in meshflow.exe meshflow_gui.exe; do
  ldd "$exe" | awk '{print $3}' | grep -i '^/ucrt64/bin/.*\.dll$' | while read -r dll; do cp -u "$dll" .; done
done
```

---

## 4. 架构

### 4.1 模块分层

```
mesh.hpp ─┬─ polymesh.hpp ─┬─ checks.hpp ─┐
          │                ├─ export.hpp ─┤
geometry.hpp ─ meshing.hpp ─┼─ polyhedral.hpp ─┬─ runner.hpp ─ cli/main.cpp
                            │                 │
              backend/providers/paths ────────┘
                            │
              layer_core / prism / round / freeform / polygon_layers / pins
                            │
              dual / dual_grading / dual_joint / dual_topology
                            │
                 gui/ (meshflow_widgets 静态库)
```

核心库 `meshflow_core`（静态）**PRIVATE 依赖 `Qt6::Core`**——用于 `QProcess` 拉起 provider 独立进程，不是界面依赖。

### 4.2 关键设计

| 设计 | 说明 |
| --- | --- |
| **provider 隔离** | Netgen/OpenFOAM 不链接进主程序，通过 `backends/worker.py` 子进程调用；编译期宏 `MESHFLOW_PROVIDER_FILE` 指向 worker.py 绝对路径 |
| **gmsh 可选** | `MESHFLOW_WITH_GMSH=OFF` 时用 `no_gmsh.cpp` 提供空实现 |
| **后端抽象** | `backend.cpp` + `providers.cpp` + `paths.hpp`，几何/体网格后端可替换 |
| **棱柱层族** | `layer_core`（通用）、`prism`（显式）、`round`（圆角/环隙）、`freeform`（自由曲面）、`polygon_layers`、`pins`（销钉/弯管收口） |
| **多面体** | `polyhedral.cpp`：freeform-graph 策略，tets → polyhedra 聚合；`backend.volume="gmsh-dual"` 为 gmsh 5 `DualMesh` 插件直出多面体路径（默认重心对偶，`parameters.voronoi=1` 切 Voronoi；非 agglomerate）。实验边界层模式需显式 `parameters.boundary_layer=1` 且配方含 `boundary_layer`：单封闭实体 wall 表面上 `BoundaryLayer → DualMesh`，输出纯多面体，`layer_mode=dualized-polyhedra`，使用 `dualized_layer_criteria()`（凹多边形不触发 face_twist、非正交告警 70°、长宽比上限 1e5）且跳过棱柱覆盖率规则；仅支持 strict 碰撞模式并拒绝 honeycomb/polygon_walls/terminate_at_features |
| **双网格** | `dual.cpp` / `dual_grading` / `dual_joint` / `dual_topology`，用于对偶网格与平衡 |

### 4.3 必须遵守的索引语义

`Cell.faces` 与 `cell_local_faces(cell)` 返回的面节点**已经是全局点索引**，不要再经 `cell.nodes[...]` 二次映射（历史上导致越界）。

---

## 5. 数据契约

### 5.1 配方新增字段（相对旧版）

```jsonc
{
  "units": "mm",
  "geometry": { "path": "...", "solid_id": 1 },       // solid_id 新增
  "backend": { "dual": "native", "surface": "gmsh", "volume": "gmsh-delaunay" },
  "sizing": { "global_size": 14, "min_size": 2.2, "local": [] },
  "boundary_layer": {
    "selection": "prism_walls",
    "layers": 5, "min_layers": 2,
    "first_layer_height": 2, "growth_ratio": 1.2,
    "collision_mode": "stair",        // stair | 折叠/收口策略
    "honeycomb": false, "polygon_walls": false,
    "terminate_at_features": true, "gap_factor": 1
  },
  "polyhedral": { "enabled": true, "strategy": "native", "max_faces": 16 }
}
```

### 5.2 产物

单区域 `<out>/`：

| 文件 | 内容 |
| --- | --- |
| `constant/polyMesh/{points,faces,owner,neighbour,boundary}` | OpenFOAM polyMesh |
| `constant/polyMesh/meshflowLayers` | **边界层几何记录**（新增，非 OpenFOAM 标准文件） |
| `workflow.json` | GUI 实际下发的配方（与 `recipe.json` 区分） |
| `quality.json` / `quality_checks.json` | 统计与完整质量报告 |
| `names.json` | 几何元信息 + 命名选择（`face_ids` / `face_names` / `fingerprints`） |
| `manifest.json` | 见 5.3 |
| `mesh.cgns` | CGNS（poly / qflux / compat） |

多区域：`regions/<name>/...`、`assembly/`（仅全共形时）、`interfaces.json`、`solver/`、`mesh_<region>.cgns`。

### 5.3 manifest.json 结构（重要）

```jsonc
{
  "status": "ok", "units": "m",
  "job_id": "20261221-185535-d3dc",
  "stats": {
    "cells": 33947, "faces": 95913, "polygon_layer_cells": 0,
    "cell_types": { "polyhedron": 11197, "prism": 22750 },
    "meshing": {
      "native": true, "algorithm": "polyhedral",
      "boundary_layer": true,
      "backend": { "protocol": 1, "gmsh_version": "5.0.0",
                   "parent_tets": 24007, "parent_sha256": "...",
                   "skin_triangles": 5476, "skin_sha256": "...",
                   "meshing_seconds": 12.5, "fallback": false },
      "prism_layers": { "layers": 5, "prisms": 22750, "method": "surface-front",
                        "depth_histogram": {"0": 178, "5": 4550},
                        "reduced_columns": 178, "walls": ["face_3"] }
    },
    "polyhedral": { "cells_before": 24007, "cells_after": 11019,
                    "graph_merges": 12988, "remaining_tets": 0,
                    "strategy": "freeform-graph" }
  },
  "versions": { "meshflow": "0.1.0-native", "gmsh": "5.0.0",
                "opencascade": "7.9.3", "cgns": "4.5.2" },
  "warnings": ["固定特征边：178 个壁面三角形没有完整棱柱…"]
}
```

`parent_sha256` / `skin_sha256` 是后端协议的可追溯凭证，改动后端或几何必须变。

### 5.4 交界面语义（不可协商）

- 非共形是主路径，各区域独立划分。
- `mrf`/`fixed` + `auto`：拓扑允许时共形。
- `sliding` + `auto`：**必须非共形**。
- 显式 `conformal` 但拓扑不支持 → **明确报错**。
- 算法不支持 → 明确 warning，禁止静默降级。
- `exchange.weights_owner = "solver"`、`face_intersection = false`。

---

## 6. GUI 现状

### 6.1 结构

`meshflow_widgets` 静态库 = `MainWindow` + `Workflow` + `Section` + `Icons` + `Viewport`。

| 组件 | 职责 |
| --- | --- |
| `MainWindow` | Ribbon、模型树、质量面板、区域选择、后台任务 |
| `Workflow` | 尺寸向导流程（导入 → 推荐 → 局部加密 → 面网格 → 体网格） |
| `Section` | 剖切视图（轴 + 位置） |
| `Icons` | 图标资源 |
| `Viewport` | 渲染、相机、拾取、分组隐藏 |
| `GeometryHints` | 可选 `geometry-hints.json`（签名校验的周期面/实体提示） |

### 6.2 已实现功能

- **Ribbon 两页**：主页（几何/网格流程/质量与导出）、视图（标准视角/显示与选择/剖切）
- **模型树两列**：名称 + 详情；分组为网格统计 / 边界 Patch / 命名选择
- **命名选择**：读 `names.json`，交界面经 `interfaces.json` 映射到重命名后的 patch，可一次高亮多 patch
- **视口**：分组着色 + 光照 + 网格边；左键旋转、右键/中键平移、滚轮缩放；CPU 射线拾取；按组隔离与恢复
- **标准视角**：轴测 / 前视 / 右视 / 顶视（顶视切换 up 向量）
- **剖切**：`Section` + `--section/--axis/--at-mm`
- **质量报告**：总览 / 拓扑规模 / 关键指标 / 单元类型统计 / **壁面边界层几何实测** / 违例明细 / 最差实体；双击条目 `locateQuality` 定位；可另存 JSON
- **自动尺寸向导**：三档（粗略/标准/精细）、按面局部加密、范围校验、偏好记忆隔离
- **Gmsh 5 混合/全六面体网格**：内核列表提供「Gmsh 5 · 六面体主导混合网格」（`backend.volume=gmsh-hybrid`，六面体为主并混合四面体/棱柱/棱锥，Trihedron 非共形界面自动拆分为共形三角形面）和「Gmsh 5 · 全六面体网格」（`backend.volume=gmsh-hex`，`Mesh.SubdivisionAlgorithm=2` 纯六面体）；GUI 自动禁用填充方式并生成 `algorithm=netgen`、`polyhedral.enabled=false` 配方
- **多区域 GUI 导入与自动交界面配对**：Ribbon「多区域网格」或多实体导入对话框的「多区域」选项会拆分同一几何中的全部封闭实体，按重合 CAD 面自动配对 `fixed + auto` 交界面并生成区域配方，运行后通过 `meshZonePicker` 切换网格区
- **Gmsh 5 实验边界层内核**：网格内核列表提供「Gmsh 5 · DualMesh 多面体 + 边界层（实验）」独立项，自动写入 `parameters.boundary_layer=1`、开启边界层、强制多面体填充与 strict 相撞策略，并隐藏蜂窝/阶梯选项；输出纯多面体，manifest/quality 记录 `layer_mode=dualized-polyhedra`

### 6.3 尚未人工走查

原生文件对话框链路（打开几何/网格/配方/导出）在自动化测试中是用 `findChildren<QAction*>()` 直接触发 action，**没有覆盖弹窗本身**。改动相关代码后需人工点一遍。

---

## 7. 自动尺寸（QuickSize）要点

设计边界写在 `native/QUICKSIZE.md`，务必先读。核心结论：

**能做**

- 纯 C++ 推荐（`include/meshflow/size_hint.hpp`），只依赖 CAD 记录，不依赖 Qt/Gmsh
- 单实体用体积立方根、2V/A 特征厚度、最短跨度、面积加权面数共同控制全局值
- 三档相对基准约 1.5 / 1 / 0.67；最小值考虑代表性曲率半径
- 参数化面推荐看面积与半径，并限制在当前范围内
- 偏好写入用户级 `MeshFlow/SurfaceSizing.ini`，按源文件内容+单位+实体+周期面清单+面序隔离

**不能做（明确边界，别越界承诺）**

- 自动尺寸**只验证面网格闭合**，不等于体网格合格
- 不是实测最小间隙、目标体单元数或网格无关性结论
- 不推断物理首层高度、边界条件或 y+
- 2025 四区（8025）成品**没有**用自动推荐尺寸重新生成；不能替代原质量记录

**闭环节点**：仅当单实体面网格每条边恰有两片三角形（闭合）后才保存尺寸偏好。

---

## 8. 已知问题与限制

| 问题 | 状态 / 说明 |
| --- | --- |
| 原生质量判定 13 项警告 | 与 cut03 基线一致，**未消除**；外检通过 ≠ 无警告 |
| `05-obstacle/prism` | 首轮超时；补跑后覆盖率 95.83%，判定仍失败，未计入成功 |
| 角度热点 | >65° 约 9,828 面，>80° 约 8 面（引用 cut03 口径，非本次原生计数） |
| 导入耗时 53–126 s | 多实体装配读取 + 几何检查 + 显示三角化，非算法耗时 |
| 周期面自动识别 | 仅通过签名过的 `geometry-hints.json`，不是通用识别 |
| 剖切 | 固定轴位剖切，非任意平面 |
| 无 VTK CLI 子命令 | CGNS/VTK 回读在 `examples/fan8025` 的 Python 脚本链里 |

---

## 9. 踩坑清单

| 坑 | 现象 | 正确做法 |
| --- | --- | --- |
| 裸 `bash` 是 WSL | `/c/...` 找不到 | 只用 `C:\msys64\usr\bin\bash.exe -lc` |
| DLL 铺到 `build/` 根目录 | `QT_QPA_PLATFORM=offscreen` 测试**永久挂起** | 运行时 DLL 只放 `build/dist/` |
| 桌面 GLSL 用 ES 语法 | 模型纯黑，`fragment_ok=0` | 桌面 GLSL 110 禁止 `precision mediump float;` |
| `TopoDS` 面绕向 | 法向朝内 → 负体积 | 三角化处理 `TopAbs_REVERSED` |
| CGNS 段类型 | 编译报强类型错误 | `Section.type` 用 `CGNS_ENUMT(ElementType_t)` |
| `parse_labels` 按 `faces.size()` 读 | `stoi(")")` 崩溃 | 读到列表右括号 |
| `std::optional<GeometrySpec>` 塞 `Region` | 编译失败 | 用 `geometry_path` 字符串 |
| json 流未及时关闭 | Windows 下 `remove_all` 失败 | 内层作用域先析构 |
| OCCT 头依赖 `M_PI` | MinGW 严格模式编译失败 | `_USE_MATH_DEFINES` |
| gmsh CMake config 指向不存在的 DLL | 链接失败 | 手工 `find_path` + `find_library` |
| GUI 选项被 cache 固化 | GUI target 不生成 | 显式 `-DMESHFLOW_BUILD_GUI=ON` 重配 |
| 顶视相机 | `lookAt` up 与视线平行，画面退化 | 顶视 `up_` 切 `(0,1,0)` |
| `edit` 误删函数头 | `expected unqualified-id` | 替换前先 `Read` 确认边界 |
| CMake target 结构变化 | 旧 build cache 残留 | 重新 configure；必要时删 `CMakeCache.txt` |

---

## 10. 后续待办

**P0**

1. 确认与下游批次（`D:\MeshFlow-QuickSize01`）的同步方向，避免双方各自改动同一文件。
2. 文件对话框链路人工走查（见 6.3）。

**P1**

3. 消除 13 项原生质量警告（需先判定是网络几何固有还是判据过严）。
4. `05-obstacle/prism` 覆盖率不达标：查首层高度与碰撞策略，或明确记录为已知限制。
5. 剖切升级为任意平面（当前仅轴向）。

**P2**

6. 8025 四区用自动推荐尺寸重新生成成品，并跑接口与流场验收——否则自动尺寸只停留在面网格证据。
7. 周期面识别泛化（当前依赖签名配置）。
8. GUI 模型树图标层级、属性面板、违例高亮联动。

---

## 11. 扩展指南

**加测试**：在 `tests/` 建 `test_xxx.cpp`（照 `test_checks.cpp` 的 `failures` + `expect()` 模式），CMake 末尾加 `add_executable` + `add_test`。GUI 测试链接 `meshflow_widgets` 并设 `QT_QPA_PLATFORM=offscreen`。带几何参数的测试用 `"${CMAKE_CURRENT_SOURCE_DIR}/examples/polyhedra/xxx.recipe.json"` 传入。

**加 CLI 子命令**：`src/cli/main.cpp` 写 `command_xxx()`，在 `main()` 分发链加分支，同步 `usage()`。

**加 GUI 功能**：`MainWindow::buildUi()` 建 action 塞进对应 `QGroupBox`；长任务必须 `std::thread` + `QMetaObject::invokeMethod(..., Qt::QueuedConnection)`，**绝不在主线程跑 OCCT/gmsh**；加完在 `test_gui_workflow.cpp` 或 `test_gui_run.cpp` 里按文本触发一次防回归。

**改后端**：动 `backend.cpp` / `providers.cpp` / `backends/worker.py` 时，注意 `parent_sha256`、`skin_sha256`、`protocol` 三个契约字段要同步演进。

---

## 12. 交接检查单

- [ ] 跑通 3.2 的配置+构建+测试，确认 18/18
- [ ] 启动 `native/build/dist/meshflow_gui.exe`，加载 `examples/polyhedra/box.step`
- [ ] 读 `include/meshflow/mesh.hpp`、`polymesh.hpp`、`polyhedral.hpp`
- [ ] 读 `native/QUICKSIZE.md`，明确自动尺寸的承诺边界
- [ ] 读 `runner.cpp` 的多区域主流程与 `label_interface_patches`
- [ ] 确认与下游批次的同步状态再改 `native/`

---

## 13. 术语

| 中文 | 代码标识 | 说明 |
| --- | --- | --- |
| 配方 | `Recipe` / `recipe.json` | 网格生成输入 |
| 工作流配方 | `workflow.json` | GUI 实际下发的版本 |
| 选择 | `Selection` | 给 CAD 面起的名字 |
| 区域 | `Region` | 多区域中的一个体 |
| 交界面 | `Interface` | 区域间耦合面 |
| 棱柱层 | `prism` / `layer_*` | 边界层六面体/棱柱 |
| 多面体聚合 | `polyhedral` | tets → polyhedra |
| 双网格 | `dual` | 对偶网格与平衡 |
| 后端 | `provider` / `backend` | 几何/体网格外部进程 |
| 共形 / 非共形 | `conformal` / `nonconformal` | 两侧是否共享网格点 |
