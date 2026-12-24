# MeshFlow

MeshFlow 是一套面向 CFD 前处理的 **CAD → 多面体网格** 工具链：读取 STEP/BREP 几何，生成曲面与体网格、边界层、原生多面体网格，并执行网格质量校验与自动修复，最终导出 OpenFOAM `polyMesh`、CGNS 或 VTK。

项目以 C++20 原生实现为主线（`native/`），同时保留 Python 参考实现与演示配方（`meshflow/`）用于行为对照和回归。

## 主要能力

- **几何导入**：基于 OpenCASCADE 读取 STEP/BREP，支持单实体与多实体/多区几何，保留 CAD 面名称与选择映射。
- **网格生成**：
  - 原生多面体对偶/聚合流程（以四面体母网构造多面体单元）
  - 曲面/体网格后端抽象，支持 Gmsh 5.0.0 提供者
  - 原生棱柱边界层、自由曲面铺层、多区与非共形接口
- **网格质量校验**：非正交角、偏斜度、面权重、体积比、面扭转、STAR-CCM+ 风格面翘曲、负体积、凹度、边界/单元开口度、缩放雅可比等。
- **自动容错与预处理**：
  - 微小不可分辨尖端特征的自动截除与局部几何愈合
  - 近重合退化边/面的愈合
  - 对可恢复的质量失败自动按缩小尺寸重试，并显式记录 warning
- **导出与接口**：`polyMesh`、CGNS（poly/compat/qflux）、VTK；支持多区导出与接口清单。
- **GUI 工作流**：导入、单位选择、尺寸设置、局部加密、边界层、生成、质量报告与导出，支持“一键完成”。

## 目录结构

| 路径 | 说明 |
| --- | --- |
| `native/` | **唯一源码主线**：C++20 核心库、CLI、Qt6 GUI、测试与示例 |
| `native/include/meshflow/` | 公共头文件与数据契约 |
| `native/src/` | 网格、几何、对偶、边界层、质量检查、导出与 GUI 实现 |
| `native/examples/polyhedra/` | 盒体、管道、环面、狭缝、弯头等示例 STEP 与配方 |
| `native/tests/` | CTest 测试源与 STEP 回归脚本 |
| `meshflow/` | Python 参考实现、CLI/GUI 原型及演示资产（`.demo/`） |
| `HANDOFF.md` | 开发交接说明、当前状态与回归约定 |
| `native/ARCHITECTURE.md` | 分层架构、模块职责与数据契约 |
| `native/QUICKSIZE.md` | 自动尺寸与局部加密设计说明 |

## 构建

已验证环境为 Windows + MSYS2 UCRT64 工具链；Linux 下需相应调整 CMake 中的库路径与依赖查找方式。

### 依赖

- CMake ≥ 3.24、Ninja、支持 C++20 的编译器
- Qt 6：`Core`、`Widgets`、`OpenGLWidgets`
- OpenCASCADE（OCCT）：`TKernel`、`TKMath`、`TKG2d`、`TKG3d`、`TKGeomBase`、`TKBRep`、`TKGeomAlgo`、`TKTopAlgo`、`TKPrim`、`TKMesh`、`TKCDF`、`TKLCAF`、`TKCAF`、`TKVCAF`、`TKXSBase`、`TKDESTEP`、`TKXCAF`
- Gmsh 5.0.0（头文件与导入库；可通过 CMake 缓存变量指定安装前缀）
- CGNS（`cgnslib.h` / `libcgns`）
- nlohmann_json

### 编译与测试

```powershell
cmake -S native -B native/build -G Ninja -DCMAKE_BUILD_TYPE=Release `
  -DMESHFLOW_GMSH_ROOT=<gmsh-5.0.0-install-prefix>
cmake --build native/build
ctest --test-dir native/build --output-on-failure
```

> `native/CMakeLists.txt` 中 `MESHFLOW_GMSH_ROOT` 的默认值是开发机路径，换机器构建时请通过 `-DMESHFLOW_GMSH_ROOT=...` 覆盖，或直接修改该缓存变量。

构建产物位于 `native/build/`：
- `meshflow.exe`：命令行工具
- `meshflow_gui.exe`：Qt GUI
- `meshflow_tests.exe` 等测试程序

## 使用

### CLI

```powershell
meshflow inspect model.step
meshflow run recipe.json output_dir
meshflow quality output_dir/constant/polyMesh --json report.json
meshflow export output_dir/constant/polyMesh mesh.cgns
```

示例配方与几何位于 `native/examples/polyhedra/`，例如：

```powershell
meshflow run native/examples/polyhedra/box.recipe.json out/box
```

### GUI

启动 `meshflow_gui.exe`，按向导依次完成几何导入、尺寸设置、边界层设置、网格生成、质量检查与导出。示例文件会随构建复制到构建输出目录的 `examples/polyhedra/` 下。

### 测试与回归

- 单元/集成测试：`ctest --test-dir native/build --output-on-failure`（当前 **18/18 通过**）
- 外部模型回归：75 个自动配方模型当前 **75/75 通过**（质量警告与自动修复记录见各案例 `manifest.json`）
- 网格算法或质量检查修改后，应同时执行 [native/tests/STEP_REGRESSION.md](native/tests/STEP_REGRESSION.md) 中的固定回归。

## 质量与容错说明

MeshFlow 不会静默降级：当预处理截除微小尖端、局部愈合几何或触发尺寸回退重试时，会在输出 `manifest.json` 的 `warnings` 与 `backend` 中记录原因和参数。质量检查仍按硬阈值区分 `ok` / `warning` / `failed`，任何硬阈值失败都会返回非零退出码。

## 许可证与第三方声明

本项目整体采用 **GNU General Public License v3.0 or later（GPL-3.0-or-later）**，见 [LICENSE](LICENSE)。

选择 GPL-3.0-or-later 的原因：`native/` 构建链接 Gmsh（GPL-2.0-or-later，带有限连接例外）及其他第三方组件；分发包含这些依赖的可执行文件时需遵守相应许可证的源码提供、声明保留与动态链接/可替换性要求。第三方组件清单与分发注意事项见 [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)。

> 说明：本仓库早期曾使用 MIT 许可证占位；根据实际依赖审计，自 2026-12 起调整为 GPL-3.0-or-later。第三方组件本身仍适用各自许可证，不因本项目许可证变更而改变。
