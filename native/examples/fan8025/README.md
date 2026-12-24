# 8025 风扇：多面体核心 + 叶片棱柱层

## 8025 四区 · 接口渐变（当前，2026-12-20）

[工程和比较](file:///D:/MeshFlow-8025-growth/QFlux/REPORT.html) · [新 QFX](file:///D:/MeshFlow-8025-growth/QFlux/fan8025.qfx) · [同截面](file:///D:/MeshFlow-8025-growth/QFlux/growth.png) · [算法和限制](GROWTH.md)

保持 `8025-fitted/blades` 及其层记录，重新生成三个静止区域。上游、下游均以 R=41 mm 的有限盘为源，盘面目标 0.80 mm，最大目标 12 mm。静子转静面 0.70 mm、出流面 0.80 mm，全局 1.0 mm，尺寸场下限 0.20 mm。CAD 小特征仍可产生小于场下限的单元。名义增长率 1.10 仅对尺寸场；叶片首层 0.030 mm、四层、层厚增长 1.20 不变。`--near-ports` 保留原版，不与 `--port-growth` 混用。

```powershell
# 在 native 目录中执行，$step 和 $ex、$cli 按下方示例或使用当前的实际路径
$env:Path='C:\msys64\ucrt64\bin;'+$env:Path
$py='C:/Users/25832/AppData/Local/Python/pythoncore-3.14-64/python.exe'
$ex=(Resolve-Path examples/fan8025).Path
$step=(Get-Content build/8025-fitted/blades.recipe.json -Raw | ConvertFrom-Json).geometry.path
$cli='D:/MeshFlow-8025-growth/QFlux/viewer/meshflow.exe'
$env:PYTHONPATH=(Resolve-Path build/8025-zones/python314-deps).Path
$job='D:/MeshFlow-8025-replay' # 必须全新
& $py -B -X utf8 "$ex/run.py" $step "$job/run" --exe $cli --cases inlet stator outlet --port-growth 1.10
if ($LASTEXITCODE) { throw '检查 run/*.log' }
& $py -B -X utf8 "$ex/assemble.py" "$job/QFlux" --near "$job/run" --rotor build/8025-fitted/blades --exe $cli
if ($LASTEXITCODE) { throw '装配或质量失败' }
& $py -B -X utf8 "$ex/audit_zones.py" "$job/QFlux"
if ($LASTEXITCODE) { throw '回读失败' }
$env:MF_ASSEMBLY="$job/QFlux"
foreach ($a in 'save','readback') {
    $env:MF_ACTION=$a
    & 'D:/Program Files/TenFong/TF-QFLUX/pyQFlux.exe' file "$ex/qflux_roundtrip.py"
    if ($LASTEXITCODE -or !(Test-Path "$job/QFlux/qflux-$a.json")) { throw "QFlux $a" }
}
& $py -B -X utf8 "$ex/zones_report.py" "$job/QFlux" --compare build/8025-zones/QFlux --near "$job/run"
```

**本次现场**：D 盘 `near` 是第一轮入口/出口和均匀 0.8 mm 静子，`scoped` 只含按面渐变的静子，`edges` 是磁盘不足中断的短边试验，严禁作验收输入。最终 `run` 复用第一轮已通过的入口和出口（无 VC≤0.01 单元），静子用加入短边和受约束合并的新 CLI 重跑；四区由新 CLI 重做质量检查、CGNS 导出与独立回读。目录中仅 `QFlux` 为装配结果。重跑时可直接用最终程序走上述步骤。

**对比**：每个接口面与对侧多边形做平面求交，按交叠面积加权统计双方 owner 单元 `max(V1,V2)^(1/3)/min(V1,V2)^(1/3)`，每对只计一遍。95 分位：入口→叶轮 5.56→1.48，转静 3.28→1.90，静子出口 2.68→1.73。最差转静接触却从 6.29 升到 6.76，约在 (-18.933,-19,-3.331) mm；最大出口接触 7.98。静子 VC≤0.01 单元 27→2，最差 1:426→1:122；有 1 个 9.55e-14 m³ 小单元，静子最高非正交角 69.60°→74.85°。不能用平均改善代替局部验收。静子和出口仍有扭曲警告，叶轮有收口与高角度警告。无层三区并不表示全部机壁有棱柱。

## 8025 四区交付 · 2026-12-20（上版对照）

**[QFlux 原生工程](../../build/8025-zones/QFlux/fan8025.qfx)** · [四区截面与接口图](../../build/8025-zones/QFlux/REPORT.html) · [边界与原 CAD 面号](../../build/8025-zones/QFlux/boundaries.csv) · [新进程回读](../../build/8025-zones/QFlux/qflux-readback.json)

- 旧 `8025-fitted/blades` 只是实体 2。旧 CGNS 虽写了 93 个 `ZoneBC`，本机 QFlux 只建立了 `NFACE_n` 网格区与 `NGON_n` 壁面。对同一份网格重新按 `Elements_t` 分段，QFlux 实测读取全部 93 个 CAD patch，面数逐项一致。四区整机按用途另命名，七叶分别保留叶面、叶尖和其余边缘；机壳、轮毂、电机等独立。仅入口和出口本身使用 `inlet` / `outlet` 字样，避免目标版本按子串把端板误设为压力边界。
- 同一 STEP 的实体 3（入口）、2（带层叶轮）、4（静子）、1（出口）沿 −Y 排列，不再叠加实体 2 的无层对照。叶轮沿用 fitted 真实多面体核心、三角和多边形底棱柱，保持全部 359,280 单元；另外三区重划，进出口端面目标 3.4 / 2.5 mm。静子第 72 面是第八个出口开口之一，已从旧的墙选择移到通流面。四个网格区不是四个互不相通的求解域。
- `assemble.py` 的面号、容差和三处 Y 平面**仅用于该 8025 STEP**，校验输入 SHA-256、原始网格文件哈希、单位与面号。按平面网格真实轮廓做 GEOS 求交及求差，非重合区作为壁面；切点传播至原网格边的所有关联面，保持 owner/neighbour 与层记录。Y=−19 mm 只连接 3,328.83 mm²；转子内圈余面 77.93、静子外圈余面 204.15 mm²，不能把两圈当通流面。Y=−25 mm 是 8 个独立窗口。切分前对开口内部近交点做限幅面内微移，固定外围轮廓。接口定义为非共形，不把两侧节点强行焊接。首版直接精确切割出现入口单元边长比 1,958.7，已拒绝；限幅版为 46.24，未放宽阈值。开口向名义 CAD 平面最大校正约 0.01489 mm，量值见 inventory.json。
- QFX 重开：一个求解域，4 区、54 个边界，10 对双向接口。选中叶片区完整四层 97.66%，将未选小边缘也计入全部叶片面积后为 95.48%。不是全机壁面覆盖率；静子与进出口没有新增边界层。仍有局部扭曲、体积比、高角度及特征收口警告。默认压力边界是占位类型。没有施加 MRF、转速、壁面参考系或求解参数，不代表耦合守恒或计算已验收。

### 复现（在 native 下执行；使用全新目录）

普通 Python 3.11+ 需 NumPy、Shapely ≥2.1、h5py、Matplotlib。`pyQFlux.exe` 是厂商安装目录内的独立宿主；普通 Python 不加载商业库。仅最后的原生工程生成/回读需要本机厂商安装。C++ 输出和算法不依赖商业 DLL。

```powershell
$env:Path='C:\msys64\ucrt64\bin;'+$env:Path
$ex='examples/fan8025'; $cli='build/v8025/meshflow.exe'
$step=(Get-Item 'C:/Users/25832/Desktop/test/8025外框+无翘扇叶-清理完-正确风向20261203.stp').FullName
$job='build/8025-reproduce'
py -3.14 -X utf8 "$ex/run.py" $step "$job/raw" --exe $cli --cases blades inlet outlet stator --graded --near-ports
if ($LASTEXITCODE) { throw 'raw mesh failed' }
# 或复用 8025-fitted/blades，另用 --cases inlet outlet stator --near-ports 仅重跑静止区。
py -3.14 -X utf8 "$ex/assemble.py" "$job/QFlux" --near "$job/raw" --rotor "$job/raw/blades" --exe $cli
if ($LASTEXITCODE) { throw 'assembly failed' }
py -3.14 -X utf8 "$ex/audit_zones.py" "$job/QFlux"
if ($LASTEXITCODE) { throw 'CGNS audit failed' }
$env:MF_ASSEMBLY=(Resolve-Path "$job/QFlux").Path
foreach ($mode in 'save','readback') {
  $env:MF_ACTION=$mode
  & 'D:/Program Files/TenFong/TF-QFLUX/pyQFlux.exe' file "$ex/qflux_roundtrip.py"
  if ($LASTEXITCODE -or !(Test-Path "$env:MF_ASSEMBLY/qflux-$mode.json")) { throw "QFlux $mode failed" }
}
py -3.14 -X utf8 "$ex/zones_report.py" "$job/QFlux"
```

对照报告中的历史文件 `before-qflux.json`、`single-zone-check.json` 和 GUI 截图非必需。`audit_zones.py` 独立检查 CGNS 分段、面与 BC 范围、全体有符号 NFACE 引用、接口法向及投影对称差。`qflux_roundtrip.py` 分两进程核对区、单元、点、边界名/面数/归属、米制尺度、互指和导出的 `interfaceGroup`，拒绝覆盖已有 QFX。将来要重算，先另存为新工程并填写工况。

依据：[CGNS SIDS 元素拓扑](https://cgns.org/standard/SIDS/grid.html) · [FaceCenter 边界](https://cgns.org/standard/SIDS/boundary.html) · [Shapely 集合操作](https://shapely.readthedocs.io/en/stable/set_operations.html)。QFlux 的分段读取行为按本机实际测试，不外推至所有版本。

## 8025 层顶适配版 · 2026-12-20（叶轮单区历史版）

从 `native/build/dist-8025-fitted/` 双击 `show-wall.cmd`（叶片表面）、`show-8025.cmd`（Y = −10.5 mm 真实截面）、`show-report.cmd`（[前后图与检查](../../build/8025-fitted/REPORT.html)）。GUI 仍用蓝色核心、橙色边界层、紫色收口；对照报告单独将贴合层顶的核心标成紫色，边界层为绿色。用本版程序读新网格，旧程序只认识三角分面层顶。

本轮与 `build/8025-polygon` 使用完全相同的 [graded.recipe.json](graded.recipe.json)、STEP 实体 2、四层设定和 39 个选面。只改变同一 CAD 面上完整列的组合及其紧邻的核心。没有通过移除层列、虚构层数或更换阈值改善数据。合并曲面外环会略微改变面心扇形对几何的离散，总容积变化约 +0.0032%。

- 35 个所选叶片面合计四层覆盖 97.66%，主曲面 97.77%（最低 97.44%），端面 96.31%（最低 96.30%），叶尖小圆角 94.36%。39 个所选壁面 97.65%；全部实体壁面约 80.01%，面 21 仍未选。两版零层的 CAD 分区及三角形坐标排序后哈希相同（坐标取 1e−8 mm）。Z 向狭缝测线约 1.912 mm，4+4 层。
- 39 个所选壁面三角形 17,797 → 15,018，五边及以上面面积 76.48% → 81.61%。剩下 9,455 个完整三角列和 5,563 个零层位置。6,294 / 11,355 个多边形列有一个完整共面邻居，占多边形顶面积 63.91%；其余 5,061 列保留分面。实际输出核心 270,612，收口 5,428，多边形层 45,420，三角棱柱 37,820，四面体 0。
- 体积质心：全部层顶 >65° 面积占比 48.96% → 13.70%，多边形列层顶 62.99% → 16.38%；核心内部 >65° 面数 2,299 → 2,298。距离比 P95 按面积 8.505 → 8.092，按面等权 8.231 → 8.360，不混用。顶点均值：全域 >65° 内面 15,658 → 8,235；平均角 21.08° → 21.30°，最大 85.84°；面数 1,775,560 → 1,793,117。两个中心均无 >90°、低权重或偏斜超标；VC≤0.01 为 0。首层整厚中位约 29.99 μm。警告仍在，未计算流场或真实 y⁺。
- `polygon_layers.cpp` 先沿扇区外边扩展整圈铺排，再用可选组合数优先处理窄条。参考 [Owen & Saigal (2001)](https://doi.org/10.1016/S0045-7825(00)00330-3) 在不匹配界面局部插点、构造过渡单元的思路，非论文逐行实现：这里是多边形底而非四边形底。整圈抬升原内点，条带提升内部对角线插点并在该边所有相关核心面上同步重剖；基面外环和其他层保持不动。直棱锥质心高 H/4，初试 H=2.5h 使其与厚 h 末层的理论法向距比为 1.25。逐步降低高度，核验全部受影响单元的带符号分体积、扭转、面数、两种中心及相邻面；不合格则还原。阈值是项目工程选择，并非商业软件参数。新旧 v3 均按真实面环追踪，`stats.polyhedral.final_interface_faces` 是最终层顶接触面数，原 `interface_faces` 仅为合并前的前沿统计。
- 重新编译并通过 [16/16 测试](../../build/8025-fitted/tests.log)，新增平面整面连接、错序面环拒绝、无可行过渡时回退和幂等性。原始 STEP 复跑约 289 秒（与其他编译测试有重叠，不作性能基准）。VTK、CGNS 独立核对有符号拓扑与 93 个边界分区。后续优先处理分面区，尤其小圆角，不要强行扩大合并阈值。

### 重跑层顶适配版本

在 `native/` 下运行下方「重跑加密版」的 PowerShell 流程，但将 `$exe` 指向 `build/dist-8025-fitted/meshflow.exe`，`$job` 改为全新目录，`$old='build/8025-polygon'`。在 `verify.py` 成功之后，用以下三行替代最后三行（旧案例需已有 `bands.json` 和 `audit.json`；不要覆盖旧目录）。

```powershell
py -3.14 -B -X utf8 "$ex/centroids.py" "$old/blades" "$job/baseline"
py -3.14 -B -X utf8 "$ex/local_quality.py" $case $case --screen-flat
py -3.14 -B -X utf8 "$ex/fitted_report.py" $job $old
```

## 历史加密版 · 多边形壁面与双侧狭缝

- 在 `native/` 下双击 `build/dist-8025-polygon/show-wall.cmd` 单独看叶片 `face_28` 的最终壁面；用 `show-8025.cmd` 打开 Y = −10.5 mm 的真实截面，`show-report.cmd` 打开[图文对比](../../build/8025-polygon/REPORT.html)。图例：GUI 橙色为边界层，报告中为绿色。GUI 的“面网格”是铺层前的三角网格；查看最终表面请打开生成后的体网格，选择“外表面”。
- 这是原 STEP 的实体 2 独立叶轮流体区域。全局 1.20、最小 0.09、叶片 0.70、机壳局部 0.80 mm；首层 0.030 mm，增长 1.20，共 4 层，目标累计 0.16104 mm。最小尺寸不是首层厚度。精确选面见 [graded.recipe.json](graded.recipe.json)。不要把这组本地面号用于其他 STEP。
- 新版第 7 步选“保首层 · 压缩后阶梯减层”、固定特征边收口，勾选“蜂窝多面体核心与多边形壁面”，第 8 步选多面体。对应 `boundary_layer.honeycomb=true` 与 `polygon_walls=true`。仅传旧开关不自动合并壁面。新 `meshflowLayers-v3` 保存多边形面环与列深，读取器仍支持旧 v2；不能只用单元类型推断层数。

### 合并与验收边界

1. 核心采用受限顶点对偶，检查局部碎块和相邻体积比，拒绝不安全种子；在冻结壁面、层列和公共顶面的前提下处理内部局部体积分配。对穿过狭缝的过长边，先对整圈关联四面体做共形二分。参考 [Arnold、Mukherjee、Pouly 的共形四面体二分工作](https://doi.org/10.1137/S1064827597323373)，不是该论文算法的逐行复现。
2. 参考 [Fluent 多面体](https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/flu_ug/tgd_user_poly_mesh.html) 和 [棱柱层](https://ansyshelp.ansys.com/public/views/secured/corp/v252/en/flu_ug/tgd_user_prism.html) 的工作流。项目自己的 `polygon_layers.cpp` 在同一壁面等深完整列上抵消反向内边，逐层检查外环、曲率、首层变化、带符号子体积和两种中心下的相邻面。只接受整列均安全的组合，壁面与各层底面一起合并，层顶保留与不同核心单元共用的三角分面。局部阈值是工程筛查条件，不是商业软件参数或求解精度保证。
3. 真实输出为 264,318 核心、5,428 收口、40,136 多边形底面层单元和 48,936 三角棱柱，零四面体。39 个所选面上有 10,034 个五边及以上面和 17,797 个三角形；前者按面积计 76.48%，不是按面数计。对比原来的 14 个叶片主曲面，完整四层总覆盖 95.93% → 97.77%，最差单面 95.35% → 97.44%。7 个叶尖端面完整四层总覆盖 96.31%，机壳内壁 98.50%。测线处两侧各 4 层；特征边仍可能为 0 层，未选轮毂柱面 21，全部实体壁面四层覆盖 80.01%。
4. `local_quality.py` 按实际 VTK 类型和层记录追踪，不依赖旧版单元号。VC 为本单元体积除以最大邻居体积、上限为 1。VC ≤ 0.01 单元、相差超过 100 倍的相邻对、对应内面数分别为 6,348 → 0、6,983 → 0、11,337 → 0。`--screen-flat` 只筛查同一核心邻居对的共面凸四边形候选，不改变网格，不计为体积改善。`transition-by-wall.csv` 给每个生长分区的层数、首层整厚和体心壁距分位数（μm）、真实层顶分面数与距离比；`terminated-faces.csv` 给出零层坐标及相邻类型。几何距离不是 y⁺。
5. 警告未消除。最大角 85.84°，15,658 个内面 >65°，其中 10,402 个在多边形层与核心之间。层顶法向距离比 P95（全部所选）6.38 → 8.23，仅看原始 14 个主曲面，距离比 P95 6.38 → 7.20，按体积质心计算的层顶 >65° 接触面 43/32,394 → 16,259/31,476。三角棱柱最小带符号 SJ 0.180 → 0.045。下轮优先处理层顶，不删除已有列。此例没有拼接转静区，也没有求解流场。

### 重跑加密版（PowerShell）

在 `native/` 下，使用全新 `$job`，保留已复核的蜂窝基线 `$old`（须含原始 `mesh.vtk`、`audit.json`、`outer-caps.csv` 和 `centroid-sensitivity.json`）。`run.py` 会检查 STEP 的 SHA-256。以下任一步失败均应先停下来排查。依赖及其他分区见后文。

```powershell
$src='C:\Users\25832\Desktop\test\8025外框+无翘扇叶-清理完-正确风向20261203.stp'
$exe='build/dist-8025-polygon/meshflow.exe'; $ex='examples/fan8025'
$job='build/rerun-8025-polygon'; $old='build/8025-dual'; $case="$job/blades"
py -3.14 -B -X utf8 "$ex/run.py" $src $job --exe $exe --cases blades --graded
if ($LASTEXITCODE) { throw 'Generation or hard checks failed' }
& $exe export "$case/constant/polyMesh" "$case/poly.cgns" --mode poly
py -3.14 -B -X utf8 "$ex/audit_cgns.py" $case
py -3.14 -B -X utf8 "$ex/centroids.py" $case
py -3.14 -B -X utf8 "$ex/verify.py" $job --exe $exe --cases blades
if ($LASTEXITCODE) { throw 'Readback failed' }
py -3.14 -B -X utf8 "$ex/local_quality.py" "$old/blades" "$job/baseline" --screen-flat
py -3.14 -B -X utf8 "$ex/local_quality.py" $case $case --screen-flat
py -3.14 -B -X utf8 "$ex/graded_report.py" $job $old
```

## 上版 · 蜂窝基线（未合并壁面）

在 `native/` 下双击 `build/dist-8025-dual/show-8025.cmd`，载入已生成的独立叶轮流体区，默认 Y = −10.5 mm。选“截面”看平面，选“剖切”看保留整单元后露出的内部面；都能选 X/Y/Z 或输入毫米坐标。Qt：蓝色核心、橙色棱柱、紫色过渡；[报告](../../build/8025-dual/REPORT.html) 的离线剖切图沿用原有配色，绿色棱柱、橙色收口。图从实际面环与平面求交生成，不是表面渲染。

本轮仅对 `blades` 做同一输入的 A/B 验收。两个配方只相差 `boundary_layer.honeycomb=true`。新开工作流：第 7 步选“保首层 · 压缩后阶梯减层”、固定特征边收口，层数至少 2，勾选“收窄边缘过渡，使用蜂窝多面体核心”；第 8 步选“多面体”，本例聚合面数上限 32。上限限制局部聚合而非对偶星的天然面数。运行现成配方用 `build/8025-dual/blades.recipe.json`，不要用之前的 exe 运行该开关。

- 叶片壁面：只细分跨越固定边与生长区的三角形。两侧共享边插点，优先保留整列，同时预留间隙；边过短或受阻时不强插。重建邻接后重跑射线、前沿相交和有符号棱柱检查。不是改小测量面积，也没有删除难铺的壁面。实际仍有 0 层区，不能称 100% 或逐层消失。
- 核心：参考 [Fluent Meshing 7.12](https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/flu_ug/tgd_user_poly_mesh.html) 的四面体顶点对偶与保留铺层思路。`freeform-dual` 在内部围绕种子构造闭合多面体，对混合四面体只截取内侧子体，外侧用过渡多面体精确匹配现有三角顶面。共享切点、倾斜分隔面、退回不安全种子和收口合并是本项目的工程实现与启发式参数，并非 Fluent 原生算法或 Poly-Hexcore。未通过两套中心和面扭曲筛查的顶点不做对偶；未能合并的四面体始终按真实类型报告。
- 过渡指标：每个共享顶面两侧核心质心到面的法向距离 / 末层棱柱质心到面的法向距离，用有符号体积一阶矩。10 是邻接聚合优先目标，不是全体接口的硬限制。未匹配单元逐档尝试更宽的距离比，始终保留硬检查。`outer-caps.csv` 逐顶面降序列出。本例中位 8.48 → 4.46，P95 12.11 → 6.38，最大 18.59 → 13.81，超过 10 的顶面 6,826 → 44。
- 结果：321,483 单元，186,348 核心多面体、5,559 收口多面体、129,576 棱柱，无四面体。所选面积 6,022.448 mm²，完整四层 5,777.084 mm²（95.93%），14 面分别 95.35%–96.40%。32,394 列真实顶面均通过核对。至少 10 面的核心单元占核心体积 79.17%（不是占单元数）。硬性检查通过，状态 warning。最大非正交角 84.83°，5,132 个面 >65°，最小相邻体积比 0.000494，最小体积 4.50e−14 m³，最小棱柱有符号 SJ 0.180。代价是更多单元和面，局部质量不如原版。优先检查报告中的热点，未做整机流场求解。

### 重跑蜂窝版与对比

在 `native/` 下执行，使用新的 `$job` 目录。`$old` 是已通过旧版检查的基线目录（含 `blades/audit.json`），两版必须使用同一 STEP 和同一绝对路径。`centroids.py` 可指定第二参数将原版复算结果单独存放，不会改写原版。报告与核验依赖见下方。任何步骤非零退出都应先排查原因。

```powershell
$src = 'C:\Users\25832\Desktop\test\8025外框+无翘扇叶-清理完-正确风向20261203.stp'
$exe = 'build/dist-8025-dual/meshflow.exe'
$job = 'build/rerun-8025-dual'; $old = 'build/8025'; $ex = 'examples/fan8025'
py -3.14 -X utf8 "$ex/run.py" $src $job --exe $exe --cases blades --honeycomb
if ($LASTEXITCODE) { throw 'Generation or quality failed' }
& $exe export "$job/blades/constant/polyMesh" "$job/blades/poly.cgns" --mode poly
py -3.14 -X utf8 "$ex/audit_cgns.py" "$job/blades"
py -3.14 -X utf8 "$ex/centroids.py" "$job/blades"
py -3.14 -X utf8 "$ex/verify.py" $job --exe $exe --cases blades
if ($LASTEXITCODE) { throw 'Readback failed' }
py -3.14 -X utf8 "$ex/centroids.py" "$old/blades" "$job/baseline"
py -3.14 -X utf8 "$ex/sections.py" $job blades $old
py -3.14 -X utf8 "$ex/compare.py" $old $job
```

## 原版 · 五个分区与聚合基线

在 `native/` 下，双击 `build/dist-8025/show-8025.cmd` 打开已验收的网格。Qt 的「截面 X」切开单元，「剖切 X」移走整单元。「质量检查」可重新检查当前网格。沿轴向看叶片截面、首层、收口和分区对照请打开 `build/8025/REPORT.html`。报告里的面号、单元号从 0 起算；**CAD 面号与实体编号从 1 起算**。

`blades` 是要求的同一区域组合网格；其余四个目录是无层对照，`rotor` 与 `blades` 同一流体区，不要叠加。真实原始几何不随示例复制。配方只适用于 SHA-256 为 `d4a0bba4d370ae07fca5332bb693467af561da9417feff12ca9f2c6227078b5c` 的 STEP。不要把这些面号套给另一个版本。

## 从源文件复现原版

PowerShell 在 native 下执行，使用新输出目录。`run.py` 只使用标准库；核验和剖切还需 NumPy、VTK、h5py、Matplotlib 与 Windows 微软雅黑字体。不要用 `python -O`，检查脚本使用断言。没有 Python 依赖时，可用 `run.py` 不加 `--exe` 写出带绝对 STEP 路径的配方，再从 GUI 运行该配方。

```powershell
$src = 'C:\Users\25832\Desktop\test\8025外框+无翘扇叶-清理完-正确风向20261203.stp'
$exe = 'build/dist-8025/meshflow.exe'
$job = 'build/rerun-8025'
$ex = 'examples/fan8025'
& $exe inspect $src
py -3.14 -X utf8 "$ex/run.py" $src $job --exe $exe
if ($LASTEXITCODE) { throw 'Meshing or quality failed' }
py -3.14 -X utf8 "$ex/verify.py" $job --exe $exe
if ($LASTEXITCODE) { throw 'Readback failed' }
& $exe export "$job/blades/constant/polyMesh" "$job/blades/poly.cgns" --mode poly
py -3.14 -X utf8 "$ex/audit_cgns.py" "$job/blades"
py -3.14 -X utf8 "$ex/centroids.py" "$job/blades"
py -3.14 -X utf8 "$ex/sections.py" $job
py -3.14 -X utf8 "$ex/report.py" $job
```

快速只划叶轮：给 `run.py` 和 `verify.py` 都追加 `--cases blades`，剖切用 `sections.py $job blades`。`report.py` 需要全套五例及核验文件。`meshflow.exe run`、`check` 或 `quality` 返回非零时应先看日志/JSON，不能只看是否有文件输出。`meshflowLayers` 是跟随网格导出的层信息；仅有 VTK 不能重建所有零层收口的规划信息。

## 共用设置与原版验收基线

- 导入：STEP 从原中文路径读入；识别 4 个有效闭壳、300 面。选中「实体 2」后，局部重参数化面为 `29,39,49,59,69,79,89`；静子对照是实体 4，面 `27,201`。仅对指定的非整周期、无缝圆柱或环面用 OCCT `GeomConvert_ApproxSurface` 处理支撑曲面，检查误差、边界 p 曲线、形状有效性和体积变化，不改源文件。不能自动把任意壳修成实体。
- 组合：全局 1.4 mm，最小 0.12 mm，叶片局部 0.7 mm。选中 7 片的主曲面 `28,30,38,40,48,50,58,60,68,70,78,80,88,90`；其余壁面未要求长层。首层 0.030 mm、4 层、1.2 倍，名义总厚 0.16104 mm。选「保首层 · 压缩后阶梯减层」，最少 2 层、间隙系数 0.4，显式启用「在选区边缘、锐边收口」，体填充选「多面体」。该选项允许固定特征处为零层，不将其计作成功铺满。此例实测 4 或 0 层，不等于几何上实现了逐层平滑消失。
- 先铺层再聚合：`native` 在自由曲面前沿走 `freeform-graph`，在真实共享顶面两侧验算，冻结棱柱和收口，按邻接度匹配，再局部借位、连通子图试探，失败回滚。对候选聚合用顶点均值和有符号体积重心分别检查角度、偏斜和面权重。常规目标 70°，仅特征收口路径的残余四面体分档重试至验收上限，仍不安全则保留并单报。不能把残留四面体重命名为多面体。本案例另要求最终仅有 VTK 13/42 且四层覆盖面积 ≥85%；不保证别的模型也能清零。与不带层的顶点对偶策略不同，不是 Poly-Hexcore。
- 默认**非正交角 ≤90° 接受，>90° 失败**；>65° 提示，70° 不再是硬门槛。按中心连线与有向面法向算，不取绝对值。插值投影分母为零、壳绕向、非正体积、局部翻转、低面权重等另行判断。默认质量取顶点均值；`centroids.py` 复算有符号体积重心并平移参考点验证。`critical-faces.csv` 记录超提示角度和极值面，`terminated-faces.csv` 记录未铺满的三角形，`walls.csv` 记录首层整厚及首层体心法向距分位数。几何距离不等于 y⁺。
- 结果：256,854 单元，145,651 核心多面体、3,783 收口多面体、107,420 棱柱、0 四面体；26,855 列顶面直接连核心，选中面积四层覆盖 88.01%。193 个面 >65°，其中仅 1 个 >70°，最大 70.5249°；体积重心复算最大 71.3508°。生成日志保留 Gmsh BFGS 诊断。未做流场求解，分区不自动拼装，特别是 Y = −19 mm 的转静接口仅局部重合，须先处理交叠面与剩余壁面。

## 技术参照

- [OpenFOAM 网格描述](https://doc.cfd.direct/openfoam/user-guide-v13/mesh-description)：公共面/边界面绕向、几何闭合与边关联。90° 是本项目验收值，不是对求解器精度的保证。
- [Fluent 棱柱生成](https://ansyshelp.ansys.com/public/views/secured/corp/v252/en/flu_ug/tgd_user_prism.html) 和 [多面体转换](https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/flu_ug/flu_ug_GridPoly.html)：选区、分层、间隙控制和保留边界层的工作流。不是调用 Fluent。
- [ONERA CoMMA](https://github.com/onera/CoMMA)：非结构网格几何聚合的公开参照。这里的受约束邻接聚合和两套中心校验由本项目实现，没有链接该库。


新版轮廓先布点、冻结对侧网格、可选修复 A/B 与成品放行请看 [PORTS.md](PORTS.md)。
