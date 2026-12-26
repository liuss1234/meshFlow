# 固定 STEP 回归 · 13 个模型、26 个工况

**网格内核或质量规则每轮修改后**，用新编译的 CLI 回归 13 例 × `poly` / `prism`，不能用 8025、局部小试或 CTest 代替。固定输入均为 mm；`prism` 是指定壁面四层，不是所有壁面。无求解任务。不改参数，不按模型编号分支，不放宽门槛，不用回读时的修补掩盖问题。警告不算无警告通过。

## 一键运行

可信输入为本机 `C:\Users\25832\Documents\ChatGPT\网格软件\STAR-CCM-2510-cases\MeshFlow-STEP-kit.zip`（SHA-256 `51b0d4077a64db2beb2b555a8bb802d1a09ea0e356a3b549bfcfb9e151b322ef`）。如有更新先审查输入、脚本和指纹，不能从不可信目录运行 Python。原始库含历史试划，不在其中复跑。独立解压到空间充足的非系统盘；本轮 `D:\MeshFlow-regression-20261220` 已准备好，可追加**新批号**。需要 Python 3.11+、NumPy、h5py、VTK 和可用的原生工具链。在 `native` 目录：

```powershell
$env:Path='C:\msys64\ucrt64\bin;'+$env:Path
$py='C:/Users/25832/AppData/Local/Python/pythoncore-3.14-64/python.exe'
$kit='D:/MeshFlow-regression-20261220'
# 新库先用改动前基线 CLI 留一份对照。已有 before 时跳过。
# & $py -B -X utf8 tests/regress_step.py $kit before --exe "$kit/engines/before/meshflow.exe"
# 传入实际新构建的可执行文件。建议每批归档 EXE 和相同目录的 libgmsh.dll。
& $py -B -X utf8 tests/regress_step.py $kit next01 --exe 'D:/MeshFlow-8025-growth/build/meshflow.exe' --compare graded
if ($LASTEXITCODE) { throw '检查对应批次的 gate.json / 日志' }
```

`regress_step.py` 显式设置 `MESHFLOW_EXE`，逐例检查 STEP、配方 SHA、单位、实体、包围盒、CAD 面号、面型、面积和质心，调用库内 `run_selected.py`（240 s / 例），仅对新批次逐个调用库内 `audit.audit()` 复核 polyMesh、CGNS 符号拓扑、边界、VTK 与单元体积。已由库脚本完成试划和 `audit.py` 的批次可用同名参数追加 `--collect` 重建汇总，不重跑网格。`audit_error.json`、缺项、引擎指纹不符、质量失败、原无警告项回退、覆盖下降或 VC 异常数增加均应调查；脚本的退出码仅是最低门槛。

## 结果与后续优先级

- `runs/<批号>/REPORT.html`、`comparison.csv`、`gate.json`、`engine.json`；逐个检查 `receipt.json`、`audit.json` 或 `audit_error.json`、`mesh/quality_checks.json`，保留现场和 `run.log`、`check.log`。CSV 的 `old_` 列是上一批次真实回读，未加前缀是新值。`first_m_by_patch` 按壁面给首层厚度 P05/P50/P95（米），汇总两列为壁面中位数最小/最大值（毫米）。同机并行时不要把秒数当成加速比。
- 分开检查生成、读回、无警告、警告与失败。先查有向体积、闭合、面向、>90° 和拓扑；再逐项看 >65° 面数、偏斜、权重、扭曲、VC（自身与最大邻居体积比，上限 1）、单元数和耗时，复核层厚与覆盖。即使状态没变也要报告指标恶化和位置。
- 先处理 05/07/08/09/12 的多面体扭曲与体积突变，随后 04/06/09 的凹角、局部终止和层顶过渡。03 径向扫掠中局部尺寸的全域传播是独立问题。不得删难点或丢层换数值。固定库来自公开案例、重建和研究几何，非商业软件验证或流场精度证明。

## 2026-12-20 · before → graded

[26 项对比](file:///D:/MeshFlow-regression-20261220/runs/graded/REPORT.html) · [详细 CSV](file:///D:/MeshFlow-regression-20261220/runs/graded/comparison.csv)。比较的是本轮冻结的 `before` 和 `graded` 引擎，而非旧展示库版本。两个批次各 26/26 生成、检查与导出回读，无负体积、闭合、面向或 >90° 错误。两版均为无层 8 ok + 5 warning、有层 5 ok + 8 warning，0 失败；13 个有层覆盖率与原版一致。固定配方没有显式启用本次新增的渐变场，此项由几何测试和 8025 实测覆盖。并发负载不同，累计划分时间 685.48 / 864.08 s 仅作记录。

只有 09-ONERA M6 无层合并了一对：21,092 → 21,091 单元，VC≤0.01 为 8→7，最小 VC 仍 0.002621，最大非正交角保持 68.893°。最坏偏斜从 0.4242 升到 0.5305，已核对顶点坐标完全相同：移除旧内部面 71798 后，邻面 93395（新 93394，零基）在 (1147.695,1193.842,-1.218) mm 附近因邻居中心改变成为新最大值。未超原阈值，但存在局部退化，下一轮需加入局部偏斜预算，不得只按 VC 数量取舍。05/07/08/09/12 的面扭曲及 8 个带层警告案例仍待优化。

## 2026-12-20 · 工程复核：graded → engineering01

**后续内核变更使用以下完整命令**，`$py`、`$kit` 和 `PATH` 如上，`$exe` 指向本轮新编译且已冻结的 CLI。`next02` 为未使用的新批号示例；不要把旧引擎当成新版本。默认串行；`--jobs 3` 仅并发独立目录的 CLI，不更改单例线程、单位、参数、超时或门槛。`--foam14 FanOF14` 在 Windows 使用本机 WSL 的 OpenFOAM Foundation 14（Linux 直接使用本机 `/opt/openfoam14`）。只复制原始五个 polyMesh 文件到临时目录，不运行案例自带字典、不排序、不补网格。不要只看进程返回码，日志须有 `Mesh OK.`、`End` 且无 `Failed` 和致命错误。

```powershell
$batch='next02'
$exe="$kit/engines/$batch/meshflow.exe"
& $py -B -X utf8 tests/regress_step.py $kit $batch --exe $exe --compare engineering01 --jobs 3 --foam14 FanOF14
if ($LASTEXITCODE) { throw '检查 gate.json、逐例日志与 foam14 子目录；不得自动放行' }
& $py -B -X utf8 tests/mesh_hotspots.py "$kit/runs/$batch" "$kit/runs/$batch/hotspots" --logs "$kit/runs/$batch/foam14"
if ($LASTEXITCODE) { throw '独立复核不一致，请查热点目录和日志' }
```

- `--collect --foam14 FanOF14` 只适用于已有 26 个 `audit.json` 且指纹与引擎未变的批次：若没有 `foam14` 目录则补做外部复核，已有结果只读取，不覆盖残缺日志。不要将已改动的文件和旧的回执混用。脚本现在逐壁面比较首层实测 P50 相对目标的绝对误差，容差为目标的 1e-6；原覆盖率、VC、质量和模型指纹检查仍执行。外部复核与热点脚本是开发测试，不是最终用户运行网格软件的依赖。
- 热点脚本面向本套原生 ASCII polyMesh 和已核对 NGON 的 CGNS，输出 CSV 与可叠加在 `mesh/mesh.vtk` 的 VTK 面片。CSV 坐标为毫米，VTK 坐标为米。面号与 owner/neighbour 均为零基，边界 neighbour 及非内部面的角度填 -1。`issue_mask` 可叠加：1=有限体积非正交角 >65°，2=质心扇三角扭曲 <0.02，4=层计划不足四层，8=偏斜 ≥3.5 的观察带（并非失败线），16=面锥不正。`depth_plan` 是 sidecar 的计划层数，-1 为无该项；真实覆盖率看 `audit.json`。无热点不产生空 VTK。脚本独立复核 OpenFOAM 的 >65° 数、偏斜超限数、反向面锥数和两项最大值。
- [当前批次对比表](file:///D:/MeshFlow-regression-20261220/runs/engineering01/REPORT.html) · [门槛记录](file:///D:/MeshFlow-regression-20261220/runs/engineering01/gate.json) · [可定位的风险面](file:///C:/Users/25832/Documents/ChatGPT/网格软件/MeshFlow-Engineering/index.html)。原始 26 份 `checkMesh` 从 0 通过到 26 通过，排序错误 26→0 份、反向面锥 149→0 个、偏斜 >4 为 28→0 个，VC≤0.01 从 7 降为 0。内部仍为 13 无告警、13 有告警。非正交角代价不可忽略：OpenFOAM 无层 >65° 面从 4 增到 122，其中 07 有 23、09 有 99；带层仍有 10,842。不要用外部通过数掩盖退化。
- 下一轮先控制 09、07 的局部最大角和偏斜，同时保持本轮三个硬错误为零；然后提高 04、12、08 指定壁面完整四层覆盖，并排查 05 的 `face_3` 首层偏薄。用相同配方验证每次改动，不删除真实困难几何。新 CLI 仍依赖 Gmsh；以上仅为内部工程验收，无流动求解、网格无关性或闭源分发结论。


### 尺寸场与对偶的同拓扑验收（dualbalance）

继承上述全量验收。2026-12-20 的 `dualgrade` 和 `dualbalance` 都已跑完 26 例、外部回读与 OF14，后续优先 `--compare dualbalance`。在 `native` 下追加以下命令，独立计算体积、邻居等效边长比 H、逐面与面积加权层顶法向距离比 R，并单列未使用新路径的扫掠/挤出案例。

```powershell
$control='dualbalance'
& $py -B -X utf8 tests/compare_dual.py "$kit/runs/$control" "$kit/runs/$batch" "$kit/runs/$batch/dual-size.csv"
if ($LASTEXITCODE) { throw '核对实际拓扑、层记录和配方；不允许跨拓扑按面号比较' }
```

此补充脚本只用于**网格连接关系不变**的尺寸松弛比较；若修改了拓扑，必须分别在两份原网格上按当前层记录独立重算，再按物理壁面和区域对照。不要把接触面计数、面积加权 P95、体积比和铺层倍率当作同一指标。每次同时检查 `mesh_hotspots.py` 给出的 OF 面偏斜和角度，即便 `Mesh OK.` 也要报告恶化项。8025 独立复跑见 [DUAL_GRADING.md](../examples/fan8025/DUAL_GRADING.md)。


### 跨拓扑验收（capcore，2026-12-20）

当前对照更新到 `capcore`。先按上面配置 PATH、Python 依赖、构建、完整 CTest 和本机 OF14。新批次不用 `compare_dual.py` 对面号做一一对应。从 `native` 执行，`$cli` 必须是本次冻结的 `meshflow.exe`，`$batch` 为新批号。不要使用 `-O` 跳过 Python 断言。

```powershell
$base='capcore'
$out="$kit/runs/$batch"
& $py -B -X utf8 tests/regress_step.py $kit $batch --exe $cli --compare $base --jobs 3 --foam14 FanOF14
if ($LASTEXITCODE) { throw 'check gate.json; keep failed batch' }
& $py -B -X utf8 tests/mesh_hotspots.py $out "$out/hotspots" --logs "$out/foam14"
if ($LASTEXITCODE) { throw 'check OF14 logs and independent hotspot counts' }
& $py -B -X utf8 tests/compare_caps.py "$kit/runs/$base" $out "$out/cap-size.csv"
if ($LASTEXITCODE) { throw 'check CAD, recipe, actual layer records and shared faces' }
& $py -B -X utf8 tests/cap_tail.py step "$kit/runs/$base" $out $out
if ($LASTEXITCODE) { throw 'check core-to-core H and triangle counts' }
```

`compare_caps.py` 读取每份原始 polyMesh、层记录及配方，独立计算单元体积、邻居 H、层顶 R、共面柱数和面积。`tail.csv` 按邻接类型分解 H>2 和三角面，避免只把分片移到核心。扫掠和没有多边形柱的案例不计入整面统计，仍必须跑完。

本轮 `capfit` 与 `capcore` 各完成 16 个 CTest 和 26 份固定回归；比较基线均为 `dualbalance`。最终版 26 份生成、独立回读、OF14 全通过，MeshFlow 13 无警告、13 警告。8 个有多边形顶面的案例整面柱 4,497→4,893；层顶分片 13,540→12,314，整体三角面反增 1,505，26 份 H>2 内面净增 49。OF14 >65° 10,653→10,329，反向面锥、偏斜>4 及 VC≤0.01 仍为零；49 个低扭曲指标面未清除。首高和覆盖未靠换配方改善，04/08/12 仍低于 95%。[逐项](file:///D:/MeshFlow-regression-20261220/runs/capcore/REPORT.html) · [跨拓扑](file:///D:/MeshFlow-8025-capcore/cap-size.csv) · [8025 复核](../examples/fan8025/CAP_CORE.md)。风扇独立验收，不属于这 26 份。

## 联合重构与独立后端 · 每轮必检

当前默认基准 `provider01` 的 26 组原始文件和 `jointcaps` 完全一致，保留前后两版收据，下一批以 provider01 为 `--compare`。每次算法变更重新冻结新目录的 `meshflow.exe`、`libgmsh.dll` 和 `backends/{worker.py,poly_dual.sh}`，并把 `MESHFLOW_BACKEND_WORKER` 明确指向新冻结副本，禁止复用旧二进制。先运行全 CTest 和上节固定 13×2（含 OF14），不允许删除失败记录。除 compare_caps / cap_tail 外，另跑以下步骤；复核 `jointcaps` 与新批次时将 `$prev` 指回 `jointcaps`，基线热点目录要匹配，输出必须使用独立目录。

```powershell
# $out、$prev 为本次和基线 run 目录；$hot、$oldHot 为对应 mesh_hotspots.py 结果；$where 是全新诊断目录。
& $py -B -X utf8 tests/joint_zones.py $prev $oldHot "$where/old"
if ($LASTEXITCODE) {throw 'baseline classification'}
& $py -B -X utf8 tests/joint_zones.py $out $hot "$where/new"
if ($LASTEXITCODE) {throw 'candidate classification'}
& $py -B -X utf8 tests/track_extremes.py $prev $out "$where/old" "$where/new"
if ($LASTEXITCODE) {throw 'inspect paired feature coordinates'}
& $py -B -X utf8 tests/audit_joint_disks.py $prev $out $oldHot $hot "$where/new"
if ($LASTEXITCODE) {throw 'check wall, layer and disk correspondence'}
& $py -B -X utf8 tests/fv_columns.py $prev $out "$where/new"
if ($LASTEXITCODE) {throw 'linear FV diagnostic failed'}
```

追踪依据同一物理边环、互反邻域及合并后的单元包含关系，不把面号当作稳定 ID。分开列新出现、原位残留、已消除、合并吸收和匹配失败。不匹配的壁面不能按顺序硬配。顶盘背侧按相邻核心唯一内面另算。FV 诊断用三组笛卡尔线性场，未校正 Green–Gauss 相对单位阵的 Frobenius 范数除以 √3，记录面心直接赋值参考、相邻核心最差 E 和逐壁面差异（绝对变化 ≤1e-10 只视作数值噪声）。导出/求解器网格检查不等于流场精度验证。

当前固定对照：capcore → jointcaps → provider01，OF14 大于 80° 83 → 56 → 56，大于 65° 10,329 → 10,062 → 10,062，完整顶盘 4,893 → 5,037 → 5,037 / 8,616。优先看 05 带层 48、04 带层 5、09 无层 3；别漏掉 4 根新共面的 ΔE>0.01 和 09 带层 R 面积 P95 略有增加。`jointcaps` 首轮 05 和独立重跑 `jointconfirm` 的 03 回读超时记录及限时补验均保留。`provider01` 已全量首次通过生成/导出/OF14，质量仍 13 ok、13 warning，不把警告记作通过。实测 [联合重构报告](file:///D:/MeshFlow-8025-jointcaps/REPORT.html)、[后端对照](file:///D:/MeshFlow-Backends01/REPORT.html)、[新基准](file:///D:/MeshFlow-regression-20261220/runs/provider01/REPORT.html)。新生产后端同时执行 [后端矩阵及 8025 四区](../backends/README.md)；不兼容的专用路径要明确列出，不允许切换为别的引擎后记为通过。

固定验收入口（按本页设置 MSYS2、Python 依赖）：`./tests/run_kernel_gate.ps1 -Kit $kit -Batch NEW_TAG -Exe "$build/meshflow.exe" -Build $build -Python $py -Previous provider01`。预检、冻结、26 次运行、外部回读、OF14、热点、双基线与 FV 诊断分开保存；若诊断失败保留证据，不重用批号。

### 2026-12-21 firstrow · 历史对照

保留 provider01、jointcaps 历史批。下一轮使用新批号明确传 `-Previous firstrow`，其余基准不改：

```powershell
./tests/run_kernel_gate.ps1 -Kit $kit -Batch NEW_TAG -Exe "$build/meshflow.exe" -Build $build -Python $py -Previous firstrow
```

[本批冻结回归](file:///D:/MeshFlow-regression-20261220/runs/firstrow/REPORT.html)与[联合验收](file:///D:/MeshFlow-8025-firstrow/REPORT.html)。两模式共 26 组生成、独立回读及 OF14 全过，原生通过 13、警告 13。按 FV 体心计，>65° 10,062→9,841；>80° 56→9。全部 9 面来自 05 障碍流道带层：补做双向锚点跟踪，3 个残留、6 个由原本未超限的邻面变为超限，见 [lineage.csv](file:///D:/MeshFlow-8025-firstrow/lineage.csv)。04、09 最大值仍接近 80°。整顶 5,037→5,349 / 8,616；312 根新增中有 20 根线性场 Green–Gauss E 增量超过 0.01。48 个指定壁面、层顶背面、H、R、原生与 FV 口径不能省。下一轮仍需检查原有通过项是否退化。

可另编译 tests/firstrow_probe.cpp 对两个网格的 constant/polyMesh 做同口径 FV 分区检查；参数为旧网格、新网格、新文件前缀（不复用）。[8025 四区复现与裁剪后失败判据](../examples/fan8025/FIRSTROW.md)。需独立记录最终导出四区，不得把裁剪前的通过记为成品通过。

### 2026-12-21 ports01 · 以此批为新对照

推荐新批次保留与 ports01、jointcaps 的独立比较，firstrow 原始基线不覆盖。沿用上面的固定 STEP × poly/prism 门槛，`-Previous ports01`，源与配方不可按案例调参。对比 [ports01/REPORT.html](file:///D:/MeshFlow-regression-20261220/runs/ports01/REPORT.html)：26/26 生成、回读和 OF14，原生 13 ok / 13 warning，05-obstacle/prism 的 9 个 FV >80° 仍在，不能当作已修复。26 组 five-file polyMesh 与存在的层文件逐个匹配 firstrow。新增插件用 [独立测试和隔离构建](../backends/STAGES.md)，不要将可选试验路线与默认 26 例混合统计。还应运行 tests/test_product_gate.py、[8025 四区对照及最终外检](../examples/fan8025/PORTS.md)。

## Front02：生成端 A/B、平面环与转静联合约束

持续以同一冻结清单、配方和阈值复跑。保留 ports01，候选批次 front02 → front02b → front02c。主比较为 **front02c-verified 对 ports01**；前两批是过程记录，不用其通过项补 C。新 CLI 摘要以各自 engine.json 为准。26 组是默认后端回归，不是无 Gmsh 的 26 组。

- 首轮超时以及缺失外检均需保留失败状态。C 首测 05-obstacle/prism 的 run 已完成但 check 超时；同网格同 CLI 在原 30 s 内补验，包含逐文件前后指纹。额外一次 05 重生成也超时，不将其算作通过。09-onera-m6/poly 按相同配方和 240 s 限制独立重跑。source-receipts.json 记录汇总来源，合并样本仍需再跑全 26 份 OF14，不能借用其它批次的日志。不能将补验汇总说成“首轮一次通过”。
- 样例和分段验证见 [8025 说明](../examples/fan8025/FRONT.md)。隔离两组：真 OFF（--no-optional-repair；不匹配）对 OFF，ON（含匹配）对 ON。不能将收口前 / 必要收口后 / 选修后 / 接口裁剪成品混作同一阶段。核对生成母网指纹、相同层记录、拼装的实际来源、裁剪后内外偏斜分项及双阈值 OF14 原始回执。对偶平面环自交是硬错误，不能以正面积或外检通过替代简单性检查。
- 增加最小后端测试：配置独立 Netgen 解释器和可信目录后，运行 `py -B tests/test_spatial_provider.py <新CLI> <含01-cavity的完整基准批次目录> <全新输出目录>`，核验无声明时拒绝空间约束、组件版本与底层引擎版本分开。标准插件及缺失依赖测试仍照前节。
- C 的源文件、分阶段产物在 D:/MeshFlow-Front02；研究样本不是合格产品。接口站点需通过 --port-front 显式传入。若叶轮内侧裁剪偏斜或层顶背侧第二圈退化，不得用静子的改善抵消。


## 表面重分组或前沿改变（cut03 起）

固定 STEP/配方/门槛与 26 组全量验收照常执行。原同拓扑 fv_columns.py 和 audit_joint_disks.py 遇到壁面指纹变化必须停止，不能屏蔽断言或改按编号匹配。此时用 `py -B tests/remesh_audit.py <旧批次> <新批次> <旧热点目录> <新热点目录> <新对照目录>`，保留两侧全样本 FV 分布、精确同底面配对、未配对的 old_only/new_only、背面和各壁面的实测记录。角度、丢失/新增面另外跑 track_extremes.py。8025 同时验收开启和关闭可选修复，装配后再核对 21 条测线、几何指纹、两侧命名与覆盖率。见 [cut03](../examples/fan8025/CUT03.md)。

## 合并开发版：终态支撑与回读证据

- `generated` 仍是收口后、可选修复前的实网格。打开可选修复时，先让后续聚合选择确定邻居；关闭时不执行这段优化。两种模式都保存 `contact-input`，之后只针对终态低权重邻接作一次局部构造。用 `--trace-stages` 比较它和 `final`；不能把这一步的贡献算成原始布点的改善。
- 受约束选点冻结物理边界、棱柱和收口点，拒绝后恢复原坐标与体积矩。仅在一侧为层、另一侧为孤立核心四面体且不能移动时，才尝试正重心坐标的 1→4 内点剖分：不切层顶，不改变四张外面，明确增加 3 个核心四面体，并检查内外权重、邻居、体积比、偏斜、角度及方向秩。没有合格候选则保持原状、记录 `unplaced`，终检照常失败。计数见 `manifest.json → stats.meshing.dual_grading.fv_guard.contacts`。
- 原 `regress_step.py` 命令会逐个运行 `quality --product`，校验 CLI、重开网格（包括 `meshflowLayers`）、生成报告和严格报告的摘要。只有连续量的读写舍入比对使用相对误差 1e-12；层数、面号、判定结果、拓扑及门槛不作近似。OF14 需原日志及网格哈希，不能只交 CSV。旧批次无新证据时不自动补绿。对已完成的新批次只做重新汇总，使用 `--collect --report-tag <新英文名>` 避免覆盖旧表。
- 裸 `polyMesh` 重开时，规则扫掠的目标来源为 `observed_max`，生成时为 `recipe`。仅在输入/随网格保存的配方与回执、清单的 SHA-256 一致，且每壁全部列数、完整列数、层数直方图都证明**每根柱都等于请求层数**、无减层和终止时才允许这项来源差别。`local_plan` 不得转为观察值，丢失计划或壁面仍然失败。终检还比对两份报告的完整拓扑、偏斜、支撑模板、权重与体积等关键量。
- 另跑 `python -B tests/fv_regression.py <kit/runs/批次> <全新输出目录> --exports`。它用独立的投影面积一阶矩和有符号体积复算，并核对 CGNS/VTK、低权重、反向支撑、夹角、邻接体积比、线性 GG 和二次场 QR。保留原包 `audit.py` 的结果；顶点均值法和投影面积法不同，不能将差异算作几何改善，也不能用补验覆盖超时或旧门禁失败。
- 风扇 OFF 仍使用四份冻结输入加 `--no-optional-repair`，不做匹配尺寸的可选优化。成功装配、CGNS 独立回读与两进程 QFlux 验证后，执行 `bash tests/check_ports.sh <案例目录> <全新日志目录> --off`，再执行 `python -B examples/fan8025/product_gate.py <案例目录> <日志目录> <新回执.json> --off`。应有 4 个原区及 4 个裁剪区 × 65°/80° = 16 份验证，缺一即不放行。ON 不加这两个 `--off`，仍需 2 个匹配区及 4 个裁剪区共 12 份。失败时不跳过严格检查强行导出。
- 脚本反例：`python -B tests/test_product_gate.py`、`python -B tests/test_strict_readback.py`、`python -B examples/fan8025/test_precut.py`。预裁剪需 NumPy + Shapely ≥2.1，回读还需 h5py 和 VTK。独立桌面 GUI 复测与整机放行另计；这些诊断不验证流场精度。

### 8025 裁剪时的局部拒绝

避交的初始平面位移也需要通过支撑检查。预裁剪仅在实测负支撑时回退相邻单元上本次提议的可动平面点，冻结被撤回点后重算原始邻域与外圈。没有可撤回的位移就报错，不接受反向面。尝试时同时守住顶点平均及投影面积/有符号体积两种权重下界；最终产品判定仍使用真实 FV 口径。各区 `precut.json` 的 `rejected_separation` 保存被拒单元和顶点。单区质量失败保留诊断，切勿当作已完成 CGNS/QFlux 交付。

### 层顶距离与尺寸比的离线复核

`python -B tests/test_cap_metrics.py` 覆盖共用面的方向、翘曲面投影形心、局部体积矩、协议及异常输入。`compare_caps.py`、`compare_dual.py` 与 `cap_tail.py` 按各自报告声明的 `fv_convention` 独立读取实际网格。v1 使用投影面积一阶矩、以各单元的面心均值为参考点的有向面锥；旧文件只在没有该字段时采用原来的三角扇口径。未知声明、层顶非正支撑和体积或距离不符都要报错。

在新建的空输出目录中运行 `python -B tests/compare_caps.py <旧批> <新批> <输出目录>/cap-size.csv` 和 `python -B tests/cap_tail.py step <旧批> <新批> <输出目录>`。前者覆盖全部 26 组，后者只统计包含 meshflowLayers 的带层组。两份新表都不能替代原始回读或覆盖旧门禁记录。
