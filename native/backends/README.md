# MeshFlow 独立网格后端 · provider01

> 当前默认 `auto` 保留原算法，不是自动挑选或失败重试。`netgen` 旧配方算法名不代表调用了独立 Netgen。查看 `manifest.json → stats.meshing.backend`（多区为各区 meshing.backend）。试用入口：`D:/MeshFlow-Backends01/OPEN.cmd`；带参数时转发给 CLI，不带参数启动 GUI。运行依赖本机 MSYS2 和已安装的独立运行环境，不是可拷贝到任意电脑的单文件。

## 选择与约束

在 GUI 的“网格内核”选择，或在单区域 JSON 根、每个 `regions[]` 的同一层添加一项，例如 `"backend":{"surface":"gmsh","volume":"netgen","dual":"native"}`。多区不允许根级 backend。只认固定枚举，禁止配方指定命令、脚本或可执行文件。通常 `algorithm` 仍为 `polyhedral`、`polyhedral.enabled=true`、`strategy=native`。请求不支持时失败，不删层、不换引擎。日志与网格检查都要保留，不能只看文件存在。

|代号|surface|volume|dual|说明|
|---|---|---|---|---|
|自动|gmsh|auto|native|旧配方；包括专用扫掠和平板；核对实际 volume|
|A|gmsh|gmsh-delaunay|native|Gmsh 算法 1；冻结层顶可用|
|B|gmsh|gmsh-frontal|native|Gmsh 算法 4；不是独立 Netgen|
|C|gmsh|netgen|native|独立 Netgen 填充已有三角面壳/自由曲面层顶，保留自研受限对偶与收口|
|D|gmsh|gmsh-delaunay|foam14|无层。从 A 的纯四面体经独立 polyDualMesh 转换|
|E|gmsh|netgen|foam14|无层。从 C 的纯四面体经独立 polyDualMesh 转换|
|F|netgen|netgen|native|独立 Netgen OCC 从 BREP 生成表面及体；不调用 Gmsh 生成，不支持已有层顶或圆盘场|

A/B/C 每次由同一 CAD/配方重新生成面壳，只有 `skin_sha256` 一致才称“同一表面”。签名按带标签的三角面物理坐标排序，不依赖点编号。C 还逐点、逐三角连接和标签验证输入输出；自身不合格则拒收。D/E 要逐个核实 `parent_sha256` 与对应的 A/C 相等（坐标及四面体连接，m），不把仅同 CAD 认作同母网格。独立重跑不承诺位级确定性。F 是另一项全流程试验。按区域比较各自实际单元数；同参数不等于同预算。5 个专用铺层案例仍以原路径走固定回归，不能挪作试算成功。`polyDualMesh` 不处理已铺层的成品。`blockMesh`/`snappyHexMesh` 不在本期：未实现的完整后端不能在 GUI 当作可用选项。

## 适配和替换

- 上游 CAD 和命名仍由 OCCT 管理。`src/backend.hpp/.cpp` 负责 `SizeField`、`Triangulation`、签名、文件协议和独立进程；`meshing.cpp` 与 `freeform.cpp` 使用同一入口。`sizes()` 合并重叠局部约束取严值，使用 CAD 长度单位；冻结自由曲面使用 m 并缩放目标和圆盘。Netgen `maxh/minh` 是请求值；`grading=growth-1`，无增长设置为 0.30，要求 (0,1]，不是边长/体积比硬约束。C 先 `CalcLocalH`，再在局部面节点和接口圆盘采样 `RestrictLocalH`。F 将名称和局部上限附加到按面积/中心一一匹配的几何面；歧义拒收。两种均显式 `OptimizeVolumeMesh` 三步。Gmsh 仍使用其相应原生场，Frontal 与 Delaunay 对尺寸场响应不同。`optimizer_fallback_reason` 是同一 Gmsh 后端的优化器降级，不是体网格引擎替换。
- `backends/worker.py` 以 `python -I -B -X utf8` 经 QProcess 在私有临时目录中运行。`request.json` op=fill/occ/foam；小端 int32 计数与零基连接，float64 坐标。skin.bin = np,ntri, xyz[np,3], [i,j,k,faceId][ntri]，tet.bin = np,ntri,ntet, xyz, tris+label, [a,b,c,d][ntet]。OCC 使用 cad.brep；foam 用 `constant/polyMesh`。返回 `result.json`，运行时间/版本/二进制哈希及调用参数进入 manifest；进程失败保留 `backend_failure.json` 或 run.log。质量失败可能已输出诊断网格；不算通过。
- `backends/poly_dual.sh` 使用本机 WSL `FanOF14` 已安装的 `/opt/openfoam14`，`polyDualMesh -noFunctionObjects 60` 后 `checkMesh -constant -noFunctionObjects -nonOrthThreshold 65`。检查 `Mesh OK.` 与 `End`、排除 `Failed`。C++ 回读、构造拓扑并核对边界名、非空及分片面积漂移（2% 拒收阈值，不是 CAD 精度承诺）；最终原生与导出审计另算。只交换文件，不链接 OF 源码或库。安装依赖仍包含 Gmsh，即使 F 不走 Gmsh 生成也不能声称已解除其链接或分发许可限制。
- 运行时指定 `MESHFLOW_BACKEND_PYTHON` 为独立环境的绝对 python.exe 路径；`MESHFLOW_BACKEND_WORKER` 为可信适配层的绝对 worker.py，兼容替换需同时部署同目录的 poly_dual.sh（LF）。不设置时使用编译期源码路径。后端缺失报错。自行编译或修改上游时另建环境，保留 commit/补丁、编译器、wheel 与加载库哈希并新建批号。要使用自编的 OF 二进制，在独立的脚本副本 source 对应 bashrc，并通过该副本的 worker 运行，核对 manifest 记录的二进制哈希。无需改配方或在核心编译 GPL 源码。当前未改上游代码或补丁。

## 独立环境和复测

```powershell
# 在 native 目录，先安装 MSYS2 UCRT64 工具链、Qt6、OCCT、Gmsh、CGNS、nlohmann_json、CMake、Ninja
$env:Path='C:\msys64\ucrt64\bin;'+$env:Path
$py='C:/Users/25832/AppData/Local/Python/pythoncore-3.14-64/python.exe'
./backends/build.ps1 -Build D:/MyMeshTest/build
./backends/bootstrap.ps1 -Directory D:/MyMeshTest/ng -Python $py
$env:MESHFLOW_BACKEND_PYTHON='D:/MyMeshTest/ng/Scripts/python.exe'
$env:MESHFLOW_BACKEND_WORKER=(Resolve-Path ./backends/worker.py).Path
# 先按 tests/STEP_REGRESSION.md 使用新的冻结目录和批号跑 26 组；本机示例沿用已冻结版本，不重写实际结果。
$kit='D:/MeshFlow-regression-20261220';$tag='provider01';$exe="$kit/engines/$tag/meshflow.exe";$out='D:/MyMeshTest/compare'
$env:MESHFLOW_BACKEND_WORKER="$kit/engines/$tag/backends/worker.py"
$env:PYTHONPATH="$pwd/build/8025-zones/python314-deps;$pwd/examples/fan8025;$pwd/tests"
$env:OMP_NUM_THREADS='1';$env:OPENBLAS_NUM_THREADS='1'
& $py -B -X utf8 tests/backend_matrix.py $kit $exe $out --auto "$kit/runs/$tag" --jobs 2
& $py -B -X utf8 tests/backend_inspect.py $kit $out
# 换成实际 WSL 挂载路径。结果目录必须不存在，非零可能是网格拒收，逐行检查 results.csv。
$check=(Resolve-Path tests/backend_foam.sh).Path.Replace('\','/')
$sh=wsl -d FanOF14 --exec wslpath -a $check
wsl -d FanOF14 --exec bash $sh /mnt/d/MyMeshTest/compare /mnt/d/MyMeshTest/compare/foam14
$fan='D:/MeshFlow-8025-jointcaps';$trial='D:/MyMeshTest/fan-C'
& $py -B -X utf8 tests/backend_matrix.py $kit $exe $trial --fan $fan --profiles C --jobs 1
& $py -B -X utf8 tests/backend_fan.py $trial $fan C
wsl -d FanOF14 --exec bash $sh /mnt/d/MyMeshTest/fan-C /mnt/d/MyMeshTest/fan-C/foam14
```

审计解释器与后端 venv 分开。审计需 NumPy/h5py/vtk，风扇额外依赖 Shapely、Matplotlib 等。固定批 240 秒生成/30 秒回读；风扇大区 1800 秒/180 秒。`inspection/*.json` 逐例，`linear.csv` 用同一壁面几何配对；`--auto` 仅借用同 CLI/模型/配方且实际体引擎吻合的结果，`--watch` 仅用于正在运行且预计能结束的批次。峰值内存为 Windows 主 CLI 工作集，不含 Python、WSL，缺失留空。失败没有实际父网格哈希时不可猜测匹配。

## 版本与来源

Netgen 6.2.2608，绑定 libngpy 的 SHA256 为 `6d9138413b35eb32cd3226fa0e61af3ab9d4986357b3e9ccacf99736235d37ae`（[上游](https://github.com/NGSolve/netgen)，wheel 元数据 LGPL-2.1-only），netgen-occt 7.8.1，NumPy 2.5.5；wheel 固定在 `windows314.lock`，本机原始安装回执 `D:/MeshFlow-Backends01/upstream.json`。OpenFOAM Foundation 14（[源码与构建](https://openfoam.org/download/14-source/)，GPLv3），`polyDualMesh` SHA256 `57743d3f3277023093eaa4fb6c246634ee3dd68a1ba835a96c4a6256c470928f`。Gmsh 4.15.2 为旧对照；`engine.json` 有 DLL 及主程序哈希。这里只是本机验证，外发必须另核许可证、发行件及第三方声明。


## provider01 复核与独立诊断

GUI 在“生成表面网格”选网格内核，在体网格任务复核所选内核。默认自动不改旧版结果；显式选择失败不会改用别的引擎。带层保留自研对偶与层顶重构；OpenFOAM 整体对偶不适用于有棱柱层的区域。

接续上面的固定 STEP 矩阵和四区生成命令。所有新运行使用全新目录；失败时先看 receipt、run.log、各独立复检，不覆盖失败记录。诊断失败样本不改变原生判决。多区拼装以各区通过为前提，切勿用另一引擎输出补齐失败区。下例假设 `$root='D:/MyMeshTest'`、`$out="$root/compare"`、`$trial="$root/fan-C"`。独立 Netgen 的转子在 provider01 被拒收，`backend_fan.py` 写出诊断图后返回非零，以下静子试验仅为隔离变量。

```powershell
& $py -B -X utf8 tests/backend_rejected.py $kit $out
& $py -B -X utf8 tests/backend_regions.py $out "$out/zones"
& $py -B -X utf8 tests/backend_cuts.py $out
& $py -B -X utf8 tests/stator_only.py $fan $exe "$root/stator-B" B
& $py -B -X utf8 tests/backend_contacts.py $fan $root
$fs=(Resolve-Path tests/backend_fan_foam.sh).Path.Replace('\','/')
$fsh=wsl -d FanOF14 --exec wslpath -a $fs
wsl -d FanOF14 --exec bash $fsh /mnt/d/MeshFlow-8025-jointcaps /mnt/d/MyMeshTest /mnt/d/MyMeshTest/fan-of
& $py -B -X utf8 tests/backend_report.py $out "$kit/runs/$tag" $fan "$root/REPORT.html"
```

`backend_report.py` 对新批次输出 `cases.csv`、`totals.json` 和 `fv-paired.csv`。HTML 含人工复核结论，只允许在本批冻结矩阵及风扇清单下生成（`tests/backend_report.py D:/MeshFlow-Backends01/matrix D:/MeshFlow-regression-20261220/runs/provider01 D:/MeshFlow-8025-jointcaps D:/MeshFlow-Backends01/REPORT.html`）。新批次按实际结果重新写结论。`R` 是核心体心与末层体心到接触面的法向距离之比，`H` 是相邻大单元与小单元体积比的立方根。独立 OF14 需查原始 `Mesh OK.`、`End` 和退出码，阈值 80° 的补查不替代 65°。风扇 9 区各两次，失败时脚本非零；旧网格与候选转子的偏斜均未通过。这些是几何与离散诊断，未调用 QFlux 求解。


增量： [meshflow.stage/1 受信阶段、隔离构建与真实带层复测](STAGES.md)。插件路线是试验选项，不替换默认。
