# 8025 · 多边形柱顶直接参与核心重构（capcore）

[本机报告与原始数据](file:///D:/MeshFlow-8025-capcore/REPORT.html) · [13×2](file:///D:/MeshFlow-regression-20261220/runs/capcore/REPORT.html) · [原有尺寸场说明](DUAL_GRADING.md)

## 范围与方法

- 在自由曲面 `freeform-dual`、开启 `polygon_walls` 的路径，`grade_dual` 后以 `meshflowLayers-v3` 对应的列记录为约束执行 `rebuild_layer_caps`。不移动原有节点、不改变壁面、层数或单列轮廓，不替换已整面相接的层顶。`polygon_layers.cpp` 以有向边抵消重建简单外环；当前局限于 n−2 三角剖分的盘，含中心点的扇形等保留。共用一个核心邻居时重写两侧壳；不同邻居时纳入对角边星形邻域（含只接触该边的单元），向核心侧试插脊点，试验不同的过渡多面体封闭方式。整张顶面只有一个 owner 和一个 neighbour。
- 对候选先做闭壳/反向半边、面数预算、带符号子体积、面扭曲、正体积和体积比检查。新过渡体及受影响核心至少六面，原核心保留至少 55% 体积。顶点均值、体积矩与有限体积投影中心检查法向支撑、面权重、偏斜，新增接触和受影响面限制高角；不可接受则回退原分片，不删难列。首轮 capfit 的四、五面核心分别 689 和 258 个，已拒绝；capcore 为 0。`tests/test_freeform.cpp` 包含刻意撕开层顶、面预算不足回退及原节点、体积检查。
- 无铺层路径 `repair_clipped_dual`：以体积下限及非壁面、显式尺寸 patch 的局部目标为依据，尝试一次消掉同一邻居之间完整共享面集，避免只删一片导致自邻居。局部等效边长目标取指定尺寸的 0.55 倍；`balance_patch_dual` 对裁切后过小的单元最多执行五次受限松弛，设 1.4 倍最小体积的缓冲。均为工程启发式参数，不是放宽质量标准或保证最小尺寸。只用几何、层记录和配方，不按文件名或 CAD 号分支；不跨区合并或强制转静共形。
- 方法依据：Owen & Saigal, *Formation of pyramid elements for hexahedra to tetrahedra transitions* (2001), DOI `10.1016/S0045-7825(00)00330-3`，启发来自不动一侧界面、局部换拓扑/插入过渡单元；OpenFOAM `removeFaces::compatibleRemoves`，参考合并涉及的完整面集。此处是独立的多边形柱/多面体变体，不是论文的六面体-四面体算法照搬，也未调用商业网格 DLL。

## 复跑（从 native 目录运行）

环境和全量要求见 [固定回归](../../tests/STEP_REGRESSION.md)。用新建空目录，不覆盖历史；准备用于 STEP / VTK / CGNS 检查的 NumPy、VTK、h5py、Shapely 与 Matplotlib。`$cli` 指向新冻结的可执行文件，`$py` 指向本机 Python 3.14。每步检查退出码和 JSON，不用 `python -O`。实测输入为下述目录的配方，原始 STEP 的本机路径在配方里。

```powershell
$ex=(Resolve-Path examples/fan8025).Path
$base='D:/MeshFlow-8025-dualbalance'    # 复现此轮；新比较改用 capcore
$ref='D:/MeshFlow-8025-capcore'
$env:PYTHONPATH="$PWD/build/8025-zones/python314-deps;$ex;$PWD/tests"
# $job 必须是未使用的独立绝对路径，$cli、$py 已配置
if (!$job -or (Test-Path -LiteralPath $job)) { throw 'set a fresh job path' }
New-Item -ItemType Directory -Path "$job/run" -Force | Out-Null
foreach ($z in 'stator','inlet','outlet') {
  & $cli run "$ref/run/$z.recipe.json" "$job/run/$z"
  if ($LASTEXITCODE) { throw $z }
}
& $cli run "$ref/blades.recipe.json" "$job/blades"
& $py -B -X utf8 "$ex/verify.py" $job --cases blades --exe $cli
& $py -B -X utf8 "$ex/centroids.py" "$job/blades"
& $py -B -X utf8 "$ex/local_quality.py" "$job/blades" "$job/blades" --screen-flat
& $py -B -X utf8 tests/cap_tail.py rotor "$base/blades" "$job/blades" $job
& $py -B -X utf8 "$ex/cap_sections.py" "$base/blades" "$job/blades" $job
& $py -B -X utf8 "$ex/cap_sections.py" "$base/blades" "$job/blades" $job --plot
& $py -B -X utf8 "$ex/assemble.py" "$job/QFlux" --near "$job/run" --rotor "$job/blades" --exe $cli
& $py -B -X utf8 "$ex/audit_zones.py" "$job/QFlux"
& $py -B -X utf8 "$ex/cap_export.py" $base $job "$job/cap-export.json"
& $py -B -X utf8 "$ex/growth_audit.py" "$job/QFlux" "$job/QFlux/growth.json"
& $py -B -X utf8 "$ex/cap_interfaces.py" "$base/QFlux" "$job/QFlux" $job
```

`cap_sections.py` 是本次对照：前后都须有 `outer-caps.csv`，以 CAD 与壁面坐标匹配，要求壁面和全部层截面未改变、存在实际恢复整面的剖切示例。若修改了铺层或用不同基线，请先检查前提与图例，不可用原面号跨版配对。`cap_export.py` 分别对每版追踪原始 polyMesh 到同版最终 CGNS：装配保留内面编号但外面可拆分，核验 NGON 点环、坐标和两次相反 NFACE 归属。QFX 保存、另进程回读见本目录说明。原始转静域另跑本机 OF14；`D:/MeshFlow-8025-capcore/reproduce/` 存有这一轮专用报告、面数复核和偏斜定位工具，此轮报告不应当成通用验收判据。

## 结论和下一步

本轮从 STEP 重划无层三区（capfit），核对哈希后在只收紧铺层分支的 capcore 复用，见 `unlayered.json`；最终转子、四区导出及全回归使用 capcore。另用 capcore 从 STEP 独立重划静子、入口、出口，`replay/hashes.json` 证实 15 个 polyMesh 文件与装配输入逐字节一致。11,355 列中共享 6,294→7,056，面积 63.91%→69.40%；其中叶片 68.79%→73.02%。70 张叶片面完整四层覆盖 95.48%，14 主曲面 97.77%，叶尖端面 96.31%，小圆角 94.36%。转子顶面少 2,414 三角片，核心内部新增 5,029 三角面，净增 2,615。整体层顶 R 面积 P95 8.092 持平，最差壁面 R P95 12.943→13.067，不能只报局部漂亮剖切。静子小于 1e−13 m³ 单元 23→0、VC≤0.01 由 1→0，转静尺寸比 H 面积 P95 1.887→1.777，极值仍 5.711；静子原生 >65° 77→78，仍有扭曲警告。QFX 4 区 54 边界 10 接口对回读通过，不等价于流场验证。

先处理 `skew-pairs.csv` 的 31 个 OF14 失败面，按坐标核对旧版位置相同，七片叶尖的主面—端面交界（首层 24、第二层 7），不是新层顶。其次减少脊点周围新增三角面、兼顾 H 与 R 长尾，避免由接口移入核心；静子至出口最大 H 仍 11.239。守住 6 面、覆盖、首高、两种中心与 FV 的约束，不用删除难点、放宽阈值或更改固定配方过关。
