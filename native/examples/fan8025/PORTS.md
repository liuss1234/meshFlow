# 8025 / ports01：生成前传递轮廓，裁剪后独立验收

本批用 firstrow 四份原配方，不改尺寸、质量阈值、面组或层数。阶段插件参见 [STAGES.md](../../backends/STAGES.md)。对外交换网格不等于发布通过；本批未通过成品验收。

## 本地复跑

在 native 目录设置 [STEP 回归环境](../../tests/STEP_REGRESSION.md) 和 [四区依赖](FIRSTROW.md)，使用可导入 NumPy、Shapely、VTK、h5py 的 Python；本机需把 build/8025-zones/python314-deps 放在 PYTHONPATH。保持原 STEP 路径不变。$job 必须是不存在的绝对目录，不要沿用下例历史批号。

```powershell
$ex=(Resolve-Path examples/fan8025).Path
$cli=(Resolve-Path "$build/meshflow.exe").Path
$base='D:/MeshFlow-8025-firstrow'
$job='D:/MeshFlow-NewPortTrial'
& $py -B -X utf8 "$ex/run_ports.py" $base $job --exe $cli
if ($LASTEXITCODE) {throw 'generation or readback'}
& $py -B -X utf8 "$ex/run_ports.py" $base $job --verify-only
& $py -B -X utf8 "$ex/centroids.py" "$job/blades"
& $py -B -X utf8 "$ex/local_quality.py" "$job/blades" "$job/blades" --screen-flat
& $py -B -X utf8 "$ex/verify.py" $job --cases blades --exe $cli
```

run_ports.py 顺序执行实际区域，不触发求解或网络。它从基线复制 blades.recipe.json 和 run/{stator,inlet,outlet}.recipe.json，先生成转子与静子，按对侧 5 个 polyMesh 文件和转子层记录的哈希确认轮廓，由 port_front.py 根据实际开口轮廓弧长取样。盘面尺寸来自原配方；点间最小分离 0.72h，默认不加侧排。后端在原 CAD 平面上先校验投影、面内与尺寸范围，再在生成表面之前嵌入站点。对偶单元的种子由此更靠近后续切线，减少板壁/通流口边缘小碎片；它不是预先强制多边形边与切线完全重合，最终仍需保形切分。采用 Gmsh 默认无层表面 + 原生对偶，仅在两个接收盘启用。不支持一般曲面、带层接收盘或任意转静多侧共形。转静盘仍使用 firstrow 的 --joint-sizes。接口为配对、非共节点，不合并边界标签。

`meshflow.port/1` 是 CLI 宿主输入，不进配方；sites 表行 [x,y,z,h] 一律米。只否决表内点的几何/数值非法并不证明输入新鲜。用 run_ports.py 或 --verify-only 核实请求指纹、对面网格哈希和 manifest 实际消费的站点哈希。本批为缩短时间，入口预先从 firstrow 叶轮生成，装配前验证本轮叶轮的 6 文件完全相同。重复试验不要无校验复用旧站点。

## 生成、必要收口、可选修复和装配不可混同

- `--trace-stages NEW_DIR` 仅用于单区；parent 是母四面体，带层时仅指封闭的层顶核心。before-rim 是核心已拼合、必要收口与壁面多边形柱合并之前。generated 是**必要收口及拼柱之后、可选修复之前**；无层是受保护对偶之后。final 是最终输出前。不是每条路径都有全部阶段。
- `--no-optional-repair` 是显式诊断参数，不跳过层推进安全检查、必要收口或生成期受限重构。不能用作放行捷径。出口无布点对照通过同一个 CLI 去掉 --port-front，再对 generated、final 做相同裁剪。开启单排的关闭修复样本另起 run；比对 parent 和 generated 全部文件。05 的层前沿和母四面体也单独验证。备选 --rows 会在弧段中点两侧加隔行点，当前不设为默认。
- 查看 `meshflow quality <polyMesh> --product --json <新结果>`。fv_skew.internal、boundary 分别统计 FV 偏斜 >4 和无效样本。--product 将其计入退出状态；不带时保留历史原生口径，用于保留失败现场和继续独立诊断。此命令没有触发外检，不能凭内部结果通过最终放行。

## 成品检查

QFlux 保存和独立进程回读按 [README](README.md)，必须使用本批 CGNS。只做导入、另存和重开，不求解。OF 14 的两档日志在 FanOF14 中产生，参数必须填实际的 WSL 绝对路径。两次过程互不替代。外检非零时仍继续收集诊断；以下两个程序都应以成品为准，失败不得发布。

```powershell
$wjob=(wsl -d FanOF14 --exec wslpath -a $job).Trim()
$wsh=(wsl -d FanOF14 --exec wslpath -a ((Resolve-Path tests/check_ports.sh).Path -replace '\\','/')).Trim()
wsl -d FanOF14 --exec bash $wsh $wjob "$wjob/foam-done"
$of=$LASTEXITCODE
& $py -B -X utf8 "$ex/product_gate.py" $job "$job/foam-done" "$job/product-gate.json"
if ($of -or $LASTEXITCODE) {throw 'NOT RELEASED: inspect product-gate.json'}
```

check_ports.sh 不改原成品，在独立临时目录逐区复制 5 个原文件、生成 65° 和 80° 原始日志及 SHA-256；需 matched 两区 4 份、assembled 四区 8 份。product_gate.py 拒绝缺档、重复、退出非零、错误的版本或阈值、哈希不配、未出现 Mesh OK. 和 End、出现 Failed 的记录、内部或边界偏斜超限，以及不匹配的 CGNS/QFlux 回读。原生 warning 与无告警分开报告，外检缺失时不允许默认成功。执行 `python -B tests/test_product_gate.py -v` 检查反例。正式四区检查不使用试划或单区结果。接着按 FIRSTROW.md 编译 firstrow_probe 和 firstrow_rays，执行：

```powershell
& $py -B -X utf8 "$ex/firstrow_audit.py" "$base/QFlux" "$job/QFlux" "$job/product" --probe $probe
& $rays "$job/QFlux/matched/rotor/constant/polyMesh" "$job/matched"
```

第一条在存在高偏斜面时会正常写诊断并返回 1。原始表、分区、截面与日志见 [ports01 本地报告](file:///D:/MeshFlow-Ports01/REPORT.html)。未验证真实流量、压升或 y+。
