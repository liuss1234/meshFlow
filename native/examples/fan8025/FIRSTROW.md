# 8025 / firstrow — 复现与数据口径

仅处理给定 STEP 的网格，未配置 MRF、求解流场或推算 y+。使用主机 MSYS2 UCRT64 构建的 CLI，默认后端不变。新目录不可与原网格共用。先根据 tests/STEP_REGRESSION.md 设置 MSYS2、Python 与依赖。首行参数示例中 $job 必须是未使用的绝对路径。原始验收按 jointcaps 各区同名配方原样复制运行，以下命令由模板构造等价配方。

```powershell
$ex=(Resolve-Path examples/fan8025).Path
$cli=(Resolve-Path "$build/meshflow.exe").Path
$env:OMP_NUM_THREADS='1';$env:OPENBLAS_NUM_THREADS='1'
& $py -B -X utf8 "$ex/run.py" $step $job --cases blades --graded --exe $cli
& $py -B -X utf8 "$ex/run.py" $step "$job/run" --cases stator inlet outlet --port-growth 1.10 --exe $cli
& $py -B -X utf8 "$ex/centroids.py" "$job/blades"
& $py -B -X utf8 "$ex/local_quality.py" "$job/blades" "$job/blades" --screen-flat
& $py -B -X utf8 "$ex/verify.py" $job --cases blades --exe $cli
& $py -B -X utf8 "$ex/assemble.py" "$job/QFlux" --near "$job/run" --rotor "$job/blades" --joint-sizes --exe $cli
& $py -B -X utf8 "$ex/audit_zones.py" "$job/QFlux"
& $py -B -X utf8 "$ex/growth_audit.py" "$job/QFlux" "$job/QFlux/growth.json"
& $py -B -X utf8 "$ex/cap_interfaces.py" "$old/QFlux" "$job/QFlux" $job
& $py -B -X utf8 tests/cap_tail.py rotor "$old/blades" "$job/blades" $job
& g++ -std=c++20 -O2 -Iinclude -Isrc tests/firstrow_probe.cpp "$build/libmeshflow_core.a" -o "$job/fvprobe.exe"
& "$job/fvprobe.exe" "$old/blades/constant/polyMesh" "$job/blades/constant/polyMesh" "$job/rotor"
& $py -B -X utf8 "$ex/firstrow_views.py" "$old/blades" "$job/blades" $job
& $py -B -X utf8 "$ex/firstrow_views.py" "$old/blades" "$job/blades" $job --crest
```

按顺序执行，任一步非零立即停查；QFlux 厂商原生工程回读见本目录 README.md。不要将本次的面号、TSV 或层标记直接用于别的拓扑。接近退化几何时保留分片，不能只根据整面列数判断可用性。

## 算法与保护

* 棱柱顶：先用原有保守的铺层、对偶、聚合流程；在修复后的真实邻接上，再展开每根柱顶三角盘的边界环。所有穿过对角线的供体都参与。联合核算最外层和核心的新壳；若不能抵消所有内面，则用实际供体法向净空与侧面方向构造不同倾斜量的脊点，禁止通过把更多三角面移到背面来换整顶。验收包括有向半边、星形壳、正体积、三种中心、权重、过渡距离和新增侧面的有限体积偏斜。另统计背面两圈及线性场梯度误差，而非以剖面代替数值诊断。
* 极端夹角：只在非铺层、非收口核心里枚举 2–4 单元小腔的闭合分隔环（壳面数上限 16），交替搜索相邻供体、消掉限制自由点运动的小内面并进行最差面优先的受约束步长搜索。不可行则原样保留。阈值沿用原验收文件；大于 80° 是专项追踪线，不是 90° 硬失败线。方法沿用 Klingner 与 Shewchuk 2007 的局部腔体改造思路，评价函数针对本项目有限体积中心，并非其四面体实现。
* 叶尖偏斜：对完整的三角底棱柱列，从壁面连续追踪至层顶。只在同级侧面存在 OF 偏斜超限时，以相同重心坐标贯穿列深分成三列。固定原三角形边界及每级轮廓，核查有符号棱柱雅可比、相邻全部侧面和顶面供体。列数会增加，覆盖率按面积、不是按列数计算。
* 接口：新增可选 --joint-sizes。板面上真实多边形相交 → 静子体积反馈 → 重算 → 转子反馈 → 裁剪分区 → CGNS 独立复核。CLI match-size 输入按行：零基边界面号、对侧单元体积立方根（m）、交叠面积（m²）；同一面可多行。使用面积加权 log 尺寸差、峰值、超过两倍面积共同筛查。先合适配小单元，再仅对长尾尝试内部点位移，禁止修改边界环或棱柱层。是成品第一排的双向匹配，不是同节点共形化，也不是强制同一 CAD 网格。初始及中间值见 QFlux/matched/balance.json，交付数值以最终 QFlux/growth.json 为准。

## 切面、成品与外检必须分开

构建回执使用 MSYS2 UCRT64、Ninja、C++20、Qt6、OCCT、CGNS 和 Gmsh。配置为 `cmake -S . -B $build -G Ninja -DCMAKE_CXX_FLAGS=-O2`，然后 `cmake --build $build -j 3` 和 `ctest --test-dir $build --output-on-failure`。从 native 目录运行，先把 UCRT64 的 bin 放到 PATH 首位，避免构建与运行时混用 DLL。使用未占用的 $build、$job。若要逐字对齐旧配方，直接把 $old 下的 blades.recipe.json、run/*.recipe.json 各自复制到 $job 保持层次，并分别用 `meshflow run <recipe.json> <输出区目录>` 生成，再从上文 centroids 步骤继续。保留原 STEP 文件，核对四组 manifest 中 input_sha256 和 recipe_sha256。勿将裁剪后的组合区替代原始分区做壁面编号诊断。

```powershell
& g++ -std=c++20 -O2 -Iinclude -Isrc tests/firstrow_rays.cpp "$build/libmeshflow_core.a" -o "$job/rays.exe"
& "$job/rays.exe" "$job/QFlux/matched/rotor/constant/polyMesh" "$job/matched"
& "$job/fvprobe.exe" "$old/blades/constant/polyMesh" "$job/QFlux/matched/rotor/constant/polyMesh" "$job/matched"
& $py -B -X utf8 "$ex/firstrow_audit.py" "$old/QFlux" "$job/QFlux" "$job/product" --probe "$job/fvprobe.exe"
```

* 21 根测线是该 STEP 的专用验收工具：在保留 CAD 标签的分区上运行，检查叶尖、机壳实穿四层及夹缝中的实际核心单元数。不能直接用于已合并壁面名字的成品或其他几何。
* 成品检查必须另读最终四个 constant/polyMesh。firstrow_audit.py 产生 product-zones.csv 与 product-hot.csv，独立列出内面和边界面。热点同位置只是区域、补丁名和 7 位小数 mm 面心的唯一匹配，不替代四顶点或拓扑证明。现有 CSV 可在单独新目录内用 --reuse 代替 --probe 路径；该目录须有 end-{inlet,rotor,stator,outlet}-{zones,hot}.csv 且无原报告。偏斜 > 4 返回 1，保留失败证据。脚本按 MeshFlow 生成的 ASCII boundary 字段解析，不是通用 OpenFOAM 字典处理器。
* WSL/FanOF14 的实际判据为 checkMesh -constant -noFunctionObjects -nonOrthThreshold 65 和 80，要求 Mesh OK.、End 及无 Failed/FOAM FATAL，不以退出码代替。测试脚本及回执在本机 D:/MeshFlow-8025-firstrow/{raw-check.sh,final-check.sh,old-check.sh,foam-raw,foam-done,foam-prior}，以独立目录覆盖原区、双侧匹配后和裁剪成品三阶段，不重写任何历史网格。调用顺序为 bash <脚本> <旧版根目录> <待测根目录> <新日志目录>，路径均用 /mnt/d/...；old-check.sh 的第二个目录也用旧版。校验脚本不足以替代流场验证。

## 本轮未解决项

[完整对照及图](file:///D:/MeshFlow-8025-firstrow/REPORT.html)。内面高偏斜 31→0，裁剪后边界高偏斜另有 542→539，旧、新成品均 0/4 通过 OF14。叶轮 >80° 仍有 40；重构第一圈新增一个 FV 低权重 0.04876；R 面积 P95 约 8.092 基本未动。进一步重构需同时约束另一侧、厚度与间距，不能以合面率替代离散质量。不得用合并壁面命名、删去接口或缩短首层来消除这些警告。
