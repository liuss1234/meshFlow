# 四面体尺寸与对偶过渡：dualbalance

## 边界与算法

- 保留原生成器：普通无层四面体默认 Gmsh Frontal (4)，有通用尺寸增长场时使用 Delaunay (1)；自由曲面先形成层顶封闭前沿，再以 Delaunay 填芯，调用 Gmsh 的 Netgen 四面体优化，失败沿用原回退。不是独立 Netgen 替换版。参考 Netgen 上游 [MeshingParameters](https://github.com/NGSolve/netgen/blob/master/libsrc/meshing/meshtype.hpp) 的 `uselocalh`、`grading`、`elsizeweight`、`optimize3d` 与 [三维网格优化代码](https://github.com/NGSolve/netgen/tree/master/libsrc/meshing) 的节点移动、交换、拆分与合并思路。下列图传播、裁剪对偶插值与成品有限体积回退是本项目设计，不是上游公式逐项复刻。
- `src/dual_grading.cpp`: 表面三角形等面积正三角形边长为 L；有层面采用邻点实际计划的末层厚度均值 t（局部压缩倍率和层数），以 `clamp(4t,0.45L,L)` 为局部种子。未铺层时用 L。多源 Dijkstra 沿四面体边取 `min(h_i + g*d_graph(i,x))`，默认 g=0.30，有显式尺寸增长率时 g=growth−1。这里的 g 是长度斜率，不是层厚倍率，也不保证任意两相邻成品单元都符合一个固定倍率。
- 不改 CAD、前沿或母网格连接关系。仅对靠壁内部点试算一次法向/切向和边长平衡位移，按最短边限步、回溯；要求每个相邻四面体的有符号行列式与原值同号且比值大于 0.72，限制 mean ratio 下降。位移通过普通与受保护对偶、部分裁剪星形邻域的实际重心插值权重传递，在多边形柱压缩编号时同步重排。它不是把所有试算位置写回四面体文件，也不改变用户单独请求纯四面体的旧路径。
- 聚合及收口完成后冻结壁面、棱柱/多边形柱、过渡和非多面体单元。无层核心对相邻等效边长比 H>1.5 的面用体积差推动共享节点。有层先拉近距离比 R>2 的层顶邻居并纠正横向偏移，再重算实际法向和体心；第二次同时让体积比大于 12 的核心邻居让出空间，避免把畸变推到下一圈。局部目标含 `max(log(V大/(8V小)),0)^2` 的体积尾项。常数是试验参数，不是放宽验收标准。
- 每个候选位移对所有相关单元及其全部面联合检查。对顶点均值、体积一阶矩以及独立有限体积支撑分别防止翻转、超限或恶化，并检查扭曲、面权重、偏斜、体积、增长、所有邻近层顶。代价没有下降或触发保护即缩步，四次都失败则恢复原顶点、几何与缓存。`manifest.stats.meshing.dual_grading` 分开记录试调母点数、成品接受和否决次数、使用母点插值的接受次数。接受次数不等于唯一移动节点数。

## 复核

按 `../../tests/STEP_REGRESSION.md` 执行 `regress_step.py`、`mesh_hotspots.py`、`compare_dual.py`。同一模型、固定参数，不改原始文件。前后拓扑与层记录不完全相同则 `compare_dual.py` 停止，不复用旧面号。八项自由曲面案例用有符号体积矩重算 R，核对真实接触面数和最大值；其他路径不套用蜂窝柱分类。使用 8025 原始 blades 配方和三份分区配方，运行此目录中的脚本：

```powershell
# 设置 MSYS2 PATH、Python 3.14、依赖和工作目录见 README.md；各目录不可覆盖。
& $cli run $bladeRecipe "$job/blades"
& $py -B -X utf8 "$ex/verify.py" $job --cases blades --exe $cli
& $py -B -X utf8 "$ex/centroids.py" "$job/blades"
& $py -B -X utf8 "$ex/local_quality.py" "$job/blades" "$job/blades" --screen-flat
& $py -B -X utf8 "$ex/dual_sections.py" $controlRotor "$job/blades" $job
& $py -B -X utf8 "$ex/assemble.py" "$job/QFlux" --near $unlayeredRoot --rotor "$job/blades" --exe $cli
& $py -B -X utf8 "$ex/audit_zones.py" "$job/QFlux"
& $py -B -X utf8 "$ex/growth_audit.py" "$job/QFlux" "$job/QFlux/growth.json"
```

逐步核验退出码、JSON 诊断及哈希，并按 README 单独执行 QFX 保存和另进程回读。`dual_sections.py` 仅适用相同编号的这对 8025 输出；对照也须先执行 `centroids.py`。断面来自实际面环与切平面的交线；`contact.png` 是主动选出的局部改善示例，需与固定位置 `transition.png` 及全部接触面分布同时查看。R 指共享层顶至核心体心与至末层体心的法向距离之比。H 指相邻大/小体积比的立方根。VC 为本单元体积除以所有共面邻居中的最大体积、上限 1。三者不可互换。

本次原始输出在 D:/MeshFlow-8025-dualgrade（baseline 为 engineering01，blades 为第一轮，run 为无层三区）与 D:/MeshFlow-8025-dualbalance（第二轮 blades 与四区复核）。`dual_review.py` 按此次目录布局汇总两轮结果，读取第二轮目录的 `hotspots-before`、`hotspots`、`dual-stator.json`、`dual-size.csv` 及 QFlux 子目录。没有运行流场求解。不要将风扇全部区域、70 张叶片面、14 张主曲面、指定生长壁面及单条探针混为同一覆盖率指标。
