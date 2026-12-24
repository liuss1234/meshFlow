# meshflow native · 水密几何工作流

## 自动尺寸与局部加密（QuickSize01）

[使用与复测](QUICKSIZE.md) · [本机启动](file:///D:/MeshFlow/01-软件运行版本/开发/QuickSize01/OPEN.cmd) · [单独验收](file:///D:/MeshFlow/09-测试报告/开发/QuickSize01/REPORT.html)。导入后默认标准档，点选面可加密或跟随全局。原配方与后端不变，首层高度需按工况填写。

## 8025 · 四区尺寸渐变版（2026-12-20）

[打开对比报告](file:///D:/MeshFlow-8025-growth/QFlux/REPORT.html) · [QFlux 原生工程](file:///D:/MeshFlow-8025-growth/QFlux/fan8025.qfx) · [查看器](file:///D:/MeshFlow-8025-growth/QFlux/show-8025.cmd) · [增长率说明](examples/fan8025/GROWTH.md) · [复现](examples/fan8025/README.md)

新交付位于 `D:/MeshFlow-8025-growth/QFlux/`。完整工程请用 QFlux “打开工程”，单独导入 CGNS 不会配好接口。新 MeshFlow 在“生成表面网格”增加可选尺寸增长率（非棱柱倍率）。入口及出口接口目标 0.80 mm，增长率 1.10，外场上限 12 mm。含静子共重划三区，叶轮保持原网格。按非共形接口实际交叠面积，等效边长比 >2 的占比 69.97% → 1.91%；转静最坏接触仍为 6.76 倍。共 550,674 单元，95.48% 全叶片面积有完整四层，仍有局部警告。未做流场计算。

**开发验收**：网格算法或质量检查每轮修改后，除 CTest 外必须执行 [13 个固定 STEP × 两种模式回归](tests/STEP_REGRESSION.md)。[本次逐项对照](file:///D:/MeshFlow-regression-20261220/runs/graded/REPORT.html)。

## 8025 风扇 · 四个网格区与 QFlux（上版对照）

**用 QFlux 打开 [fan8025.qfx](build/8025-zones/QFlux/fan8025.qfx)**，不要把它当成待导入网格。`fluid` 是一个流体求解域，展开后是入口、叶轮、静子和出口四区，共 504,211 单元。54 个边界，10 对非共形接口。单独导入 [CGNS](build/8025-zones/QFlux/fan8025.cgns) 也保留区和分组，但本机导入器把 20 个接口侧默认读成壁面，QFX 已显式配好并用独立进程回读。未设转速，未算流场。

MeshFlow 查看：双击 [show-8025.cmd](build/8025-zones/QFlux/show-8025.cmd) 或用新版本“打开网格”选择含 `meshflow-zones.json` 的 `QFlux` 文件夹。视口上方切换四区；局部剖切、质量检查和 VTK 只针对所选区，“导出全部 4 区”写单一 CGNS。单独打开某个 `constant/polyMesh` 仍为单区。新多区配方的清单在 `regions/`。清单明列网格区，不能按同级目录猜测，避免把有层/无层对照重复装入。

[剖切、接口和质量](build/8025-zones/QFlux/REPORT.html) · [54 项边界对照](build/8025-zones/QFlux/boundaries.csv) · [案例复现](examples/fan8025/README.md) · [测试](build/8025-zones/tests-verified.log)

### 分区导出

- CLI：`meshflow export <polyMesh> <mesh.cgns>` 默认 `--mode qflux`。单区 GUI 同样使用分段布局。`--mode poly` 保留旧的单 NGON 段，`--mode compat` 仅支持标准单元。既有配方 `cgns` 的旧布局不变，给 QFlux 用 `{"format":"cgns_qflux","path":"fan.cgns"}`。
- `meshflow export-zones fan.cgns fluid_A pathA/constant/polyMesh fluid_B pathB/constant/polyMesh` 按顺序传入区名和目录。每个区一个同名 NFACE 段，边界各有同名 NGON 段与 BC，面编号在区内连续。不同区复用同一个 patch 名时自动加区名前缀；32 字节清洗后仍重复、分段遗漏或重叠则拒绝。仅打包**已处理**的网格，不会自动判断哪个接触区域通流。

## 8025 风扇 · 层顶适配版（叶轮单区历史版）

在 `build/dist-8025-fitted/` 中双击 **show-wall.cmd** 查看最终壁面，或 **show-8025.cmd** 查看 Y = −10.5 mm 的实际截面。[同尺寸对比报告](build/8025-fitted/REPORT.html) · [配方、限制与复现](examples/fan8025/README.md) · [测试日志](build/8025-fitted/tests.log)。仍是 `boundary_layer.honeycomb=true`、`polygon_walls=true`，没有新增必填参数。核心按层顶轮廓插入局部过渡多面体，不安全的组合回退到共形分面或原棱柱。旧可执行文件不识别新的整面层顶，读取新版请用新程序。

原 STEP 实体 2：35 个所选叶片分区四层面积合计 97.66%，其中 14 个主曲面 97.77%，7 个叶尖端面 96.31%，14 个小圆角 94.36%；39 个所选壁面的多边形面积 81.61%。非正交角最大 85.84°，仍有 65° 和特征终止提示，未做流场求解。

## 8025 风扇 · 历史蜂窝基线

双击 **build/dist-8025-dual/show-8025.cmd** 直接查看多面体核心 + 棱柱组合网格，默认 Y = −10.5 mm。[同位置对照、剖切与质量报告](build/8025-dual/REPORT.html) · [配方与复现步骤](examples/fan8025/README.md)。新策略 `boundary_layer.honeycomb=true` 只用于原生多面体、阶梯减层、特征边收口且至少 2 层。该案例七片叶片 14 个主曲面四层覆盖 95.93%，无残留四面体。最大非正交角 84.83°，最小局部体积与相邻体积比仍有提示。默认 ≤90° 接受，>65° 提示，局部翻转、闭合、面权重和体积单独检查。原版[聚合基线及无层对照](build/8025/REPORT.html)保留。

## 看棱柱层与多面体

双击 **build/dist-8025-dual/meshflow_gui.exe**，在 **网格划分 → 示例 → 棱柱层示例** 右侧点小箭头，可选方形流道、直圆管、同轴环隙、90° 弯管、针柱阵列、双喉自由曲面。直接点按钮仍打开方形流道。程序从附带的 STEP 在内存中重划，默认显示 50% X 截面：蓝色是核心、橙色是棱柱层、紫色是阶梯过渡单元。发布目录内的 **show-freeform.cmd** 可直接打开已验收的双喉剖面，无需重新划分。示例不覆盖已有案例。右上角可切换：

- **外表面**：按边界着色，黑线是网格面轮廓，不是用于显卡绘制的三角剖分线。
- **截面 X/Y/Z**：与实际体网格求交，非平面多边形按面心扇形分片，单击截面读单元编号、类型、面数和顶点数。方向下拉框切换法向，位置可输入绝对毫米值，或拖动百分比滑块。启动示例 `meshflow_gui.exe <polyMesh目录> --section --axis Y --at-mm -10.5`。
- **剖切 X/Y/Z**：按单元中心在所选轴的坐标移除一侧，露出真实内部面。保留完整单元，剖面呈阶梯状。命令行用 `--cutaway`。
- **单个多面体**：默认定位面数最多的一个；用数字框切换多面体序号。标题中的 # 是网格实际单元编号（从 0 起），不是序号。该按钮在没有多面体时禁用。

模型树展开“网格统计”可核对各类型的数量和比例。左键拖动旋转，中键或右键平移，滚轮缩放。以上显示操作不改网格；导出作用于整张体网格。

## 给自己的几何划网格

1. 导入单个已封闭流体实体的 STEP/BREP。STEP 按 mm 导入；BREP 需指定正确单位。生成的体网格坐标为 m。
2. “添加局部尺寸”：单击图形中的面，填写目标尺寸；留空使用全局尺寸。设置最小/全局尺寸后生成面网格。**此时显示三角形是正常的**；体网格会按相同尺寸参数重新生成表面。
3. 确认几何描述，先把入口和出口从默认壁面改为相应类型，再更新区域。暂不自动封盖开口。多区域使用“运行配方”。
4. 在第 7 步 **添加边界层** 选“是”，选择所有壁面或指定壁面。指定时在图形上点击可定位，在列表中勾选才会生效。输入层数、首层高度（或总厚度）、增长率和狭缝处理方式。点“添加边界层”先做间隙预检（自由曲面用当前面网格）。冲突时停留在原任务，高亮冲突壁面。下一步可查看实际增长率和剩余间隙，再生成体网格。选“否”可跳过。参数修改用“回退并编辑”。
5. “生成体网格”默认填充 **多面体 / Polyhedra**。指定已有的输出父目录，程序会新建独立案例子目录，保留 workflow.json、recipe.json、constant/polyMesh 和质量文件。需要修改上游参数时回退并重算；不会删除之前保存的案例。
6. “检查网格质量”后，在下方报告中双击标有“定位”的行，高亮最差面或单元。点击“清除选择”取消。查看警告后再导出 CGNS poly 或 VTK。

## 自由曲面与阶梯减层

- **操作**：第 7 步选“指定壁面”，勾选连续的光滑壁面。狭缝处理选“保首层 · 压缩后阶梯减层”。设置最少层数与间隙系数，确认后核对预估层数范围、减层列数及过渡单元数，下一步生成多面体体网格。检查质量时区分“完整 N 层”和“局部计划覆盖率”，双击标有定位的行可找减层面或异常缺层面。
- **复现**：examples/polyhedra/freeform.step 是单实体双喉流道。全局/最小尺寸 0.235/0.09 mm，face_2 入口，face_4 出口，face_1、face_3 生长，侧板不生长；请求 6 层，首层 0.085 mm，增长率 1.17，最少 2 层，间隙系数 1.00。也可直接用 freeform.recipe.json。
- **参数**：boundary_layer.collision_mode 取 strict（相撞停止）、compress（只降低增长率，保留全部层数）或 stair（允许局部减少外层）。stair 使用 min_layers（1–layers）和 gap_factor（0–5）。按顶点射线为核心预算 max(20% 局部射线间隙, 系数 × 最长相邻生长面基边)，保留原始首层推进边和至少指定层数，最低增长率为 1。若仍冲突则明确拒绝，不删除整列。remaining_gap_m 是限制射线的预算余量，不是成品的最小欧氏净距。
- **拓扑**：用壁面三角网格定向和推进，平滑相邻节点的厚度上限和增长率，控制相邻深度差不超过 1。三个角点共同推进的部分是三棱柱；多出的一个或两个角点分别以四面体或金字塔收口。冻结末端三角面，对剩余核心生成四面体；选择多面体（native）时，在棱柱和核心接合后用面邻接图做质量约束聚合，保留无法安全合并的四面体并报告。不是 Poly-Hexcore。manifest.json 的 stats.polyhedral.fill 和 stats.meshing.prism_layers 记录实际策略和统计。
- **限制**：要求单个连通的水密外壳，光滑曲面可跨 CAD 分面；默认生长边缘须能沿相邻平面滑动。显式开启 stair 的 terminate_at_features 可在固定轮廓和锐边局部零层收口，未铺满面积单报。独立内壳、过大厚度造成的局部翻转或非邻接扫掠区相交仍拒绝。stair 总是走通用路径；方形四壁等有尖角的已有专用例请保留 strict 或 compress。局部预检不是成品质量保证。处理顺序参考 Fluent 的 Scoped Prisms（保首层、压缩、阶梯过渡），这里是自研的推进前预算和共形连接，不等同于 Fluent 的质量优化器。

## 三维棱柱层的适用范围

- 每个区域支持一组层参数。**平面凸域**要求三个独立平面相交的角点，共面分区须同时生长或同时跳过。**直圆管、同轴环隙**要求单个流体实体、两个平端面和一或两个未分割的完整圆柱面。将端面指定为进出口，圆柱壁可选内壁、外壁或两者，填充选择“多面体”。专用径向路径不支持偏心。另有单圆弧等截面圆弯管（bend-sweep）和矩形通道贯穿圆针柱阵列（pin-dual-sweep）；针柱按局部间距约束生成平滑厚度，保留首层。
- 圆管采用逐圈减点的 Voronoi 截面，同轴环隙采用错列多边形带，沿轴向扫掠；各层沿半径推进并共享接口节点。圆弧用直弦近似。双壁占用过半间隙的矩形平行板使用按剩余空间布置的正交核心，贴壁面再切分共形三角形。两种专用扫掠分别记为 radial-sweep 和 plate-sweep，不沿用顶点对偶。扫掠使用最小有效局部尺寸作为统一目标；限制预计 150 万单元。体网格会重建壁面，不沿用预览三角形。
- 专用路径狭缝处理：boundary_layer.collision_mode 为 strict（默认）或 compress。平行相对面和同轴圆柱先按净距与生长侧数预算。严格模式遇相撞或相接即停止。压缩仅在将碰撞时降低公共增长率，保首层、层数不变，目标预留 20% 净间隙，增长率不低于 1；无法满足则拒绝。按总厚度输入时首层取原始换算值。不自动修复斜面角点冲突。manifest 记录请求/实际增长率、总厚、逐层厚度、受限壁面和剩余间隙。
- 平面凸域按边界平面法向控制层高，角点位置由多个偏移平面相交得到，侧棱在角部会倾斜。原外壁和进出口的几何位置不变；入口和出口继承对应侧面条带。多面体贴壁面会三角化，最内层棱柱顶面直接与核心共面、共节点。表面的三角形不是内部核心的类型。
- JSON：boundary_layer.selection 引用壁面选择。layers 为 1–100 的整数，growth_ratio ≥ 1；first_layer_height 与 total_thickness 必须二选一，使用导入几何的长度单位。manifest.json 中 stats.meshing.prism_layers 记录所选壁面、各层厚度（m）、总厚度（m）、棱柱与接口面数。
- 方形示例为 10 mm × 10 mm × 10 mm 的短流道，X 两端为进出口，另外四面为壁面。5 层、首层 0.14 mm、增长率 1.2，总厚 1.041824 mm。尺寸只用于展示和网格回归，未按特定流体或目标 y+ 设计，未运行 CFD 求解。

## 质量报告与实测

- quality_checks.json 的 cell_quality 按类型分别列 cell_count、sj_sample_count；旧 count 仍指有效 SJ 样本数。一般多面体没有固定参考拓扑，SJ 不适用（N/A），仍检查面方向、闭合、体积、非正交角、扭转、面权重等。带符号局部缩放 Jacobian 用有序单位边三重积，非正失败；0.5 告警只适用于六面体。三棱柱另检查层内行列式二次函数的极小点。该数值与 VTK Verdict 的楔体归一化不同，不能直接当作同一个指标。
- wall_layers 从壁面三角形沿共用面追踪至核心，给出完整层覆盖面积、缺层面样本（最多 32 个）、首层整厚和第一单元体心至壁面法向距离的 P05 / P50 / P95（分位数按列，文件单位 m、界面 µm）。圆管径向首层 80 µm 在弦面上法向投影略小。这是几何量，不是 y+。自由曲面在 constant/polyMesh/meshflowLayers 保存逐面计划与过渡单元编号。请随五个标准文件一起保留，重新编号后不可沿用旧计划。coverage 是达到请求层数的面积占比；planned_coverage 是逐列追踪后满足局部计划的面积占比，计划外缺层报错。末层邻接的可能是过渡单元而非核心。无计划、无配方时只按实测最大层数判断。
- 示例直圆管和环隙长 12 mm，外半径 6 mm；环隙内半径 2.5 mm。5 层、首层 0.08 mm、增长率 1.2，单侧总厚 0.595328 mm。狭缝示例间距 1 mm，两壁首层 0.04 mm，7 层、请求增长率 1.25，使用压缩策略。

## 配方和文件

- **Gmsh DualMesh 多面体**：显式设置 `backend.volume = "gmsh-dual"`（GUI 网格内核选「Gmsh 5 · DualMesh 多面体对偶（无层）」或「Gmsh 5 · DualMesh 多面体 + 边界层（实验）」），要求 `algorithm` 为 `polyhedral`（或 `polyhedral.enabled` 且 `strategy` 非 none），无层内核不支持边界层与 agglomerate。GUI 选择实验边界层内核时会自动写入 `backend.parameters.boundary_layer=1`、开启边界层、强制多面体填充和严格相撞策略，并隐藏蜂窝/阶梯选项；面网格阶段不会提前写入该实验开关。由 gmsh 5 内置 `DualMesh` 插件直接把四面体母网转为多面体；默认重心对偶（`Voronoi=0`），可用 `backend.parameters = {"voronoi": 1}` 切换 Voronoi 对偶（部分粗网格会出现长宽比过大或告警）。母网强制关闭 `Mesh.Optimize` 与 `Mesh.OptimizeNetgen`，否则插件可能产生重复顶点/退化多面体。边界多边形按 gmsh 表面实体映射回 CAD patch；棱边处未分类的对偶面按最近 CAD 面补齐并记录告警计数。
- **Gmsh DualMesh + 边界层（实验模式）**：仅当显式设置 `backend.parameters = {"boundary_layer": 1}` 且配方包含 `boundary_layer` 时开启；无开关或 `boundary_layer=0` 仍按“不支持层”明确失败，开关开启但缺少 `boundary_layer` 也明确失败。流程为单封闭实体上 `generate(3)` → 仅对壁面选择对应的 gmsh 表面运行 `BoundaryLayer` 插件 → 运行 `DualMesh`（不支持反向顺序）。`first_layer_height` 或 `total_thickness` 与 `layers`、`growth_ratio` 一起换算出 CAD 单位的插件 `Size`/`Ratio`/`Thickness`（`SmoothingLayers=3`、`HighOrder=1`），实际层数由插件按总厚度决定；仅支持 `collision_mode=strict`，拒绝 `honeycomb`/`polygon_walls`/`terminate_at_features`。输出全部为多面体，不再插入棱柱；`manifest.json`/`quality.json`/`quality_checks.json` 标记 `layer_mode="dualized-polyhedra"`，不套用棱柱 `wall_layers` 覆盖率规则，质量检查使用 `dualized_layer_criteria()`（多面体边界的凹多边形不触发 `face_twist` 告警，非正交告警线 70°，近壁薄多面体长宽比上限放宽至 1e5，体积/拓扑/非正交 90°/偏斜度/面权重/体积比硬失败阈值不变）。backend trace 记录 `boundary_layer_sequence`、`parent_tets/prisms/hexes/pyramids/cells`、`bl_volume/bl_surfaces/bl_layers/bl_size/bl_ratio/bl_thickness`。
- **Gmsh 5 六面体主导混合 / 全六面体**：显式设置 `backend.volume = "gmsh-hybrid"`（GUI 选「Gmsh 5 · 六面体主导混合网格」）使用 `Mesh.Algorithm/Algorithm3D=9` + `Recombine3DAll/Prisms/Pyramids` 生成六面体为主、含四面体/棱柱/棱锥的混合网格，并自动把零体积 Trihedron 非共形界面转换为共形多边形单元；`backend.volume = "gmsh-hex"`（GUI 选「Gmsh 5 · 全六面体网格」）使用 `Mesh.SubdivisionAlgorithm=2` 输出纯六面体。两者要求 `algorithm=netgen` 且关闭 polyhedral，暂不支持边界层、体尺寸渐变和 disk sizing；GUI 会自动禁用填充方式并强制该配方。
- **多区域 GUI 导入**：Ribbon「多区域网格」或在多实体导入对话框勾选「多区域」，程序把同一 STEP/BREP 中的封闭实体拆为 `region_1..N`，按几何重合 CAD 面自动配对 `fixed + auto` 交界面（每个区域自动生成接口选择与 `walls` 选择，并按实体推荐尺寸），写入多区域配方并运行；完成后在视口上方切换各网格区。
- **顶点对偶**（上述专用扫掠及自由曲面前沿除外）：algorithm 为 polyhedral，或显式开启 polyhedral.enabled 且 strategy 为 native。从纯四面体构造共享多边形面，平面分区内合并表面片，保留曲面折线和分区边界。按实际拓扑统计，部分单元可能被识别为常规六面体等。不是 Fluent 的专有实现，不保证任意输入都通过质量检查。
- **成对聚合**：显式使用 strategy 为 agglomerate，按凸性、最大面数和非正交角限制合并。外边界仍是三角形，可能保留四面体。max_faces 也限制自由曲面图聚合的单元面数。
- **四面体**：netgen，关闭 polyhedral。旧版 meshflow/.demo/box.recipe.json 就是这种配置。打开旧网格不会自动转换单元类型。cartesian 目前拒绝执行。
- **导出**：多面体使用 CGNS NGON_n / NFACE_n 或 VTK legacy 类型 42。CGNS compat 只适用于受支持的固定拓扑单元。solver 导出提供案例描述和相对网格路径，不启动求解器。

在 native/build/dist-freeform 目录打开 PowerShell，可用下列命令生成持久案例（选择一个未使用的输出路径）：

~~~powershell
.\meshflow.exe run .\examples\polyhedra\freeform.recipe.json .\my-freeform
.\meshflow_gui.exe .\my-freeform\constant\polyMesh --section
.\meshflow.exe run .\examples\polyhedra\elbow.recipe.json .\my-elbow
.\meshflow.exe run .\examples\polyhedra\pins.recipe.json .\my-pins
.\meshflow.exe run .\examples\polyhedra\pipe.recipe.json .\my-pipe
.\meshflow.exe run .\examples\polyhedra\annulus.recipe.json .\my-annulus
.\meshflow_gui.exe .\my-annulus\constant\polyMesh --section
.\meshflow.exe run .\examples\polyhedra\slit.recipe.json .\my-slit
.\meshflow.exe run .\examples\polyhedra\layers.recipe.json .\my-prism-case
.\meshflow_gui.exe .\my-prism-case\constant\polyMesh --section
.\meshflow_gui.exe .\my-prism-case\constant\polyMesh --cutaway
.\meshflow.exe run .\examples\polyhedra\box.recipe.json .\my-poly-case
.\meshflow_gui.exe .\my-poly-case\constant\polyMesh
.\meshflow.exe vtk .\my-poly-case\constant\polyMesh .\my-poly-case\review.vtk
~~~

重新构建时 CMake 会复制 examples/polyhedra 下的 STEP 和配方。分发 GUI 时请把 examples 子目录与 DLL、platforms 一同放在可执行文件旁。编译与回归检查见仓库根目录 HANDOFF.md。
