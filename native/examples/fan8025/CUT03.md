# 8025 / cut03：转静接口预裁剪、圆角收口、第一排过渡

这是研究分支的显式功能。默认旧配方和不带 --precut 的装配继续使用原路径；不改变几何容差、0.05 面权重、90° 硬限制或偏斜 4。入口是 run_front.py / assemble.py，并非一个新的 GUI 按钮。必须用新编译的 meshflow，不能混用旧版导出器或用上轮 QFlux 替换未通过的产物。

## 改动和界限

1. **层前沿**：freeform.cpp 在多法向折棱旁的非折棱肩部按整列物理厚度预留缓冲。最小占边比例从 0.31 降为 0.19，但仍取与 0.8 × 层总厚 / 边长的较大值，原首层、对壁净距、碰撞及反转保护继续生效。不是任意薄隙自动填满。记录 front_rails.shoulder。母四面体可能随前沿变化。
2. **层顶**：polygon_layers.cpp 增加从层顶实际相邻供体体积质心反算的第一排候选。按法向间距倒数加权，法向步长取调和距离并限幅，切向偏置限幅；按原有约束尝试。不能共享整顶时保留真实三角接触；不以显示时去边代替拓扑。dual_joint.cpp 在可选修复阶段针对核心偏斜和极端柱侧面增加局部支撑搜索，复核闭合邻域后才接受。OFF 禁用该步，不关闭引擎内建优化、必要收口、尺寸预布点或装配必需的裁剪。
3. **预裁剪**：原先的 --port-front 在建面之前给点，--joint-sizes 在组装前按实际重叠匹配。新增 --precut 发生在体网格完成后、最终分面前，是局部试切重构，并非从 CAD 直接生成共享节点的共形转静网格。实际取对侧多边形轮廓，锁住 CAD 外缘及层节点；在接收平面内搜索候选，试切后将所有交点传播到相邻内面，区分去重顶点中心与体积质心，检查面环、法向距离、权重、偏斜、体积与邻接比。只在同 owner、同物理 patch、合法共面环上消去冗余分片，禁止跨边界并面。ON 另尝试受约束的内点支撑移动，OFF 不做此可选内部移动。precut.json 中 before/after 的 3.96 是搜索余量，非最终超限计数。最终读 quality_checks.json 的 fv_skew.internal 和 boundary，并独立复核 checkMesh。
4. **比较**：仅将顶点集合完全相同的多边形壁面柱配对。对不相同的层计划使用 tests/remesh_audit.py 独立报告两版全样本、未配对记录、层后单元和 48 个指定壁面的变化。原 fv_columns.py / audit_joint_disks.py 的同拓扑断言保留，不套用在改变了壁面分组的批次。

## 本地复现

参考 FRONT.md 设置 MSYS2、Python 3.14、NumPy、Shapely 2、h5py、Matplotlib 及后端运行环境。13 × 2 必须按 ../../tests/STEP_REGRESSION.md 先全量执行，模型、面号表、配方、版本指纹和门限冻结。以下路径以本机为例，每次更换新目录。别复用已存在的输出，先确认有足够空间。脚本均需检查退出码。

~~~powershell
$fan = (Resolve-Path './examples/fan8025').Path    # 在 native 下
$base = 'D:/MeshFlow-Ports01'
$exe = 'D:/MeshFlow-regression-20261220/engines/cut03/meshflow.exe'
$on = 'D:/new-comparison/enable'
$off = 'D:/new-comparison/disable'
& $py -B -X utf8 "$fan/test_precut.py" -v
& $py -B -X utf8 "$fan/run_front.py" $base $on  --exe $exe --precut
& $py -B -X utf8 "$fan/run_front.py" $base $off --exe $exe --precut --off
& $py -B -X utf8 "$fan/verify_precut.py" $on "$on/preservation.json" --reference D:/MeshFlow-Front02/on-c/weight-forensics.json
& $py -B -X utf8 "$fan/verify_precut.py" $off "$off/preservation.json"
& $py -B -X utf8 "$fan/cut_sections.py" 'D:/MeshFlow-Front02/on-c/QFlux' "$on/QFlux" "$on/sections"
~~~

只在旧低权重面至少三个不共线锚点不变时传入 --reference。若几何再变，不能把最近面当成同一面。verify_precut 从装配的真实 loop 验证层记录、整顶与分片，对输入模拟一次与写出相同的 mm → m → mm 换算，再按浮点字节比较受保护点集和环指纹，不放宽容差。tests/firstrow_rays.cpp 接受原 CAD 分区，或用最后一个参数 --assembled 接受命名区，导出 7 × 3 条射线测线；检查真实间隙两侧层序和去重核心数，不能代表每一点都有满层。上面脚本按 FRONT.md 实时生成端口表；本次工程批次使用已核验的 front02c 冻结表，见 D:/MeshFlow-Cut03/run-{on,off} 下的 *-front.json、*-input.json、*-receipt.json、cases.json 和 stage-*，逐区运行以便保留失效现场。冻结复验脚本在 D:/MeshFlow-Cut03/reproduce，使用前必须指定新批号和目录。

## 放行

* 保存四区回读、实际运行参数和两次全新进程 QFlux 保存/回读。不得因能打开就认定质量通过。用 OpenFOAM 14 分别在 65°、80° 外检，要求 Mesh OK.、End 且无 Failed 或 FATAL；ON 复核匹配后两区和最终四区，OFF 复核原始四区和裁剪后四区。最终见 product_gate.py，回执不完整不得放行。
* 结果、失效项及实剖图见 D:/MeshFlow-Cut03/REPORT.html。cut03 未替换已安装版本，不作为已验证的求解网格。若改善层顶的同时背面、叶尖或其他分区恶化，必须独立报告。

### 2026-12-21 冻结复核

D:/MeshFlow-Cut03/run-on 与 run-off 是两次真实生成。四份一一配对的端口点数为转子 346、静子 340、入口 318、出口 1039。两版的预裁剪时点相同；OFF 保留试切和同组并片，但不匹配和移动内部支撑。层保护验收以 exact.json 为准。对照文件 preservation.json 来自首轮十进制分格诊断，跨格不等于实际移点；改为对原始输入重放一次写出的单位换算后按二进制逐字节对比。装配表面法向视图：

~~~powershell
& $py -B -X utf8 "$fan/cut_plan.py" 'D:/MeshFlow-Front02/on-c/QFlux' "$on/QFlux" $on "$on/plan.png"
~~~

cut_plan.py 读取 firstrow_probe 生成的 end-{rotor,stator}-hot.csv，每个表的 before 和 after 必须分别对应传入的两套实网格。使用该次前/后对照的最大异常点定位三组放大区域，不能套用未复核的历史编号。最终验收保留了 6 个静子外壁超限面，研究文件不得替代已发布版本。
