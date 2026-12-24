# 8025：生成前约束及分阶段验收（front02c）

实验路线，不代替已冻结的 ports01。保留原 STEP、区域配方与绝对坐标，独立目录，先做 OFF/OFF。下列脚本是本机四区实例，不是任意风扇的 CAD 识别器。面号只在样例输入和测量程序里出现，核心不根据案例名称或面号选择优化。

## 几何与阶段

1. 从冻结的对侧面投影提取轮廓；输入为真实 polyMesh，检查配方、CAD、五个几何文件及轮廓摘要。inlet/outlet 沿对侧通流周界布点。转静面外缘由静子按弧长上界采样，起点取几何极值；三角前沿的转子在内缘两侧放错列肩点，避免原始顶点正落在对侧裁剪线上。输出 meshflow.port/1，以 m 表示位置和尺寸。不能把母三角面顶点命中理解成最终通流口边已共形。
2. MeshFlow 的 SizeField 统一读取最小/全局/局部尺寸、增长率、圆盘、站点。Gmsh 消费连续圆盘距离约束并嵌入站点。独立 Netgen 路线将圆盘限制采样给建面和填芯，平面站点由 OCCT 约束三角化复核植入；仅适用已支持的平面和预算，不能把离散采样宣称为与连续场逐点等价。外部处理器须声明能力并回报站点哈希与采样数，缺能力明确拒绝。
3. 在铺层间隙预算和体填充之前，估算折棱两侧 L1/L2 共享侧面的有限体积偏斜，检查原三角形内的候选轨道与层顶子三角形。插入发生在原面内，不移动已有端点。看 manifest.stats.meshing.backend 中的 front_rails、skin_sha256、parent_sha256 和 skip_optional_repairs。OFF 仍包括后端的母网优化、必需收口、对偶及拓扑构造；不是“零优化”。parent 是核心母四面体；before-rim 在必要收口前；generated 在必要收口后、可选修复前；final 是本区导出态。后两个阶段都不是接口装配成品。
4. 对平面边界环做非相邻边交叉、接触与重叠检查，零面积矢量时重建投影法向。guarded_dual 在星域折线捷径自交时先保留中点、同步相邻面，再考虑局部截星。不能用重排边界面顶点修复悬空内面。仅检测平面边界环，不证明一般三维曲面绝无穿插。裁剪只去相邻/首尾**同编号**的重复项，保留共形性及既有面积公差。

## 可复现命令

在 native 目录按 tests/STEP_REGRESSION.md 设置 MSYS2 UCRT64、Python、编译目录及后端环境。Python 还需 NumPy、Shapely、Matplotlib、h5py。下列路径仅为例，新批次不要复用已存在目录。

~~~powershell
$base='D:/MeshFlow-Ports01'
$exe='D:/MeshFlow-regression-20261220/engines/front02c/meshflow.exe'
$fan='examples/fan8025'
$off='D:/fresh-front-off'; $on='D:/fresh-front-on'
& $py -B -X utf8 "$fan/run_front.py" $base $off --exe $exe --off
& $py -B -X utf8 "$fan/run_front.py" $base $off --verify-only --off
& $py -B -X utf8 "$fan/run_front.py" $base $on --exe $exe
& $py -B -X utf8 "$fan/run_front.py" $base $on --verify-only
& $py -B -X utf8 "$fan/front_sections.py" 'D:/MeshFlow-Front02/old-off/blades' "$off/blades" "$off/slices.png"
& "$base/firstrow_rays.exe" "$off/blades/constant/polyMesh" "$off/tip"
& $py -B -X utf8 "$fan/front_compare.py" 'D:/MeshFlow-Front02/old-off/blades' "$off/blades" "$off/paired" --rays 'D:/MeshFlow-Front02/old-off/tip-rays.csv' "$off/tip-rays.csv"
& $py -B -X utf8 "$fan/front_compare.py" "$base/blades" "$on/blades" "$on/paired"
~~~

每个命令都应检查退出码及回执；若有硬错误保留结果，禁止替换目录或降低阈值。按同目录原有流程完成新进程 QFlux 保存及回读、tests/check_ports.sh (FanOF14) 和 product_gate.py。只有 ON 走 match-size 并留下 matched 两区供该产品门禁检查；OFF 对四个原区及四个裁剪区分别外检，不能套用 ON 日志。对每区用 meshflow quality <polyMesh> --product --json <新路径> 分开看 internal 与 boundary。OpenFOAM 日志必须有 Mesh OK. 和 End，且无 Failed 或 FATAL；仍要单列 >65°、>80° 和偏斜 >4 的数量。四区最终 54 个边界、10 对接口及 QFlux 文件读回成功均不能替代几何验收。

## 本轮冻结记录

D:/MeshFlow-Front02 中 old-off 是同配方重新生成的 ports01；pilot-rail-off / pilot-rail-on 是 C 版转子，pilot-median-off / pilot-median-on 是 C 版静子。off-c / on-c 以 cases.json 绑定四区：进出口分别用本轮 new-off / on 的同条件成品，不谎称由 C 版再次生成。组装 CLI 为 C。带有这些历史目录的拼装任务不是 run_front.py 的单目录输出，不可用 --verify-only 冒充复验。本轮按区执行并保存原始 receipt、stage、quality、assembly 和 OF14 日志。A/B 为未通过产品验收的过程样本，不安装、不覆盖其他版本。
