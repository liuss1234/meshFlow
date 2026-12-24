# MeshFlow 自动尺寸 · 第一版

本轮只更新交互、CAD 约束的复用和验收，不改变网格内核、默认后端、已有配方和质量门槛。以 cut03 为固定配方基准。面网格能闭合不等于成品体网格合格。

## 操作

1. 导入 STEP 或 BREP；多个独立流体区按所需区域选择。**标准**会填入当前实体的全局和最小尺寸，并显示单位。可直接点**生成面网格**。粗略、标准、精细只改变全局和最小尺寸；不批量改用户填过的面。
2. 点模型上的面或展开**局部加密**。点**应用推荐**采用该面的建议，也可以双击尺寸列手动修改。**跟随全局**会清空这一行。已填值超范围时阻止快速生成，不会静默截断。可回到**高级设置**改范围、增长率和内核；**恢复标准尺寸**保留局部值及内核选择。
3. 仅在单实体面网格闭合（每条边恰有两片三角形）后保存全局、最小和局部尺寸。取消**下次沿用此模型的尺寸**并成功生成闭合面会清除此键。正式偏好在用户级 MeshFlow/SurfaceSizing.ini 独立命名空间；不迁移或清除试用数据、窗口布局或其他应用的设置。读取失败不影响手动操作。按源文件内容、单位、实体、周期面清单和导入后面序隔离，重命名但内容相同可复用。
4. 需要铺层时，先选壁面，按工况输入正的首层高度或总厚度。默认不铺层，密度档位不推断物理首层、边界条件或 y+。**狭缝与收口**默认折叠，预检发生碰撞时展开供选择；不会自行切换碰撞策略或网格后端。

## 建议值来源和限制

[纯 C++ 计算](include/meshflow/size_hint.hpp)只依赖 CAD 记录，不依赖 Qt 或 Gmsh。单实体用体积立方根、2V/A 特征厚度、最短跨度和按面积计权的面数共同控制全局值；设置成本保护下限，防止一个小特征使全域过细。三档相对基准约为 1.5、1、0.67 倍，四舍五入；最小值考虑有代表性的曲率半径。选面推荐另看该面的面积与半径，并限制在当前范围内。开放或多实体的几何无法可靠推算体积时仅按外形提示。**这是启发式起点，不是实测最小间隙、目标体单元数或网格无关性结论。**

可选 geometry-hints.json 只从程序旁载入，不从模型目录加载。配置仅描述核对过的实体名称、周期面和几何签名；不提供尺寸或引擎。当前本机 8025 选叶轮或静子时可以关闭配置或勾选手动设置。无文件、未签名、文件内容/单位/实体序列不一致时不启用；选区导入后若局部签名不符，拒绝使用并提示重新选择。面序、CAD 或导入器变化必须先人工复核，不能自动刷新信任。不是通用周期面识别。

## 构建与独立复测

按工程环境设置 MSYS2 UCRT64、Qt、OCCT 和后端。发布时复制已复核的签名配置到可执行文件旁；无配置时通用自动推荐仍可用。以 PowerShell 运行，变量分别指向本机新构建、可信参考和新输出。测试临时 INI 隔离，不要将测试偏好写入产品。

~~~powershell
# 在 native/ 内。新目录均建在 D:/MeshFlow 对应分类下，旧目录只读。
$tag = 'sizing-check-001'  # 复跑请换新批号
$base = 'D:/MeshFlow'
$b = "$base/02-开发构建/开发/$tag"
$bin = "$b/bin"
$tmp = "$base/Temp-临时文件/开发/$tag"
$out = "$base/06-回归测试/开发/$tag"
[void][IO.Directory]::CreateDirectory($tmp)
$env:TEMP=$tmp; $env:TMP=$tmp
$env:PATH='C:/msys64/ucrt64/bin;'+$env:PATH
$env:QT_QPA_PLATFORM='offscreen'
$env:OMP_NUM_THREADS='1'; $env:OPENBLAS_NUM_THREADS='1'
cmake -S . -B $b -G Ninja -DCMAKE_CXX_FLAGS=-O2 "-DCMAKE_RUNTIME_OUTPUT_DIRECTORY=$bin"
if ($LASTEXITCODE) { throw 'configure failed' }
cmake --build $b -j 2
if ($LASTEXITCODE) { throw 'build failed' }
ctest --test-dir $b --output-on-failure -j 1
if ($LASTEXITCODE) { throw 'ctest failed' }
$cases = 'D:/MeshFlow-regression-20261220/runs/cut03'
$fan = 'D:/MeshFlow-Cut03/run-off'
Copy-Item -LiteralPath "$base/01-软件运行版本/开发/QuickSize01/bin/geometry-hints.json" -Destination $bin
& ./tests/verify_quicksize.ps1 -Bin $bin -Cases $cases -Fan $fan -Output $out -TempDir $tmp
~~~

- GUI 回归运行与正式程序同一静态库中的 MainWindow、区域选择器和后台生成器。window/ 下仅给文件和实体，保存实际下发的面配方与计时；profiles/ 用同一几何复测三档顺序和标准档三角形数；missing/、disabled/ 只核对关闭或手动覆盖后的**真实配方**，不宣称无配置的 8025 也能闭合。13 个标准例与四个风扇区分列，测试不读入原尺寸作为推荐。
- 离线工具 gui_size_tests --seal-hints <已审核风扇配方根目录> <已审核的源映射.json> <全新签名输出.json> 要求参考源文件 SHA-256 与四个独立配方的面表完全相同，拒绝覆盖。**不要**为了消除签名失败直接重签。
- 旧配方兼容性另按 [13×2 验收](tests/STEP_REGRESSION.md) 使用新 CLI、独立批号和可写基准套件副本，保留第一次失败与同限补验。它不是自动推荐尺寸的体网格质量试验。
