# 外部网格阶段 / meshflow.stage/1

**范围**：第一步仅开放独立进程的 surface 和 volume。新表面可接 Netgen 冻结填芯；新体填充可接 Gmsh 表面。层前沿、对偶重构与质量检查不是可执行脚本插槽。不要把命令成功或没有 Gmsh 调用等同于成品质量通过。

## 发现与使用（在 native 目录）

```powershell
$env:MESHFLOW_BACKEND_PYTHON='D:/MeshFlow-Backends01/ng/Scripts/python.exe'
$env:MESHFLOW_BACKEND_WORKER=(Resolve-Path backends/worker.py).Path
$env:MESHFLOW_TRUSTED_PLUGINS=(Resolve-Path backends/example).Path
& $cli providers
& $cli run $recipe $out --trace-stages $freshTrace
```

GUI 的引擎列表与 CLI 使用同一份 providers::routes()，启动前设置变量；重启刷新。providers 输出未配置原因、已拒清单、每个引擎的层能力。保留旧配方的默认路径，禁用 Gmsh 的构建不把 auto 改派给其他引擎。预检只检查已知的编译能力、文件、参数和组合；第三方包是否可加载由真实执行回执确认。GUI 选路采用插件默认参数；指定数值走配方，例如：

```json
{"backend":{"surface":"ext-ngskin","volume":"netgen","dual":"native","parameters":{"surface_scale":1.0}}}
```

受信目录由主机管理员指定，一个绝对路径，默认不扫描。不要用收件箱、模型目录或可被非受信用户写入的位置。仅加载同级普通文件 `ext-名称.json` + `ext-名称.py`，入口与清单同名，不能以配方传路径、解释器或命令。ID 长度 ≤64，限 a-z、0-9、短横线和下划线。清单示例见 [ext-ngskin.json](example/ext-ngskin.json)。stage、input、output 为 surface/brep/tri32 或 volume/frozen-tri32/tet32。layers 是布尔值。parameters 限有界数值。更新后用 `(Get-FileHash <entry.py> -Algorithm SHA256).Hash.ToLowerInvariant()` 更新清单，注意换行转换会改哈希。脚本复制到私有临时目录后再次校验，执行 `python -I -B -X utf8 entry.py <dir>`，启动 15 秒、运行 900 秒超时。**这是受信代码扩展，不是安全沙箱**；清单的 SHA-256 只保证一致性而非发布人身份。Python 环境、内置 worker、上游库和目录权限同样要由主机管理。不要把带脚本的第三方案例目录直接列为受信目录。

## 输入输出

请求文件 `request.json`。共同字段：protocol、plugin、version、op、parameters、patch_labels（名字→CAD 整数 ID）、meters_per_unit、size（min/max/local/grading/disks）。全部长度和坐标用该请求的同一单位，转换到米乘 meters_per_unit；不同阶段可不同。最大尺寸、局部面尺寸与 growth−1 在统一尺寸场生成。独立表面示例不支持 disks，绝不静默丢掉。特征线目前由 BREP 边界表达，没有独立任意折线或多零件匹配。

- `op=surface`：`cad.brep` + brep_sha256、faces 表 [ID, 面积, cx, cy, cz]、features=brep-edges。示例映射 CAD 面积和形心，有歧义或遗漏面拒绝；只运行 Netgen 的 MESHSURFACE。写 `skin.bin`，格式为下方输出表且 nt=0。宿主检查索引、坐标、标记、闭合和退化三角形。顶点属于原始 CAD 的严格误差仍需分例验收。
- `op=fill`：`skin.bin` 冻结壳**输入**为 np,nf（没有 nt）→点→带标签三角形；同时传 frozen=true 和文件 SHA-256。输出 `tet.bin`。冻结前沿所有原点须在前缀中坐标完全一致，三角形连接和面标识必须完全一致；只可追加内部点。层单元由宿主管理，不交给外部程序重划。当前冻结交换面为三角形，整顶重构发生在宿主后续步骤，不能称任意多边形体内核。
- **输出二进制**（本机构建，小端）：3 个 int32 np,nf,nt；np 组三个 float64 坐标；nf 组四个 int32（零基点号 a,b,c 和 CAD 面 ID）；nt 组四个 int32（零基四面体连接）。检查字节数、合法点号、标签和正向化。点/面分别至多 600 万、四面体 150 万。
- `result.json`：ok=true、原 protocol/plugin/version、operation（回显 op）、engine、diagnostics 对象、seconds 数值、fallback=false。失败返回非零并说明 error；启动失败、回执不匹配或改变冻结壳不换引擎。宿主将记录写入 `manifest.json → stats.meshing.backend`。样例入口、Netgen 动态库与内置 worker 分别有指纹。

## 可选构建与复测

```powershell
# $prefix 是不含 Gmsh 开发文件和 DLL 的隔离 UCRT64 前缀，非运行目录。
$env:PATH="$prefix/bin;$env:SystemRoot/System32;$env:SystemRoot"
$env:CPATH=$null; $env:CPLUS_INCLUDE_PATH=$null; $env:LIBRARY_PATH=$null
$env:Qt6_DIR=$null; $env:OpenCASCADE_DIR=$null; $env:CMAKE_PREFIX_PATH=$prefix
cmake -S . -B $bare -G Ninja -DMESHFLOW_WITH_GMSH=OFF -DMESHFLOW_BUILD_GUI=OFF "-DCMAKE_CXX_COMPILER=$prefix/bin/g++.exe" "-DCMAKE_IGNORE_PREFIX_PATH=C:/msys64/ucrt64" -DCMAKE_CXX_FLAGS=-O2
cmake --build $bare --target meshflow -j 2
objdump -p "$bare/meshflow.exe" | Select-String 'DLL Name:'
ninja -C $bare -t deps | Select-String 'libgmsh|[/\\]gmsh.h|C:[/\\]msys64'
& $py -B -X utf8 tests/test_providers.py "$bare/meshflow.exe" backends/example "$kit/runs/firstrow" $newDir --isolated $prefix --front 04-step
```

$py 和 $bare 用绝对路径，$newDir 不得存在；设置上文 Netgen Python 与 worker。普通构建复测不传 --isolated。实际依赖和编译证据见 D:/MeshFlow-Ports01/{imports.txt,bare-deps.txt,no-build.log,bare-contracts/checks.json}。隔离版本仍依赖 OCCT、Qt Core、独立 Netgen 环境。默认 ON 版本编译 Gmsh 适配代码（含条件编译的自由曲面调用）并链接库；不是在运行时卸载 DLL。插件不是自动择优，polyDualMesh 与 checkMesh 仍是独立的可选转换和外检。上游环境的复建、替换和许可边界见 [README.md](README.md)。
