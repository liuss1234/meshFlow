# 第三方组件与许可证声明

MeshFlow 使用或链接以下第三方组件。各组件的版权与许可证归其各自权利人所有；本文件仅作清单与合规提示，不构成法律意见。

| 组件 | 用途 | 许可证（依据本地安装/源码文件） | 分发注意事项 |
| --- | --- | --- | --- |
| **Gmsh 5.0.0** | STEP/BREP 曲面/体网格提供者 | GPL-2.0-or-later，附 Gmsh 连接例外（仅点名 Netgen、METIS、OpenCASCADE、ParaView 及 contrib 项目） | MeshFlow 不属于该例外点名对象；分发链接 Gmsh 的可执行文件时，整体需按 GPLv2+ 兼容条款提供源码并保留许可证与修改说明；仓库不包含 Gmsh 源码或二进制。 |
| **Open CASCADE Technology (OCCT)** | 几何内核（STEP/BREP 读取、曲面信息） | LGPL-2.1 及 OCCT LGPL Exception 1.0 | 动态链接发布；保留 LGPL 与例外文本；在支持文档中显著声明本软件使用或基于 Open CASCADE Technology 提供的功能；确保用户可替换 OCCT 动态库。 |
| **Qt 6**（Core / Widgets / OpenGLWidgets） | 原生核心基础类型与 GUI | Qt 6 双许可/多许可：LGPL-3.0-or-later、GPL-3.0-or-later 或商业许可（以实际安装包为准） | 本仓库按开源许可使用；动态链接发布时遵守 LGPLv3 的可替换/重链接与许可证文本要求，或整体按 GPLv3 发布。 |
| **CGNS** | CGNS 导出 | CGNS License（zlib/libpng 风格宽松许可，含署名与声明保留条款） | 保留版权与许可声明；不得移除或篡改声明；修改版本需明确标注。 |
| **nlohmann_json** | JSON 解析 | MIT | 保留版权与许可声明。 |
| **Python 参考实现依赖**（如 numpy、pydantic、typer、mcp、h5py、pysmesh、PySide6、matplotlib） | 仅 `meshflow/` 参考实现与可选 GUI/脚本 | 各包自身许可证（以 `pyproject.toml` 与各包元数据为准） | 单独分发 Python 包或含其代码的环境时，按各依赖许可证保留声明并履行相应义务。 |

## 二进制分发检查清单

1. 不要将包含 Gmsh 链接的二进制标注为 MIT 或仅以 MIT 分发；按 GPL-3.0-or-later（及 Gmsh GPLv2+ 兼容要求）提供对应源码或有效源码获取方式。
2. 随二进制保留 [LICENSE](LICENSE) 与第三方许可证文本；OCCT 例外要求在文档中声明使用 Open CASCADE Technology。
3. 保留 Qt/OCCT 动态库的可替换性，不阻止用户替换这些库；如修改了第三方组件，需按对应许可证提供修改源码与说明。
4. CGNS、nlohmann_json 等宽松许可组件保留原始版权与许可声明。
5. 若仅分发本仓库源代码，第三方依赖仍按各自许可证从外部获取和构建。
