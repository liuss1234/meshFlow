## 无层区的尺寸渐变

“生成表面网格 → 限制尺寸增长率”是**可选**的表面与体联合控制，初始建议值 1.10。开启时，局部面和比全局尺寸小的有效 CAD 边成为细化源，采用 Gmsh Distance + 线性 Threshold，取所有尺寸上界的最小值。短边按 1.25 倍尺度分桶，最细受 `min_size` 限制；不删除或改动 CAD 短边。Gmsh 距离是采样近似（面 Sampling=64、曲线 12），不能替代严格几何公差或间隙检测。体网格改用支持空间尺寸场的 Delaunay，再做 Netgen 优化和原有对偶转换。未指定 `sizing.growth` 沿用原始 Frontal 划分。无层顶点对偶另对 VC≤0.01 的极端跳变尝试局部合并，保护边界面、面数限制、闭合和两个中心定义下的角度、权重及偏斜；不在回读阶段修改网格。

配方还可指定任意方向的有限圆盘，避免把整个大端板加密，示例为毫米制 `sizing`：

```json
{"global_size":12,"min_size":0.12,"growth":1.10,"disks":[{"center":[0,-25,0],"normal":[0,1,0],"radius":41,"size":0.80}]}
```

每个圆盘使用到盘内或盘缘的真实最近距离 `d`，`h_target = min(h_max, h0 + (growth - 1) * d)`；圆盘必须有有效法向、正半径，目标在允许范围内。`growth=1` 为从最细源传播均匀尺寸，可能很耗内存；GUI 限 1.01–2.00。增长率约束的是尺寸场，不是多面体成品体积比。与 `boundary_layer.growth_ratio` 独立，目前专用铺层路径不支持同区叠加，须分区配置。参照 [Gmsh t10](https://gmsh.info/doc/texinfo/#t10) 和 [Fluent 尺寸控制](https://ansyshelp.ansys.com/public/views/secured/corp/v252/en/flu_ug/tgd_user_size_functions.html)，不是 Fluent 内核。

**开发验收**：每轮内核修改后执行 [固定 13 例 × 两模式回归与对照](../../tests/STEP_REGRESSION.md) 及 CTest；不得将警告计作无警告通过。
