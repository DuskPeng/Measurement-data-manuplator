# 模块 1：平面度计算（RMS）

## 目标
计算任意输入曲面三坐标数据（ID, X, Y, Z）的平面度均方根值（RMS）。

本模块使用**参考曲面点云**作为输入：对每个测量点在参考点云中查找最近邻点集，并进行局部拟合（平面/二次曲面），计算点到局部参考面的距离。

## 文件结构
- `src/flatness/flatness_rms.m`：平面度 RMS 计算主函数
- `src/flatness/normalize_plane.m`：平面参数标准化（单位法向 + 偏置）
- `examples/flatness_demo.m`：示例与可视化

## 接口说明
### `flatness_rms`
```matlab
result = flatness_rms(data, reference, options)
```

**输入**
- `data`：Nx4 的数值矩阵或表格，列为 `[ID, X, Y, Z]`。
  - X/Y/Z 单位为 mm。
  - 允许 NaN，NaN 所在行会被排除，并记录对应 ID。
- `reference`：参考曲面点云，格式与 `data` 相同。
  - 参考点云可为平面或曲面（离散点）。
- `options`（可选）：结构体参数
  - `k_neighbors`：局部拟合的近邻点数（默认 20）
  - `fit_type`：`'plane'` 或 `'quadratic'`（默认 `'plane'`）
  - `compute_curvature`：是否输出曲率指标（默认 true）

**输出**
- `result.rms`：有效点的平面度 RMS（mm）
- `result.distances`：每个点的点到参考曲面距离，Invalid 点为 NaN
- `result.curvature`：局部曲率指标（基于邻域主成分，作为可选参考）
- `result.invalid_ids`：`data` 中 X/Y/Z 为 NaN 的点的 ID
- `result.reference_invalid_ids`：`reference` 中 X/Y/Z 为 NaN 的点的 ID
- `result.valid_ids`：参与 RMS 计算的 ID
- `result.num_points`：总点数
- `result.num_valid`：有效点数
- `result.options`：最终使用的参数

## 算法说明
1. 解析输入数据，找出含 NaN 的行，记录其 ID。
2. 对每个测量点：
   1) 在参考点云中查找最近的 K 个点
   2) 在局部邻域内拟合平面或二次曲面
   3) 计算测量点到局部参考曲面的距离
3. 平面度 RMS：
   `sqrt(mean(dist.^2))`

曲率指标基于邻域 PCA：
`curvature = lambda_min / sum(lambda)`，可用作曲面复杂度的参考。

## 示例
运行示例脚本：
```matlab
flatness_demo
```

示例包含：
- 参考点云 + 测量点云
- NaN 异常点演示
- 点云对比可视化
- 误差分布色阶图

## 后续扩展建议
- 引入鲁棒拟合（剔除离群点）
- 局部曲面拟合算法拓展（样条/高阶曲面）
- 输出更多统计量（max/min/mean/std）
