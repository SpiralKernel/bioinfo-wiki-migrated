---
title: "空间自相关 Moran's I / Geary's C 与置换检验边界"
aliases: ["Moran's I", "Geary's C", "Spatial Autocorrelation", "Spatial Weights"]
topic: "空间与多模态"
updated: "2026-12-17"
---

# 空间自相关 Moran's I / Geary's C 与置换检验边界

## 一句话本质

`Moran's I` 与 `Geary's C` 均用于衡量基因表达或指标在物理空间权重矩阵 $W$ 下的空间自相关程度：前者偏向度量全局协方差（范围通常约 `[-1, 1]`），后者聚焦相邻节点差值平方（理想期望为 `1`，小于 `1` 代表正相关局部平滑，大于 `1` 代表邻域负相关反差）。

## 核心公式与特征区别

设组织有 $n$ 个有效空间单元，空间权重矩阵 $W = [w_{ij}]$（总权重和 $S_0 = \sum_{i,j} w_{ij}$），中心化表达量 $z_i = x_i - \bar{x}$：

$$\text{Moran's } I = \frac{n}{S_0} \frac{\sum_{i,j} w_{ij}\, z_i z_j}{\sum_i z_i^2}, \qquad \text{Geary's } C = \frac{n - 1}{2 S_0} \frac{\sum_{i,j} w_{ij}\, (x_i - x_j)^2}{\sum_i z_i^2}$$

- **尺度互补性**：`Moran's I` 由全局均值偏离乘积主导，在检测大片宏观组织分层趋势时尤为稳健；`Geary's C` 直接考察邻域两两点对差值的平方 $(x_i - x_j)^2$，对局部边界锐利突变与小范围斑块极度敏感。
- **`Squidpy` 默认邻域权重风险**：`sq.gr.spatial_neighbors(adata, n_neighs=6, coord_type="grid")` 默认在相邻 Spot 构造对称拓扑边；当组织边缘被切片折叠或含大面积无细胞裂隙时，跨越空洞强行连接邻边会改变权重矩阵谱特性，进而扭曲正态近似及置换 $p$ 值。

## 置换检验误区与底线

1. **置换检验的随机零假设过弱**：`spatial_autocorr(..., n_perms=1000)` 仅仅是在固定坐标节点上把表达向量随机打乱洗牌，检验的是“空间完全随机（CSR）”；但任何具有细胞类型聚类结构的实体组织天生存在细胞簇共聚，**细胞亚群标记基因自然都会呈现极高的 Moran's I**！不能把某个细胞谱系标记者的高 `Moran's I` 直接标榜为“受空间位置调控的微环境诱导”。
2. **权重带宽高度敏感**：改变近邻数 `k`（如 6 vs 30）或半径阈值会系统性平滑或拉低 $I$ 与 $C$ 统计量，跨样本横向比较前必须严格锁定完全一致的构建参数与行归一化方式。

## 关联概念与延伸阅读

* [细胞分割 Cellpose_Baysor_Proseg 与边界溢漏污染](细胞分割Cellpose_Baysor_Proseg与边界溢漏污染.md)
* [空间点模式 Ripley's L 与邻域富集 Z 分数陷阱](空间点模式RipleyL与邻域富集Z分数陷阱.md)
* [空间可变基因 SPARK-X 投影与 SpatialDE 长度尺度](空间可变基因SPARKX投影与SpatialDE长度尺度.md)
* 跨章延伸：[原位成像空间组学、细胞分割误差与邻域微环境分析](../../10-空间组学与单细胞多模态整合/02-原位成像空间组学细胞分割误差与邻域微环境分析.md)
