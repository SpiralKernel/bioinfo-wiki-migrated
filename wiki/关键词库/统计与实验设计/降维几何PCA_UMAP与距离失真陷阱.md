---
title: "降维几何 PCA / UMAP 与距离失真陷阱"
aliases: ["PCA", "UMAP", "t-SNE", "Global Distance Distortion", "Scale Dominance"]
topic: "统计与实验设计"
updated: "2026-12-17"
---

# 降维几何 PCA / UMAP 与距离失真陷阱

## 一句话本质

`PCA` 忠实保持全局线性几何却会被未缩放的大方差维度统治；`t-SNE / UMAP` 擅长展示高维流形局域邻近关系，但二维画布上的簇间距与团块视觉面积全无全局欧氏定量意义。

## 三大核心边界

1. **未标准化 `PCA` 的量纲碾压**：若特征 1 方差 `100.0`、特征 2 方差 `0.01`，协方差 `PCA` 的 `PC1` 直接吞下 `99.99%` 方差；除非单位天然同尺度（如对称 `log1p` 基因表达），混合指标一律先 Z-score 标准化再计算。另外必须排查前 5 个 PC 是否高度相关于测序深度或缺失率。
2. **`t-SNE / UMAP` 全局几何不可解读**：两簇之间的空白间隔受 `perplexity` / `n_neighbors`、`min_dist` 与排斥优化主导；密集簇会被人工铺大、稀疏簇被压小。
3. **“高维算邻居，二维只画图”**：聚类（`Leiden`）、轨迹和组间距离检验（`PERMANOVA` / Aitchison 距离）一律基于线性空间或高维特征图，**严禁在二维 `UMAP/t-SNE` 坐标上再跑聚类或欧氏距离检验**。

## 关联概念与延伸阅读

* [成分数据 CLR 变换与 Aitchison 伪相关](成分数据CLR变换与Aitchison伪相关.md)
* [Leiden 聚类分辨率与 UMAP 边界](../转录组与多组学/Leiden聚类分辨率与UMAP边界.md)
* 跨章延伸：[高维降维几何与距离度量：PCA、t-SNE、UMAP 与聚类稳定性](../../00-公共基座/实验设计与统计基础/降维可视化几何_PCA_UMAP_tSNE与距离度量陷阱.md)
