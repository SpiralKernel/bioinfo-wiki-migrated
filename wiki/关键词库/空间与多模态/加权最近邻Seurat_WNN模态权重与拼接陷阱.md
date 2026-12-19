---
title: "加权最近邻 Seurat WNN 模态权重与拼接陷阱"
aliases: ["Seurat WNN", "Weighted Nearest Neighbor", "Concatenation Pitfall"]
topic: "空间与多模态"
updated: "2026-12-17"
---

# 加权最近邻 Seurat WNN 模态权重与拼接陷阱

## 一句话本质

`Seurat WNN`（Hao 等, *Cell*, 2021）通过评估每个模态各自 kNN 邻域对自身及跨模态特征的局部预测亲和度比率，为每颗细胞自动分配动态模态权重，避免了高维 RNA 直接拼接低维 ADT 蛋白时被基因维度和方差吞没的致命缺陷。

## 核心数学机制与计算逻辑

1. **为什么不能直接特征拼接？**
   * `2,000` 个高变基因的平方欧氏距离方差会轻松淹没仅有 `30–50` 个蛋白的表面抗体表型面板（如 `CD4 / CD8` 或 `CD45RA / CD45RO` 记忆分型信息）。此外，在增殖周期群 RNA 信息强、在静息记忆淋巴细胞群 ADT 信息强，静态全局拼接权重无法反映跨细胞状态的不均一信息密度。
2. **逐细胞 WNN 亲和度与 Softmax 归一化**：
   * 对细胞 $i$ 分别计算模态 $m$ 自预测亲和度 $A_i^{m \mid m}$ 与跨模态邻域预测亲和度 $A_i^{m \mid u}$；
   * 计算模态相对信息比率并截断：
     $$s_i^m = \operatorname{clip}_{[0, 200]}\!\left(\frac{A_i^{m \mid m}}{A_i^{m \mid u} + 10^{-4}}\right), \qquad w_i^m = \frac{\exp(s_i^m)}{\exp(s_i^m) + \exp(s_i^u)}$$
   * 例：若 RNA 亲和度为 $(0.8,\, 0.4)$ 而 ADT 为 $(0.6,\, 0.6)$，则 $w_i^{\text{RNA}} = \mathbf{0.7310},\, w_i^{\text{ADT}} = \mathbf{0.2690}$。

## 实战工程避坑 (`Seurat v5`)

- **10x Multiome 的第一主成分 `LSI_1` 陷阱**：跑 `FindMultiModalNeighbors(multi, reduction.list = list("pca", "lsi"), dims.list = list(1:50, 2:40))` 时，scATAC-seq 的 `LSI_1` 极度相关于测序总片段数深度而非染色质结构，若误将 ATAC 维度设为 `1:40` 会让深度偏差主导 ATAC 权重和局部构图。
- **审查权重生物学合理解**：绘制 `RNA.weight` 的 UMAP 分布与按簇小提琴图；若某群明显因蛋白标签缺失或滴度失效导致高权重反而异常归向某单个模态，需检查上游 ADT 背景或 QC。

## 关联概念与延伸阅读

* [联合潜变量 totalVI 蛋白背景与 MultiVI_GLUE](联合潜变量totalVI蛋白背景与MultiVI_GLUE.md)
* [峰基因关联 Signac_ArchR 与启动子泄漏风险](峰基因关联Signac_ArchR与启动子泄漏风险.md)
* 跨章延伸：[单细胞多组学联合表征：WNN 与 RNA/ATAC 模态桥接](../../10-空间组学与单细胞多模态整合/04-单细胞多组学联合表征WNN与RNA_ATAC模态桥接.md)
