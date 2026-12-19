---
title: "空间解卷积 RCTD 泊松与 cell2location 层级模型"
aliases: ["RCTD", "cell2location", "Spot Deconvolution", "Platform Effect"]
topic: "空间与多模态"
updated: "2026-12-17"
---

# 空间解卷积 RCTD 泊松与 cell2location 层级模型

## 一句话本质

当空间 Spot 直径涵盖多个细胞时，解卷积方法利用高质量单细胞参考图谱在概率空间（`RCTD` 的泊松回归、`cell2location` 的层级负二项模型）中反推出每个 Spot 内各类细胞的绝对贡献数量或加权比例。

## 核心数学骨架与差异

1. **`RCTD`（Cable 等, *Nat Biotechnol*, 2022）**：
   * 对 Spot $i$ 中基因 $j$ 的期望计数建模为各细胞类型参考平均表达 $\mu_{k,j}$ 的线性加性混合与平台效应缩放 $\gamma_j$：
     $$\lambda_{i,j} = N_i \exp(\gamma_j) \sum_{k=1}^K w_{i,k}\, \mu_{k,j}, \qquad Y_{i,j} \sim \text{Poisson}(\lambda_{i,j})$$
   * 允许以 `doublet_mode = "doublet"`（每个小捕获点假定最多混合 2 种主力细胞，如 Slide-seq）或 `"full"`（开放式混合，适用 Visium）运行，并明确区分 `reject` 不可靠点。
2. **`cell2location`（Kleshchevnikov 等, *Nat Biotechnol*, 2022）**：
   * 通过贝叶斯层级负二项分布（Negative Binomial）联合估计基因特异的过度离散度、检测灵敏度偏移与技术加性背景，输出各细胞类型在每个 Spot 的**绝对预期细胞数**而非单纯归一化后总和为 1 的比例，天然适配空间密度随组织坏死区/密集区大幅波动的现实场景。

## 常见误区与失效边界

- **参考图谱缺失导致“强行摊派”**：只要单细胞参考矩阵缺少空间上客观存在的某类细胞（如切片特有的髓系浸润亚群或血管周细胞），线性解卷积只能把该 Spot 的未知基因强行分摊给谱系最相近的参考类别，从而人为捏造高比例的假阳性免疫浸润。
- **平台与解剖采样错配**：切忌用外周血 PBMC 参考图谱去解卷积实体肝癌或脑胶质瘤组织切片，微环境激活态与驻留态缺失会造成严重的细胞错配。

## 关联概念与延伸阅读

* [空间捕获平台 Visium HD 与原位成像 Xenium_MERSCOPE](空间捕获平台VisiumHD与原位成像Xenium_MERSCOPE.md)
* [单细胞空间映射 Tangram 与测序分辨率混淆](单细胞空间映射Tangram与测序分辨率混淆.md)
* 跨章延伸：[空间转录组测序平台原理、捕获分辨率与 Spot 解卷积](../../10-空间组学与单细胞多模态整合/01-空间转录组测序平台原理捕获分辨率与Spot解卷积.md)
