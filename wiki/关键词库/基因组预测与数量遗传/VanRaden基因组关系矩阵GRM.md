---
title: "VanRaden 基因组关系矩阵 GRM"
category: "基因组预测与数量遗传"
aliases: ["VanRaden", "GRM", "Method 1", "Method 2", "realized relationship"]
updated: "2026-12-16"
summary: "VanRaden Method 1 对中心化剂量阵按总杂合度 2Σp(1-p) 统一缩放对齐系谱尺度；Method 2 按位点逐一除以方差缩放会放大低频基因型噪声，且任何关系矩阵都高度依赖中心化参考频率。"
---

# `VanRaden` 基因组关系矩阵 `GRM`

## 一句话定义

**`VanRaden GRM`** 通过直接比对全基因组高密度 SNP 等位剂量偏离（$Z_{ij} = M_{ij} - 2p_j$），以实测的**实现亲缘关系**捕捉全同胞间绕不过去的孟德尔抽样差异，令未测表型的年轻个体自出生即可获得超越父母均值的基因预测。

## Method 1 vs Method 2 对比与 2 个体算例

* **VanRaden Method 1**：$\mathbf{G}_1 = \frac{\mathbf{Z}\mathbf{Z}^\top}{\sum_j 2p_j(1-p_j)}$（所有位点等加性权重，无关个体对角期望均值 $\approx 1$、非对角期望均值 $\approx 0$）。
* **VanRaden Method 2**：$\mathbf{G}_2 = \frac{1}{m}\mathbf{Z}\mathbf{D}\mathbf{Z}^\top$，其中 $D_{jj} = \frac{1}{2p_j(1-p_j)}$（隐含假设每个 SNP 方差相同，**稀有等位每拷贝效应被放大且极易被低频分型误差污染**）。
* **算例直觉**：两只个体剂量 `(0, 0)` 与 `(2, 1)`，频率 $p=(0.50, 0.25)$ $\implies s = 0.875$，$\mathbf{G}_1$ 对角为 `+10/7`、非对角为 **`-10/7`**（出现负值完全正常，仅代表相对基准频率的负相关偏离）。

## 高频误区与坑点

1. **拿候选预测群自己单独重新计算均值中心化后再往训练集拼关系矩阵**：会彻底扭曲基准起跑线、破坏真实训练-候选交叉协方差；中心频率 $p_j$ 必须锁定源自训练集或指定共同参考群。
2. **忽视 `rrBLUP::A.mat()` 的 `-1/0/1` 编码要求**：把 `0/1/2` 剂量原封不动传给 `A.mat()` 会把纯合参考 `0` 当杂合中心错乱计算全矩阵。

## 延伸阅读

* 公式展开与 R 构建脚本：[03. GBLUP 与 RR-BLUP 等价性：基因组关系矩阵构建与调校 · 第 1、4 节](../../05-基因组预测与数量遗传/03-GBLUP与RR-BLUP等价性及GRM构建.md)
* 关联词条：[GBLUP 与 RR-BLUP 代数等价](GBLUP与RR-BLUP代数等价.md) · [亲缘关系 IBS、IBD 与 GRM](../群体遗传与选择/亲缘关系IBS_IBD与GRM.md)
