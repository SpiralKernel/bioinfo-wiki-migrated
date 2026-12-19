---
title: "联合潜变量 totalVI 蛋白背景与 MultiVI / GLUE"
aliases: ["totalVI", "MultiVI", "GLUE", "Unpaired Multi-omics"]
topic: "空间与多模态"
updated: "2026-12-17"
---

# 联合潜变量 totalVI 蛋白背景与 MultiVI / GLUE

## 一句话本质

当单细胞多组学面临“CITE-seq 液滴游离抗体背景干扰”、“部分样本仅有单模态（配对与未配对混杂）”，乃至“RNA 与 ATAC 完全独立采样”时，生成式变分模型体系（`totalVI / MultiVI / GLUE`）分别提供概率混合去噪、混合桥接潜空间与调控先验引导图跨越模态隔离。

## 三大框架定位与机制差异

| 模型 | 适用数据结构 | 核心统计/图算法突破 |
|---|---|---|
| **`totalVI`**（Gayoso 等, *Nat Methods*, 2021） | 同细胞配对 RNA + ADT (CITE-seq) | RNA 使用负二项分布（NB）；ADT 建构**双成分负二项混合模型**显式分离“环境游离抗体背景成分”与“表面真实结合前景成分”，通过 `get_protein_foreground_probability()` 定量剥离非特异背景污染 |
| **`MultiVI`**（Ashuach 等, *Nat Methods*, 2023） | Multiome 双模态 + 单测 scRNA / 单测 scATAC 混编队列 | RNA-NB + ATAC-Bernoulli 独立双编码器；利用双模态细胞上的对称潜空间对齐损失约束单模态隐分布靠拢统一潜坐标 |
| **`GLUE`**（Cao & Gao, *Nat Biotechnol*, 2022） | 完全无同细胞配对的独立 scRNA-seq + scATAC-seq | 构建基因-峰协调先验引导图（`rna_anchored_guidance_graph`），同步学习细胞潜表示与特征图自编码嵌入，以双内积重构跨模态耦合矩阵并支持顺式调控峰基因关联推断 |

## 实战排雷要点

- **跑 `totalVI` 务必传入未经 `CLR` 变换的原生 `protein_counts` 矩阵与 `batch_key`**；因为跨批次抗体池浓度和液滴破损度不同，背景混合比例必须分批估计。
- **使用 `GLUE` 必须预先校验引导图连通度**：调用 `scglue.graph.check_graph(guidance, [rna, atac])` 确认核心高变基因与启动子/远端峰节点之间的拓扑连通完整；若基因组版本（如 `hg38` vs `hg19` / `mm10`）混用导致节点零匹配，整合将瞬间崩溃为无意义随机配对。

## 关联概念与延伸阅读

* [加权最近邻 Seurat WNN 模态权重与拼接陷阱](加权最近邻Seurat_WNN模态权重与拼接陷阱.md)
* [峰基因关联 Signac_ArchR 与启动子泄漏风险](峰基因关联Signac_ArchR与启动子泄漏风险.md)
* 跨章延伸：[单细胞多组学联合表征：WNN 与 RNA/ATAC 模态桥接](../../10-空间组学与单细胞多模态整合/04-单细胞多组学联合表征WNN与RNA_ATAC模态桥接.md)
