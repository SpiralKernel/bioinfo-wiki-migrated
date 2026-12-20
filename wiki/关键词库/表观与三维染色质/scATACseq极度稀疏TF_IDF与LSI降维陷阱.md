---
title: "scATAC-seq 极度稀疏 TF-IDF 与 LSI 降维陷阱"
aliases: ["scATAC-seq", "TF-IDF", "LSI", "SVD", "LSI_1 depth correlation"]
topic: "表观与三维染色质"
updated: "2026-12-19"
---

# `scATAC-seq` 极度稀疏 `TF-IDF` 与 `LSI` 降维陷阱

## 一句话本质

单细胞 `scATAC-seq` 二值峰矩阵 `95%–99%` 以上全零；经 **`TF-IDF`** 降权普遍看家峰并突出稀有增强子后运行 SVD **`LSI` 降维**时，**第一维 `LSI_1` 常与测序碎片总数高度共线（$|r| > 0.85$）**——进聚类与 UMAP 前必须核查相关性并踢除受技术深度主导的成分！

## 关联概念与延伸阅读

* [单细胞表观引擎ArchR与SnapATAC2谱嵌入](单细胞表观引擎ArchR与SnapATAC2谱嵌入.md)
* [scATAC双胞体AMULET同位超二片段与基因活性](scATAC双胞体AMULET同位超二片段与基因活性.md)
* 正文详解：[单细胞 scATAC-seq 稀疏 LSI 降维与多组学桥接](../../14-表观基因组与三维染色质架构/06-单细胞scATACseq矩阵稀疏性LSI降维与多组学桥接.md)
