---
title: "单细胞表观引擎 ArchR 与 SnapATAC2 谱嵌入"
aliases: ["ArchR", "Iterative LSI", "SnapATAC2", "Spectral embedding", "Jaccard"]
topic: "表观与三维染色质"
updated: "2026-12-19"
---

# 单细胞表观引擎 `ArchR` 与 `SnapATAC2` 谱嵌入

## 一句话本质

**`ArchR`** 基于外存 `.arrow` 文件与 `500 bp` 窗口 + **Iterative LSI** 分群后再呼出稀有群专属峰；新一代 **`SnapATAC2`** 基于 Python/Rust 与 Jaccard / 余弦相似度的**拉普拉斯谱嵌入（Spectral Embedding）**，对深度扰动更稳健且直接兼容 `.h5ad` 缩放到百万级单细胞图谱。

## 关联概念与延伸阅读

* [scATACseq极度稀疏TF_IDF与LSI降维陷阱](scATACseq极度稀疏TF_IDF与LSI降维陷阱.md)
* [scATAC双胞体AMULET同位超二片段与基因活性](scATAC双胞体AMULET同位超二片段与基因活性.md)
* 正文详解：[单细胞 scATAC-seq 稀疏 LSI 降维与多组学桥接](../../14-表观基因组与三维染色质架构/06-单细胞scATACseq矩阵稀疏性LSI降维与多组学桥接.md)
