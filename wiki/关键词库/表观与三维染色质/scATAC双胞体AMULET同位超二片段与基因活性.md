---
title: "scATAC 双胞体 AMULET 同位超二片段与基因活性"
aliases: ["AMULET", "scATAC doublets", "Gene Activity Score", "chromVAR"]
topic: "表观与三维染色质"
updated: "2026-12-19"
---

# `scATAC` 双胞体 `AMULET` 同位超二片段与基因活性

## 一句话本质

因为正常二倍体单细胞在同一基因组位点最多仅有 `2` 条染色质拷贝，**`AMULET`** 通过检索同一条码同一坐标出现 **`> 2` 个独立重叠片段**来物理抓捕包括同型双胞在内的油滴粘连细胞；细胞类型注释则结合基因体近邻衰减加权的 **`Gene Activity Score`** 与 `chromVAR` 基序偏差分数。

## 关联概念与延伸阅读

* [scATACseq极度稀疏TF_IDF与LSI降维陷阱](scATACseq极度稀疏TF_IDF与LSI降维陷阱.md)
* [单细胞表观引擎ArchR与SnapATAC2谱嵌入](单细胞表观引擎ArchR与SnapATAC2谱嵌入.md)
* 正文详解：[单细胞 scATAC-seq 稀疏 LSI 降维与多组学桥接](../../14-表观基因组与三维染色质架构/06-单细胞scATACseq矩阵稀疏性LSI降维与多组学桥接.md)
