---
title: "单细胞组库可视化：scRepertoire 克隆追踪"
aliases: ["scRepertoire", "Borcherding", "STARTRAC", "Morisita", "Clonal overlap"]
topic: "免疫信息学与免疫组库"
updated: "2026-12-20"
---

# 单细胞组库可视化：`scRepertoire` 克隆追踪

## 一句话本质

`scRepertoire`（Borcherding 等）立足 `R/Seurat` 单细胞生态，把配对 `TCR / BCR` 扩增比例与 `GEX` 细胞群态无缝对齐，一键估算器官间克隆迁移及重叠率（`Morisita / Jaccard`）与 `STARTRAC` 指数，实现“究竟哪群扩增了的克隆在向肿瘤微环境衰竭态转化”的直接空间和状态联结。

## 关联概念与延伸阅读

* [B细胞SHM体细胞超突变与ChangeO克隆树](B细胞SHM体细胞超突变与ChangeO克隆树.md)
* [单细胞VDJ整合Dandelion特征空间与双链去噪](单细胞VDJ整合Dandelion特征空间与双链去噪.md)
* 正文详解：[`B` 细胞超突变 `SHM`：`Immcantation / Change-O` 与单细胞 `Dandelion`](../../19-免疫信息学与适应性免疫组库/03-B细胞超突变SHM_Immcantation_ChangeO与单细胞Dandelion.md)