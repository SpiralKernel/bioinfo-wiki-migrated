---
title: "单细胞 VDJ 整合：Dandelion 特征空间与双链去噪"
aliases: ["Dandelion", "Suo 2024", "scVDJ-seq", "V(D)J feature space", "Doublet filtering"]
topic: "免疫信息学与免疫组库"
updated: "2026-12-20"
---

# 单细胞 `VDJ` 整合：`Dandelion` 特征空间与双链去噪

## 一句话本质

`10x scVDJ-seq` 常藏液滴混包双胞引起的 `2 IGH + 2 IGK` 假双配对污染。`Dandelion`（Suo 等, *Nat Biotechnol* 2024）融入 `Change-O` 规则清掉非法重配双链多链后，独创把受体序列编码进连续 **`V(D)J Feature Space`** 与 `Scanpy` 单细胞转录流联动，重塑胸腺与 B 细胞发育平滑轨迹。

## 关联概念与延伸阅读

* [B细胞SHM体细胞超突变与ChangeO克隆树](B细胞SHM体细胞超突变与ChangeO克隆树.md)
* [单细胞组库可视化scRepertoire克隆追踪](单细胞组库可视化scRepertoire克隆追踪.md)
* 正文详解：[`B` 细胞超突变 `SHM`：`Immcantation / Change-O` 与单细胞 `Dandelion`](../../19-免疫信息学与适应性免疫组库/03-B细胞超突变SHM_Immcantation_ChangeO与单细胞Dandelion.md)