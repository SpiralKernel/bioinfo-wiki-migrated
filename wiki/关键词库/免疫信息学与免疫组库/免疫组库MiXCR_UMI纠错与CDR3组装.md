---
title: "免疫组库 MiXCR UMI 纠错与 CDR3 组装"
aliases: ["MiXCR", "Bolotin 2015", "CDR3", "V(D)J", "Cys 104", "Phe/Trp 118"]
topic: "免疫信息学与免疫组库"
updated: "2026-12-20"
---

# 免疫组库 `MiXCR UMI` 纠错与 `CDR3` 组装

## 一句话本质

体细胞 `V(D)J` 重排加上 `TdT` 随机插碱造就每例宿主独有超多态 `CDR3`（锚定于 `104 Cys` 与 `118 Phe/Trp` 之间）。`MiXCR`（Bolotin 等, *Nat Methods* 2015）先对齐种系片段，再对跨越区局部组装并把测序错邻近副本合并及联合 **`UMI` 去重**，彻底防虚报海量“假稀有克隆”。

## 关联概念与延伸阅读

* [肿瘤微环境RNAseq反推TRUST4重构](肿瘤微环境RNAseq反推TRUST4重构.md)
* [AIRR标准规范与克隆扩增Gini_Shannon指标](AIRR标准规范与克隆扩增Gini_Shannon指标.md)
* 正文详解：[`TCR / BCR` 重排：`MiXCR` 与 `TRUST4` 重构及 `AIRR` 规范](../../19-免疫信息学与适应性免疫组库/02-TCR_BCR重排MiXCR与TRUST4重构及AIRR规范.md)