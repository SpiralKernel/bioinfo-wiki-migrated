---
title: "AIRR 标准规范与克隆扩增 Gini / Shannon 指标"
aliases: ["AIRR", "rearrangement.tsv", "productive", "Clonality", "Rarefaction"]
topic: "免疫信息学与免疫组库"
updated: "2026-12-20"
---

# `AIRR` 标准规范与克隆扩增 `Gini / Shannon` 指标

## 一句话本质

国际 `AIRR` 社区以 `rearrangement.tsv` 统一重排数据交接格式；做功能免疫库研究前必须滤除移码或含止码的 **`productive == FALSE`** 废重排。统计多样性及扩增度（`1 - Normalized Shannon` / `Gini`）前须行等深度稀释抽样（`Rarefaction`），严防高测深样本仅凭测得多霸榜Richness。

## 关联概念与延伸阅读

* [免疫组库MiXCR_UMI纠错与CDR3组装](免疫组库MiXCR_UMI纠错与CDR3组装.md)
* [肿瘤微环境RNAseq反推TRUST4重构](肿瘤微环境RNAseq反推TRUST4重构.md)
* 正文详解：[`TCR / BCR` 重排：`MiXCR` 与 `TRUST4` 重构及 `AIRR` 规范](../../19-免疫信息学与适应性免疫组库/02-TCR_BCR重排MiXCR与TRUST4重构及AIRR规范.md)