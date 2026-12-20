---
title: "肿瘤微环境 RNA-seq 反推：TRUST4 重构"
aliases: ["TRUST4", "Song 2021", "Bulk RNA-seq TCR", "Unmapped reads"]
topic: "免疫信息学与免疫组库"
updated: "2026-12-20"
---

# 肿瘤微环境 `RNA-seq` 反推：`TRUST4` 重构

## 一句话本质

面向既有的常规 `Bulk RNA-seq` 临床队列，`TRUST4`（Song 等, *Nat Methods* 2021）从 `.bam` 中抽取免疫基因座读段连同携 `CDR3` 陌插碱基的 `Unmapped` 读段，在无需靶向富集下高速 `de novo` 拼出主体 `TCR/BCR` 高扩增克隆与浆细胞抗体链——但对低浸润样本的极低频克隆灵敏度远不如专项扩增库。

## 关联概念与延伸阅读

* [免疫组库MiXCR_UMI纠错与CDR3组装](免疫组库MiXCR_UMI纠错与CDR3组装.md)
* [AIRR标准规范与克隆扩增Gini_Shannon指标](AIRR标准规范与克隆扩增Gini_Shannon指标.md)
* 正文详解：[`TCR / BCR` 重排：`MiXCR` 与 `TRUST4` 重构及 `AIRR` 规范](../../19-免疫信息学与适应性免疫组库/02-TCR_BCR重排MiXCR与TRUST4重构及AIRR规范.md)