---
title: "ENCODE 表观质控 TSS Enrichment 与 FRiP 标准"
aliases: ["TSS Enrichment", "FRiP", "ENCODE Blacklist"]
topic: "表观与三维染色质"
updated: "2026-12-19"
---

# `ENCODE` 表观质控 `TSS Enrichment` 与 `FRiP` 标准

## 一句话本质

依据 **ENCODE ATAC-seq 标准**，除去 `chrM`、黑名单区与 PCR 重复后：**`TSS Enrichment Score < 5`** 直接判报废、**`> 7` 合格、`> 10` 优秀**；同时 **`FRiP`（峰内读段占比）一般需 `> 0.2`（20%）**，两者联合检验可防止低信噪烂文库蒙混下游分析。

## 关联概念与延伸阅读

* [ATACseq_Tn5九碱基错位与正四负五偏移](ATACseq_Tn5九碱基错位与正四负五偏移.md)
* [核小体周期分布与ATAC线粒体污染剔除](核小体周期分布与ATAC线粒体污染剔除.md)
* 正文详解：[ATAC-seq 染色质开放、Tn5 偏移与 ENCODE 质控](../../14-表观基因组与三维染色质架构/01-ATACseq染色质开放Tn5偏移与ENCODE质控.md)
