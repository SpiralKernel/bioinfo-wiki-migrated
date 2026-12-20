---
title: "核小体周期分布与 ATAC 线粒体污染剔除"
aliases: ["NFR", "Mononucleosome", "chrM contamination", "Omni-ATAC"]
topic: "表观与三维染色质"
updated: "2026-12-19"
---

# 核小体周期分布与 `ATAC` 线粒体污染剔除

## 一句话本质

健康 `ATAC-seq` 片段长度分布呈现标志性周期梯级：**`<100 bp` 核小体游离区（`NFR`）、`~180–200 bp` 单核小体与 `~380–400 bp` 双核小体**（丧失周期塌成斜坡代表死细胞或过消化）；而无核小体保护的 **`chrM` 线粒体 DNA** 可吸走过半读段，必须在计数与建峰前优先剔除。

## 关联概念与延伸阅读

* [ATACseq_Tn5九碱基错位与正四负五偏移](ATACseq_Tn5九碱基错位与正四负五偏移.md)
* [ENCODE表观质控TSSEnrichment与FRiP标准](ENCODE表观质控TSSEnrichment与FRiP标准.md)
* 正文详解：[ATAC-seq 染色质开放、Tn5 偏移与 ENCODE 质控](../../14-表观基因组与三维染色质架构/01-ATACseq染色质开放Tn5偏移与ENCODE质控.md)
