---
title: "ATAC-seq Tn5 九碱基错位与正四负五偏移"
aliases: ["Tn5 transposase", "9 bp TSD", "+4 bp -5 bp shift", "MACS2 ATAC"]
topic: "表观与三维染色质"
updated: "2026-12-19"
---

# `ATAC-seq Tn5` 九碱基错位与 `+4 bp / -5 bp` 偏移

## 一句话本质

`Tn5` 二聚体以错位 **`9 bp`** 在开放染色质双链切口插接头，导致正链 `5'` 坐标偏向中心左侧、负链偏向右端；在做转录因子足迹分析或高精度定位中心时，必须将正链坐标 **`+4 bp`**、负链 **`-5 bp`** 聚拢至单个切口中心，而调用宽峰则需 `MACS2 --nomodel --shift -100 --extsize 200`。

## 关联概念与延伸阅读

* [核小体周期分布与ATAC线粒体污染剔除](核小体周期分布与ATAC线粒体污染剔除.md)
* [ENCODE表观质控TSSEnrichment与FRiP标准](ENCODE表观质控TSSEnrichment与FRiP标准.md)
* 正文详解：[ATAC-seq 染色质开放、Tn5 偏移与 ENCODE 质控](../../14-表观基因组与三维染色质架构/01-ATACseq染色质开放Tn5偏移与ENCODE质控.md)
