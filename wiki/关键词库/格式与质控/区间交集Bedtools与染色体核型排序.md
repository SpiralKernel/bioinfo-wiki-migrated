---
title: "区间交集 Bedtools 与染色体核型排序"
aliases: ["bedtools intersect", "Reciprocal Overlap", "-sorted", "Karyotypic Order"]
topic: "格式与质控"
updated: "2026-12-17"
---

# 区间交集 Bedtools 与染色体核型排序

## 一句话本质

`bedtools intersect` 的重叠率过滤必须严格区分基于 query（`-f`）、基于 target（`-F`）与双向对称（`-f ... -r`）；超大型区间文件唯有提前对齐染色体顺序并启用 `-sorted -g` 才能实现常数内存 $O(1)$ 流式扫表。

## 精确算例与核心机制

1. **三参数重叠判定差异**：设查询片段 $A=[0, 1000)$（`1,000 bp`）与靶标 $B=[800, 1200)$（`400 bp`）交集 `200 bp`（占 $A$ `0.20`，占 $B$ `0.50`）：
   * `-f 0.5`（要求占 $A \ge 0.5$）$\implies$ 剔除；
   * `-F 0.5`（要求占 $B \ge 0.5$）$\implies$ 保留；
   * `-f 0.5 -r`（要求 $A$ 与 $B$ 双向同时 $\ge 0.5$）$\implies$ 剔除（SV/CNV 同源匹配标准做法）。
2. **`-sorted -g genome.txt` 流式内存革命与排序对齐红线**：
   * 未排序时 `bedtools` 将全部 `-b` 载入常驻内存（百兆 BED 可耗 10–40 GB RAM）；开启 `-sorted` 配合 `-g` 后双指针流式推进，峰值内存降至 $O(1)$。
   * **致命前提**：`a.bed`、`b.bed` 与 `-g` 基因大小文件三者的染色体先后顺序必须一字不差地完全同步（禁止混用 `LC_ALL=C` 字典序与 BAM `chr1, chr2..chr10` 核型序）。

## 关联概念与延伸阅读

* [命令行文本流 AWK 与 Sort 区域排序陷阱](命令行文本流AWK与Sort区域排序陷阱.md)
* [FLAG 位运算与 CIGAR 和索引压缩](../生信工程与数据库/FLAG位运算与CIGAR和索引压缩.md)
* 跨章延伸：[命令行高效文本流与区间运算](../../00-公共基座/格式与数据资源/命令行文本流与区间运算_awk_samtools_bedtools.md)
