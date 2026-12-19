---
title: "BWT 压缩索引与 FM-index 反向检索"
category: "序列与演化"
aliases: ["BWT", "Burrows-Wheeler Transform", "FM-index", "LF-mapping", "backward search", "BWA", "Bowtie2"]
updated: "2026-12-16"
summary: "BWT 通过循环后缀排序将相同前导字符聚集提升压缩率，且同一字符在尾列 L 与首列 F 中保持绝对秩序守恒（LF-mapping）；配以 C/Occ 表即成 O(|P|) 搜索全基因组的 FM-index。"
---

# `BWT` 压缩索引与 `FM-index` 反向检索

## 一句话定义

**Burrows–Wheeler 变换（`BWT`）**是把字符串全部循环移位排序后抽取末列 `L` 的无损可逆重排；**`FM-index`** 利用 `L` 列与首列 `F` 之间严格不变的字符秩映射，实现用极小内存、仅按查询模式长度 $|P|$ 步数就完成几十亿碱基高精度子串定位的反向查找。

## `"banana$"` 核心手算对照表

* `T = "banana$"` $\implies$ 排序后首列 `F = "$aaabnn"`，末列 **`L = BWT(T) = "annb$aa"`**；
* **`LF-mapping` 定理**：`L` 中第 $k$ 个字符 `c`，必然指向它在 `F` 中第 $k$ 个出现的位置（前一个字符即原地回到原文本前一位！）；
* **3 步反向搜索 `"ana"`**：按 $[C[c]+\mathrm{Occ}(c,l),\; C[c]+\mathrm{Occ}(c,r+1)-1]$ 更新，`'a'` $\to$ `[1, 3]` $\to$ 查 `L[1..3]` 含 2 个 `'n'` $\to$ `[5, 6]` $\to$ 查 `L[5..6]` 含第 2、3 个 `'a'` $\to$ 精确锁定 **`[2, 3]`**（即 `ana$ban` 与 `anana$b`，对应原文本 0-based 坐标 `3` 与 `1`，升序 `[1, 3]`！）。

## 高频误区与坑点

1. **以为 `BWT/FM-index` 本身就能直接容许大量测序错配和 Indel**：精确反向搜索对错配极度敏感；实际比对器（`BWA-MEM` / `Bowtie2`）必须靠“**先找完全匹配种子（MEM / Seed）+ 局部动态规划延伸（SW）**”或回溯容错剪枝来处理变异。
2. **忘记 30 亿碱基比对器加载索引时的内存差异**：经典 `bwa mem` 约仅占 `4–5 GB`，而现代 `bwa-mem2` 为加速 AVX SIMD 矢量化以空间换时间（官方人类基因组索引示例内存约 **`10 GB`**，若包含完整表可达更高），集群申内存务必看清版本！

## 延伸阅读

* 完整循环矩阵推导与 3 步搜索详解：[02. 索引结构 BWT 与从头基因组组装评估 · 第 1 节](../../06-序列比对组装与分子演化/02-索引结构BWT与从头基因组组装评估.md)
* 关联词条：[de Bruijn 图与 OLC 及三代单倍型分相](deBruijn图与OLC及三代单倍型分相.md) · [组装评估 N50 与 BUSCO 和 Merqury QV](组装评估N50与BUSCO和Merqury_QV.md)
