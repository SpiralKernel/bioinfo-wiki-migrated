---
title: "异构体切换（Isoform Switching）掩盖基因均值"
aliases: ["Isoform Switching", "DTU", "IsoformSwitchAnalyzeR", "satuRn", "BCL2L1"]
topic: "全长异构体与表观转录"
updated: "2026-12-19"
---

# 异构体切换（`Isoform Switching`）掩盖基因均值

## 一句话本质

如凋亡调控基因 `Bcl-xL` 与 `Bcl-xS` 此消彼长（`100+0 → 20+80`），基因总表达保持 `log2FC = 0` 令常规 `DESeq2` 完全瞎掉，细胞却其实在经历生死切换。捕获这一现象须使用差异转录本使用率模型 **`DTU`（`IsoformSwitchAnalyzeR / satuRn / DEXSeq / Swish`）** 并映射至蛋白 `Pfam` 结构域变更。

## 关联概念与延伸阅读

* [串联单细胞长读长MAS_IsoSeq与Kinnex扩增](串联单细胞长读长MAS_IsoSeq与Kinnex扩增.md)
* [单细胞长读长Barcode与UMI编辑距离找回](单细胞长读长Barcode与UMI编辑距离找回.md)
* 正文详解：[单细胞全长异构体：`MAS-ISO-seq / Kinnex` 与异构体切换](../../17-全长异构体与表观转录组/03-单细胞全长异构体测序MAS_IsoSeq_Kinnex与转换检验.md)