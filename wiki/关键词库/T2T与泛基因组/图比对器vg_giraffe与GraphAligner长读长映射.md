---
title: "图比对器 vg giraffe 与 GraphAligner 长读长映射"
aliases: ["vg giraffe", "GraphAligner", "GBWT", "GAF", "vg surject"]
topic: "T2T与泛基因组"
updated: "2026-12-19"
---

# 图比对器 vg giraffe 与 GraphAligner 长读长映射

## 一句话本质

`vg giraffe` 依靠 **`GBWT`** 单倍型索引仅沿着真实出现过的单倍型路线搜索，避免千条交织气泡导致的指数级路径组合爆炸，使短读长在泛基因组上的比对速度比肩 `BWA-MEM`；`GraphAligner` 则专注将超长 `ONT / HiFi` 读段锚定并穿透巨型变异气泡与有环图区域。

## 两大比对工具分工与出口格式

1. **`vg giraffe`（Sirén 等, *Science*, 2021）**：输入短读长 + `.gbz` 泛基因组索引，利用 `GBWT` 剪掉从未出现过的假嵌合连线；配合 `vg pack + vg call` 分型或 **`vg surject`** 投射为带参考坐标的标准 BAM（需警惕 surject 回传统参考时落在纯非参考插入气泡内的碱基可能丢失或重编码）。
2. **`GraphAligner`（Rautiainen & Marschall, *Genome Biol*, 2020）**：借最小化器种子加位并行窄带动态规划，耐受有环结构并将结果写入通用图比对文本格式 **`GAF`**。

## 关联概念与延伸阅读

* [建图流程 Minigraph_Cactus 与 PGGB 无参对比](建图流程Minigraph_Cactus与PGGB无参对比.md)
* [非比对分型 PanGenie 与多态复杂 SV 解码](非比对分型PanGenie与多态复杂SV解码.md)
* [泛基因 PAV 统计 Heaps 定律与 Liftoff 防假缺失](泛基因PAV统计Heaps定律与Liftoff防假缺失.md)
* 跨章延伸：[泛基因组图比对、复杂变异 PanGenie 分型与 PAV 统计](../../12-T2T基因组与图泛基因组/05-泛基因组图比对基因分型PanGenie与PAV统计.md)
