---
title: "碱基修饰堆积 modkit 阈值与单倍型 ASM"
aliases: ["modkit pileup", "ASM", "CDR", "HP Tag", "Centromere Dip Region"]
topic: "T2T与泛基因组"
updated: "2026-12-19"
---

# 碱基修饰堆积 modkit 阈值与单倍型 ASM

## 一句话本质

`modkit pileup` 将单分子 `modBAM` 的 `MM/ML` 概率聚集为全基因组 `bedMethyl` 比例表；结合长达几十 kb 读段上携带的单倍型 `HP=1 / HP=2` 标签，研究得以突破传统短读长重复盲区直接测定父母等位基因特异甲基化（`ASM`）与着丝粒 `CDR` 低甲基化凹谷。

## 核心实操与科学边界

1. **分相解析印记与着丝粒（`--partition-tag HP`）**：先借助 `WhatsHap / HiPhase` 结合长读长上的杂合 SNP 写入 `HP:i:1/2`，随后运行 `modkit pileup --cpg --partition-tag HP --filter-threshold 0.80`。短读段完全“比不上去（UNMappable）”的片段重复与印记制御域，长读段轻松分出父源全甲基 vs 母源低甲基状态。
2. **着丝粒 `CDR` 发现**：T2T-CHM13 借助原生 5mC 图谱首次揭示活跃 `HOR` 内部有一段低甲基化洼地（Centromere Dip Region），恰好锚定动粒蛋白 `CENP-A` 着落位置（Gershman 等, *Science*, 2022）。
3. **动态估计与阈值验证**：务必检查 `modkit` 默认自动分位滤除或人工锁死 `0.80 (ML≥204)` 后低置信读段的丢弃比例。

## 关联概念与延伸阅读

* [单倍型分相 Trio_HiC 与开关错汉明错](单倍型分相Trio_HiC与开关错汉明错.md)
* [长读长原生修饰 5mCG 与 Dorado_MM_ML 标签](长读长原生修饰5mCG与Dorado_MM_ML标签.md)
* [染色质纤维 Fiber_seq 的 6mA 足迹与暗区可及](染色质纤维Fiber_seq的6mA足迹与暗区可及.md)
* 跨章延伸：[长读长原生表观修饰：5mC / 6mA 与 Fiber-seq 解码](../../12-T2T基因组与图泛基因组/03-长读长原生表观修饰5mC_6mA与FiberSeq解码.md)
