---
title: "着丝粒高阶重复 HOR 与 StainedGlass 热图"
aliases: ["HOR", "Higher-Order Repeat", "StainedGlass", "HumAS-HMMER", "171 bp"]
topic: "T2T与泛基因组"
updated: "2026-12-19"
---

# 着丝粒高阶重复 HOR 与 StainedGlass 热图

## 一句话本质

人类着丝粒并非单调直铺同一段重复，而是将 ~`171 bp` α-卫星单体按顺序排成高阶重复单元（**`HOR`**）再串联数兆碱基；常规 Dot plot 在兆碱基近同源区糊成一团，唯有 **`StainedGlass`** 序列一致性热图与 **`HumAS-HMMER`** 分层轮廓能直观解析其演化层序与结构断点。

## 两大着丝粒核心解码工具

1. **`HumAS-HMMER` 单体与 `HOR` 分型**：将数兆碱基着丝粒切分为特定祖先单体家族与明确编号的高阶重复块（区分中心最年轻、高一致并锚定动粒蛋白 `CENP-A` 的活跃 `live HOR` 与外缘老化散乱层）。
2. **`StainedGlass`（Vollger 等, *Bioinformatics*, 2022）**：把多兆碱基区切作 `2–5 kb` 窗口两两计算百分比一致性并用彩色热图呈现：中央对称高红区（`>99%`）标出核心串联体，内部突然垂直断色或色带错位常直观暴露倒位变异或组装坍塌断点。

## 关联概念与延伸阅读

* [短读长抛光反致错与 rDNA_HOR 假共识](短读长抛光反致错与rDNA_HOR假共识.md)
* [组装质控 Merqury_QV 公式与 Flagger 折叠识别](组装质控Merqury_QV公式与Flagger折叠识别.md)
* [染色质纤维 Fiber_seq 的 6mA 足迹与暗区可及](染色质纤维Fiber_seq的6mA足迹与暗区可及.md)
* 跨章延伸：[T2T 抛光质控与着丝粒 HOR / rDNA 暗区解析](../../12-T2T基因组与图泛基因组/02-T2T抛光质控与着丝粒HOR_rDNA暗区解析.md)
