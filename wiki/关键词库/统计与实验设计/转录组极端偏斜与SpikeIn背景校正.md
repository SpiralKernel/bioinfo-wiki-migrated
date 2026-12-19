---
title: "转录组极端偏斜与 SpikeIn 背景校正"
aliases: ["Compositional bias", "Library skew", "ERCC Spike-in", "controlGenes"]
topic: "统计与实验设计"
updated: "2026-12-19"
---

# 转录组极端偏斜与 `SpikeIn` 背景校正

## 一句话本质

在极少数高表达分泌/结构基因（如卵黄蛋白、酪蛋白或血红蛋白）瞬间占据 `40%–60%+` 固定总测序深度的生物样品中，常规 `TPM / TMM / DESeq2` 默认多数基因不变的假设会坍塌并制造全库假下调（`40%/90% = 0.444×`）；须配 `ERCC` Spike-in 或剥离高表达巨头重估背景 `sizeFactors`。

## 关联概念与延伸阅读

* [纵向随机回归RRM与反应规范斜率](纵向随机回归RRM与反应规范斜率.md)
* [成分数据CLR变换与Aitchison伪相关](成分数据CLR变换与Aitchison伪相关.md)
* 正文详解：[纵向随机回归RRM、反应规范与极偏斜转录校正](../../00-公共基座/实验设计与统计基础/纵向随机回归RRM、反应规范与极偏斜转录校正.md)
