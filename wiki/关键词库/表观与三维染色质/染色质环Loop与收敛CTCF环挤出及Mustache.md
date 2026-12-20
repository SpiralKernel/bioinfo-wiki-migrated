---
title: "染色质环 Loop 与收敛 CTCF 环挤出及 Mustache"
aliases: ["Chromatin Loop", "Convergent CTCF", "Cohesin", "HiCCUPS", "Mustache"]
topic: "表观与三维染色质"
updated: "2026-12-19"
---

# 染色质环 `Loop` 与收敛 `CTCF` 环挤出及 `Mustache`

## 一句话本质

`Cohesin` 环挤出遇到左正右负**反向收敛 `CTCF` 基序（`>--> <--<`）** 停驻锚定，拉出 **`10–300 kb`** 尖端染色质环 **`Loop`**（检验环真伪的重要生物尺度）；除依赖 GPU 的经典 `HiCCUPS` 外，**`Mustache`** 基于尺度空间理论可在纯 CPU 多分辨率极速捕捉细微 `Hi-C / Micro-C` 环结构。

## 关联概念与延伸阅读

* [TAD拓扑域与绝缘分数InsulationScore边界](TAD拓扑域与绝缘分数InsulationScore边界.md)
* [增强子靶基因ABC模型活性与接触乘积](增强子靶基因ABC模型活性与接触乘积.md)
* 正文详解：[TAD 边界绝缘、染色质环 Loop 与增强子 ABC 模型](../../14-表观基因组与三维染色质架构/05-TAD边界绝缘分数染色质环Loop与增强子ABC模型.md)
