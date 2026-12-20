---
title: "基因组尺度代谢网络 GEM 与 CarveMe 构建"
aliases: ["GEM", "CarveMe", "Machado 2018", "BiGG", "Top-down"]
topic: "系统生物学与代谢建模"
updated: "2026-12-19"
---

# 基因组尺度代谢网络 `GEM` 与 `CarveMe` 构建

## 一句话本质

传统自下而上构建 `GEM` 易产生大量无法生长的死胡同而陷入繁琐修补；`CarveMe`（Machado 等, *Nucleic Acids Res* 2018）基于 `DIAMOND/HMMER` 比对从已严密守恒且能生长的“通用模型”里通过混合整数规划自上而下裁剪掉无同源证据反应，直接生成仿真就绪的单菌与群落 `BiGG` 模型。

## 关联概念与延伸阅读

* [基因蛋白反应GPR布尔逻辑AND_OR映射](基因蛋白反应GPR布尔逻辑AND_OR映射.md)
* [代谢模型质控MEMOTE质量电荷守恒与无效循环](代谢模型质控MEMOTE质量电荷守恒与无效循环.md)
* 正文详解：[基因组尺度代谢网络 `GEM` 构建、`GPR` 逻辑与 `MEMOTE` 质控](../../18-系统生物学与代谢通量建模/01-基因组尺度代谢网络GEM构建GPR逻辑与MEMOTE质控.md)