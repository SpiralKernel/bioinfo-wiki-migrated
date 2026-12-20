---
title: "生物制造双层优化 OptKnock 生长偶联产率"
aliases: ["OptKnock", "Burgard 2003", "Bilevel Optimization", "Growth Coupling"]
topic: "系统生物学与代谢建模"
updated: "2026-12-19"
---

# 生物制造双层优化 `OptKnock` 生长偶联产率

## 一句话本质

简单将 FBA 目标改成“产化合品最大化”常得到细菌毫无生长（`v_biomass=0`）的空谈解。`OptKnock`（Burgard 2003）构造双层嵌套优化：外层敲除 `2–5` 个基因堵死常规副产物排放出路，迫使内层依然自私最大化生长（$\max v_{\text{biomass}}$）的菌株必须顺带高分泌目标产物实现**生长偶联（Growth Coupling）**。

## 关联概念与延伸阅读

* [合成致死双基因敲除与缺口填补GapFilling](合成致死双基因敲除与缺口填补GapFilling.md)
* [无目标通量采样ACHR与OptGpSampler空间探索](无目标通量采样ACHR与OptGpSampler空间探索.md)
* 正文详解：[代谢工程基因敲除、`OptKnock` 与通量采样空间解析](../../18-系统生物学与代谢通量建模/03-代谢工程基因敲除OptKnock与通量采样空间解析.md)