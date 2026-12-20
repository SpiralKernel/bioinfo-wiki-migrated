---
title: "Nextclade 突变质控：私有突变与移码罚分"
aliases: ["Nextclade", "Aksamentov 2021", "Private mutations", "Frame shifts", "Missing N"]
topic: "病毒基因组与流行病"
updated: "2026-12-19"
---

# `Nextclade` 突变质控：私有突变与移码罚分

## 一句话本质

`Nextclade`（Aksamentov 等 2021）在入库共享前凭 `Nextalign` 对齐密码子执行四大安检罚分裁定 **`good / mediocre / bad`**：缺失 `N` 过多（如越过 `300` 基线罚分）、偏离最近发育节点的 **私有突变** 过高（引物残余或交叉混样）、关键基因非三倍数 **移码 `Frame shifts`**（常属测序同聚物误读）及非正常提前终止密码子。

## 关联概念与延伸阅读

* [病毒动态命名Pangolin与UShER最大简约置树](病毒动态命名Pangolin与UShER最大简约置树.md)
* [病毒重组嵌合体断点检测与XBB识别](病毒重组嵌合体断点检测与XBB识别.md)
* 正文详解：[病毒动态分型 `Pangolin / UShER` 与 `Nextclade` 突变质控](../../16-病毒基因组与流行病学实时追踪/04-病毒分型Pangolin_UShER与Nextclade突变质控.md)