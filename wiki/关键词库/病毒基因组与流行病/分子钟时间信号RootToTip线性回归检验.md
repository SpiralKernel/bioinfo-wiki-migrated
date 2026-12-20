---
title: "分子钟时间信号 Root-to-Tip 线性回归检验"
aliases: ["Root-to-tip regression", "TempEst", "Temporal signal", "Molecular clock outliers"]
topic: "病毒基因组与流行病"
updated: "2026-12-19"
---

# 分子钟时间信号 `Root-to-Tip` 线性回归检验

## 一句话本质

在将序列塞进分子钟软件硬推 `tMRCA` 前，须先用常规树算 `Root-to-Tip` 遗传距离对真实采样日期的回归散点：正斜率对应替代速率（如 `~0.8–1.1×10^-3 subs/site/year`），若 $R^2 \approx 0$ 或斜率为负则提示无时间信号不可强制建钟；飞离残差直线极远的离群点多因采样年份录错、重组或慢性加速超突变。

## 关联概念与延伸阅读

* [实时演化Nextstrain_Augur与TreeTime时间树](实时演化Nextstrain_Augur与TreeTime时间树.md)
* [BEAST2贝叶斯天际线有效种群Ne与再生数Re](BEAST2贝叶斯天际线有效种群Ne与再生数Re.md)
* 正文详解：[实时演化追踪：`Nextstrain / TreeTime` 与 `BEAST 2` 动力学](../../16-病毒基因组与流行病学实时追踪/05-实时演化Nextstrain_Augur_TreeTime与分子钟及BEAST2.md)