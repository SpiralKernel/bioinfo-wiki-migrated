---
title: "BEAST 2 贝叶斯天际线有效种群 Ne 与再生数 Re"
aliases: ["BEAST 2", "Bouckaert 2014", "Bayesian Skyline", "BDSKY", "Effective population size", "Re"]
topic: "病毒基因组与流行病"
updated: "2026-12-19"
---

# `BEAST 2` 贝叶斯天际线有效种群 $N_e$ 与再生数 $R_e$

## 一句话本质

`BEAST 2`（Bouckaert 等, *PLoS Comput Biol* 2014）给出带 `95% HPD` 不确定性的动力学推断：溯祖 `Bayesian Skyline / Skygrid` 由分支聚并率估计相对有效种群大小 $N_e(t)$（受传播方差缩放、不等同绝对确诊数）；生死模型 `BDSKY` 显式拟合采样率 $\psi$ 并输出有效再生数 $R_e(t)$，未分段调整采样率激增会假性吹高 $R_e$。

## 关联概念与延伸阅读

* [实时演化Nextstrain_Augur与TreeTime时间树](实时演化Nextstrain_Augur与TreeTime时间树.md)
* [分子钟时间信号RootToTip线性回归检验](分子钟时间信号RootToTip线性回归检验.md)
* 正文详解：[实时演化追踪：`Nextstrain / TreeTime` 与 `BEAST 2` 动力学](../../16-病毒基因组与流行病学实时追踪/05-实时演化Nextstrain_Augur_TreeTime与分子钟及BEAST2.md)