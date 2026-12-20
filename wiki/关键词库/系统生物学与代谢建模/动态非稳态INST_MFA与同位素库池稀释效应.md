---
title: "动态非稳态 INST-MFA 与同位素库池稀释效应"
aliases: ["INST-MFA", "Isotopically Nonstationary MFA", "Pool dilution", "Natural abundance correction"]
topic: "系统生物学与代谢建模"
updated: "2026-12-19"
---

# 动态非稳态 `INST-MFA` 与同位素库池稀释效应

## 一句话本质

光自养生物吃 `13CO2` 到达稳态后会全员变成 `100%` 全标而丧失路径分辨力，且慢倍增体系迟迟达不到稳态。`INST-MFA` 用一阶常微分方程拟合秒/分钟级快速动态爬坡轨迹同步估计代谢池大小与流率；且拟合前须扣除自然界 `1.1% 13C` 丰度、并在模型内加建非标记外部稀释项通过卡方 $\chi^2$ 检验。

## 关联概念与延伸阅读

* [同位素示踪13CMFA解析平行途径与可逆通量](同位素示踪13CMFA解析平行途径与可逆通量.md)
* [基本代谢单元EMU分解降维算法Antoniewicz](基本代谢单元EMU分解降维算法Antoniewicz.md)
* 正文详解：[`13C` 同位素代谢流分析（`13C-MFA`）与 `EMU` 基本代谢单元算法](../../18-系统生物学与代谢通量建模/04-13C同位素代谢流分析MFA与EMU基本代谢单元算法.md)