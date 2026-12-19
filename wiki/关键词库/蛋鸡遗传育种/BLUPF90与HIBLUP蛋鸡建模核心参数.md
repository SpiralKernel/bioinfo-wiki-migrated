---
title: "BLUPF90 与 HIBLUP 蛋鸡建模核心参数"
aliases: ["RENUMF90", "BLUPF90", "HIBLUP", "RANDOM_REGRESSION", "Extreme Category Problem"]
topic: "蛋鸡遗传育种"
updated: "2026-12-19"
---

# `BLUPF90` 与 `HIBLUP` 蛋鸡建模核心参数

## 一句话本质

跑通蛋鸡大规模遗传评估必须守住三大硬编码门槛：1）`PLINK` 必加 `--chr-set 38` 防 `chr29–38` 高密度微染色体被截断；2）`renumf90` 纵向下蛋 `RRM` 必须在随机回归中显式配置 `pe` 永久环境效应项防 `h²` 虚高翻倍；3）采用 `tunedG 2` 与 `AlphaBeta 0.95 0.05` 对齐 $\mathbf{G}$ 与 $\mathbf{A}_{22}$。

## 关联概念与延伸阅读

* [OptiSel配种选配与ChickenQTLdb注释](OptiSel配种选配与ChickenQTLdb注释.md)
* 正文详解：[BLUPF90_HIBLUP蛋鸡建模模板OptiSel选配与QTLdb注释](../../13-蛋鸡遗传育种与生信实战/03-四系杂交与商业基因组育种/BLUPF90_HIBLUP蛋鸡建模模板OptiSel选配与QTLdb注释.md)
