---
title: "OptiSel 配种选配与 ChickenQTLdb 注释"
aliases: ["OptiSel", "AlphaMate", "ChickenQTLdb", "OMIA", "Ensembl VEP"]
topic: "蛋鸡遗传育种"
updated: "2026-12-19"
---

# `OptiSel` 配种选配与 `ChickenQTLdb` 注释

## 一句话本质

算得 `ssGBLUP` 综合选择指数后，`OptiSel / AlphaMate` 基于 $\mathbf{G}$ 阵直接限定商业纯系单代 $\Delta F \le 0.5\%$ 并避开致死单倍型与亲兄弟寡头垄断生成可执行配对清单；发现关联信号后须在更新为 `GRCg7b` 坐标的 `ChickenQTLdb`、`OMIA` 与本地 `Ensembl VEP` 缓存下核对因果候选。

## 关联概念与延伸阅读

* [BLUPF90与HIBLUP蛋鸡建模核心参数](BLUPF90与HIBLUP蛋鸡建模核心参数.md)
* 正文详解：[BLUPF90_HIBLUP蛋鸡建模模板OptiSel选配与QTLdb注释](../../13-蛋鸡遗传育种与生信实战/03-四系杂交与商业基因组育种/BLUPF90_HIBLUP蛋鸡建模模板OptiSel选配与QTLdb注释.md)
