---
title: "蛋白推断简约原则与 Razor 共享肽分配"
aliases: ["Protein Inference", "Parsimony", "Razor Peptide", "Unique Peptide", "Protein Group"]
topic: "质谱蛋白与代谢组"
updated: "2026-12-19"
---

# 蛋白推断简约原则与 `Razor` 共享肽分配

## 一句话本质

胰酶切后多条同源异构体共享相同短肽，使蛋白推断遵循“以最少蛋白组解释全部可信肽段”的简约原则（`Parsimony`）。为防共享肽被同时计入多蛋白导致定量重复虚高，`Razor` 规则将其定量权重排他性地划归至拥有最多独立肽段证据的主导 `Protein Group`。

## 关联概念与延伸阅读

* [目标诱饵库FDR与PSM到蛋白级膨胀](目标诱饵库FDR与PSM到蛋白级膨胀.md)
* [质谱常见污染库cRAP与胰酶角蛋白过滤](质谱常见污染库cRAP与胰酶角蛋白过滤.md)
* 正文详解：[蛋白搜库 `FDR` 控制、目标诱饵库与蛋白推断 `Razor` 规则](../../15-质谱蛋白组与非靶向代谢组全流程/02-蛋白搜库FDR控制目标诱饵库与蛋白推断Razor规则.md)