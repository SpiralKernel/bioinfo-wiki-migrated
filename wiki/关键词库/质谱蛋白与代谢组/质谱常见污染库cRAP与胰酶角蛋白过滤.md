---
title: "质谱常见污染库 cRAP 与胰酶角蛋白过滤"
aliases: ["cRAP", "Contaminants", "Keratin", "Trypsin", "One-hit wonders"]
topic: "质谱蛋白与代谢组"
updated: "2026-12-19"
---

# 质谱常见污染库 `cRAP` 与胰酶角蛋白过滤

## 一句话本质

建库搜库阶段务必并入 `cRAP`（人皮肤角蛋白、牛血清 `BSA`、外加猪胰酶等常见污染序列库），防止外源污染碎片被强行错误匹配成宿主或样本本身蛋白；下游定量过滤须立即删除所有 `Potential contaminant`、`REV__` 诱饵及 `Only identified by site`，并对单肽段（`One-hit wonders`）从严复核。

## 关联概念与延伸阅读

* [目标诱饵库FDR与PSM到蛋白级膨胀](目标诱饵库FDR与PSM到蛋白级膨胀.md)
* [蛋白推断简约原则与Razor共享肽分配](蛋白推断简约原则与Razor共享肽分配.md)
* 正文详解：[蛋白搜库 `FDR` 控制、目标诱饵库与蛋白推断 `Razor` 规则](../../15-质谱蛋白组与非靶向代谢组全流程/02-蛋白搜库FDR控制目标诱饵库与蛋白推断Razor规则.md)