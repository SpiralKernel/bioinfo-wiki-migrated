---
title: "代谢模型质控 MEMOTE 质量电荷守恒与无效循环"
aliases: ["MEMOTE", "Lieven 2020", "Mass balance", "EGC", "SBML fbc"]
topic: "系统生物学与代谢建模"
updated: "2026-12-19"
---

# 代谢模型质控 `MEMOTE` 质量电荷守恒与无效循环

## 一句话本质

`MEMOTE`（Lieven 等, *Nat Biotechnol* 2020）为 `SBML Level 3 fbc` 代谢模型强制审计物理化学底线：所有内部反应必须严守元素原子与电荷守恒（`test_reaction_mass_balance`），并检验是否存在闭合热力学伪回路（无效能量循环 `EGC`——关掉所有碳源却无中生有狂产 `ATP`）。

## 关联概念与延伸阅读

* [基因组尺度代谢网络GEM与CarveMe构建](基因组尺度代谢网络GEM与CarveMe构建.md)
* [基因蛋白反应GPR布尔逻辑AND_OR映射](基因蛋白反应GPR布尔逻辑AND_OR映射.md)
* 正文详解：[基因组尺度代谢网络 `GEM` 构建、`GPR` 逻辑与 `MEMOTE` 质控](../../18-系统生物学与代谢通量建模/01-基因组尺度代谢网络GEM构建GPR逻辑与MEMOTE质控.md)