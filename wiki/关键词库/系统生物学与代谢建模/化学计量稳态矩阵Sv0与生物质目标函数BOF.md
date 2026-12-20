---
title: "化学计量稳态矩阵 Sv=0 与生物质目标函数 BOF"
aliases: ["Sv=0", "Stoichiometric matrix", "BOF", "Biomass Objective Function", "COBRApy"]
topic: "系统生物学与代谢建模"
updated: "2026-12-19"
---

# 化学计量稳态矩阵 $S v = 0$ 与生物质目标函数 `BOF`

## 一句话本质

约束线性规划模型（`COBRApy`, Ebrahim 2013）以拟稳态守恒方程 $S \cdot v = 0$、热力学方向和培养基摄取界定界构筑高维多面体解空间，并把按实测核酸、蛋白、脂质及维持 ATP 组装的伪反应定义为**生物质目标函数 `BOF`** 执行最大化（$\max c^T v$），无需千百个未知动力学常数即可算出细胞生长率。

## 关联概念与延伸阅读

* [通量平衡FBA多解性与简约通量pFBA筛选](通量平衡FBA多解性与简约通量pFBA筛选.md)
* [通量变异性FVA最小最大区间与代谢瓶颈](通量变异性FVA最小最大区间与代谢瓶颈.md)
* 正文详解：[通量平衡分析：`FBA`、`pFBA` 简约解与 `FVA` 可变性区间](../../18-系统生物学与代谢通量建模/02-通量平衡分析FBA_pFBA简约解与FVA可变性区间.md)