---
title: "基因–蛋白–反应 GPR 布尔逻辑 AND / OR 映射"
aliases: ["GPR", "Gene-Protein-Reaction", "Boolean rules", "Isoenzymes", "Complex"]
topic: "系统生物学与代谢建模"
updated: "2026-12-19"
---

# 基因–蛋白–反应 `GPR` 布尔逻辑 `AND / OR` 映射

## 一句话本质

`GPR` 将基因组映射到生化反应速率：`AND` 代表多亚基蛋白质复合体（任一亚基敲除即反应 `v=0`，表达取 `min` 木桶短板）；`OR` 代表彼此独立催化的同工酶（单敲一个仍由替代酶补位通畅，双敲方绝）。复杂嵌套规则 `(A AND B) OR C` 构成合成致死靶点筛选的数学基石。

## 关联概念与延伸阅读

* [基因组尺度代谢网络GEM与CarveMe构建](基因组尺度代谢网络GEM与CarveMe构建.md)
* [代谢模型质控MEMOTE质量电荷守恒与无效循环](代谢模型质控MEMOTE质量电荷守恒与无效循环.md)
* 正文详解：[基因组尺度代谢网络 `GEM` 构建、`GPR` 逻辑与 `MEMOTE` 质控](../../18-系统生物学与代谢通量建模/01-基因组尺度代谢网络GEM构建GPR逻辑与MEMOTE质控.md)