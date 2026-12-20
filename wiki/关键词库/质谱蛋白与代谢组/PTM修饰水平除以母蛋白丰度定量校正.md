---
title: "PTM 修饰水平除以母蛋白丰度定量校正"
aliases: ["PTM Normalization", "Occupancy", "Stoichiometry", "MSstatsPTM"]
topic: "质谱蛋白与代谢组"
updated: "2026-12-19"
---

# `PTM` 修饰水平除以母蛋白丰度定量校正

## 一句话本质

若处理组某底物母蛋白总表达自身上涨 4 倍而其磷酸化比例毫无改变，绝对磷酸化肽段强度同样会呈现 4 倍“伪显著”。除 `1–15 min` 急性刺激外，其余长期处理必须同步测定未富集全蛋白组背景，执行 $\Delta\log_2\text{PTM}_{\text{norm}} = \Delta\log_2\text{PTM} - \Delta\log_2\text{Protein}$（或 `MSstatsPTM` 联合检验）以还原真实化学计量占有率与激酶激活。

## 关联概念与延伸阅读

* [磷酸化定位概率0_75与Ascore_ptmRS](磷酸化定位概率0_75与Ascore_ptmRS.md)
* [全局假定位率FLR与诱饵氨基酸校准](全局假定位率FLR与诱饵氨基酸校准.md)
* 正文详解：[修饰蛋白组：`PTM` 位点定位概率、`FLR` 与母蛋白背景校正](../../15-质谱蛋白组与非靶向代谢组全流程/04-修饰蛋白组PTM位点定位概率FLR与差异表达边界.md)