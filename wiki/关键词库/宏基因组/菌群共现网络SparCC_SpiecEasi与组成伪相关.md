---
title: "菌群共现网络 SparCC_SpiecEasi 与组成伪相关"
category: "宏基因组"
aliases: ["co-occurrence network", "SpiecEasi", "SparCC", "compositional bias", "glasso"]
updated: "2026-12-17"
summary: "由于相对占比总和死锁为 1，独立细菌在相对尺度算 Pearson 也会产生虚假负/正边；SpiecEasi 在 CLR 空间以 glasso(稀疏精度矩阵)或 mb(邻域选择)推断条件关联，SparCC 估计边际对数比相关。"
---

# 菌群共现网络 `SparCC_SpiecEasi` 与组成伪相关

## 一句话定义

**`SpiecEasi` / `SparCC`** 是面向微生物组单纯形封闭数据的网络推断工具，分别依托条件稀疏逆协方差/邻域选择与对数比边际相关，遏制直接套用 Pearson 相关带来的**组成假边**。

## 为什么 `cor(rel_abundance)` 会无中生有？

1. **总和约束产生虚假正负边**：绝对丰度完全独立的细菌在归一化至总和为 1 后算 Pearson 相关，既会对优势菌产生大量虚假负边，非优势菌之间还会互相产生显著虚假正边！
2. **方法区隔与生物学边界**：`SparCC` 估计**边际（Marginal）对数比相关**（另需 Bootstrap 与低流行度过滤）；`SpiecEasi` 先做 `CLR`（保留 $D$ 个求和为零的坐标，有效维数 $D-1$）再用 `glasso`（稀疏精度矩阵）或 `mb`（邻域选择）求条件关联——**即使如此，共现边仍只是统计学伴生（须注意零值处理、StARS 稳定性及重复样本单位），绝不等同实验室共培养机理！**

## 延伸阅读

* 封闭假边原理与网络边界：[05. 菌株级解析 StrainPhlAn 与宏基因组纵向因果设计 · 第 2 节](../../09-宏基因组与微生物组全流程/05-菌株级解析StrainPhlAn与宏基因组纵向因果设计.md)
* 关联词条：[菌株追踪 StrainPhlAn4 与 inStrain 的 popANI 区别](菌株追踪StrainPhlAn4与inStrain的popANI区别.md) · [纵向队列混合效应 MaAsLin2 防伪重复设计](纵向队列混合效应MaAsLin2防伪重复设计.md)
