---
title: "突变特征矩阵：COSMIC 96 三联体 SBS、DBS 与 ID 分类"
tags: [COSMIC, SBS, DBS, ID, 突变特征]
topic: "21-肿瘤体细胞基因组与精准肿瘤"
updated: "2026-12-20"
---

# 突变特征矩阵：`COSMIC 96` 三联体 `SBS`、`DBS` 与 `ID` 分类

> **核心定位**：**`COSMIC v3`（Alexandrov et al., *Nature* 2020）** 将散落全基因组的随机单碱基、双碱基与微插删突变按侧翼核苷酸语境严谨归并分解，为肿瘤追溯环境致癌曝露与内在 `DNA` 修复破损提供正交数学坐标系。

## 三大标准化核心分类维度

1. **`SBS-96`（Single Base Substitutions）**：依据互补对称归一以嘧啶参考（`C` 与 `T`）划分出 `6` 类单替换（`C>A, C>G, C>T, T>A, T>C, T>G`），结合突变位点上下游各 `1 bp` 相邻碱基上下文（$4 \times 4 = 16$ 种），构成最具普适性的 **`96` 频道矩阵**（加入转录正负链偏倚时扩展至 `192/288` 通道）。
2. **`DBS-78`（Doublet Base Substitutions）**：针对相邻两枚碱基同时突变统计成 **`78`** 类互斥双连接模式，其中 **`CC>TT` (`DBS1`)** 几乎 100% 实锤紫外线光化学二聚体损伤，`DBS5` 特异性指向含铂类化疗（Cisplatin）既往暴露史！
3. **`ID-83`（Small Insertions & Deletions）**：区分为均聚连续碱基滑动（如单碱基 `[T]n` 长度变动）vs 由 **`MMEJ` 微同源末端连接** 产生的含同源微臂的较长小缺失归成 **`83`** 维特征，最灵敏揪出微卫星不稳定（`ID1/2`）与同源修复缺失 `HRD`（`ID6`）。

## 关联条目

* **主讲长文**：[03｜体细胞突变特征：COSMIC SBS / DBS / ID 与 SigProfiler 提取](../../21-肿瘤体细胞基因组与精准肿瘤/03-体细胞突变特征COSMIC_SBS_DBS_ID与SigProfiler.md)
* **对称词卡**：[特征提取与拟合SigProfilerExtractor非负矩阵分解](特征提取与拟合SigProfilerExtractor非负矩阵分解.md) ｜ [内源外源突变特征APOBEC_dMMR与UV环境印迹](内源外源突变特征APOBEC_dMMR与UV环境印迹.md)
