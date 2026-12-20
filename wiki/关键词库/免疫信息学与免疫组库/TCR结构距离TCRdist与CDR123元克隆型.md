---
title: "TCR 结构距离 TCRdist 与 CDR1/2/3 元克隆型"
aliases: ["TCRdist", "tcrdist3", "Meta-clonotypes", "CDR1", "CDR2", "CDR3"]
topic: "免疫信息学与免疫组库"
updated: "2026-12-20"
---

# `TCR` 结构距离 `TCRdist` 与 `CDR1/2/3` 元克隆型

## 一句话本质

与 `GLIPH2` 侧重短模体撒网不同，`TCRdist / tcrdist3` 采用类 `BLOSUM` 替换矩阵全面纳入接触 `MHC` 的 `CDR1 / CDR2 / CDR2.5` 环以及施加 **`3×` 权重**直击抗原的 `CDR3` 环度量配对 `αβ` 连续几何距离，收敛出在极低假阳半径（`< 10⁻⁵`）下可跨病人追踪的 **元克隆型（`Meta-clonotypes`）**。

## 关联概念与延伸阅读

* [TCR特异性聚簇GLIPH2局部模体与百万级扩展](TCR特异性聚簇GLIPH2局部模体与百万级扩展.md)
* [TCR_pMHC深度学习未见新表位泛化陷阱](TCR_pMHC深度学习未见新表位泛化陷阱.md)
* 正文详解：[`TCR` 特异性聚类 `GLIPH2` 与 `TCRdist` 及未见表位墙](../../19-免疫信息学与适应性免疫组库/05-TCR特异性聚类GLIPH2与TCRdist及未见表位墙.md)