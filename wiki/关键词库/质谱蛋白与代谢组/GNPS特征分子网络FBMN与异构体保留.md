---
title: "GNPS 特征分子网络 FBMN 与异构体保留"
aliases: ["GNPS", "FBMN", "Feature-Based Molecular Networking", "Modified Cosine"]
topic: "质谱蛋白与代谢组"
updated: "2026-12-19"
---

# `GNPS` 特征分子网络 `FBMN` 与异构体保留

## 一句话本质

`FBMN`（Nothias 等, *Nat Methods* 2020）将上游 `MZmine / XCMS` 解卷积出的精确 `RT` 与定量峰面积注入 `GNPS` 网络，既能把同质量但分峰洗脱的同分异构体拆成独立节点，又借改进余弦（`Modified Cosine`）依据特征修饰质差（如 `+O`、`+CH2`）把库中已知结构与海量未收录“暗物质”连成化学家族簇传播注释。

## 关联概念与延伸阅读

* [代谢组MSI四级鉴定置信标准与MS1陷阱](代谢组MSI四级鉴定置信标准与MS1陷阱.md)
* [SIRIUS裂解树与CSI_FingerID及CANOPUS](SIRIUS裂解树与CSI_FingerID及CANOPUS.md)
* 正文详解：[代谢物 `MSI` 四级置信、`GNPS FBMN` 网络与 `SIRIUS` 破译](../../15-质谱蛋白组与非靶向代谢组全流程/06-代谢物MSI四级置信标准GNPS分子网络与SIRIUS解析.md)