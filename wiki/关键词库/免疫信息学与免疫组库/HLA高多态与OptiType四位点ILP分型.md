---
title: "HLA 高多态与 OptiType 四位点 ILP 分型"
aliases: ["OptiType", "Szolek 2014", "HLA 4-digit", "ILP", "6p21.3"]
topic: "免疫信息学与免疫组库"
updated: "2026-12-20"
---

# `HLA` 高多态与 `OptiType` 四位点 `ILP` 分型

## 一句话本质

`6p21.3` `HLA` 区域存在逾三万种高变等位，单线参考比对会扔掉大半读段。精确氨基酸级分型要求达 **`4-digit`（双字段如 `A*02:01`）** 才能锁定抗原结合槽。`OptiType`（Szolek 2014）改用全 `HLA` 参库比对并以 **整数线性规划（`ILP`）** 选出解释最多读段的 `Class I` 最优组合。

## 关联概念与延伸阅读

* [RNAseq_HLA分型arcasHLA与HLA_HD](RNAseq_HLA分型arcasHLA与HLA_HD.md)
* [肿瘤免疫逃逸LOHHLA等位拷贝缺失](肿瘤免疫逃逸LOHHLA等位拷贝缺失.md)
* 正文详解：[`HLA` 高多态分型：`OptiType / arcasHLA` 与等位缺失 `LOHHLA`](../../19-免疫信息学与适应性免疫组库/01-HLA高多态分型OptiType_arcasHLA与LOHHLA缺失.md)