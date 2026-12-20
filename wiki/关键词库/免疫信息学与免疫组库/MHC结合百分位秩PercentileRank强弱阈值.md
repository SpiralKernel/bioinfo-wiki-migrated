---
title: "MHC 结合百分位秩 Percentile Rank 强弱阈值"
aliases: ["Percentile Rank", "EL %Rank", "Strong Binder 0.5%", "Weak Binder 2.0%", "IC50 500 nM"]
topic: "免疫信息学与免疫组库"
updated: "2026-12-20"
---

# `MHC` 结合百分位秩 `Percentile Rank` 强弱阈值

## 一句话本质

由于 `HLA-A*02:01` 等广粘等位原始绝对 `IC50` 天然偏低，而稀有 `HLA-B` 等位普遍偏高，死卡旧线 `IC50 < 500 nM` 会使榜首被前者假阳性淹没。统一按每个特定 `HLA` 背景自然肽分布定标的 **`EL %Rank`（强呈递 ≤ `0.5%`，弱呈递 ≤ `2.0%`）** 才是消除等位尺度偏斜的行业金线。

## 关联概念与延伸阅读

* [抗原递呈NetMHCpan洗脱配体EL与亲和力BA](抗原递呈NetMHCpan洗脱配体EL与亲和力BA.md)
* [新抗原差亲和指数DAI与MHC蛋白酶体加工](新抗原差亲和指数DAI与MHC蛋白酶体加工.md)
* 正文详解：[`pMHC` 递呈预测：`NetMHCpan-4.1` `EL %Rank` 与新抗原排序](../../19-免疫信息学与适应性免疫组库/04-pMHC递呈NetMHCpan41_EL百分位秩与新抗原排序.md)