---
title: "高敏变异检测 LoFreq 泊松二项与链偏倚"
aliases: ["LoFreq", "Wilm 2012", "Poisson-binomial", "Strand Bias", "DP4"]
topic: "病毒基因组与流行病"
updated: "2026-12-19"
---

# 高敏变异检测 `LoFreq` 泊松–二项与链偏倚

## 一句话本质

`LoFreq`（Wilm 等, *Nucleic Acids Res* 2012）不靠固定频率硬切或均等二项模型，而是融合每位点所有读段独立的碱基 `Phred` 错率、比对可信度，精确计算 **泊松–二项分布（Poisson-Binomial）** 检验 $P$ 值，并执行基于 `DP4` 双向计数与 `SB` 的链偏倚硬过滤剔除只出现在单链的测序伪影。

## 关联概念与延伸阅读

* [病毒准种与iVar低频iSNV百分之三阈值](病毒准种与iVar低频iSNV百分之三阈值.md)
* [iSNV双技术重复交叉验证与共感染辨别](iSNV双技术重复交叉验证与共感染辨别.md)
* 正文详解：[宿主内准种 `iSNV` 检测：`iVar`、`LoFreq` 与双重复校验](../../16-病毒基因组与流行病学实时追踪/03-宿主内准种iSNV检测iVar_LoFreq与双重复校验.md)