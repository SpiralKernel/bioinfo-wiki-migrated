---
title: "差异甲基化区域 DMR 检验 DSS 与 β 二项模型"
aliases: ["DMR", "DSS", "Beta-binomial", "bsseq", "methylKit"]
topic: "表观与三维染色质"
updated: "2026-12-19"
---

# 差异甲基化区域 `DMR` 检验 `DSS` 与 β 二项模型

## 一句话本质

禁止把每个 `CpG` 甲基化比直接跑普通 `t` 检验或把生物学重复 reads 混池跑 χ²（会彻底丧失方差权重与样本间变异）；标准流程采用 **`DSS / bsseq`** 基于覆盖深度加权与局部平滑离散估计的 **层次 β-二项分布检验**，稳健聚合成具备生物学一致性的完整 `DMR` 区域。

## 关联概念与延伸阅读

* [WGBS亚硫酸盐降解偏倚与EMseq酶法转化](WGBS亚硫酸盐降解偏倚与EMseq酶法转化.md)
* [甲基化比对Bismark与不完全转化率审计](甲基化比对Bismark与不完全转化率审计.md)
* 正文详解：[DNA 甲基化：WGBS vs EM-seq 酶法保护与 DMR 模型](../../14-表观基因组与三维染色质架构/03-DNA甲基化WGBS与EMseq差异区域DMR建模.md)
