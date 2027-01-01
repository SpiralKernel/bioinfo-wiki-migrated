---
title: "筛选统计检验：MAGeCK 负二项方差与 RRA 排序聚合"
tags: [MAGeCK, RRA, 负二项分布, CRISPR筛选]
topic: "20-CRISPR功能筛选与PerturbSeq"
updated: "2027-01-01"
---

# 筛选统计检验：`MAGeCK` 负二项方差与 `RRA` 排序聚合

> **核心定位**：**`MAGeCK`（Li et al., *Genome Biol* 2014）** 解决了高通量文库筛选极易遇见的“强阳性富集拖垮总计数归一”与“单条奇葩脱靶 `sgRNA` 拉偏基因排名”的双重数学陷阱。

## 核心三段式统计原理

1. **中位数比例法与负对照校准（Median Normalization）**：严禁在药物阳性筛选直接拿总读段和（`Total RPM`）强除——若极少数几条超级耐药克隆大幅增加抢占 70% 总数，普通基因全会被假象压低；中位数因子或以 `NTC` 阴性集估算稳健规模，完全抗拒异常巨峰。
2. **负二项均值–方差平滑拟合（Mean-Variance NB Model）**：借鉴 `DESeq` 跨全库数十万位点拟合方差–均值回归斜率平滑离散度估计，挽救只有 `2–3` 次生物学重复时的统计功效。
3. **截断排序一致性 $\alpha$-`RRA`（Robust Rank Aggregation）**：仅收集排名落入全局显著分位阈值 $\alpha$（默认 `sgRNA p ≤ 0.25`）以内的投票算 $\rho$ 偏移分并置换求 `FDR`。哪怕某个靶基因有 `1` 条异常脱离的假阳性达到 100 倍大幅上升、其余 `3` 条一动不动，它也绝无法抢过“4 条一致稳健下降”的真正靶点。

## 关联条目

* **主讲长文**：[02｜富集枯竭检验：MAGeCK RRA / MLE 与 BAGEL2](../../20-CRISPR功能筛选与PerturbSeq/02-富集枯竭检验MAGeCK_RRA_MLE与BAGEL2.md)
* **对称词卡**：[多条件建模MAGeCK_MLE广义线性与Beta分数](多条件建模MAGeCK_MLE广义线性与Beta分数.md) ｜ [必备基因分类BAGEL2贝叶斯因子与正负对照QC](必备基因分类BAGEL2贝叶斯因子与正负对照QC.md)
