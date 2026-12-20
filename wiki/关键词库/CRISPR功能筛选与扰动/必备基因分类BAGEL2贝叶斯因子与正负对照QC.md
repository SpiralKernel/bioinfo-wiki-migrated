---
title: "必备基因分类：BAGEL2 贝叶斯因子与正负对照 QC"
tags: [BAGEL2, BayesFactor, CEG2, PR-AUC]
topic: "20-CRISPR功能筛选与PerturbSeq"
updated: "2026-12-20"
---

# 必备基因分类：`BAGEL2` 贝叶斯因子与正负对照 `QC`

> **核心定位**：**`BAGEL2`（Kim & Hart, *Genome Med* 2021）** 专攻适应度致死（Drop-out）筛选，巧妙借助人体先验已知的必备与非必备黄金标尺量化单基因致死贝叶斯因子（`BF`）并把它们当作检测实验自身成败的第一道质检关！

## 原理与质量判定门槛

1. **有监督先验核密度模型**：`BAGEL2` 拿一套经过数百株人类细胞千锤百炼确立的 **`684` 个核心必备基因（`CEG2`，如蛋白酶体/核糖体）** 与 **`927` 个静默非必备基因（`NEG1`）** 训练本次特定筛选中的 fold-change 核密度分布，为每个其余基因算出属于必备与否的 **`Bayes Factor (BF)`**（通常 `BF > 5–10` 判定显性细胞必死）。
2. **多目标脱靶降噪惩罚**：`BAGEL2` 引进 `multi-target` 惩罚机制压低带有潜在多对齐脱靶倾向的 `sgRNA` 权重，进一步遏制单向导乌龙。
3. **湿实验成败“急救体检指标”**：拿到测序结果第一件事便是检验 **`CEG2 vs NEG1`** 的 `ROC-AUC / PR-AUC`！合格哺乳动物细胞致死筛选必须达到 **`ROC-AUC ≥ 0.90`**；若跌至 `< 0.75`，直接断定 Cas9 表达极低、污染或培养传代不足，立即停止深挖数据重检实验。

## 关联条目

* **主讲长文**：[02｜富集枯竭检验：MAGeCK RRA / MLE 与 BAGEL2](../../20-CRISPR功能筛选与PerturbSeq/02-富集枯竭检验MAGeCK_RRA_MLE与BAGEL2.md)
* **对称词卡**：[筛选统计检验MAGeCK负二项方差与RRA排序聚合](筛选统计检验MAGeCK负二项方差与RRA排序聚合.md) ｜ [多条件建模MAGeCK_MLE广义线性与Beta分数](多条件建模MAGeCK_MLE广义线性与Beta分数.md)
