---
title: "基因调控网络 GRNBoost2 与 GENIE3"
category: "调控与因果"
aliases: ["GRN", "GRNBoost2", "GENIE3", "cisTarget", "direct target", "indirect target"]
updated: "2026-12-17"
summary: "GENIE3（随机森林）与 GRNBoost2（梯度提升树）基于转录组提取 TF→靶基因非线性预测权重，但仍包含大量间接级联共表达假阳性，必须叠加 cisTarget 基序剪枝或物理结合筛选才成可靠调控边。"
---

# 基因调控网络 `GRNBoost2` 与 `GENIE3`

## 一句话定义

**`GENIE3` 与 `GRNBoost2`** 是单细胞和海量样本场景下构建有向候选**基因调控网络（`GRN`）**的主力回归引擎，通过决策树集成衡量每个候选转录因子组合对靶基因表达波动的解释贡献。

## 核心特点与必须配套的下一刀

1. **从线性相关转向非线性特征重要性**：能够捕捉转录因子之间的组合交互与非单调激活阈值；`GRNBoost2` 借助梯度提升（GBM）+ Dask 分布式调度比早期随机森林 `GENIE3` 提速数十倍，可从容吃下数万个单细胞。
2. **绝不可单独“直接发论文”**：如果 `TF1 → TF2 → Target`，`GRNBoost2` 往往给 `TF1 → Target` 也打高分！因此它的定位仅仅是“第 1 步候选树权重撒网”，**必须送进第 2 步 `cisTarget` 按顺式基序富集与前沿子集筛选候选靶标！**
3. **稀疏评测指标红线（`AUROC` / `AUPRC` / `Precision@k` / `EPR`）**：全基因组 `GRN` 真实调控边常仅占 `1%–2%`，无信息随机排序期望 `AUROC = 0.50`；极度不平衡下低 `FPR` 仍对应数万条假阳性而 `AUROC` 容易显得还不错，因此必须协同报告全集 **`AUPRC`、`Precision@k` 与 `Early Precision Ratio (EPR)`**！

## 延伸阅读

* `pySCENIC` 第一步与 `BEELINE AUPRC` 分析：[05. 基因调控网络推断 GRN 与单细胞 SCENIC 闭环 · 第 1、3、4 节](../../07-转录调控网络剪接与因果推断/05-基因调控网络推断GRN与单细胞SCENIC闭环.md)
* 关联词条：[SCENIC 调控子 Regulon 与 AUCell 活性](SCENIC调控子Regulon与AUCell活性.md) · [分类评估 ROC 与 PR 及过拟合防线](../统计与实验设计/分类评估ROC与PR及过拟合防线.md)
