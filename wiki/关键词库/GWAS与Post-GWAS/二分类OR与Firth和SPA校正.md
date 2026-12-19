---
title: "二分类 OR 与 Firth 和 SPA 校正"
category: "GWAS与Post-GWAS"
aliases: ["Odds Ratio", "OR", "Firth", "SPA", "saddlepoint approximation", "case-control imbalance"]
updated: "2026-12-14"
summary: "逻辑回归产出 log-odds 尺度的条件 OR（不同于风险比和概率差）；面对极端病例对照不平衡与完全分离，需靠 Firth 校正系数、靠 SPA 校准尾概率 P 值。"
---

# 二分类 `OR` 与 `Firth` 和 `SPA` 校正

## 一句话定义

**优势比（Odds Ratio, OR）**指效应等位每增加 1 份时患病优势 $p/(1-p)$ 乘上的倍数（$e^{\beta}$），属于非线性对数优势尺度而非绝对概率差或风险比（RR）。针对病例对照极度不平衡与极罕见变异引发的崩溃，**`Firth` 惩罚似然**抑制完全分离带来的 $\hat{\beta}\to\infty$ 发散，**`SPA`（鞍点近似）**则取代正态近似准确计算极度偏态得分统计量的尾部 $P$ 值。

## 核心数字边界与矫正工具分工

* **基线依赖与非可折叠性**：`OR = 2` 在 $p_0=0.1$ 时仅将概率拉高到 `0.1818`（$RR=1.82$），在 $p_0=0.5$ 时变为 `0.6667`（$RR=1.33$）；即使协变量非混杂，两层 `OR=2` 混合后边缘表 `OR` 也会自然缩至 **`1.408`**。
* **信息瓶颈公式**：100 病例 vs 100,000 对照，平衡等效样本数 $N_{\text{eff}} = \frac{4 n_1 n_0}{n_1+n_0} \approx \mathbf{399.6}$，远不如看起来的十万庞大。

| 崩溃场景 | 核心症状 | 对应统计对策 | 代表工具 |
|---|---|---|---|
| **完全/准完全分离** | 所有携带者全为病例，$\hat{\beta}$ 和 $\mathrm{SE}$ 冲向极巨值 | **Firth 惩罚似然** | `PLINK 2 --glm firth-fallback`、`REGENIE --firth --approx` |
| **病例对照极端不平衡（<1:10）** | 得分统计量极度右偏，正态分布批产大量 $P<10^{-10}$ 假峰 | **鞍点近似（SPA）** | **`SAIGE`**、`REGENIE --spa`（与 `--firth` 互替）、`fastGWA-GLMM` |

## 高频误区与坑点

1. **把 `0/1` 性状喂给普通 LMM 输出 `BETA` 后直接取 `exp(BETA)` 当作 `OR`**：连续 LMM 拟合的是观测概率线性差，不是 log-odds 尺度的逻辑回归。
2. **用 `OR` 直接加减 `SE` 画置信区间**：标准误属于 log-odds（$\beta$）尺度，必须先算 $\hat{\beta} \pm 1.96\,\mathrm{SE}$ 再取指数，区间在 OR 尺度天然非对称。
3. **只开 Firth 或 SPA 却忽略亲缘关系协方差**：Firth/SPA 不解决家系相关，处理相关家系二分类必须连同混合模型/LOCO 偏移（`SAIGE` 或 `REGENIE`）并用。

## 延伸阅读

* 公式推导、2×2 手算例与 `REGENIE` 命令行：[03. 二分类性状不平衡校正、稀有变异集合与 Meta 分析 · 第 1、4 节](../../03-GWAS与Post-GWAS/03-二分类性状稀有变异与跨队列Meta分析.md)
* 关联词条：[线性混合模型 LMM 与 REML](线性混合模型LMM与REML.md) · [罕见变异 Burden 与 SKAT 检验](罕见变异Burden与SKAT检验.md)
