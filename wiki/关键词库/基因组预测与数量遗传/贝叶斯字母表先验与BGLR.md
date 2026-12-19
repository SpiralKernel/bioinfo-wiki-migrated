---
title: "贝叶斯字母表先验与 BGLR"
category: "基因组预测与数量遗传"
aliases: ["Bayesian alphabet", "BayesA", "BayesB", "BayesCpi", "BayesR", "BGLR", "probIn"]
updated: "2026-12-16"
summary: "贝叶斯字母表模型通过重尾 t、点质量混合或四级高斯先验允许主效 QTL 逃脱强零收缩；用 BGLR 时务必分清 probIn（非零比例）与 Meuwissen π（零比例）意义完全相反。"
---

# 贝叶斯字母表先验与 `BGLR`

## 一句话定义

**贝叶斯字母表（`BayesA / BayesB / BayesCπ / BayesR`）**在全基因组标记线性回归 $\mathbf{y} = \mathbf{X}\mathbf{b} + \mathbf{Z}\mathbf{a} + \mathbf{e}$ 中打破 `GBLUP / BRR` 所有标记同正态方差假设，通过重尾先验或零点质量混合让大效应 QTL 得以保留幅度而将噪音位点压至近零。

## 先验谱系与 `probIn` vs $\pi$ 参数反转坑

| 模型 | 先验构造核心 | 最适用性状架构 | 工程易犯坑 |
|---|---|---|---|
| **`BRR`** | 共享单一正态方差 $\mathcal{N}(0,\sigma_a^2)$ | 高度多基因微效性状 | 与 `GBLUP` 数学等价，纯微效下优势有限 |
| **`BayesA`** | 各自独立方差 $\tau_j^2$ $\implies$ 重尾 Student-$t$ 边际 | 效应尺度不一且无明显海量精确零 | 对超参数自由度 $\nu$、尺度 $S$ 较敏感 |
| **`BayesB`** | $\pi\,\delta_0 + (1-\pi)\,\mathcal{N}(0, \tau_j^2)$ | **少数主效 QTL + 多数无关背景** | **`BGLR` `probIn = 1 - π`**（非零比例）；注意 CRAN 1.1.4 两侧各加 `1` 伪计数，`probIn=0.05, counts=10` 有效均值 **`0.125`**（`0.95` 则为 **`0.875`**）且预测须开 `saveEffects=TRUE` 用 `readBinMat` 取 $E[db\mid y]$ |
| **`BayesCπ` / `BayesR`** | 零点质量 + 共享正态 / 四级方差混杂 | 广谱或寡基因与多基因并存 | 高度多基因下准确度常与 `GBLUP` 打平但算力消耗高数十倍 |

* **共轭缩放直觉**（$y=2, \tau^2=1$）：误差 $\sigma^2=1 \implies \mathrm{E}[a\mid y] = \mathbf{1.00}$；误差增至 $\sigma^2=4 \implies \mathbf{0.40}$。

## 高频误区与坑点

1. **迷信“贝叶斯字母表全宇宙全面碾压 `GBLUP`”**：在日增重、产奶量、株高等极端多基因性状上，`BayesB/R` 通常只与快得多的 `GBLUP` 几乎持平；只有在存在强主效基因座时优势才会明显拉开。
2. **拿 `Bayesian LASSO` 的后验均值盼着自动挑选稀疏 0 集合**：Laplace 先验在 0 处没有正概率点质量，MCMC 算出的后验均值永远是连续微小数，不像 L1 最优化众数那样输出硬 0。

## 延伸阅读

* 公式与 `BGLR BayesB` 实操脚本：[05. 贝叶斯字母表（BayesA/B/Cπ/R）与核方法 RKHS · 第 1、4 节](../../05-基因组预测与数量遗传/05-贝叶斯字母表与核方法RKHS.md)
* 关联词条：[贝叶斯 MCMC 稀疏性与收敛诊断](贝叶斯MCMC稀疏性边界.md) · [GBLUP 与 RR-BLUP 代数等价](GBLUP与RR-BLUP代数等价.md)
