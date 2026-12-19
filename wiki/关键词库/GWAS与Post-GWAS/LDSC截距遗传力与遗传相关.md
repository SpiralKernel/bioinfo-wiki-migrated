---
title: "LDSC 截距遗传力与遗传相关"
category: "GWAS与Post-GWAS"
aliases: ["LDSC", "LD Score Regression", "Intercept", "SNP heritability", "genetic correlation"]
updated: "2026-12-14"
summary: "LDSC 利用 χ² 对 LD Score 回归斜率估计常见 SNP 遗传力、利用截距度量非多基因混杂膨胀，并可无偏穿透样本重叠直接估算两性状间的遗传相关 rg。"
---

# `LDSC` 截距遗传力与遗传相关

## 一句话定义

**连锁不平衡得分回归（LDSC）**通过将单标记 GWAS 统计量对每个 SNP 的周边 $r^2$ 总和（LD Score $\ell_j$）进行加权线性回归 $\mathrm{E}[\chi^2_j] \approx 1 + Na + \frac{Nh^2}{M}\ell_j$：其中**斜率**正比于常见变异捕获的 SNP 遗传力 $h^2_{\text{SNP}}$，**截距**分离出与 LD 无关的群体混杂膨胀；双性状回归斜率则估算消除样本重叠后的**遗传相关 $r_g$**。

## 核心解读指标与适用条件边界

* **一句话区分 $\lambda_{GC}$ vs `LDSC Intercept`**：若 `50 万人` 多基因性状算出 $\lambda_{GC}=1.35$、全基因组平均卡方 $\overline{\chi^2}=1.40$，而 `LDSC Intercept = 1.02`（衰减比 `(1.02-1)/(1.40-1) = 0.05` 极低；注意衰减比必须用 $\overline{\chi^2}$ 而非中位数 $\lambda_{GC}$），代表整体偏移主要归功于真实多基因微效；反之若 `Intercept = 1.25`，说明存在未校净的混杂结构（若分层恰与 LD 相关，斜率与截距均会偏倚）！
* **遗传相关 $r_g$ 不等于观察表型相关 $r_P$**：在加性遗传+残差环境独立分解假设下，$r_P = \sqrt{h_1^2 h_2^2}\,r_g + \sqrt{(1-h_1^2)(1-h_2^2)}\,r_e$ 掺杂了环境协方差 $r_e$，两种相关完全可能差异很大甚至正负相反；且在 LDSC 模型与匹配 LD 面板下样本重叠偏差主要被吸收到双性状回归**截距**中，免于直接污染 $r_g$。

## 高频误区与坑点

1. **在极小样本（$N < 5,000$）或极高近交群里硬跑 `LDSC`，或拿 `CHR:POS:REF:ALT` 直接喂给 `munge_sumstats --merge-alleles w_hm3.snplist`**：LDSC 依赖大样本与匹配 LD 面板（`eur_w_ld_chr` 仅作人类 EUR 示例，`w_hm3.snplist` 按 `rsID` 与 `A1/A2` 对齐）；小样本动物/作物群体应优先用个体级基因型跑 `GCTA --reml` / `--reml-bivar`。
2. **忽视二分类性状在 `LDSC` 中的观察尺度与责任尺度（Liability scale）转换**：评估患病性状遗传力时须提供人群真实流行率 `--pop-prev` 与样本病例比 `--samp-prev` 转换至潜在责任尺度，否则高低抽样比例不可直接横比。

## 延伸阅读

* 理论拆解与 `munge_sumstats.py` / `ldsc.py` 完整命令：[06. 候选靶基因映射、基因集富集、LDSC 与多基因风险评分 · 第 3、5 节](../../03-GWAS与Post-GWAS/06-候选靶基因映射通路富集LDSC与多基因风险评分.md)
* 关联词条：[群体混杂与膨胀因子 λGC](群体混杂与膨胀因子lambdaGC.md) · [线性混合模型 LMM 与 REML](线性混合模型LMM与REML.md)
