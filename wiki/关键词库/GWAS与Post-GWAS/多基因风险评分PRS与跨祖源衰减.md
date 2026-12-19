---
title: "多基因风险评分 PRS 与跨祖源衰减"
category: "GWAS与Post-GWAS"
aliases: ["PRS", "PGS", "Polygenic Risk Score", "PRS-CS", "LDpred2", "sample overlap", "portability"]
updated: "2026-12-14"
summary: "PRS 基于 GWAS 权重的收缩组合预测个体遗传倾向；连续收缩（PRS-CS/LDpred2）优于简单阈值 C+T，但严禁 Base/Target 样本重叠，且跨祖源准确性显著衰减。"
---

# 多基因风险评分 `PRS` 与跨祖源衰减

## 一句话定义

**多基因风险评分（PRS / PGS）**将独立发现队列（Base GWAS）估算出来的成千上万个 SNP 效应权重 $\hat{b}_j$ 按个体携带剂量加权求和 $\widehat{\mathrm{PRS}}_i = \sum_j \hat{b}_j G_{ij}$，用于量化目标测试人群（Target）个体的相对遗传倾向或分层风险（通常评估指标为排除协变量后的增量解释方差 $\Delta R^2$ 或 AUC）。

## 两大方法家族与两大核心风险对比

| 方法体系 | 权重如何消解高 LD 冗余 | 预测表现特点 |
|---|---|---|
| **`C+T / P+T`**（如 `PRSice-2`） | 硬 LD 聚类（Clumping）挑单一 Lead SNP + 多级 $P$ 值截断筛选 | 实现简单快速；丢弃同簇微调信号，多基因性状往往不如联合收缩 |
| **贝叶斯 LD 收缩家族**（**`PRS-CS` / `LDpred2` / `SBayesR`**） | 结合参考 LD 矩阵联合求解收缩后验（`PRS-CS` 用连续收缩，`LDpred2/SBayesR` 用混合稀疏先验） | 吸收微效信号并压低随机噪音，是现代复杂性状预测的主力方案 |

## 高频误区与坑点

1. **Base GWAS 发现样本、Tuning 调参样本与 Target 测试样本存在重叠或一级亲属（Data Leakage）**：只要存在样本或近亲混入，噪声过拟合就会直接透支评估成绩，算出虚假极高的 $\Delta R^2$ / AUC！发现集、调参集与最终独立测试集必须物理隔离（PLINK 2 `--score ... cols=+scoresums` 在保留默认 `SCORE1_AVG` 的同时追加加和列 `SCORE1_SUM`）。
2. **将单一祖源（如 EUR）算出来的 PRS 直接用于不同祖源人群而不评估衰减**：由于因果变异代理与真实位点之间的 LD 链条结构、MAF 分布及 G×E 环境跨人群截然不同，在既往基于 EUR 训向非 EUR 的经典基准实证研究（如 Martin et al., 2019）中，相对 $R^2$ 常出现 **`50%–75%`** 级别的经验衰减：这是标记代理结构与人群代表性差异导致的迁移亏损，须用同祖源面板或 **`PRS-CSx`** 多祖源联合建模。
3. **混用 GWAS 里的“显著关联 P 值”替代全基因组预测（GS/PRS）**：即使没有单点过 $5\times 10^{-8}$ 的全基因组高峰，千万个微小真实信号照样能聚沙成塔形成可观 PRS 预测力。

## 延伸阅读

* 方法对比与 `plink2 --score` 实战命令：[06. 候选靶基因映射、基因集富集、LDSC 与多基因风险评分 · 第 4、5 节](../../03-GWAS与Post-GWAS/06-候选靶基因映射通路富集LDSC与多基因风险评分.md)
* 关联词条：[LDSC 截距遗传力与遗传相关](LDSC截距遗传力与遗传相关.md) · [GWAS 结果 Harmonization 与 Meta 分析](GWAS结果Harmonization与Meta分析.md)
