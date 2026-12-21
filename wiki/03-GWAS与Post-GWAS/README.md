---
title: "03. GWAS 与 Post-GWAS · 专题导航"
topic: "03-GWAS与Post-GWAS"
updated: "2026-12-21"
---

# 专题三：GWAS 与 Post-GWAS

本专题沿着“**关联模型基础与表型预处理 → 混合模型 LOCO 与多位点架构 → 二分类不平衡/稀有变异/Meta → 条件分解与贝叶斯精细定位 → 分子 QTL 共定位与 SMR/TWAS → 靶基因映射与全局架构 → 分层遗传力 S-LDSC 与跨祖源 PRS**”的完整科研证据链，共分为 **7 篇核心长文**，并配套 18 张精炼关键词卡片与 18 张出版级 SVG 配图。

> **核心研究边界**：群体遗传（专题二）重在重建种群演化与选择历史；**GWAS 与 Post-GWAS**（专题三）重在统计识别“等位变异如何关联并可能调控复杂表型”；基因组选择（专题五）则重在跨全基因组的预测准确度。上游过滤规范与下游验证单位完全不同：切忌把 GWAS 显著代表位点（Lead SNP）直接当成因果突变，更切忌拿“显著峰数最多”评选最优模型！

---

## 长文阅读主线（7 篇）

| 序号 | 篇目 | 核心解决的问题 | 状态 |
|---:|---|---|---|
| 01 | [GWAS 基石：剂量编码、表型 RINT 预处理与混杂控制](01-GWAS基石表型预处理与混杂控制.md) | 剂量与加性/非加性假设、`D-INT/I-INT` 尺度不可逆陷阱、遗漏变量斜率偏移、低频 SE 膨胀、$\lambda_{GC}$ 与 `simpleM` | **已完成（3 张配图）** |
| 02 | [混合模型、LOCO 近端污染与多位点 GWAS 架构](02-混合模型LOCO与多位点GWAS架构.md) | `LMM` 随机协方差与 REML、`近端污染`特征值推演与 `LOCO`、多位点 `FarmCPU / BLINK` 与 `REGENIE` 实战 | **已完成（3 张配图）** |
| 03 | [二分类性状不平衡校正、稀有变异集合与 Meta 分析](03-二分类性状稀有变异与跨队列Meta分析.md) | `OR` 非可折叠性与 $N_{\text{eff}}$、`Firth` 与 `SPA`、基因集合 `Burden / SKAT / SKAT-O`、等位统一与回文位点陷阱 | **已完成（3 张配图）** |
| 04 | [条件独立分解与贝叶斯精细定位（COJO 与 SuSiE）](04-条件独立分解与贝叶斯精细定位SuSiE.md) | `locus/signal/lead` 分层、`COJO` 边际到联合逆矩阵、Wakefield `ABF`、95% 可信集合与 `SuSiE-RSS` LD 失配排雷 | **已完成（3 张配图）** |
| 05 | [分子 QTL、贝叶斯共定位（coloc）与 SMR / TWAS 整合](05-分子QTL共定位SMR与TWAS机制整合.md) | `eQTL/sQTL` 尺度与 Bulk 细胞组成混杂、`coloc` $H_0\text{–}H_4$ 与 `coloc.susie`、垂直介导 vs 水平多效、`SMR/HEIDI/TWAS` | **已完成（3 张配图）** |
| 06 | [候选靶基因映射、基因集富集、LDSC 与多基因风险评分](06-候选靶基因映射通路富集LDSC与多基因风险评分.md) | `0-based/1-based` 坐标与基因体/TSS 距离、`MAGMA`、`LDSC` 截距拆解 $h^2/r_g$、`PRS` 泄漏与跨祖源衰减 | **已完成（3 张配图）** |
| 07 | [分层遗传力（S-LDSC）与跨祖源多基因风险评分（PRS）](07-分层遗传力SLDSC与跨祖源多基因风险评分PRS.md) | `S-LDSC` 细胞类型条件 $\tau^*$ vs 边际富集、`LDpred2 / PRS-CSx` 跨祖源联合收缩、临床校准斜率与连续 PC 去偏移 | **已完成（独立长文）** |

---

## 本专题配套关键词库

* **建模架构、不平衡与聚合（第 01–03 篇）**：
  * [遗传剂量与 RINT 表型转换](../关键词库/GWAS与Post-GWAS/遗传剂量与RINT表型转换.md) · [群体混杂与膨胀因子 λGC](../关键词库/GWAS与Post-GWAS/群体混杂与膨胀因子lambdaGC.md) · [有效检验数 simpleM 与多重校正](../关键词库/GWAS与Post-GWAS/有效检验数simpleM与多重校正.md)
  * [线性混合模型 LMM 与 REML](../关键词库/GWAS与Post-GWAS/线性混合模型LMM与REML.md) · [LOCO 与近端污染](../关键词库/GWAS与Post-GWAS/LOCO与近端污染.md) · [FarmCPU 与 BLINK 多位点模型](../关键词库/GWAS与Post-GWAS/FarmCPU与BLINK多位点模型.md)
  * [二分类 OR 与 Firth 和 SPA 校正](../关键词库/GWAS与Post-GWAS/二分类OR与Firth和SPA校正.md) · [罕见变异 Burden 与 SKAT 检验](../关键词库/GWAS与Post-GWAS/罕见变异Burden与SKAT检验.md) · [GWAS 结果 Harmonization 与 Meta 分析](../关键词库/GWAS与Post-GWAS/GWAS结果Harmonization与Meta分析.md)
* **精细定位、分子共定位与全局架构（第 04–06 篇）**：
  * [条件分析 COJO 与边际联合效应](../关键词库/GWAS与Post-GWAS/条件分析COJO与边际联合效应.md) · [精细定位 PIP 与可信集合 CS](../关键词库/GWAS与Post-GWAS/精细定位PIP与可信集合CS.md) · [SuSiE 模型与 LD 匹配诊断](../关键词库/GWAS与Post-GWAS/SuSiE模型与LD匹配诊断.md)
  * [分子 QTL 与组织细胞混杂](../关键词库/GWAS与Post-GWAS/分子QTL与组织细胞混杂.md) · [共定位 coloc H0 至 H4 与多信号模型](../关键词库/GWAS与Post-GWAS/共定位coloc_H0至H4与多信号模型.md) · [SMR、HEIDI 与 TWAS 统计边界](../关键词库/GWAS与Post-GWAS/SMR_HEIDI与TWAS统计边界.md)
  * [靶基因映射与坐标区间重叠](../关键词库/GWAS与Post-GWAS/靶基因映射与坐标区间重叠.md) · [LDSC 截距遗传力与遗传相关](../关键词库/GWAS与Post-GWAS/LDSC截距遗传力与遗传相关.md) · [多基因风险评分 PRS 与跨祖源衰减](../关键词库/GWAS与Post-GWAS/多基因风险评分PRS与跨祖源衰减.md)
* **前置跨专题衔接**：
  * [LD 剪枝与 Clumping](../关键词库/群体遗传与选择/LD剪枝与Clumping.md) · [主成分分析 PCA 与参考投影](../关键词库/群体遗传与选择/主成分分析PCA与参考投影.md) · [亲缘关系 IBS、IBD 与 GRM](../关键词库/群体遗传与选择/亲缘关系IBS_IBD与GRM.md)

---

返回[知识库总览](../README.md) ｜ 返回[专题二导航](../02-群体遗传与选择信号/README.md) ｜ 进入[关键词库总目录](../关键词库/README.md)
