---
title: "GWAS 结果 Harmonization 与 Meta 分析"
category: "GWAS与Post-GWAS"
aliases: ["Harmonization", "Meta-analysis", "METAL", "palindromic SNP", "effect allele"]
updated: "2026-12-14"
summary: "合并跨队列 GWAS 汇总统计必须先统一基因组组装、Indel 归一化与效应等位方向（翻转 BETA 时同步反转 EAF），并警惕频率近 0.5 的 A/T 和 C/G 回文位点链歧义。"
---

# GWAS 结果 Harmonization 与 Meta 分析

## 一句话定义

**汇总结果统一（Harmonization）**是指在把多组独立 GWAS 结果表送入逆方差加权 **Meta 分析**（如 `METAL`）或下游 `SuSiE/coloc/LDSC` 之前，严格把所有研究的参考基因组坐标、变异格式、**效应等位（EA）朝向**、效应尺度与单位对齐到完全一致的标准参考体系。

## 四大对齐换算规则与软件表头映射

* **翻转方向三联动**：双等位位点从 `EA=A, OA=G` 统一为 `EA=G, OA=A` 时，必须同步执行 **$\beta \to -\beta$（$\mathrm{OR} \to 1/\mathrm{OR}$）+ $\mathrm{EAF} \to 1 - \mathrm{EAF}$**（$\mathrm{SE}$ 与双侧 $P$ 不变）。
* **主流输出效应列核对**：`PLINK 2`（`A1` 为效应列、`OMITTED`、`--glm log10` 下输出 **`NEG_LOG10_P`**）、`GEMMA`（`allele1/allele0`）、`GCTA MLMA`（`A1/A2`）、`REGENIE`（`ALLELE1/ALLELE0` 且自带 `LOG10P` 柱）。

## 高频误区与坑点

1. **回文 SNP（Palindromic SNPs：`A/T`、`C/G`）链方向撞车**：正链 `EA=A, OA=T` 与互补负链 `EA=T, OA=A` 的字母完全一样；当队列缺少正负链标注且 **`EAF` 落在 `0.42–0.58` 附近**时，单靠字符和频率绝对无法安全分辨方向，严谨整合理当剔除！
2. **不同表型预处理尺度直接喂给固定效应 Meta**：一个队列做原始 cm 回归、另一个做了 RINT 秩正态转换，两者的 $\beta$ 和 $\mathrm{SE}$ 单位完全不同，逆方差加权会产生虚假极大异质性 $I^2$。
3. **无视队列间样本重叠直接跑 `METAL SCHEME STDERR`**：固定效应逆方差和 `ANALYZE HETEROGENEITY` 并不会校正重叠误差协方差（`OVERLAP ON` 只用于 `SCHEME SAMPLESIZE`）；重叠严重时须去重或使用协方差加权的广义最小二乘 Meta。

## 延伸阅读

* 规范对齐清单与 `METAL` 执行模板：[03. 二分类性状不平衡校正、稀有变异集合与 Meta 分析 · 第 3、4 节](../../03-GWAS与Post-GWAS/03-二分类性状稀有变异与跨队列Meta分析.md)
* 关联词条：[SuSiE 模型与 LD 匹配诊断](SuSiE模型与LD匹配诊断.md) · [VCF 标准化与 bcftools 表达式](../变异与比对/VCF标准化与bcftools表达式.md)
