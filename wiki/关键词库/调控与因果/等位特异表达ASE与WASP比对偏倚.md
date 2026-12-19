---
title: "等位特异表达 ASE 与 WASP 比对偏倚"
category: "调控与因果"
aliases: ["ASE", "allele-specific expression", "WASP", "reference mapping bias", "beta-binomial", "ASEReadCounter"]
updated: "2026-12-17"
summary: "普通短读段天然偏向匹配参考等位基因造成假 ASE；须经 STAR --waspOutputMode 等位翻转重比对过滤（保留 vW:i:1）；统计检验必用 Beta-二项取代普通二项以免过离散引发大量假阳性。"
---

# 等位特异表达 `ASE` 与 `WASP` 比对偏倚

## 一句话定义

**等位特异表达（`ASE`）**测量杂合个体携带不同遗传等位基因两条同源染色体拷贝的表达失衡（$C_{\text{ref}} / (C_{\text{ref}} + C_{\text{alt}}) \ne 0.5$），是证明**顺式调控（Cis-regulatory）遗传效应**最直接的个体内置对照证据。

## 两大假阳性陷阱与数学算例

1. **参考比对偏好（Reference Bias）与 `WASP` 解法**：携带 `Alt` 变异的读段天生扣分或更易错比对；通过 `STAR --waspOutputMode SAMtag` 把跨越杂合 SNV 的读段按等位组合重比对，仅保留唯一且落回完全匹配外显子对齐块的读段（`vW:i:1`），上游须做好 PCR 重复标记并按 `ASEReadCounter` 重叠规则计数。
2. **过离散增大零假设方差（二项基准 vs Beta-二项）**：
   * 设经 `WASP` 过滤后总深度 $N=100$，测得 `Ref=60, Alt=40`（比例 `0.60`）：
   * **二项模型**（$\mathrm{SE}=0.05$）：无校正正态近似 $Z = 2.00$（$P = 0.0455$），精确双侧二项 $P = \mathbf{0.0569}$；
   * **Beta-二项教学模型**（设 $\rho = 0.05$，方差膨胀 $5.95\times$）：真实 $\mathrm{SE} = 0.1220 \implies$ **$Z = 0.8199$**（正态近似 $P = 0.4123$、精确双侧尾概率 $P = \mathbf{0.4502}$），过离散显著拉宽了零分布！

## 延伸阅读

* `STAR WASP + ASEReadCounter` 工作流：[02. 可变剪接定量 rMATS 与等位特异表达 ASE · 第 3、4 节](../../07-转录调控网络剪接与因果推断/02-可变剪接定量rMATS与等位特异表达ASE.md)
* 关联词条：[分子 QTL 与组织细胞混杂](../GWAS与Post-GWAS/分子QTL与组织细胞混杂.md) · [FLAG 位运算与 CIGAR 和索引压缩](../生信工程与数据库/FLAG位运算与CIGAR和索引压缩.md)
