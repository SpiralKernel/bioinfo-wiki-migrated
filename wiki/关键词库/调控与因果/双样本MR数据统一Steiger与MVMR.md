---
title: "双样本 MR 数据统一 Steiger 与 MVMR"
category: "调控与因果"
aliases: ["Harmonisation", "palindromic SNP", "Steiger filtering", "sample overlap", "MVMR", "Winners curse"]
updated: "2026-12-17"
summary: "双样本 MR 必在 harmonise_data 中剔除接近 MAF 0.5 的模糊回文 A/T、C/G 位点，执行 Steiger 方向过滤防反向因果，警惕样本重叠放大弱工具与 Winner's curse，共线多暴露须上 MVMR。"
---

# 双样本 `MR` 数据统一 `Steiger` 与 `MVMR`

## 一句话定义

**双样本 `MR` 数据工程规范**涵盖跨越两个不同 GWAS 队列时的等位链方向统一（Harmonisation）、通过解释方差对比识别反向因果的 **`Steiger` 检验**、样本重叠纠偏，以及拆分共线多暴露独立直接效应的 **`MVMR`**。

## 四道最致命流水线陷阱

1. **模糊回文位点翻转（`A/T`、`C/G`）**：当两个队列独立报告链方向且 `EAF` 位于 **`(0.42, 0.58)`** 模糊区间（或缺失 EAF）时无法可靠辨别正反链（若同一报道等位搞反会伴随 `EAF 0.48 ↔ 0.52` 及效应倒号）；务必在 `harmonise_data(..., action = 2)` 中自动剔除模糊回文（`mr_keep = FALSE`；`action = 3` 则排除全部回文）。
2. **`Steiger` 方向性检验与二元尺度**：`steiger_filtering()` 按位点对比 $R^2_{\text{exp}} > R^2_{\text{out}}$；对二元病例–对照结局须传 **`ncase / ncontrol / EAF / log(OR)` 单位与患病率** 以算 **liability 尺度** $R^2$（切勿用 `samplesize_col = N` 近似连续性状！），并应**先在完整 harmonised 集跑总体 `directionality_test()`** 再做过滤敏感性对照（注意 Steiger 无法单凭一家之言“宣布完全排除反向因果”！）。
3. **重叠样本与 Winner's Curse**：同一大型队列（如双表型均出自 `UKB`）混充“双样本 MR”会令弱工具偏倚倒向混杂相关；建议控制重叠或改用 `MRlap / CAUSE` 及独立验证队列。
4. **共线多暴露（如 `LDL / HDL / TG`）混杂**：先构建完整 SNP×暴露效应矩阵跑多变量 **`MVMR`**，再另行诊断各暴露条件 $F$-统计量（参考 `F_cond > 10`，注 `mv_multiple()` 本身不自动完成条件 F 检验！）！

## 延伸阅读

* `TwoSampleMR` 全流程 R 骨架：[06. 孟德尔随机化 MR 三大假设与多效性敏感性分析 · 第 3、4 节](../../07-转录调控网络剪接与因果推断/06-孟德尔随机化MR三大假设与多效性敏感性分析.md)
* 关联词条：[Wald 比值 IVW 与 Egger 多效性检验](Wald比值IVW与Egger多效性检验.md) · [GWAS 结果 Harmonization 与 Meta 分析](../GWAS与Post-GWAS/GWAS结果Harmonization与Meta分析.md)
