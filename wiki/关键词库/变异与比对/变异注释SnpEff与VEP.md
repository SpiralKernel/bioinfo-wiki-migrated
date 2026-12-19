---
title: "变异注释 SnpEff 与 VEP"
category: "变异与比对"
aliases: ["SnpEff", "VEP", "ANN", "CSQ", "HIGH", "MODERATE", "MODIFIER", "MANE Select", "Canonical"]
updated: "2026-12-04"
summary: "SnpEff（ANN）与 VEP（CSQ）将 DNA 变异映射为“等位 × 转录本 × 后果”关系；切忌直接整行 grep HIGH，且 MODIFIER 不等于无功能。"
---

# 变异注释 SnpEff 与 VEP

## 一句话定义

**`SnpEff`**（输出 `INFO/ANN` 字段）与 **`Ensembl VEP`**（输出 `INFO/CSQ` 字段）是将标准化后的基因组变异映射到基因模型、剪接位点与编码序列上的两大核心注释工具。它们输出的最小语义单位是**“一个 ALT × 一条转录本 → 后果与影响等级”**，而绝不是“一行 VCF 一个结论”。

## 工具定位与常见影响等级解读

| 工具 / 等级 | 定位与典型包含内容 | 实战边界与注意点 |
|---|---|---|
| **`SnpEff`** | 基于 FASTA + GFF3/GTF 自建库极其方便（`build -gff3`），**非模式物种主力** | 建库时务必检查 CDS/蛋白校验日志，严禁跳过序列报错强行出库 |
| **`Ensembl VEP`** | 人类与模式动物离线缓存、插件（如 SpliceAI/CADD）生态最完善 | 物种、组装版本、Release 与缓存必须严格一致；可用 `bcftools +split-vep` 拆分 |
| **`HIGH / MODERATE / LOW / MODIFIER`** | 规则化结构归类：`stop_gained`/`frameshift` (`HIGH`)、错义 (`MODERATE`)、同义 (`LOW`)、非编码/上下游 (`MODIFIER`) | **非编码调控强效应变异也标为 `MODIFIER`**；影响等级不是效应量或致病概率 |

## 高频误区与坑点

1. **一行多 ALT 时直接 `grep "HIGH"` 筛选造成错标**：当 `REF=C, ALT=T,A` 时，若 `T` 在 `tx1` 造成 `stop_gained (HIGH)` 而 `A` 仅造成 `missense (MODERATE)`，整行都带有 `HIGH` 字样。必须先拆开 `ANN/CSQ` 子字段按 `Allele` 精确对应具体 `ALT`。
2. **把“最严重转录本后果”直接当成主要生物产物**：某变异在几乎不表达的微弱剪接体上显示 `HIGH`，而在优势主转录本（如 `MANE Select`）上处于内含子——汇报候选时必须注明代表转录本选取规则。
3. **忽略同一条染色体上相邻变异的组合效应**：如编码区 `TCT` 上连续两位各自单看是错义，顺式合并为 `AGT` 却依然编码丝氨酸（同义）。
4. **把 `HIGH` 当成最终因果定论，跳过 IGV 复核**：比对假阳性、软剪切噪音或剪接边界注释瑕疵都会产出看似吓人的 `HIGH` 标签，核心候选务必回 BAM 在 IGV 里肉眼复核。

## 延伸阅读

* 4 条关系拆解与完整命令模板：[07. 变异后处理、基准评估与功能注释实战 · 第 4.3、4.4 节](../../01-测序技术与基因组变异/07-变异后处理基准评估与功能注释.md)
* 关联词条：[基因组坐标与 GFF3/GTF](../格式与质控/基因组坐标与GFF3_GTF.md) · [VCF 标准化与 bcftools 表达式](VCF标准化与bcftools表达式.md)
