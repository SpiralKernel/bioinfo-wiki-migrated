---
title: "分箱原理 TNF 与跨样本共丰度 SemiBin2"
category: "宏基因组"
aliases: ["metagenomic binning", "TNF", "differential coverage", "MetaBAT2", "SemiBin2", "DAS Tool"]
updated: "2026-12-17"
summary: "宏基因组无参分箱依赖 4-mer 碱基组成指纹 (TNF) 与跨样本回帖覆盖度共变动矩阵把同源 Contigs 聚回单物种箱；结合 MetaBAT2 与自监督 SemiBin2 再用 DAS Tool 融合明显优于单工具。"
---

# 分箱原理 `TNF` 与跨样本共丰度 `SemiBin2`

## 一句话定义

**宏基因组分箱（Binning）** 联合每条组装 `Contig` 的**序列内在四核苷酸频率（`TNF`）**与**跨多样本共变动覆盖深度（Differential Coverage）**，将散落的碎片重新归拢成独立物种基因组箱（`MAG`）。

## 双特征原理与协同精修路线

1. **`TNF`（Tetranucleotide Frequency）**：细菌全基因组呈相对稳定的 `4-mer`（折合 `136` 个正向/反向互补去重特征）使用签名——来自同条染色体的切片天然聚集（例外：外源转入质粒常偏离宿主 `TNF`，极易漏箱）。
2. **跨样本差异覆盖度（`jgi_summarize_bam_contig_depths`）**：就算两种菌 `GC%` 与 `TNF` 相仿，同属单拷贝核心染色体的 Contigs 在跨多样本间通常呈现出**共丰度协同起伏（Co-abundance）**，而非必须严格等比例。
3. **集成防偏：`MetaBAT2 + SemiBin2 → DAS Tool`**：`SemiBin2 single_easy_bin` 采用**自监督对比学习**且默认输出 `.fa.gz`，必须追加 **`--compression none`** 才可直接配合 `Fasta_to_Contig2Bin.sh -e fa` 送给 `DAS Tool` 按单拷贝基因精修！

## 延伸阅读

* 二维特征聚箱与联合命令：[03. 宏基因组组装、分箱 MAGs 与 CheckM2 质量评估 · 第 2、4 节](../../09-宏基因组与微生物组全流程/03-宏基因组组装分箱MAGs与CheckM2质量评估.md)
* 关联词条：[宏基因组共组装 MEGAHIT 与 DeBruijn 图菌株冒泡](宏基因组共组装MEGAHIT与DeBruijn图菌株冒泡.md) · [基因组完整度 CheckM2_MIMAG 标准与 dRep 去冗余](基因组完整度CheckM2_MIMAG标准与dRep去冗余.md)
