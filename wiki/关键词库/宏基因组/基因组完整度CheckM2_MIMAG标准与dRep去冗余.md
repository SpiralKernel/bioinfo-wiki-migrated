---
title: "基因组完整度 CheckM2_MIMAG 标准与 dRep 去冗余"
category: "宏基因组"
aliases: ["CheckM2", "MIMAG", "completeness", "contamination", "dRep", "GTDB-Tk", "95% ANI"]
updated: "2026-12-17"
summary: "CheckM2 用通用全特征机器学习摆脱了老 CheckM 错定谱系盲区；MIMAG 高质量需 >90% 完整、<5% 污染并含 23S/16S/5S rRNA 与 >=18 tRNA；dRep 按 90% Mash -> 95% ANI 选出种代表株。"
---

# 基因组完整度 `CheckM2_MIMAG` 标准与 `dRep` 去冗余

## 一句话定义

**`CheckM2`** 用机器学习全基因组特征预测任何新分支分箱的完整度与污染度；**`MIMAG`** 制定发表级 `MAG` 标准（注意高质量须含全套 `rRNA` 与覆盖 **`≥18` 种氨基酸** 的 tRNA），而 **`dRep`** 则按 `Mash` + `FastANI` 去冗余挑选代表基因组。

## `MIMAG` 门槛与 `dRep` 去冗余要点

| 质量层级 / 工具 | 硬核指标门槛 | 工程陷阱与操作指南 |
|---|---|---|
| **高质量 `MAG` (`MIMAG`)** | 完整 `> 90%`，污染 `< 5%`，且检出 **`23S, 16S, 5S rRNA`** 与 **覆盖 `≥ 18` 种氨基酸的 tRNA** | 短读长常丢 `16S` 致缺少全套 rRNA，汇报宜标明 *Near-complete* |
| **中质量 `MAG` (`MIMAG`)** | 完整 **`≥ 50%`**，污染 **`< 10%`** | 污染 `≥ 10%`（如演示 `92−5×12=32.0` vs 干净 `94−5×3.2=78.0`）未达中质量数值门；但单凭污染值无法独断两株混拼，须 `GUNC/Anvi'o` 排查 |
| **`dRep` + `GTDB-Tk`** | `-pa 0.90`（Mash 粗聚）$\to$ `-sa 0.95 --S_algorithm fastANI` | 务必从 `CheckM2 quality_report.tsv` 生成 **`--genomeInfo`** 传给 `dRep`（内部择优分还包含 N50 等），再按版本对应 `GTDB-Tk` 定名 |

## 延伸阅读

* 质量标准与 `--genomeInfo` 衔接代码：[03. 宏基因组组装、分箱 MAGs 与 CheckM2 质量评估 · 第 3、4 节](../../09-宏基因组与微生物组全流程/03-宏基因组组装分箱MAGs与CheckM2质量评估.md)
* 关联词条：[宏基因组共组装 MEGAHIT 与 DeBruijn 图菌株冒泡](宏基因组共组装MEGAHIT与DeBruijn图菌株冒泡.md) · [分箱原理 TNF 与跨样本共丰度 SemiBin2](分箱原理TNF与跨样本共丰度SemiBin2.md) · [菌株追踪 StrainPhlAn4 与 inStrain 的 popANI 区别](菌株追踪StrainPhlAn4与inStrain的popANI区别.md)
* 跨章延伸：[05. 菌株级解析 StrainPhlAn 与宏基因组纵向因果设计](../../09-宏基因组与微生物组全流程/05-菌株级解析StrainPhlAn与宏基因组纵向因果设计.md)
