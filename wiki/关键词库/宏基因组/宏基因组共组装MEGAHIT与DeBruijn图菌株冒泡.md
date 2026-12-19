---
title: "宏基因组共组装 MEGAHIT 与 DeBruijn 图菌株冒泡"
category: "宏基因组"
aliases: ["MEGAHIT", "metaSPAdes", "co-assembly", "strain bubble", "metaFlye", "metaMDBG"]
updated: "2026-12-17"
summary: "单样本组装可隔离个体间同种多菌株碰撞；多样本共组装虽能攒够低丰度菌覆盖深度，却极易在近缘菌株变体分叉处触发 De Bruijn 图气泡坍缩导致长 Contig 碎裂。"
---

# 宏基因组共组装 `MEGAHIT` 与 DeBruijn 图菌株冒泡

## 一句话定义

**宏基因组从头组装（`MEGAHIT / spades.py --meta`）** 在覆盖度跨越数个数量级且充满同源近缘株的短读段中通过 De Bruijn 图重建 `Contigs`；**菌株冒泡（Strain Bubble）** 则是多菌株共存时分岔位点引起图结构切断或碎裂的常见瓶颈。

## 组装策略抉择矩阵

| 组装方式 | 代表工具 | 优势与核心前提 |
|---|---|---|
| **单样本组装** | `MEGAHIT` / `spades.py --meta` | 隔离不同受试者异株微差异（注意 `metaSPAdes` 仅限单套双端短读文库）；稀少物种仅 `3×` 时易断片 |
| **同组/共组装** | 同质少数样本合并喂入 `MEGAHIT` | 汇集深度跨过低谷；当 `98%` 近缘多株共现产生气泡分岔时，常导致 `100 kb` 主干被截断碎裂或误拼成 `2 kb` 碎片 |
| **三代长读长组装** | `metaMDBG asm` / `flye --meta` | 长读段更有机会跨越重复区与 `rRNA` 操纵子生成环状 `MAG`（视工具/版本检查 ONT 支持，并仍须核查闭合完整度与误拼） |

## 延伸阅读

* 组装选型与流程命令：[03. 宏基因组组装、分箱 MAGs 与 CheckM2 质量评估 · 第 1、4 节](../../09-宏基因组与微生物组全流程/03-宏基因组组装分箱MAGs与CheckM2质量评估.md)
* 关联词条：[分箱原理 TNF 与跨样本共丰度 SemiBin2](分箱原理TNF与跨样本共丰度SemiBin2.md) · [基因组完整度 CheckM2_MIMAG 标准与 dRep 去冗余](基因组完整度CheckM2_MIMAG标准与dRep去冗余.md) · [非冗余基因目录 TPM 定量与 RNA_DNA 活性比](非冗余基因目录TPM定量与RNA_DNA活性比.md)
* 跨章延伸：[04. 功能谱定量 HUMAnN3、基因目录与耐药毒力挖掘](../../09-宏基因组与微生物组全流程/04-功能谱定量HUMAnN3基因目录与耐药毒力挖掘.md)
