---
title: "单碱基编辑筛选：CBE / ABE 编辑窗与旁观者突变解析"
tags: [BaseEditing, CBE, ABE, Bystander, 混合筛选]
topic: "20-CRISPR功能筛选与PerturbSeq"
updated: "2026-12-20"
---

# 单碱基编辑筛选：`CBE / ABE` 编辑窗与旁观者突变解析

> **核心定位**：**`CBE (C→T)`** 与 **`ABE (A→G)`** 筛选借助单链缺口酶 `nCas9 (D10A)` 彻底摆脱 `DSB` 与 `CNV` 毒性假阳性，实现基因内精细逐点筛查（Hanna & Cuella-Martin, *Cell* 2021），但必须严防共窗旁观者突变的注释误归因！

## 编辑窗特性与旁观归因困境

1. **狭窄活性窗 (`Activity Window ≈ 4–8 nt`)**：以远离 `NGG PAM` 的首位碱基计，脱氨酶活性集中爆发在 **`第 4–8 个核苷酸`**（部分扩展变体可达 `3–9 nt`）。只要在这个小窗口内除了目标碱基 `C`（或 `A`）外紧挨着还有另一枚同碱基，它们往往同时被脱氨改写，形成连带的 **旁观者突变（Bystander Edits）**。
2. **注释表欺骗警报**：一个生信注释管道绝不能只把某 `sgRNA` 单标签写成“引起密码子 `p.R175H`”——如果在第 `5` 位产生目标改变的同时第 `7` 位产生相邻错义或无义 `Stop-gained` 突变，其实真实表型是被旁观无义截短毁灭造成的！必须在统计报告显式列出 **共窗候选组合矩阵（All Window Edit Outcomes）** 与“潜在无义污染提示（Bystander Nonsense Flag）”。
3. **PAM 扩宽提升密度**：联用宽谱 `SpCas9-NG` 或近无局限 `SpRY` 可突破稀缺 `NGG` 密度天花板，对 `DDR` 通路乃至 `BRCA1/2` 实行高密度全平铺扫描。

## 关联条目

* **主讲长文**：[06｜碱基与先导编辑筛选：ABE / CBE、pegRNA 与 Sensor 文库](../../20-CRISPR功能筛选与PerturbSeq/06-碱基与先导编辑筛选ABE_CBE_pegRNA与Sensor文库.md)
* **对称词卡**：[先导编辑pegRNA设计PBS_RTT与高效筛查策略](先导编辑pegRNA设计PBS_RTT与高效筛查策略.md) ｜ [顺式靶向传感器Sensor文库与实测编辑效率矫正](顺式靶向传感器Sensor文库与实测编辑效率矫正.md)
