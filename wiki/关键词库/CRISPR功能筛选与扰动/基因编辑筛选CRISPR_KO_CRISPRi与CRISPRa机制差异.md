---
title: "基因编辑筛选：CRISPR-KO、CRISPRi 与 CRISPRa 机制差异"
tags: [CRISPR, CRISPRi, CRISPRa, 功能基因组]
topic: "20-CRISPR功能筛选与PerturbSeq"
updated: "2026-12-20"
---

# 基因编辑筛选：`CRISPR-KO`、`CRISPRi` 与 `CRISPRa` 机制差异

> **核心定位**：不同基因与非编码元件需匹配正确的遗传扰动工具；在全基因组筛选中错误用 `Cas9-KO` 敲非编码区或在不扩增体系乱用切割，是实验起点最常见的路线错配。

## 机制本质对比

1. **`CRISPR-KO`（野生型 SpCas9）**：在蛋白编码区前 `5%–65%` 内制造 DNA 双链断裂（`DSB`），经 `NHEJ` 引入不可逆移码突变。其最大限制是遭遇染色体扩增区时会触发 `DSB` 复制停滞毒性假阳性，且有约 `1/3` 几率生成框内（In-frame）逃逸突变。
2. **`CRISPRi`（`dCas9-KRAB` / `Zim3`）**：完全失活切割活性，被 `sgRNA` 引导至 **`TSS -50 ~ +300 bp`**（主峰 `+25 ~ +100 bp`），借助异染色质抑制标志 `H3K9me3` 物理闭锁启动子或远端增强子。完全避免 `DSB` 毒性及部分基因复制重排干扰，是调控 **`lncRNA` 与增强子功能筛选** 的唯一首选。
3. **`CRISPRa`（`dCas9-VP64 / VPR / SAM`）**：靶向 **`TSS -400 ~ -50 bp`** 强力招募 `Pol II`，逆向解锁体细胞内原先完全沉睡（Silent）的基因与冗余功能家族成员，发现常规敲除永远测不到的耐药驱动（Gain-of-Function）。

## 工程避坑指南

* 在同一基因组位点并存双向启动子（间隔 `< 1 kb`）时，`CRISPRi` 极易同步拉低相邻的反向伴生基因，须结合表达方向核验归因。
* 若基因拥有多条替代启动子，`CRISPRi` 必须精准瞄准目标细胞系正在活跃使用的主转录本 `TSS`。

## 关联条目

* **主讲长文**：[01｜CRISPR 筛选原理：Knockout 与 CRISPRi/a 及文库设计](../../20-CRISPR功能筛选与PerturbSeq/01-CRISPR筛选原理Knockout与CRISPRi_a及文库设计.md)
* **对称词卡**：[混合文库覆盖度500x与Gini均匀度基线质控](混合文库覆盖度500x与Gini均匀度基线质控.md) ｜ [sgRNA设计打分Azimuth靶向效率与CFD脱靶惩罚](sgRNA设计打分Azimuth靶向效率与CFD脱靶惩罚.md)
