---
title: "局域滑动窗校正：CRISPRcleanR 无监督除噪边界"
tags: [CRISPRcleanR, CBS, CNV校正, 无监督]
topic: "20-CRISPR功能筛选与PerturbSeq"
updated: "2026-12-20"
---

# 局域滑动窗校正：`CRISPRcleanR` 无监督除噪边界

> **核心定位**：当你拿到自建单株原代肿瘤细胞系测出了一套 `CRISPR-KO` 筛选、但手头既没有配套全基因组 `WGS` 也没有 `SNP Array` 拷贝数数据时，**`CRISPRcleanR`（Iorio et al., *Nat Commun* 2018）** 可零先验独立清掉 `CNV-DSB` 偏移槽沟。

## 原理与使用边界

1. **物理染色体排序 + 循环二元分段 (`CBS`)**：工具假定一个生物学大前提——真实的癌细胞必备遗传依赖绝大多数离散散布在基因组中，绝不会让几百万碱基连续区间内的几十个不同功能基因恰好一齐集体致死；于是将所有 `sgRNA` 按实际染色体坐标从头排列，运行 `DNAcopy CBS` 侦测连续非零偏斜的平坦异常区间并将整块均值中位数拉平归回 `0`。
2. **高度兼容上游算法**：`CRISPRcleanR` 除了产出纠正后的净 `log2FC`，还可把矫正逆推还原成经偏倚净化的 **虚拟校正原始读段计数（Corrected Counts）**，从而无缝丢进 `MAGeCK` 与 `BAGEL2` 继续统计推断！
3. **关键边界警报**：若一个极窄局部真实扩增子仅跨越不到几个基因且正好包含如 **`MYC` 或 `ERBB2`** 这种既是高拷贝扩增又是真实致癌成瘾（Oncogene Addiction）的核心基因，过细的窗截断或缺乏表达过滤仍需用 `RNA-seq TPM` 验证真假，勿盲信局部拉平直接一刀砍杀核心驱动基因。

## 关联条目

* **主讲长文**：[03｜基因独立假阳性：CNV 扩增偏倚与 Chronos / CRISPRcleanR](../../20-CRISPR功能筛选与PerturbSeq/03-基因独立假阳性CNV扩增偏倚与Chronos_CRISPRcleanR.md)
* **对称词卡**：[拷贝数扩增DSB毒性与基因独立假阳性偏倚](拷贝数扩增DSB毒性与基因独立假阳性偏倚.md) ｜ [增殖动力学模型Chronos纠偏与DepMap基因效应度](增殖动力学模型Chronos纠偏与DepMap基因效应度.md)
