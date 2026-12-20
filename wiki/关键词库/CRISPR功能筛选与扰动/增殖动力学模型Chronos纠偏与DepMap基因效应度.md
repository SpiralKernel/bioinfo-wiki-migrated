---
title: "增殖动力学模型：Chronos 纠偏与 DepMap 基因效应度"
tags: [Chronos, DepMap, 动力学模型, CNV校正]
topic: "20-CRISPR功能筛选与PerturbSeq"
updated: "2026-12-20"
---

# 增殖动力学模型：`Chronos` 纠偏与 `DepMap` 基因效应度

> **核心定位**：**`Chronos`（Dempster et al., *Genome Biol* 2021）** 是目前 `Broad DepMap` 大型泛癌细胞依赖性数据库全面取代 `CERES` 的新一代统计算法，显式刻画了真实的细胞动力学增殖延迟与拷贝数切割曲线。

## 模型突破与 `DepMap` 尺度解读

1. **真实动力学显式耦合**：传统方法假定 `log2FC` 跟拷贝数和基因效应只是直线加减；`Chronos` 直接建模感染率、基因敲除后蛋白周转 **延迟出现窗口（Lag Phase ~2–4 天）**、不同细胞株倍增速率（快系 vs 慢系）以及非线性拷贝数曲线的离散计数负二项似然估计，在多个纵向时间点联跑下精准分离“真正依赖”与“增长慢或拷贝数损伤”。
2. **`Gene Effect` 尺度锚点**：
   * `0.0` 代表中性非必备（`NEG1`）中位数；
   * **`-1.0`** 强制对准所有癌细胞系共有的核心共同必备基因（Common Essentials）均值！单基因在某系降到 **`≤ -0.5`** 即算显著抑增殖效应。
3. **临床转化解读避坑**：切忌在 `DepMap` 下载排名一见到某基因全部细胞得分 **`-1.3`** 就开心宣称重磅靶点——那通常是全人普杀毒物（Pan-essential）；真正在临床拥有安全治疗窗的目标是只在带有特定基因型背景（如 `MSI-H` 独赖 **`WRN`** 解旋酶）才陡跌的 **选择性依赖（Selective Dependency）**！

## 关联条目

* **主讲长文**：[03｜基因独立假阳性：CNV 扩增偏倚与 Chronos / CRISPRcleanR](../../20-CRISPR功能筛选与PerturbSeq/03-基因独立假阳性CNV扩增偏倚与Chronos_CRISPRcleanR.md)
* **对称词卡**：[拷贝数扩增DSB毒性与基因独立假阳性偏倚](拷贝数扩增DSB毒性与基因独立假阳性偏倚.md) ｜ [局域滑动窗校正CRISPRcleanR无监督除噪边界](局域滑动窗校正CRISPRcleanR无监督除噪边界.md)
