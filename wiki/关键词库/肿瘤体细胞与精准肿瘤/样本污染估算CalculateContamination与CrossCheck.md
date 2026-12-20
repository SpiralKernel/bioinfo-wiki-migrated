---
title: "样本污染估算：CalculateContamination 与 CrossCheck"
tags: [交叉污染, CalculateContamination, CrosscheckFingerprints, GATK]
topic: "21-肿瘤体细胞基因组与精准肿瘤"
updated: "2026-12-20"
---

# 样本污染估算：`CalculateContamination` 与 `CrossCheck`

> **核心定位**：实验室只要意外往肿瘤管里混入 **`1%–2%`** 其他人的正常 DNA，大量常见人群 `gnomAD` 多态瞬间化身为 `1%–2%` 低频假体细胞突变！必须靠 `CalculateContamination` 与 `CrosscheckFingerprints` 双重锁死。

## 两步防污染工程准则

1. **`GetPileupSummaries` + `CalculateContamination`**：专门统计肿瘤测序 BAM 在人群高纯合频 `gnomAD` 多态位点上的异常微弱次等位基因抬高比例——若纯合背景位点反复出现一致偏高 `~1.5%` 的他人参考碱基，系统即刻测出 `contamination = 0.015`，并在 `FilterMutectCalls` 将与这股比例吻合的低频位点一并斩杀。
2. **`CrosscheckFingerprints`（防贴错样本标签灾难）**：利用涵盖全身高信息量独立 `SNP` 指纹库核对配对的“肿瘤 vs 正常白细胞”LOD 一致分！若两者并非出自同一病人却强行配对跑 `Mutect2`，就会直接把高达上百万颗私有种系多态全部报为“惊天超突变癌症”，一旦提前指纹校验瞬间暴露错配！
3. **跨文库通用防线**：同一批次所有下机 FASTQ 均应建入指纹质量看板，污染率超 `2%–3%` 的重污染样严禁拿来评估亚克隆演化树或测低频 MRD。

## 关联条目

* **主讲长文**：[01｜体细胞变异检测：Mutect2、配对 PoN 与 FFPE 脱氨伪影](../../21-肿瘤体细胞基因组与精准肿瘤/01-体细胞变异检测Mutect2配对PoN与FFPE脱氨伪影.md)
* **对称词卡**：[体细胞SNV检测Mutect2对数似然与配对正常对照](体细胞SNV检测Mutect2对数似然与配对正常对照.md) ｜ [FFPE脱氨与8oxoG方向偏倚LearnReadOrientationModel](FFPE脱氨与8oxoG方向偏倚LearnReadOrientationModel.md)
