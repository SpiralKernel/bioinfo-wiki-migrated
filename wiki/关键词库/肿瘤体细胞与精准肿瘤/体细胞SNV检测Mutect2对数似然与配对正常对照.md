---
title: "体细胞 SNV 检测：Mutect2 对数似然与配对正常对照"
tags: [Mutect2, 体细胞突变, TLOD, 癌症基因组]
topic: "21-肿瘤体细胞基因组与精准肿瘤"
updated: "2026-12-20"
---

# 体细胞 `SNV` 检测：`Mutect2` 对数似然与配对正常对照

> **核心定位**：`Mutect2`（继承自 Cibulskis et al., *Nat Biotechnol* 2013）放弃二倍体种系假设（`0/0, 0/1, 1/1`），借配对正常血液作为参照计算肿瘤体细胞对数似然比 `TLOD`，得以安全捕获低至 `VAF 1%–5%` 的真亚克隆突变。

## 核心概率检验框架与实操底线

1. **为什么严禁把遗传病 `HaplotypeCaller` 用于肿瘤体细胞检测？**
   * 种系检测默认等位比率必须居于 `50%` 或 `100%`；混有正常间质和多重亚克隆的肿瘤常有真突变 `VAF = 3%–15%`，会被 `HaplotypeCaller` 毫不留情地当作测序错直接舍弃！
2. **`Mutect2` 双边对数似然检验（`TLOD` vs `NLOD`）**：对局部单倍型重组装位点评估“肿瘤侧支持自由频度体细胞改变的证据强弱（`TLOD`）”与“配对正常血确实是纯野生型（而非低覆盖漏检的种系杂合子）的置信度（`NLOD`）”。
3. **正常组织“Tumor in Normal (TiN)”污染防范**：提取患者对照血液 DNA 时，若患者循环肿瘤负荷极高导致外周血里也混入微量肿瘤成分，极低 `alt reads` 的真体细胞信号可能在 `Normal` 里偶见 `1–2` 条支持读段，需注意参数如 `DeTiN` 或微弱 `Normal` VAF 审核防止真热区驱动被错踢。

## 关联条目

* **主讲长文**：[01｜体细胞变异检测：Mutect2、配对 PoN 与 FFPE 脱氨伪影](../../21-肿瘤体细胞基因组与精准肿瘤/01-体细胞变异检测Mutect2配对PoN与FFPE脱氨伪影.md)
* **对称词卡**：[样本污染估算CalculateContamination与CrossCheck](样本污染估算CalculateContamination与CrossCheck.md) ｜ [FFPE脱氨与8oxoG方向偏倚LearnReadOrientationModel](FFPE脱氨与8oxoG方向偏倚LearnReadOrientationModel.md)
