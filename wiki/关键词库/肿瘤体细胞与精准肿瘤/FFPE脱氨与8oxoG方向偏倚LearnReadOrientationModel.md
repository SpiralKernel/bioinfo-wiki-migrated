---
title: "FFPE 脱氨与 8-oxoG 方向偏倚：LearnReadOrientationModel"
tags: [FFPE, 8-oxoG, 方向偏倚, LearnReadOrientationModel]
topic: "21-肿瘤体细胞基因组与精准肿瘤"
updated: "2026-12-20"
---

# `FFPE` 脱氨与 `8-oxoG` 方向偏倚：`LearnReadOrientationModel`

> **核心定位**：**`FFPE`** 石蜡包埋切片的水解 **`C>T`** 脱氨与超声打断生成的 **`8-oxoG` (`C>A`)** 均只打击单侧 DNA 链，在双端测序中会留下一边倒的 `F1R2 / F2R1` 测序方向偏斜，是临床肿瘤学最大的低频假阳性制造机！

## 物理指纹原理与 GATK 去噪流程

1. **双链真突变 vs 单链假损伤（Costello et al., 2013）**：活细胞内的真实体细胞突变早已写入互补正反两条链中，建库扩增后 Read1/Read2 正反向比例（`F1R2` vs `F2R1`）大致对称各占一半；但固定保存或物理超声损伤只改坏了单一条单链碱基，所有产出的 PCR 拷贝方向极其偏斜（`> 95%` 锁死在单向！）。
2. **`LearnReadOrientationModel` EM 学习模型**：运行 `Mutect2 --f1r2-tar-gz` 自动收集按三联体上下文切分的 `F1R2/F2R1` 计数统计，通过 EM 算法专门为每一管组织量身算定单链损伤概率先验，并交由 `FilterMutectCalls` 标定剔除 `orientation` 方向伪影！
3. **协同搭配 `Panel of Normals (PoN)`**：仅靠单方向过滤器过滤不了那些源自参考比对多模映射的系统常驻坐标黑斑；须联立 **至少 `≥ 40` 例同建库工艺正常组织制成的 `PoN`**，一并洗掉技术固定噪声。

## 关联条目

* **主讲长文**：[01｜体细胞变异检测：Mutect2、配对 PoN 与 FFPE 脱氨伪影](../../21-肿瘤体细胞基因组与精准肿瘤/01-体细胞变异检测Mutect2配对PoN与FFPE脱氨伪影.md)
* **对称词卡**：[体细胞SNV检测Mutect2对数似然与配对正常对照](体细胞SNV检测Mutect2对数似然与配对正常对照.md) ｜ [样本污染估算CalculateContamination与CrossCheck](样本污染估算CalculateContamination与CrossCheck.md)
