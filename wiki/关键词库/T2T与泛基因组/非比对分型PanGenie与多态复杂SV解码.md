---
title: "非比对分型 PanGenie 与多态复杂 SV 解码"
aliases: ["PanGenie", "Alignment-free Genotyping", "Li-Stephens HMM", "SV Genotyping"]
topic: "T2T与泛基因组"
updated: "2026-12-19"
---

# 非比对分型 PanGenie 与多态复杂 SV 解码

## 一句话本质

**`PanGenie`**（Ebler 等, *Nat Genet*, 2022）彻底跳过容易在重复区卡死的常规读段比对步骤，而是直接数出廉价短读长样本中针对已分相图谱气泡的特异 `k-mer` 频数，并借助单倍型 `Li–Stephens HMM` 连锁信息高精准推出复杂 `SV / INS / VNTR` 基因型。

## 工作机制与“已知面板”红线

1. **为什么能救回传统比对器漏掉的 `SV`？**
   许多转座子插入或串联变长 `VNTR` 的边界在 `150 bp` 短读段上不唯一（`MAPQ=0`），`Manta` 直接扔掉；而一旦上游三代完整解析了整个多态单倍型气泡，气泡两端接缝处会产生独一无二的 `31-mer` 指纹，只需数出它的拷贝频次就能结合连锁单倍型准确敲定 `0/0`、`0/1` 或 `1/1`。
2. **使用前提边界**：`PanGenie` 是针对已知组装泛基因面板的“分型器（Genotyper）”而不是“从头发现器（Discoverer）”——面板参考之外未出现过的新发独有突变不在推算之列。

## 关联概念与延伸阅读

* [参考偏倚消除与单倍型路径压缩边界](参考偏倚消除与单倍型路径压缩边界.md)
* [图比对器 vg_giraffe 与 GraphAligner 长读长映射](图比对器vg_giraffe与GraphAligner长读长映射.md)
* [结构变异 SV_eQTL 与泛基因组图 GWAS 关联](结构变异SV_eQTL与泛基因组图GWAS关联.md)
* 跨章延伸：[泛基因组图比对、复杂变异 PanGenie 分型与 PAV 统计](../../12-T2T基因组与图泛基因组/05-泛基因组图比对基因分型PanGenie与PAV统计.md)
