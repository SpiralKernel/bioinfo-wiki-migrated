---
title: "T2T 泛基因组工程闭环与跨版本复现审计"
aliases: ["T2T Audit", "Pangenome QC", "Reference Version Pinning", "End-to-End Pipeline"]
topic: "T2T与泛基因组"
updated: "2026-12-19"
---

# T2T 泛基因组工程闭环与跨版本复现审计

## 一句话本质

一套可直接投产审稿的 T2T 与图泛基因组全链路工程闭环，必须以 **`tidk` 端粒闭合 $\to$ `Merqury QV ≥ 50` + `yak` 分相 $<1\%$ $\to$ `Flagger` 结构零假塌陷 $\to$ 避开短读粗抛光 $\to$ `modkit / Fiber-seq` 带阴性验证 $\to$ `Minigraph-Cactus/PGGB` + `Liftoff` 排查假 `PAV`** 层层锁死。

## 五大关键审计门控

1. **组装与分相连续性**：核实 `Ns = 0` 与双端规范端粒；同报 `Switch Error` 与全局 `Hamming Error`（严防半条染色体 50% 错翻嵌合）。
2. **共识与深度防伪**：拒绝未过滤盲跑 `Illumina Pilon` 损害 `rDNA / HOR`；同时报告 `QV` 与 `Flagger` `Collapsed / False duplicated` 比例并用 `StainedGlass` 审视着丝粒对称性。
3. **原生表观组链保存**：确保持续透传 BAM **`MM/ML`** 并分拆 `5mC` vs `5hmC`，`6mA` 必伴 WGA 阴性对照校准假阳性基线。
4. **泛基因组与 PAV 真伪筛选**：明确 `Minigraph-Cactus`（DAG）或 `PGGB`（全对全有环）适用界限，并用 **`Liftoff` + 原读段覆盖**剥除注释差异导致的伪缺失。
5. **版本与链向彻底锁定**：绝不把跨参考 `LiftOver` 后的旧版 GWAS 效果正负号直接视作正确结果，必按新 `FASTA` 校验 `REF/ALT` 及重新计算局部 `LD`。

## 关联概念与延伸阅读

* [组装质控 Merqury_QV 公式与 Flagger 折叠识别](组装质控Merqury_QV公式与Flagger折叠识别.md)
* [泛基因 PAV 统计 Heaps 定律与 Liftoff 防假缺失](泛基因PAV统计Heaps定律与Liftoff防假缺失.md)
* [参考迁移 GRCh38 与 CHM13 的 LiftOver 分裂陷阱](参考迁移GRCh38与CHM13的LiftOver分裂陷阱.md)
* [结构变异 SV_eQTL 与泛基因组图 GWAS 关联](结构变异SV_eQTL与泛基因组图GWAS关联.md)
* 跨章延伸：[T2T 参考迁移 LiftOver 陷阱与 SV-eQTL / 图 GWAS 闭环](../../12-T2T基因组与图泛基因组/06-T2T参考迁移LiftOver陷阱与SV_eQTL图GWAS.md)
