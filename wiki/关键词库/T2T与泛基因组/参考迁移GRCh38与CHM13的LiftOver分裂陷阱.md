---
title: "参考迁移 GRCh38 与 CHM13 的 LiftOver 分裂陷阱"
aliases: ["liftOver", "GRCh38 to CHM13", "Strand Flip", "Liftoff", "Chain File"]
topic: "T2T与泛基因组"
updated: "2026-12-19"
---

# 参考迁移 GRCh38 与 CHM13 的 LiftOver 分裂陷阱

## 一句话本质

将 `GRCh38` 旧版结果或注释搬向更完整的 **`T2T-CHM13`** 时，直接套用简单区块映射 `UCSC liftOver` 极易在修正过的重复/倒位区触发区间断裂（`Split`）或静默丢弃；搬迁注释应首选 **`Liftoff`**，搬迁 GWAS 汇总统计则绝对严禁跳过 **`REF/ALT` 等位颠倒**与新版 `LD` 复核。

## 三大跨参考迁移雷区

1. **大重排区分裂丢弃（`unMapped` 误判）**：当 `GRCh38` 的塌陷错误拷贝在 `CHM13` 里舒展成多份拷贝或方向纠偏倒位时，一段 BED 区间跨越断点会被直接标记为 `Split in new` 踢出。
2. **基因注释迁移改用 `Liftoff`**：逐行转换坐标块极易扯坏剪接供体与读码框；`Liftoff` 用 `minimap2` 重新对齐全长转录体再校验阅读框完整性。
3. **GWAS 汇总统计（Summary Stats）正负号翻转惨案**：如果迁移 SNP 恰好落在方向纠偏区或参考/备选等位互换（`GRCh38` `REF=A`, `CHM13` `REF=G`），直接沿用老版本 `BETA / Z` 符号会全盘搞反效用方向；精细定位更不能拿 `GRCh38` 的 `LD` 矩阵混配到新坐标上！

## 关联概念与延伸阅读

* [端粒基序检测 tidk 与无间隙 CHM13 指标](端粒基序检测tidk与无间隙CHM13指标.md)
* [泛基因 PAV 统计 Heaps 定律与 Liftoff 防假缺失](泛基因PAV统计Heaps定律与Liftoff防假缺失.md)
* [结构变异 SV_eQTL 与泛基因组图 GWAS 关联](结构变异SV_eQTL与泛基因组图GWAS关联.md)
* [T2T 泛基因组工程闭环与跨版本复现审计](T2T泛基因组工程闭环与跨版本复现审计.md)
* 跨章延伸：[T2T 参考迁移 LiftOver 陷阱与 SV-eQTL / 图 GWAS 闭环](../../12-T2T基因组与图泛基因组/06-T2T参考迁移LiftOver陷阱与SV_eQTL图GWAS.md)
