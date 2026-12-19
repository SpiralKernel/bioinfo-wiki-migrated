---
title: "短读长抛光反致错与 rDNA / HOR 假共识"
aliases: ["Polishing Errors", "McCartney 2022", "FAM156B", "Pilon", "Short-read Polishing"]
topic: "T2T与泛基因组"
updated: "2026-12-19"
---

# 短读长抛光反致错与 rDNA / HOR 假共识

## 一句话本质

**McCartney 等（*Nat Methods*, 2022）** 在验证 T2T-`CHM13` 时证明：套用传统的全基因组 `Illumina` 短读长抛光（如 `Pilon / Racon`）反而会因为 `150 bp` 读段在多拷贝 `rDNA` 与着丝粒 `HOR` 里跨拷贝错误堆叠，把精准 `HiFi` 组装改写成人造移码与假 SNP！

## 误抛光机理与现代纠偏路线

1. **多拷贝同源交叉覆盖篡改**：高拷贝旁系基因（相似度 `99.5%`）之间常带极少数碱基特异差，短读长无法分清真归属而扎堆堆积到单一拷贝位点，欺骗抛光器覆写正确原生碱基（典型案例：`FAM156B` 等重复编码框被强改移码）。
2. **现代 T2T 合规抛光准则**：以高保真 **`PacBio HiFi`** 本身为基准；若需额外打磨超长同聚物或 ONT 缝隙，严格依托 **`k-mer` 单倍型特异校验（Marker-assisted polishing）** 过滤，只允许执行“不引入原高精读段不存在的新错误 $k$-mer”的安全修改。

## 关联概念与延伸阅读

* [组装质控 Merqury_QV 公式与 Flagger 折叠识别](组装质控Merqury_QV公式与Flagger折叠识别.md)
* [着丝粒高阶重复 HOR 与 StainedGlass 热图](着丝粒高阶重复HOR与StainedGlass热图.md)
* 跨章延伸：[T2T 抛光质控与着丝粒 HOR / rDNA 暗区解析](../../12-T2T基因组与图泛基因组/02-T2T抛光质控与着丝粒HOR_rDNA暗区解析.md)
