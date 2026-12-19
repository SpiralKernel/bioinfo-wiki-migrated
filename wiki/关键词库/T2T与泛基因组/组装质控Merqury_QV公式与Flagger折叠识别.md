---
title: "组装质控 Merqury QV 公式与 Flagger 折叠识别"
aliases: ["Merqury QV", "Flagger", "Collapsed Duplication", "False Duplication"]
topic: "T2T与泛基因组"
updated: "2026-12-19"
---

# 组装质控 Merqury QV 公式与 Flagger 折叠识别

## 一句话本质

评价 T2T 组装不能再拿 `N50` 糊弄：`Merqury` 通过无参考高精 $k$-mer 统计单碱基精度 $\text{QV}=-10\log_{10}(P_{\text{error}})$（`QV 50` 达 `99.999%`），而 `Flagger` 通过回帖 HiFi 覆盖深度曲线精准揪出“多拷贝叠成 1 份（Collapsed）”与“假冗余分叉（False dup）”的结构组装错。

## 核心指标标尺与异常分类

1. **`Merqury QV`（Rhie 等, *Genome Biol*, 2020）**：
   * `QV 40` $\to 10^{-4}$（`99.99%`）；**`QV 50` $\to 10^{-5}$（`99.999%`）**；**`QV 60` $\to 10^{-6}$（`99.9999%`）**。同时检查亲本/全集 $k$-mer 完整性占比（Completeness）。
2. **`Flagger` 深度混合物模型审计（Liao 等, 2023）**：
   * 将 HiFi 读段回帖分相组装（单倍体均值深 $D_{\text{hap}}$）：正常单拷贝区深度呈 **`1×`**；
   * 若局部覆盖突然跳到 **`≥ 2× D_hap`** 属于 **塌陷重复错误（Collapsed duplication）**（几份相似序列被压缩进 1 条）；若出现 **`0.5×`** 低覆盖孤岛则是 **虚假重复（False duplication）**。

## 关联概念与延伸阅读

* [T2T 混合组装 Verkko 与 hifiasm_UL 策略](T2T混合组装Verkko与hifiasm_UL策略.md)
* [短读长抛光反致错与 rDNA_HOR 假共识](短读长抛光反致错与rDNA_HOR假共识.md)
* [着丝粒高阶重复 HOR 与 StainedGlass 热图](着丝粒高阶重复HOR与StainedGlass热图.md)
* [T2T 泛基因组工程闭环与跨版本复现审计](T2T泛基因组工程闭环与跨版本复现审计.md)
* 跨章延伸：[T2T 抛光质控与着丝粒 HOR / rDNA 暗区解析](../../12-T2T基因组与图泛基因组/02-T2T抛光质控与着丝粒HOR_rDNA暗区解析.md)
