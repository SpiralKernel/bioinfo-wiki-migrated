---
title: "菌株追踪 StrainPhlAn4 与 inStrain 的 popANI 区别"
category: "宏基因组"
aliases: ["StrainPhlAn4", "inStrain", "popANI", "conANI", "strain transmission", "FMT", "pN/pS"]
updated: "2026-12-17"
summary: "StrainPhlAn4 以 MetaPhlAn SAM 提取共识标记树；inStrain 基于 dRep MAGs 区分 conANI (严格主等位) 与 popANI (>99.999% 示例判据容忍主次频率翻转，支持共享株追踪) 及样本内基因 pNpS_variants。"
---

# 菌株追踪 `StrainPhlAn4` 与 `inStrain` 的 `popANI` 区别

## 一句话定义

**`StrainPhlAn4`** 提取核心标记基因（`v4.1.1` 需搭配 `-s sample.sam.bz2`！）构建菌株进化树；**`inStrain`** 则在回帖到 `MAG` 代表基因组的范围比较群体共享等位交集（**`popANI`**）评估菌株共享与单样本微多样性。

## `popANI` vs `conANI` 100 kb 算例对照

设两样本在通过深度与错误过滤的共有位点比较 **`100,000 bp`**：`99,995` 位点一致，另 **`5` 个双态位点**主次等位频率翻转（供体 `60%A / 40%C` vs 受体 `45%A / 55%C`）：
* **`conANI`（只看主等位）**：`5` 处主碱基相异 $\implies$ `99.995%`；
* **`popANI`（存在交集共享等位即计一致）**：`5` 处均共享 `A/C` $\implies$ **`100.000%`**（超过 **`> 99.999%`** 示例判据——高 `popANI` 支持两样本共享同一菌株，但证实“定植传播”尚须移植前基线与方向对照证据！）。

## 高频误区与坑点

1. **混淆样本内选择指标与跨物种分歧**：`inStrain profile -g` 给出单个样本内的 **`pNpS_variants`**（多态比）与相对参考的 **`dNdS_substitutions`**，均不同于系统发育跨物种固定的 `dN/dS`。
2. **忽略最小比较广度**：比较两样本 `popANI` 时必须卡死 `comparisonsTable` 共有覆盖广度（如 `percent_compared ≥ 50%`）。

## 延伸阅读

* `sample2markers + strainphlan` 与 `inStrain` 流：[05. 菌株级解析 StrainPhlAn 与宏基因组纵向因果设计 · 第 1、4 节](../../09-宏基因组与微生物组全流程/05-菌株级解析StrainPhlAn与宏基因组纵向因果设计.md)
* 关联词条：[标记基因 MetaPhlAn4 与序列丰度 vs 细胞丰度](标记基因MetaPhlAn4与序列丰度vs细胞丰度.md) · [基因组完整度 CheckM2_MIMAG 标准与 dRep 去冗余](基因组完整度CheckM2_MIMAG标准与dRep去冗余.md) · [菌群共现网络 SparCC_SpiecEasi 与组成伪相关](菌群共现网络SparCC_SpiecEasi与组成伪相关.md) · [纵向队列混合效应 MaAsLin2 防伪重复设计](纵向队列混合效应MaAsLin2防伪重复设计.md)
