---
title: "基因组调控模型 Enformer 与 Borzoi 长窗预测"
aliases: ["Enformer", "Borzoi", "196 kb", "524 kb", "Track Prediction"]
topic: "生物大模型"
updated: "2026-12-19"
---

# 基因组调控模型 Enformer 与 Borzoi 长窗预测

## 一句话本质

`Enformer` 与 `Borzoi` 通过“前端多级 CNN 提取 TF 模体并降采样 + 后端长程 Transformer 汇总远端增强子”，实现跨十万至五十万 bp 基因组序列端到端预测数千条多组织染色质与基因转录覆盖轨道。

## 模型规格精准对照

| 模型与文献 | 输入上下文序列 | 输出物理尺度 | 预测轨道与覆盖特性 |
|---|---|---|---|
| **`Enformer`**（Avsec 等, *Nat Methods*, 2021） | **`196,608 bp`**（`~196 kb`） | **`128 bp`** 分箱（核心 `896` bin） | 涵盖 **`5,313`** 条 CAGE、DNase-seq 与 ChIP-seq 人鼠轨道；首个将 `±100 kb` 远端增强子引入注意力传递 |
| **`Borzoi`**（Linder 等, *Nat Genetics*, 2025） | **`524,288 bp`**（`~524 kb`） | **`32 bp`** 更细粒度分箱 | U-Net 式跨尺度恢复全链特异 RNA-seq 剖面，同步刻画**转录本表达、外显子剪接与多聚腺苷酸化 (APA)** |

## 实战注意要点

- 预测仅反映与训练轨道对应参考组织背景下序列固有调控潜能，切忌未校准个人等位差异直接充当人体表型因果诊断。

## 关联概念与延伸阅读

* [个人基因组 eQTL 符号反转与跨基因评估陷阱](个人基因组eQTL符号反转与跨基因评估陷阱.md)
* [DNA 长程大模型 Nucleotide Transformer 与 Evo 2 架构](DNA长程大模型NucleotideTransformer与Evo2架构.md)
* 跨章延伸：[DNA 基因组语言模型与顺式调控预测 Enformer 与 Evo](../../11-生物基础模型与Transformer应用/02-DNA基因组语言模型与顺式调控预测Enformer与Evo.md)
