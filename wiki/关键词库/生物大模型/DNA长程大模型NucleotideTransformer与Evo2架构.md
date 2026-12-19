---
title: "DNA 长程大模型 Nucleotide Transformer 与 Evo 2 架构"
aliases: ["Nucleotide Transformer", "HyenaDNA", "Evo 2", "StripedHyena 2", "AlphaGenome"]
topic: "生物大模型"
updated: "2026-12-19"
---

# DNA 长程大模型 Nucleotide Transformer 与 Evo 2 架构

## 一句话本质

无监督 DNA 基础模型沿着两条差异路线扩张：**`Nucleotide Transformer`** 以非重叠 `6-mer` 将标准编码器扩容至 `2.5B` 专攻表观区域分类迁移；而 **`HyenaDNA` → `Evo / Evo 2` 与 `AlphaGenome`** 以单碱基分辨率配合混合亚二次/长窗架构直击 **`1 Mb` 百万碱基生成与全功能轨道推理**。

## 架构差异对照

1. **`Nucleotide Transformer`（Dalla-Torre 等, *Nat Methods*, 2025）**：横跨数千份人类与多物种基因组训至 `2.5B` 参数，配合 `6-mer` MLM 非常适合有监督下端微调识别 CpG/启动子/调控区，受限于固定分词网格及数千 Token 上限。
2. **`Evo 2`（Brixi 等, 2025）与 `AlphaGenome`**：
   * `Evo 2` 基于 `StripedHyena 2` 混合卷积+状态空间+注意力架构，以 **`1-mer` 单核苷酸**跨全生命域预训练至 **`1M` 碱基窗**，支持零样本有害度评分与合成基因簇从头生成；
   * `AlphaGenome` 将多轨道表达/剪接/染色质可及/3D 边界预测一次性覆盖扩展到 **`1 Mb`** 单碱基高精度。

## 关联概念与延伸阅读

* [生物序列分词 1-mer_k-mer 与 BPE 移码突变敏感性](生物序列分词1mer_kmer与BPE移码突变敏感性.md)
* [基因组调控模型 Enformer 与 Borzoi 长窗预测](基因组调控模型Enformer与Borzoi长窗预测.md)
* [个人基因组 eQTL 符号反转与跨基因评估陷阱](个人基因组eQTL符号反转与跨基因评估陷阱.md)
* 跨章延伸：[DNA 基因组语言模型与顺式调控预测 Enformer 与 Evo](../../11-生物基础模型与Transformer应用/02-DNA基因组语言模型与顺式调控预测Enformer与Evo.md)
