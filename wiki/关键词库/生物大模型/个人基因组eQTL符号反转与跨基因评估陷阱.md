---
title: "个人基因组 eQTL 符号反转与跨基因评估陷阱"
aliases: ["Personal Genome", "eQTL Sign Failure", "Sasse 2023", "Huang 2023", "PrediXcan"]
topic: "生物大模型"
updated: "2026-12-19"
---

# 个人基因组 eQTL 符号反转与跨基因评估陷阱

## 一句话本质

**Sasse 等（2023）与 Huang 等（2023）*Nature Genetics*** 证实：主要在单一参考基因组上训出来的 `Enformer` 虽能高度预测“A 基因比 B 基因表达高”（Across-gene），但在预测同一个体携带突变后表达是升高还是降低（个人 `eQTL`）时，常发生正负符号倒转甚至逊色于简单线性 `PrediXcan`。

## 两大评估维度混淆本质

1. **跨基因相关（Across-gene $R$）**：区分强 TATA 启动子管家基因与沉默异染色质基因——模型只要记住宏观基因结构特征即获极高分数；
2. **个体间遗传效应（Across-individual $R$ / Sign Concordance）**：输入携带真实 SNP/单倍型的个人基因组，模型往往低估甚至搞错调控增益与抑制正负号——缘由在于预训练缺乏成千上万个体内遗传微扰配对信号。
3. **审查要求**：发表或筛查任意非编码变异 *in silico* 打分前，必须以独立高可信度 `fine-mapped eQTL` 核验符号方向一致性。

## 关联概念与延伸阅读

* [基因组调控模型 Enformer 与 Borzoi 长窗预测](基因组调控模型Enformer与Borzoi长窗预测.md)
* [DNA 长程大模型 Nucleotide Transformer 与 Evo 2 架构](DNA长程大模型NucleotideTransformer与Evo2架构.md)
* [生物大模型防泄漏切分 MMseqs30 与染色体留出](生物大模型防泄漏切分MMseqs30与染色体留出.md)
* 跨章延伸：[DNA 基因组语言模型与顺式调控预测 Enformer 与 Evo](../../11-生物基础模型与Transformer应用/02-DNA基因组语言模型与顺式调控预测Enformer与Evo.md)
