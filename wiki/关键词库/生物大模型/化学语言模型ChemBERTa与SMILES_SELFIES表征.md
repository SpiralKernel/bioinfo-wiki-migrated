---
title: "化学语言模型 ChemBERTa 与 SMILES / SELFIES 表征"
aliases: ["ChemBERTa", "MolFormer", "SMILES", "SELFIES", "Scaffold Split"]
topic: "生物大模型"
updated: "2026-12-19"
---

# 化学语言模型 ChemBERTa 与 SMILES / SELFIES 表征

## 一句话本质

化学语言模型把三维小分子图压成一维字符串让 Transformer 自注意力学习药理特征；传统 `SMILES` 极易因漏括号产出无法解析的无效化学废串，而 **`SELFIES`** 通过状态机文法保证任何字符组合 **`100%` 解码为物理合法有效分子**。

## 核心技术与骨架泄漏防线

1. **`SMILES` vs `SELFIES`（Krenn 等, 2020）**：`ChemBERTa` 与 `MolFormer` 通过百万/十亿级化合物字符串掩码自监督学习分子指纹嵌入；生成模型一旦切到 `SELFIES`，不再耗费模型容量死记成对括号与闭环索引平衡规则。
2. **DTI 交叉注意力的随机切分假高分陷阱**：把配体编码器同蛋白编码器拼接做结合亲和力回归时，若使用随机划分，模型仅凭配体骨架记忆（同一药效团衍生化合物反复在训练集出现）就能刷高 $R^2$；必须强用 **Bemis–Murcko 化学骨架切分（Scaffold Split）** 且配合物理质检验证结合姿态。

## 关联概念与延伸阅读

* [多模态蛋白生成模型 ESM3 序列结构功能对齐](多模态蛋白生成模型ESM3序列结构功能对齐.md)
* [计算病理基础模型 UNI_CONCH 与 BLEEP 空间基因推断](计算病理基础模型UNI_CONCH与BLEEP空间基因推断.md)
* [生物大模型防泄漏切分 MMseqs30 与染色体留出](生物大模型防泄漏切分MMseqs30与染色体留出.md)
* 跨章延伸：[跨模态生物大模型：分子图–蛋白交互、病理图像与 ESM3](../../11-生物基础模型与Transformer应用/05-跨模态生物大模型分子图病理图像与ESM3对齐.md)
