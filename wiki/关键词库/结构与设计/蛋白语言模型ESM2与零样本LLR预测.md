---
title: "蛋白语言模型 ESM2 与零样本 LLR 预测"
category: "结构与设计"
aliases: ["ESM-2", "ESM2", "ESMC", "pLM", "masked language model", "LLR", "zero-shot"]
updated: "2026-12-17"
summary: "ESM-2 通过海量序列掩码自监督学习进化和结构约束（无需显式构建 MSA），并用零样本对数似然比 LLR = ln(P_mut/P_wt) 评估突变效应（例：0.05 vs 0.80 得 -2.7726 预警破坏核心）。"
---

# 蛋白语言模型 `ESM2` 与零样本 `LLR` 预测

## 一句话定义

**蛋白语言模型（如 `ESM-2 / ESMC`）** 将十亿级天然蛋白序列视为演化语言语料，利用自监督掩码训练让注意力机制在不借助显式多序列比对（`MSA`）的前提下隐式习得全蛋白上位与结构约束。

## 零样本突变打分 `LLR` 算例

$$
\mathrm{LLR} = \ln\frac{P(\mathrm{mut}_i \mid S_{\setminus i})}{P(\mathrm{wt}_i \mid S_{\setminus i})}.
$$

* **高度受约束/模型极不偏好替换示例**：$P(\mathrm{wt}) = 0.80 \to P(\mathrm{mut}) = 0.05$ $\implies \mathrm{LLR} = \mathbf{-2.7726}$（显著负值，反映当前上下文中该替换与野生型预期严重偏离）；
* **上下文相容/模型相对偏好示例**：$P(\mathrm{wt}) = 0.20 \to P(\mathrm{mut}) = 0.40$ $\implies \mathrm{LLR} = \mathbf{+0.6931}$（仅表模型对替换氨基酸的上下文序列兼容性较高，不能单靠正号推断致病与否或增稳！）。

## 高频误区与坑点

1. **把 `LLR` 直接等同物理热力学 $\Delta\Delta G$ 或直接下功能/致病结论**：`LLR` 是序列上下文概率对数比（无法区分具体热稳定性变化或直接裁决功能优劣），常须结合结构能量模型与实验验证！
2. **混淆 `masked-marginals` 与 `wt-marginals` 的算力与偏差**：全序列 `masked-marginals` 需对每个待评位点构造单独掩码上下文分别前向，**即使批处理也慢于单次 `wt-marginals` 前向**，但其优势在于消除了模型从输入直接看到野生型带来的泄漏偏倚。

## 延伸阅读

* `Transformers + ESM-2` 零样本评分代码：[03. 蛋白语言模型 ESM 与百万级结构检索 Foldseek · 第 1、4 节](../../08-蛋白质结构预测与功能设计/03-蛋白语言模型ESM与百万级结构检索Foldseek.md)
* 关联词条：[单序列折叠 ESMFold 与孤儿基因建模](单序列折叠ESMFold与孤儿基因建模.md) · [突变稳定性 ddG 符号规范与活性稳定性权衡](突变稳定性ddG符号规范与活性稳定性权衡.md)
