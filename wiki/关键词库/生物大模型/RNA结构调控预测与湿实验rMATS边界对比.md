---
title: "RNA 结构调控预测与湿实验 rMATS 边界对比"
aliases: ["rMATS", "NMD", "RBP", "In Silico vs RNA-seq"]
topic: "生物大模型"
updated: "2026-12-19"
---

# RNA 结构调控预测与湿实验 rMATS 边界对比

## 一句话本质

*In silico* 剪接与 RNA 语言模型（`SpliceAI / RiNALMo`）仅衡量裸露核酸序列的结构与剪接潜力，并不知道受检细胞内该基因实际是否转录、反式剪接因子 RBP 浓度几何，以及错误剪接产物是否会被无义介导降解（NMD）瞬间清除。

## 序列预测与转录组实测三差异

1. **宿主基因表达开关盲区**：某突变哪怕获得 $\Delta\text{Score} = 0.95$，若在目标发病组织中基因自身完全不转录，实际功能影响仍近乎于零。
2. **反式因子（RBP / SR 蛋白）缺失**：序列模型看不到神经元 `NOVA/RBFOX` 与外周血迥异的蛋白浓度的反式调控背景。
3. **NMD 假阴性与联合验证**：产生提前终止密码子（PTC）的异常剪切本会在体内被 NMD 快速销毁，导致患者组织原生 RNA-seq `rMATS` 仅捕获零星读段；此时须联合 **`SpliceAI` 序列报警 + `WASP` 等位不平衡下降（ASE）** 或用 Minigene / NMD 抑制剂复检。

## 关联概念与延伸阅读

* [剪接预测网络 SpliceAI 万碱基窗与 Pangolin 组织特异](剪接预测网络SpliceAI万碱基窗与Pangolin组织特异.md)
* [RNA 语言模型 RiNALMo 与低字母熵共变瓶颈](RNA语言模型RiNALMo与低字母熵共变瓶颈.md)
* [注意力权重非解释性与梯度归因校准边界](注意力权重非解释性与梯度归因校准边界.md)
* 跨章延伸：[RNA 语言模型、剪接调控与结构预测 SpliceAI 与 RiNALMo](../../11-生物基础模型与Transformer应用/03-RNA语言模型剪接调控与结构预测SpliceAI与RiNALMo.md) ｜ [可变剪接定量 rMATS 与等位特异表达 ASE](../../07-转录调控网络剪接与因果推断/02-可变剪接定量rMATS与等位特异表达ASE.md)
