---
title: "剪接预测网络 SpliceAI 万碱基窗与 Pangolin 组织特异"
aliases: ["SpliceAI", "Pangolin", "10000 nt", "Cryptic Splicing", "Delta Score"]
topic: "生物大模型"
updated: "2026-12-19"
---

# 剪接预测网络 SpliceAI 万碱基窗与 Pangolin 组织特异

## 一句话本质

`SpliceAI` 借助空洞残差卷积跨越 **`±5,000 nt`（共 `10,000 nt`）**前体 mRNA 上下文预测变异导致的供体/受体隐匿剪接位点突变；后继模型 **`Pangolin`** 进一步拓展出跨物种进化训练与四类重要器官组织特异的剪接概率预测。

## 核心规则与打分解读

1. **大感受野捕捉深内含子变异**：常规基序打分仅看 `±20 bp`，根本看不到距外显子 `500–2,000 bp` 外的新生隐匿外显子或内含子滞留信号；`SpliceAI`（Jaganathan 等, *Cell*, 2019）输出 $\Delta\text{Score}$（`DS_AG/DS_AL/DS_DG/DS_DL`），临床经验常用 `≥0.2`（高敏初筛）、`≥0.5`（中等可信）、`≥0.8`（高特异）三级阈值。
2. **`Pangolin`（Zeng & Li, *Genome Biol*, 2022）多组织分辨**：除通用剪接外额外输出**脑、心、肝、睾丸**四种组织剪接增减使用率差异，辅助神经或心肌遗传病特异分型解释。

## 关联概念与延伸阅读

* [RNA 语言模型 RiNALMo 与低字母熵共变瓶颈](RNA语言模型RiNALMo与低字母熵共变瓶颈.md)
* [RNA 结构调控预测与湿实验 rMATS 边界对比](RNA结构调控预测与湿实验rMATS边界对比.md)
* 跨章延伸：[RNA 语言模型、剪接调控与结构预测 SpliceAI 与 RiNALMo](../../11-生物基础模型与Transformer应用/03-RNA语言模型剪接调控与结构预测SpliceAI与RiNALMo.md)
