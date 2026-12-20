---
title: "断裂–融合–桥循环 BFB 与复杂结构变异拓扑拆解"
tags: [BFB, Fold-back倒位, 结构变异, AmpliconClassifier]
topic: "21-肿瘤体细胞基因组与精准肿瘤"
updated: "2026-12-20"
---

# 断裂–融合–桥循环 `BFB` 与复杂结构变异拓扑拆解

> **核心定位**：**`BFB`（Breakage-Fusion-Bridge）循环** 源自染色体末端失去端粒保护帽引发姐妹染色单体反复粘连与分裂拉断，留下一系列极其鲜明的阶梯状拷贝数跃升及近端折叠倒位连边指纹。

## 拓扑特征对比与辨识规则

1. **标志性几何级数阶梯（`16 → 8 → 4 → 2` 倍）**：每一轮断裂–复制–融合循环相当于把断点内侧特定片断反向对折翻倍一圈，形成围绕某末端高拷贝核心呈现阶梯递减落下的特征平台；常见于晚期 `HER2/CCND1` 等癌基因扩增起源阶段，甚至常进一步脱离重组成闭合 `ecDNA`！
2. **`Fold-back Inversions` 近距自我折返倒位连边**：在结构变异调用器里呈现为“相距往往不到 `< 20 kb` 同一方向断裂两端原位掉头黏接（`Head-to-Head` 或 `Tail-to-Tail`），同时恰好伴随该位置左侧与右侧截然不同的整数拷贝数剧烈断崖阶梯”。
3. **三者联合分类框架（`AmpliconClassifier`）**：在现代全癌结构剖析中，依据断点图环闭度、折返倒位比例以及拷贝方差可将复杂扩增区划分为 `ecDNA`、`BFB`、`Linear` 抑或跨染色体复合重排并预测迥异的病程恶性进展度。

## 关联条目

* **主讲长文**：[04｜基因组灾难事件：Chromothripsis 与环状 ecDNA 解析](../../21-肿瘤体细胞基因组与精准肿瘤/04-基因组灾难事件Chromothripsis与环状ecDNA解析.md)
* **对称词卡**：[染色体碎裂Chromothripsis与ShatterSeek拷贝振荡判别](染色体碎裂Chromothripsis与ShatterSeek拷贝振荡判别.md) ｜ [染色体外环状ecDNA与AmpliconArchitect断点重构](染色体外环状ecDNA与AmpliconArchitect断点重构.md)
