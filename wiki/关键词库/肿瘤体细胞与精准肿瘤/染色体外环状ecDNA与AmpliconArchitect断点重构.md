---
title: "染色体外环状 ecDNA 与 AmpliconArchitect 断点重构"
tags: [ecDNA, AmpliconArchitect, 癌基因扩增, HSR]
topic: "21-肿瘤体细胞基因组与精准肿瘤"
updated: "2026-12-20"
---

# 染色体外环状 `ecDNA` 与 `AmpliconArchitect` 断点重构

> **核心定位**：游离于正常染色体之外的环形微DNA（**`ecDNA`**）因彻底缺失着丝粒，顺着非孟德尔不均等随机继承在短短几天把原癌基因拷贝堆到上百份；**`AmpliconArchitect`（Deshpande et al., *Nat Commun* 2019）** 以拷贝感知断点图识别闭合环路。

## 生物学危险机制与生信拆解途径

1. **脱离着丝粒带来的极速演化红利**：有丝分裂时没有纺锤丝锚定拉平均分，一个载着 `EGFR / MYC` 扩增的 `ecDNA` 环子体可直接偏向全部涌入其中一颗强势子代，使药物靶向逃逸细胞迅速拉起 **`> 100–500` 拷贝数**并伴随染色质高开放及远端增强子跨环劫持（Enhancer Hijacking）放大基因狂表达。
2. **`AmpliconArchitect` 断点图拆解（vs `HSR` 串联插入）**：传统读深度算子面对 `CN = 80` 看不出它在染色体内部还是游离环上。工具利用异常配对双端（Discordant Pairs）联合局部绝对拷贝数建立 **`Copy-Number-Aware Breakpoint Graph`**，从中搜寻自闭循环路径即可判定高置信 **`Circular Amplicon (ecDNA)`**！
3. **长读长与空间互作金标印证**：短读断点图偶对复杂折叠重组含歧义；叠加 **PacBio HiFi / ONT 长读长**单分子跨整块嵌合连接或 **`Hi-C`** 中显示与全基因其他核区强烈跨反式（trans）随机接触的特征可完美确诊。

## 关联条目

* **主讲长文**：[04｜基因组灾难事件：Chromothripsis 与环状 ecDNA 解析](../../21-肿瘤体细胞基因组与精准肿瘤/04-基因组灾难事件Chromothripsis与环状ecDNA解析.md)
* **对称词卡**：[染色体碎裂Chromothripsis与ShatterSeek拷贝振荡判别](染色体碎裂Chromothripsis与ShatterSeek拷贝振荡判别.md) ｜ [断裂融合桥循环BFB与复杂结构变异拓扑拆解](断裂融合桥循环BFB与复杂结构变异拓扑拆解.md)
