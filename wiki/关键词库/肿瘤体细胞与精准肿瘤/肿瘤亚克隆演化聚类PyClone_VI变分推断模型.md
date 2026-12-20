---
title: "肿瘤亚克隆演化聚类：PyClone-VI 变分推断模型"
tags: [PyClone-VI, 亚克隆, 演化重构, 变分推断]
topic: "21-肿瘤体细胞基因组与精准肿瘤"
updated: "2026-12-20"
---

# 肿瘤亚克隆演化聚类：`PyClone-VI` 变分推断模型

> **核心定位**：**`PyClone-VI`（Gillis & Roth, *BMC Bioinformatics* 2020）** 将上万条 `WGS` 体细胞突变依托纯度及局部绝对拷贝概率聚集为清晰分离的 `Clonal` 主干群与 `Subclonal` 分支群，并以变分推断摆脱传统 `MCMC` 速度瓶颈。

## 模型优势与进化推理戒律

1. **百倍提速且联合拷贝数概率边际化**：初代 `PyClone` 纯靠无参数狄利克雷过程 `MCMC` 抽样在数千突变全基因组图谱下跑不动；`PyClone-VI` 利用有限混合均值场 **变分推断（Variational Inference）**，同时对局部拷贝态多重数 $m \in [1, CN_{major}]$ 与肿瘤纯度建立似然模型并在几分钟内处理数万突变！
2. **小心“单点活检假主克隆幻觉（Illusion of Clonal Dominance）”**：只在单个穿刺取样位置聚出 `CCF = 1.0` 的克隆簇，若纳入原发与远端转移多部位多点测序（Multi-region Sequencing）联跑 `PyClone-VI`，常会暴露其其实只是局部优势分支亚克隆！
3. **输入准入底线**：对于纯度低于 **`15%–20%`** 或测序深度低于 `30×–40×` 的单域样本，VAF 的二项方差实在太大，强拆亚克隆簇只会画出虚假分支伪树。

## 关联条目

* **主讲长文**：[02｜肿瘤纯度与倍性：ASCAT / PURPLE 与 PyClone-VI 亚克隆重建](../../21-肿瘤体细胞基因组与精准肿瘤/02-肿瘤纯度倍性ASCAT_PURPLE与亚克隆PyCloneVI.md)
* **对称词卡**：[肿瘤纯度与倍性ASCAT_PURPLE等位基因特异性拷贝数](肿瘤纯度与倍性ASCAT_PURPLE等位基因特异性拷贝数.md) ｜ [癌症细胞分数CCF由原始VAF还原克隆主次](癌症细胞分数CCF由原始VAF还原克隆主次.md)
