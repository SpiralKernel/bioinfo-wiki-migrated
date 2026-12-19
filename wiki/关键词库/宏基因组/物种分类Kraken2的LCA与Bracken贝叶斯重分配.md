---
title: "物种分类 Kraken2 的 LCA 与 Bracken 贝叶斯重分配"
category: "宏基因组"
aliases: ["Kraken2", "Bracken", "k-mer", "LCA", "confidence", "Bayesian reestimation"]
updated: "2026-12-17"
summary: "Kraken2 从每个 35-mer 窗口抽 31-mer minimizer 查 LCA，并用 C/Q 评估 --confidence；Bracken 读取同库读长分布中的物种条件分类概率，把悬停在属级的读数重分配回各物种。"
---

# 物种分类 `Kraken2` 的 `LCA` 与 `Bracken` 贝叶斯重分配

## 一句话定义

**`Kraken2`** 在标准核酸库下从每个 `35-mer` 滑动窗口抽取 **`31-mer` minimizer** 查询分类学**最低共同祖先（`LCA`）**；**`Bracken`** 则读取同一库中特定读长对应的物种条件分类分布，将上层悬停读数重估回物种级。

## 核心工作流参数与常见误用

1. **为什么不能跳过 `Bracken` 直接拿 `Kraken2` 种级输出算占比？**：近缘物种共享序列的 minimizer 被 `LCA` 悬停在属级节点，导致种级直接计数偏低；需用与 `fastp` 后真实读长匹配的分布文件运行 `bracken -r <len> -l S`（基于库内条件概率而非先验丰度）重估各物种读数。
2. **`--confidence C/Q`（`Q` 含未命中窗口！）**：低于阈值将向根回退甚至不分类；默认 `0.0` 仍受最小 hit-group 约束，实操建议设 `0.05–0.15` 并结合覆盖广度防假阳性！

## 延伸阅读

* `Kraken2 + Bracken` 参数模板：[02. 宏基因组质控、去宿主与物种分类 Kraken2 和 MetaPhlAn4 · 第 2、4 节](../../09-宏基因组与微生物组全流程/02-宏基因组质控去宿主与物种分类Kraken2和MetaPhlAn4.md)
* 关联词条：[宏基因组去宿主 Bowtie2 与有效微生物深度](宏基因组去宿主Bowtie2与有效微生物深度.md) · [标记基因 MetaPhlAn4 与序列丰度 vs 细胞丰度](标记基因MetaPhlAn4与序列丰度vs细胞丰度.md)
