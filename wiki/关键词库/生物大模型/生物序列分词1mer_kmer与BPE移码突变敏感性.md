---
title: "生物序列分词 1-mer / k-mer 与 BPE 移码突变敏感性"
aliases: ["Tokenization", "BPE", "6-mer", "1-mer", "DNABERT-2"]
topic: "生物大模型"
updated: "2026-12-19"
---

# 生物序列分词 1-mer / k-mer 与 BPE 移码突变敏感性

## 一句话本质

把没有天然空格分隔的 `ACGT` 切为模型词表（Token）时，无重叠 `6-mer` 面对 1 bp 缺失会产生全序列移位般的词表崩塌，压缩式 `BPE` 会随单碱基突变拉长或缩短序列对齐坐标，只有 `1-mer` 天然维持 `1:1` 碱基分辨率。

## 三种分词路径对比与陷阱

| 分词机制 | 长度压缩效率 | 遇到单个 1 bp Indel / SNP 时的真实灾难 |
|---|---|---|
| **单核苷酸 `1-mer`**（`HyenaDNA / Evo`） | 不压缩（长度 $L$ 最大） | 零坐标偏移，适合精确单碱基饱和诱变 |
| **无重叠固定 `6-mer`**（`Nucleotide Transformer`） | 压缩 `6×`（注意力矩阵降 `36×`） | **网格移码效应**：仅丢失 `1` 个碱基就导致后续整条序列全部 `6-mer` 划分框错移 1 位，下游 `100%` Token 全部突变为陌生词 |
| **`BPE` 子词归并**（`DNABERT-2`, `117M`） | 高度压缩高频共现序列 | 单碱基 `SNP` 击中合并长词时会把它撕裂成不等长碎片，破坏输入-输出长度一一对齐关系 |

## 关联概念与延伸阅读

* [Transformer 自注意力与 FlashAttention 亚二次复杂度](Transformer自注意力与FlashAttention亚二次复杂度.md)
* [位置编码 RoPE 外推与低秩微调 LoRA 原理](位置编码RoPE外推与低秩微调LoRA原理.md)
* [DNA 长程大模型 Nucleotide Transformer 与 Evo 2 架构](DNA长程大模型NucleotideTransformer与Evo2架构.md)
* 跨章延伸：[生物序列 Transformer 核心机理、Tokenizer 与长上下文](../../11-生物基础模型与Transformer应用/01-生物序列Transformer核心机理Tokenizer与长上下文.md)
