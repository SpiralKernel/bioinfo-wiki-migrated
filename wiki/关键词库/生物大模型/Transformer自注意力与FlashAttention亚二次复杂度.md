---
title: "Transformer 自注意力与 FlashAttention 亚二次复杂度"
aliases: ["Self-Attention", "FlashAttention", "Hyena", "Quadratic Scaling"]
topic: "生物大模型"
updated: "2026-12-19"
---

# Transformer 自注意力与 FlashAttention 亚二次复杂度

## 一句话本质

标准 `Transformer` 两两计算 $L \times L$ 注意力矩阵引发计算与显存二次方爆炸；当生物序列长度增至百万碱基时，必须借助硬件感知无近似分块计算（`FlashAttention`）、卷积预降采样（`Enformer`）或亚二次状态空间长卷积（`Hyena / StripedHyena 2`）突围。

## 核心算例与架构演进

1. **二次爆炸精确算例**：输入长度从 `L = 1,024`（矩阵元素约 $1.05 \times 10^6$）扩大 `16×` 至 `L = 16,384`（约 $2.68 \times 10^8$），单层单个注意力头的矩阵规模暴涨 **`256×`**（$16^2$）。
2. **三条主流长序列路径对比**：
   * **`FlashAttention`**：计算结果**严格无损**，借 GPU 片上极速 SRAM 平铺计算省去将巨型 $L\times L$ 阵写回 HBM 显存，将显存压至线性 $O(L)$；
   * **CNN 下采样 + Transformer**：先通过卷积把碱基折叠为 `32 bp / 128 bp` 分箱再进注意力层（如 `Enformer / Borzoi`）；
   * **状态空间/隐式长卷积 (`Hyena` / `StripedHyena 2`)**：将复杂度进一步压低到 $O(L \log L)$ 或线性，撑起 `Evo 2` 达 **`1M bp`** 碱基上下文。

## 关联概念与延伸阅读

* [生物序列分词 1-mer_k-mer 与 BPE 移码突变敏感性](生物序列分词1mer_kmer与BPE移码突变敏感性.md)
* [位置编码 RoPE 外推与低秩微调 LoRA 原理](位置编码RoPE外推与低秩微调LoRA原理.md)
* 跨章延伸：[生物序列 Transformer 核心机理、Tokenizer 与长上下文](../../11-生物基础模型与Transformer应用/01-生物序列Transformer核心机理Tokenizer与长上下文.md)
