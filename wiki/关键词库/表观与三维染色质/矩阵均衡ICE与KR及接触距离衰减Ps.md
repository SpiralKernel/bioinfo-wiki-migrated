---
title: "矩阵均衡 ICE 与 KR 及接触距离衰减 P(s)"
aliases: ["ICE normalization", "KR normalization", "O/E matrix", "P(s) decay"]
topic: "表观与三维染色质"
updated: "2026-12-19"
---

# 矩阵均衡 `ICE` 与 `KR` 及接触距离衰减 $P(s)$

## 一句话本质

`Hi-C` 原始计数严重受酶切站点密度、GC 与可比对率左右：经 **`ICE`（迭代校正）或 `KR`（Knight–Ruiz）** 均衡使每行/列总和相等消偏后，再除以对应线性距离的幂律期待曲线 **$P(s) \sim s^{-1}$** 构建 **`O/E`（Observed / Expected）** 矩阵，才能客观对比远程三维结构互作。

## 关联概念与延伸阅读

* [HiC接触矩阵格式Cooler与Juicer平衡](HiC接触矩阵格式Cooler与Juicer平衡.md)
* [三维AB区室PC1基因密度定号校准](三维AB区室PC1基因密度定号校准.md)
* 正文详解：[三维基因组 Hi-C 矩阵构建、ICE 均衡与 A/B 区室](../../14-表观基因组与三维染色质架构/04-三维基因组HiC矩阵构建ICE均衡与AB区室.md)
