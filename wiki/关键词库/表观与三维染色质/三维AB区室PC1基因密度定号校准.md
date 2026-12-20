---
title: "三维 A/B 区室 PC1 基因密度定号校准"
aliases: ["A/B compartments", "PC1", "Eigenvector phasing", "cooltools eigs-cis"]
topic: "表观与三维染色质"
updated: "2026-12-19"
---

# 三维 `A/B` 区室 `PC1` 基因密度定号校准

## 一句话本质

对 `O/E` 相关矩阵分解第一特征向量 **`PC1`** 可切分开放常染色质 **`A` 区室**与静默异染色质 **`B` 区室**——但因为 PCA 特征向量符号正负完全任意随机，**每条染色体必须绑定基因密度 / `GC` / `H3K27ac` 定号校准（`r < 0` 则整条向量乘 `-1`）**，否则不同样品或染色体间符号反转将伪造假“区室大切换”。

## 关联概念与延伸阅读

* [HiC接触矩阵格式Cooler与Juicer平衡](HiC接触矩阵格式Cooler与Juicer平衡.md)
* [矩阵均衡ICE与KR及接触距离衰减Ps](矩阵均衡ICE与KR及接触距离衰减Ps.md)
* 正文详解：[三维基因组 Hi-C 矩阵构建、ICE 均衡与 A/B 区室](../../14-表观基因组与三维染色质架构/04-三维基因组HiC矩阵构建ICE均衡与AB区室.md)
