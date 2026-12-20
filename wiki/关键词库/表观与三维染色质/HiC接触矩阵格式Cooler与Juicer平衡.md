---
title: "Hi-C 接触矩阵格式 Cooler 与 Juicer 平衡"
aliases: ["Hi-C", "Micro-C", "Cooler", ".mcool", "Juicer", ".hic", "Pairtools"]
topic: "表观与三维染色质"
updated: "2026-12-19"
---

# `Hi-C` 接触矩阵格式 `Cooler` 与 `Juicer` 平衡

## 一句话本质

`Hi-C`（及核小体级 `Micro-C`）利用限制酶切重连测绘三维空间近邻，质控须达 `cis > 60%–75%` 并用 `Pairtools` 清理自连；下游沉淀为 **`Juicer (.hic)`** 与基于 HDF5 金字塔稀疏块的 **`Cooler (.cool / .mcool)`** 两大标准多分辨率交互容器生态。

## 关联概念与延伸阅读

* [矩阵均衡ICE与KR及接触距离衰减Ps](矩阵均衡ICE与KR及接触距离衰减Ps.md)
* [三维AB区室PC1基因密度定号校准](三维AB区室PC1基因密度定号校准.md)
* 正文详解：[三维基因组 Hi-C 矩阵构建、ICE 均衡与 A/B 区室](../../14-表观基因组与三维染色质架构/04-三维基因组HiC矩阵构建ICE均衡与AB区室.md)
