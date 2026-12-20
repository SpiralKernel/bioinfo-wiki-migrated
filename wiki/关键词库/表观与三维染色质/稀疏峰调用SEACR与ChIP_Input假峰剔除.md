---
title: "稀疏峰调用 SEACR 与 ChIP Input 假峰剔除"
aliases: ["SEACR", "MACS2", "IgG control", "Blacklist"]
topic: "表观与三维染色质"
updated: "2026-12-19"
---

# 稀疏峰调用 `SEACR` 与 `ChIP / IgG` 假峰剔除

## 一句话本质

`CUT&Tag / CUT&RUN` 绝大部分基因组背景读段趋近于零，直接跑假定充足均匀背景的 `MACS2` 易将宽修饰域砍碎或误估泊松底数；**`SEACR`** 利用局部连续区块累积面积搭配 **`IgG` 阴性抗体对照**与 Blacklist 屏蔽区过滤，成为低背景极稀疏数据的精准召唤标准。

## 关联概念与延伸阅读

* [CUTTag与CUTRUN低背景及pA_Tn5机理](CUTTag与CUTRUN低背景及pA_Tn5机理.md)
* [表观全局丢失与大肠杆菌SpikeIn内标校准](表观全局丢失与大肠杆菌SpikeIn内标校准.md)
* 正文详解：[ChIP-seq 与 CUT&Tag / CUT&RUN 低背景及 Spike-in 定量](../../14-表观基因组与三维染色质架构/02-ChIPseq与CUTTag_CUTRUN低背景及SpikeIn定量.md)
