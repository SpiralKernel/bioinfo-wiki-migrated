---
title: "表观全局丢失与大肠杆菌 SpikeIn 内标校准"
aliases: ["E. coli spike-in", "Global histone loss", "Scale factor", "EZH2 inhibitor"]
topic: "表观与三维染色质"
updated: "2026-12-19"
---

# 表观全局丢失与大肠杆菌 `Spike-in` 内标校准

## 一句话本质

当药物抑制造成全基因组 `H3K27me3` 等修饰全局暴跌 `70%–80%` 时，常规 `CPM / RPKM` 均分总测序量会令残留顽固峰看似反常暴涨；利用重组 `pA-Tn5 / pA-MNase` 天然携带的 **`1%–5%` 大肠杆菌（*E. coli*）残留基因组 DNA** 作内标比例定标，无需额外外参即可真实还原全局下调幅度。

## 关联概念与延伸阅读

* [CUTTag与CUTRUN低背景及pA_Tn5机理](CUTTag与CUTRUN低背景及pA_Tn5机理.md)
* [稀疏峰调用SEACR与ChIP_Input假峰剔除](稀疏峰调用SEACR与ChIP_Input假峰剔除.md)
* 正文详解：[ChIP-seq 与 CUT&Tag / CUT&RUN 低背景及 Spike-in 定量](../../14-表观基因组与三维染色质架构/02-ChIPseq与CUTTag_CUTRUN低背景及SpikeIn定量.md)
