---
title: "翻译效率 TE 交互模型：anota2seq 与缓冲陷阱"
aliases: ["Translation Efficiency", "anota2seq", "Xtail", "DESeq2 interaction", "Translational buffering"]
topic: "全长异构体与表观转录"
updated: "2026-12-19"
---

# 翻译效率 `TE` 交互模型：`anota2seq` 与缓冲陷阱

## 一句话本质

直接拿 `RPF / RNA` 算倍数并用 `t` 检验极易在低表达分母上爆发假阳性、更常混淆**转录缓冲（Translational Buffering）**。正确统计方案是在 `DESeq2` 建双因素交互公式 `~ Condition + Assay + Condition:Assay` 或选用 **`anota2seq / Xtail`** 分离纯翻译效率重编程、mRNA 稳定变化与缓冲调控。

## 关联概念与延伸阅读

* [核糖体足迹RiboSeq三核苷酸周期性与P位点偏移](核糖体足迹RiboSeq三核苷酸周期性与P位点偏移.md)
* [上游开放阅读框uORF与微肽smORF核糖体停滞](上游开放阅读框uORF与微肽smORF核糖体停滞.md)
* 正文详解：[核糖体足迹测序 `Ribo-seq`、翻译效率与 `uORF` 挖掘](../../17-全长异构体与表观转录组/06-核糖体足迹测序RiboSeq_TE翻译效率与uORF微肽挖掘.md)