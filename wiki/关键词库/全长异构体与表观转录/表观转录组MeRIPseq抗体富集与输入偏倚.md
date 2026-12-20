---
title: "表观转录组 MeRIP-seq 抗体富集与输入偏倚"
aliases: ["MeRIP-seq", "m6A-seq", "exomePeak2", "m6Am cross-reactivity"]
topic: "全长异构体与表观转录"
updated: "2026-12-19"
---

# 表观转录组 `MeRIP-seq` 抗体富集与输入偏倚

## 一句话本质

传统 `MeRIP-seq` 靠抗体抓 `~100–150 nt` 超声片段，导致 `exomePeak2 / MACS2` 算出来的峰宽达 `100–200 bp` 分不清究竟哪颗 `A` 被甲基化，还极易粘连 `5'` 帽子的 `m6Am` 与高结构 GC 假峰，更完全无法直接回答同一个基因里到底有 `10%` 还是 `90%` 分子携带修饰的化学计量比问题。

## 关联概念与延伸阅读

* [纳米孔直接RNA_m6Anet多实例化学计量比](纳米孔直接RNA_m6Anet多实例化学计量比.md)
* [Dorado原生RNA修饰基序DRACH与假尿嘧啶](Dorado原生RNA修饰基序DRACH与假尿嘧啶.md)
* 正文详解：[表观转录组：`MeRIP-seq` 偏倚与 `Nanopore m6Anet` 单分子](../../17-全长异构体与表观转录组/05-表观转录组MeRIPseq峰调用与Nanopore直接RNA_m6A单分子.md)