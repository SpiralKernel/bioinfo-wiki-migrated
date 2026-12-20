---
title: "甲基化比对 Bismark 与不完全转化率审计"
aliases: ["Bismark", "bwa-meth", "Lambda DNA conversion", "CHH", "5hmC"]
topic: "表观与三维染色质"
updated: "2026-12-19"
---

# 甲基化比对 `Bismark` 与不完全转化率审计

## 一句话本质

`C→T` 转化文库须经 **`Bismark`** 三字母参考映射并在 `M-bias` 端头修剪补平伪位点；务必借未甲基 `λ-DNA` 内参或 `CHH` 背景检验确认 **转化率 `≥ 99%`**（低于则虚高作废），同时牢记常规 `WGBS` 与标准 `EM-seq` 皆把 `5mC` 与 `5hmC` 混为一谈读成 `C`。

## 关联概念与延伸阅读

* [WGBS亚硫酸盐降解偏倚与EMseq酶法转化](WGBS亚硫酸盐降解偏倚与EMseq酶法转化.md)
* [差异甲基化区域DMR检验DSS与β二项模型](差异甲基化区域DMR检验DSS与β二项模型.md)
* 正文详解：[DNA 甲基化：WGBS vs EM-seq 酶法保护与 DMR 模型](../../14-表观基因组与三维染色质架构/03-DNA甲基化WGBS与EMseq差异区域DMR建模.md)
