---
title: "病毒基因组大型缺失 ORF8 与宿主核酸剥离"
aliases: ["ORF8 delta382", "Host depletion", "SortMeRNA", "Large deletion"]
topic: "病毒基因组与流行病"
updated: "2026-12-19"
---

# 病毒基因组大型缺失 `ORF8` 与宿主核酸剥离

## 一句话本质

短读长参考比对遇上像 `ORF8 Δ382`（382 nt 连续缺失）等大片段缺口时易被当成覆盖中断并误填参考碱基或错打 `N` 掩盖真相。宏病毒建库前须联用 `fastp`、`SortMeRNA` 与宿主比对（提取双端未映射 `-f 12` 读段）剥除占比超过 `95%+` 的宿主背景与 rRNA 杂音。

## 关联概念与延伸阅读

* [病毒组装rnaviralSPAdes与参考引导偏差](病毒组装rnaviralSPAdes与参考引导偏差.md)
* [宏病毒组准种覆盖度与Kraken2去污](宏病毒组准种覆盖度与Kraken2去污.md)
* 正文详解：[病毒宏基因组 `de novo` 组装与参考偏差 `rnaviralSPAdes`](../../16-病毒基因组与流行病学实时追踪/01-病毒宏基因组de_novo组装与参考偏差_rnaviralSPAdes.md)