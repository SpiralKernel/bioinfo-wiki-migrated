---
title: "宏病毒组准种覆盖度与 Kraken2 去污"
aliases: ["Metavirome", "Kraken2", "Uneven coverage", "0.01%-5%"]
topic: "病毒基因组与流行病"
updated: "2026-12-19"
---

# 宏病毒组准种覆盖度与 `Kraken2` 去污

## 一句话本质

未经扩增富集的临床拭子 `RNA-seq` 里病毒读段常仅占 `0.01%–5%`，且同一病毒不同区段深度差可跨越 `10×–100,000×`。入组组装前必须以 `Kraken2` 迅速扫描人/细菌/噬菌体交叉污染，谨防以高拷贝宿主或内源反转录片段污染假组装重叠群。

## 关联概念与延伸阅读

* [病毒组装rnaviralSPAdes与参考引导偏差](病毒组装rnaviralSPAdes与参考引导偏差.md)
* [病毒基因组大型缺失ORF8与宿主核酸剥离](病毒基因组大型缺失ORF8与宿主核酸剥离.md)
* 正文详解：[病毒宏基因组 `de novo` 组装与参考偏差 `rnaviralSPAdes`](../../16-病毒基因组与流行病学实时追踪/01-病毒宏基因组de_novo组装与参考偏差_rnaviralSPAdes.md)