---
title: "病毒组装 rnaviralSPAdes 与参考引导偏差"
aliases: ["rnaviralSPAdes", "coronaSPAdes", "Reference Bias", "De novo viral assembly"]
topic: "病毒基因组与流行病"
updated: "2026-12-19"
---

# 病毒组装 `rnaviralSPAdes` 与参考引导偏差

## 一句话本质

单线性参考引导比对在核苷酸一致性低于 `75%–80%` 或面对大缺失/插入时会产生丢包或参考填充假象（`Reference Bias`）。`rnaviralSPAdes / coronaSPAdes` 针对深度相差万倍的 RNA 准种重构 De Bruijn 气泡折叠，并借病毒保守蛋白 `HMM` 图拓扑跨越断裂缝合完整新病毒基因组。

## 关联概念与延伸阅读

* [病毒基因组大型缺失ORF8与宿主核酸剥离](病毒基因组大型缺失ORF8与宿主核酸剥离.md)
* [宏病毒组准种覆盖度与Kraken2去污](宏病毒组准种覆盖度与Kraken2去污.md)
* 正文详解：[病毒宏基因组 `de novo` 组装与参考偏差 `rnaviralSPAdes`](../../16-病毒基因组与流行病学实时追踪/01-病毒宏基因组de_novo组装与参考偏差_rnaviralSPAdes.md)