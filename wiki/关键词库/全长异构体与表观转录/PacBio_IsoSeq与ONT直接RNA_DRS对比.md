---
title: "PacBio Iso-Seq 与 ONT 直接 RNA（DRS）对比"
aliases: ["Iso-Seq", "ONT DRS", "Direct RNA Sequencing", "RNA004", "cDNA"]
topic: "全长异构体与表观转录"
updated: "2026-12-19"
---

# `PacBio Iso-Seq` 与 `ONT` 直接 `RNA (DRS)` 对比

## 一句话本质

`PacBio Iso-Seq (HiFi)` 精度高达 `Q20–Q30+ (> 99.9%)` 最宜精确界定微外显子剪接与等位定相，但因经过反转录与扩增丢失原生态修饰并有 `RT` 伪影；`ONT 直接 RNA (DRS, RNA004)` 零反转录、零扩增直读原分子，既无 `RT` 偏倚又能直测真实 `poly(A)` 尾长度及 `m6A / ψ` 修饰电流。

## 关联概念与延伸阅读

* [全长转录组IsoSeq流程lima与refine去嵌合](全长转录组IsoSeq流程lima与refine去嵌合.md)
* [寡聚dT内引发假截断Intrapriming陷阱](寡聚dT内引发假截断Intrapriming陷阱.md)
* 正文详解：[全长 cDNA 建库：`PacBio Iso-Seq`、`ONT` 与内引发偏倚](../../17-全长异构体与表观转录组/01-全长cDNA建库PacBio_IsoSeq与ONT直接RNA反转录偏倚.md)