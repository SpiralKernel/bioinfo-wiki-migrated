---
title: "寡聚 dT 内引发假截断（Intrapriming）陷阱"
aliases: ["Intrapriming", "Internal priming", "Oligo-dT", "A-rich"]
topic: "全长异构体与表观转录"
updated: "2026-12-19"
---

# 寡聚 `dT` 内引发假截断（`Intrapriming`）陷阱

## 一句话本质

反转录使用的 `Oligo(dT)` 引物常在内含子或外显子的基因组连续富 `A` 序列（`8–15 nt`）处中途偷跑退火，生出末端带人工接头的假短截断转录本。生信审计必须把候选 `3'` 末端投影回基因组下游 `20 bp`，若腺苷酸占比 `%A ≥ 60%–75%` 且无典型加尾信号则判为伪造必须剔除。

## 关联概念与延伸阅读

* [全长转录组IsoSeq流程lima与refine去嵌合](全长转录组IsoSeq流程lima与refine去嵌合.md)
* [PacBio_IsoSeq与ONT直接RNA_DRS对比](PacBio_IsoSeq与ONT直接RNA_DRS对比.md)
* 正文详解：[全长 cDNA 建库：`PacBio Iso-Seq`、`ONT` 与内引发偏倚](../../17-全长异构体与表观转录组/01-全长cDNA建库PacBio_IsoSeq与ONT直接RNA反转录偏倚.md)