---
title: "全长转录组 Iso-Seq 流程：lima 与 refine 去嵌合"
aliases: ["PacBio Iso-Seq", "lima", "isoseq refine", "FLNC", "Pychopper"]
topic: "全长异构体与表观转录"
updated: "2026-12-19"
---

# 全长转录组 `Iso-Seq` 流程：`lima` 与 `refine` 去嵌合

## 一句话本质

`PacBio HiFi` 原始序列不能直接入库。`lima --isoseq` 先验证并剥除 `5'` TSO 与 `3'` oligo-dT 双端扩增接头确认完整 `FL` 读段，再经 `isoseq refine --require-polya` 剔除拖尾并切离双分子粘连人工嵌合（`Concatemer`），输出方向严格锁定且结构可靠的 `FLNC` 全长读段（ONT 对应为 `Pychopper`）。

## 关联概念与延伸阅读

* [寡聚dT内引发假截断Intrapriming陷阱](寡聚dT内引发假截断Intrapriming陷阱.md)
* [PacBio_IsoSeq与ONT直接RNA_DRS对比](PacBio_IsoSeq与ONT直接RNA_DRS对比.md)
* 正文详解：[全长 cDNA 建库：`PacBio Iso-Seq`、`ONT` 与内引发偏倚](../../17-全长异构体与表观转录组/01-全长cDNA建库PacBio_IsoSeq与ONT直接RNA反转录偏倚.md)