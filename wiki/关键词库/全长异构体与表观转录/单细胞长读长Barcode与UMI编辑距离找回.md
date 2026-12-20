---
title: "单细胞长读长 Barcode 与 UMI 编辑距离找回"
aliases: ["Cell Barcode", "Whitelist", "Edit Distance", "wf-single-cell", "FLAMES", "UMI"]
topic: "全长异构体与表观转录"
updated: "2026-12-19"
---

# 单细胞长读长 `Barcode` 与 `UMI` 编辑距离找回

## 一句话本质

直接用零容错精确匹配读取 `10x` 长读长 `16 bp` 细胞条码与 `UMI` 会丢失绝大多数带轻微错误或滑移的分子。生信标准流（`wf-single-cell / FLAMES / IsoQuant`）利用同批短读长产出的高可信真实细胞白名单按编辑距离 `Edit Distance ≤ 1–2` 靶向召回条码，并作定向 `UMI` 合并防虚高定量。

## 关联概念与延伸阅读

* [串联单细胞长读长MAS_IsoSeq与Kinnex扩增](串联单细胞长读长MAS_IsoSeq与Kinnex扩增.md)
* [异构体切换IsoformSwitching掩盖基因均值](异构体切换IsoformSwitching掩盖基因均值.md)
* 正文详解：[单细胞全长异构体：`MAS-ISO-seq / Kinnex` 与异构体切换](../../17-全长异构体与表观转录组/03-单细胞全长异构体测序MAS_IsoSeq_Kinnex与转换检验.md)