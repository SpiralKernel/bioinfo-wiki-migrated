---
title: "串联单细胞长读长：MAS-ISO-seq 与 Kinnex 扩增"
aliases: ["MAS-ISO-seq", "PacBio Kinnex", "Al'Khafaji 2023", "cDNA concatenation", "skera"]
topic: "全长异构体与表观转录"
updated: "2026-12-19"
---

# 串联单细胞长读长：`MAS-ISO-seq` 与 `Kinnex` 扩增

## 一句话本质

单细胞 `cDNA` 均长仅 `~1.0–1.5 kb`，单测极其浪费 `15–20 kb` 的 `PacBio HiFi` 读长窗口。`MAS-ISO-seq`（Al’Khafaji 等, *Nat Biotechnol* 2023；商业化为 **`PacBio Kinnex`**）编程将 `8–16` 条 cDNA 串联拼车读出后再由 `skera` 拆解还原，令单细胞全长通量暴力暴涨 **`12–32×`**。

## 关联概念与延伸阅读

* [单细胞长读长Barcode与UMI编辑距离找回](单细胞长读长Barcode与UMI编辑距离找回.md)
* [异构体切换IsoformSwitching掩盖基因均值](异构体切换IsoformSwitching掩盖基因均值.md)
* 正文详解：[单细胞全长异构体：`MAS-ISO-seq / Kinnex` 与异构体切换](../../17-全长异构体与表观转录组/03-单细胞全长异构体测序MAS_IsoSeq_Kinnex与转换检验.md)