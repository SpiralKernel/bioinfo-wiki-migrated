---
title: "短读长 APA 推算：DaPars、QAPA 与 APAlyzer 比较"
aliases: ["DaPars", "QAPA", "APAlyzer", "PDUI", "PAU", "Intronic APA"]
topic: "全长异构体与表观转录"
updated: "2026-12-19"
---

# 短读长 `APA` 推算：`DaPars`、`QAPA` 与 `APAlyzer` 比较

## 一句话本质

在常规短读 `RNA-seq` 上推算 `APA` 存在三路思路：`DaPars`（Xia 2014）靠覆盖深度两段线性拐点做 `de novo` 搜寻（`PDUI`），易被建库 `3'` 衰减斜面误导；`QAPA`（Ha 2018）借 `PolyASite` + `Salmon` 计算抗噪极佳的 `PAU`；`APAlyzer`（Wang & Tian 2020）凭 `PolyA_DB` 兼顾产生截短蛋白的内含子 `IPA`。

## 关联概念与延伸阅读

* [可变多聚腺苷酸化APA近端短UTR逃逸机制](可变多聚腺苷酸化APA近端短UTR逃逸机制.md)
* [长读长直测PolyA加尾信号AAUAAA精准定标](长读长直测PolyA加尾信号AAUAAA精准定标.md)
* 正文详解：[可变多聚腺苷酸化（`APA`）与 `3'` UTR 长度动力学](../../17-全长异构体与表观转录组/04-可变多聚腺苷酸化APA与3端UTR长度动力学算法.md)