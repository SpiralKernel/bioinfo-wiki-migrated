---
title: "长读长原生修饰 5mCG 与 Dorado MM / ML 标签"
aliases: ["Dorado", "5mCG_5hmCG", "MM Tag", "ML Tag", "modBAM", "IPD"]
topic: "T2T与泛基因组"
updated: "2026-12-19"
---

# 长读长原生修饰 5mCG 与 Dorado MM / ML 标签

## 一句话本质

无需破坏脆弱分子的亚硫酸氢盐处理，`ONT Dorado` 离子电流或 `PacBio HiFi IPD` 动力学可直接从未扩增原生 DNA 读出 `5mC / 5hmC / 6mA`，并无损封存在标准 BAM 的 **`MM`（相对跳过间隔索引）** 与 **`ML`（0–255 概率字节）** 标签中。

## 编码规范与防丢标签红线

1. **`MM` 与 `ML` 精确定义**：`MM:Z:C+m?,...` 记录基准碱基、链向与每次跳过未修饰同字母数；`ML:B:C,...` 按 8 位无符号整数 `0–255` 编码修饰后验概率（例如 **`0.80` 对应 `ML = 204`**，计算式 $p \approx \text{ML}/255$）。
2. **格式转码全链保存**：从 `unaligned modBAM` 重比对时，必须经过 **`samtools fastq -T "*" | minimap2 -y ...`**，否则旧工具默认剥光头部备注会令所有辛辛苦苦测出的表观信息彻底清空！
3. **严格剥离 `5mC` 与 `5hmC`**：脑神经元组织跑 `5mCG_5hmCG` 时不可把 `C+h` 活跃去甲基化信号错误合并算入抑制型 `C+m`。

## 关联概念与延伸阅读

* [碱基修饰堆积 modkit 阈值与单倍型 ASM](碱基修饰堆积modkit阈值与单倍型ASM.md)
* [染色质纤维 Fiber_seq 的 6mA 足迹与暗区可及](染色质纤维Fiber_seq的6mA足迹与暗区可及.md)
* 跨章延伸：[长读长原生表观修饰：5mC / 6mA 与 Fiber-seq 解码](../../12-T2T基因组与图泛基因组/03-长读长原生表观修饰5mC_6mA与FiberSeq解码.md)
