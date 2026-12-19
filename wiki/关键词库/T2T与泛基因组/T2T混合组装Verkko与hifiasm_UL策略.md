---
title: "T2T 混合组装 Verkko 与 hifiasm --ul 策略"
aliases: ["Verkko", "hifiasm --ul", "ONT Ultra-Long", "PacBio HiFi", "T2T Assembly"]
topic: "T2T与泛基因组"
updated: "2026-12-19"
---

# T2T 混合组装 Verkko 与 hifiasm --ul 策略

## 一句话本质

无间隙 T2T 二倍体组装需要 `PacBio HiFi`（`15–20 kb, Q30`）先构建高保真序列分叉图，再用 `ONT Ultra-Long`（`N50 ≥ 100 kb`）一口跨过 `HOR / rDNA` 串联巨型重复把断点彻底连接：`Verkko` 偏向自动化 de Bruijn + 拓扑穿透，`hifiasm --ul` 则走紧凑高速弦图一并耦合分相。

## 架构对比与选型要点

| 组装引擎 | 构图底座 | 超长 ONT 穿图与分相模式 |
|---|---|---|
| **`Verkko`**（Rautiainen 等, *Nat Biotechnol*, 2023） | 多重 de Bruijn Unitig Graph (MBG) | 对齐 ONT UL 解开复杂多倍或串联微环，原生支持 Trio / Hi-C 及单倍型自动气泡疏通 |
| **`hifiasm --ul`**（Cheng 等, *Nat Methods*, 2024） | 全内存精确重叠 String Graph | 单一命令直接融合 `--ul` ONT、`--h1/--h2` Hi-C 或 `yak` 双亲 $k$-mer，极速紧凑 |

## 关联概念与延伸阅读

* [单倍型分相 Trio_HiC 与开关错汉明错](单倍型分相Trio_HiC与开关错汉明错.md)
* [端粒基序检测 tidk 与无间隙 CHM13 指标](端粒基序检测tidk与无间隙CHM13指标.md)
* [组装质控 Merqury_QV 公式与 Flagger 折叠识别](组装质控Merqury_QV公式与Flagger折叠识别.md)
* 跨章延伸：[T2T 超长组装架构：Verkko / hifiasm 与单倍型定相](../../12-T2T基因组与图泛基因组/01-T2T超长组装架构Verkko与hifiasm单倍型定相.md)
