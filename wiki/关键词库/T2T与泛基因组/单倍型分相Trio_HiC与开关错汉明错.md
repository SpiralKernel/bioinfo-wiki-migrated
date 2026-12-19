---
title: "单倍型分相 Trio / Hi-C 与开关错（Switch）vs 汉明错（Hamming）"
aliases: ["Switch Error", "Hamming Error", "Trio Binning", "yak", "Hi-C Phasing"]
topic: "T2T与泛基因组"
updated: "2026-12-19"
---

# 单倍型分相 Trio / Hi-C 与开关错（Switch）vs 汉明错（Hamming）

## 一句话本质

`Switch Error` 只计算相邻杂合位点翻转一次的局部切换比例，而 `Hamming Error` 统计整条染色体亲本归属出错的全局百分比——哪怕全程中间只发生 `1` 次单点开关错，`Switch Error ≈ 0.01%`，也能导致后半条染色体完全颠倒使 **`Hamming Error` 瞬间飙到 `50%`**！

## 指标差异与长程锚定防线

1. **经典悖论数字对照**：整条染色体含 `10,000` 个杂合 SNP，只在正中第 `5,000` 位切换一次 $\implies \text{Switch} = 1 / 9{,}999 \approx \mathbf{0.01\%}$，$\text{Hamming} = 5{,}000 / 10{,}000 = \mathbf{50\%}$。
2. **两路定相锚定手段**：
   * **`Trio Binning`（双亲 `yak` $k$-mer）**：全局天然绝不发生跨段 50/50 倒转，但无法覆盖双亲大段纯合共有区；
   * **`Hi-C`（`hifiasm --h1/--h2`）**：无需双亲样本，依靠同一物理染色体内强 `cis` 空间三维互作把全局 `Hamming` 压低至 `< 1%`。

## 关联概念与延伸阅读

* [T2T 混合组装 Verkko 与 hifiasm_UL 策略](T2T混合组装Verkko与hifiasm_UL策略.md)
* [端粒基序检测 tidk 与无间隙 CHM13 指标](端粒基序检测tidk与无间隙CHM13指标.md)
* [碱基修饰堆积 modkit 阈值与单倍型 ASM](碱基修饰堆积modkit阈值与单倍型ASM.md)
* 跨章延伸：[T2T 超长组装架构：Verkko / hifiasm 与单倍型定相](../../12-T2T基因组与图泛基因组/01-T2T超长组装架构Verkko与hifiasm单倍型定相.md)
