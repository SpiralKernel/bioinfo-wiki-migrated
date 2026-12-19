---
title: "端粒基序检测 tidk 与无间隙 CHM13 指标"
aliases: ["tidk", "TTAGGG", "TTTAGGG", "CHM13v2.0", "200 Mb"]
topic: "T2T与泛基因组"
updated: "2026-12-19"
---

# 端粒基序检测 tidk 与无间隙 CHM13 指标

## 一句话本质

达到 T2T（Telomere-to-Telomere）完成度绝不能只看超长 Contig N50：必须验证每一条完整染色体 `Ns = 0` 且借助 `tidk` 在染色体两端末端均检出成百上千份串联端粒重复基序（脊椎动物 `TTAGGG` / 植物典型 `TTTAGGG`）。

## CHM13 里程碑与端粒检出实践

1. **T2T-`CHM13v2.0` 的 `~200 Mb` 增量意义**：补齐了 `GRCh38` 长期空白的全套着丝粒、`13/14/15/21/22` 短臂 `rDNA` 及新增的完整 `Y` 染色体（约人类基因组 8% 暗物质序列，Nurk 等, *Science*, 2022）。
2. **`tidk search` 实践检查**：沿组装每条序列首尾滑窗搜寻规范端粒重复并绘图核对波峰：须警惕假端粒插在染色体中间（ITS, Interstitial Telomeric Sequences）造成的“伪满端粒错觉”，确保双端真正位于物理 `0 kb` 与末端 `L kb` 边缘。

## 关联概念与延伸阅读

* [T2T 混合组装 Verkko 与 hifiasm_UL 策略](T2T混合组装Verkko与hifiasm_UL策略.md)
* [单倍型分相 Trio_HiC 与开关错汉明错](单倍型分相Trio_HiC与开关错汉明错.md)
* [参考迁移 GRCh38 与 CHM13 的 LiftOver 分裂陷阱](参考迁移GRCh38与CHM13的LiftOver分裂陷阱.md)
* 跨章延伸：[T2T 超长组装架构：Verkko / hifiasm 与单倍型定相](../../12-T2T基因组与图泛基因组/01-T2T超长组装架构Verkko与hifiasm单倍型定相.md)
