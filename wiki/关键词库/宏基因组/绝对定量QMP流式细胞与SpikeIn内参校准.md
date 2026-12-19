---
title: "绝对定量 QMP 流式细胞与 SpikeIn 内参校准"
category: "宏基因组"
aliases: ["QMP", "quantitative microbiome profiling", "flow cytometry", "spike-in", "microbial load"]
updated: "2026-12-17"
summary: "当干预使总菌载量掉 5 倍 (1e10 -> 2e9 cells/g) 时，拟杆菌相对占比从 40% 看似升到 60%，乘以负荷后其实从 4.0e9 暴跌 70% 至 1.2e9；必须配合流式 QMP 或外源 Spike-in 还原绝对数量。"
---

# 绝对定量 `QMP` 流式细胞与 `SpikeIn` 内参校准

## 一句话定义

**绝对微生物组定量（`QMP` / `Spike-in`）** 将可匹配口径的相对组成比例乘上独立测得的总负荷（或借提取前投入的外源内参反推），揭示菌群净载量的真实变化。

## 方向完全逆转经典手算

设用药前总菌负荷 $= 1.0 \times 10^{10}\text{ cells/g}$，用药后总负荷大幅萎缩 **`5` 倍**降至 $2.0 \times 10^{9}\text{ cells/g}$：
* **只看相对比例（假结论！）**：拟杆菌属 `40% → 60%`（增 `20` 百分点、相对增幅 **`+50%`**）；梭菌属 `40% → 20%`；
* **还原 `QMP` 净载量（$\text{Rel} \times \text{Load}$）**：
  * 拟杆菌属：$0.40\times 10^{10} = \mathbf{4.0\times 10^9} \longrightarrow \mathbf{1.2\times 10^9\text{ cells/g}}$（**实际净载量暴跌 `-70%`**；注：仅净载量无法直接推知内在抗杀伤速率！）；
  * 梭菌属：$4.0\times 10^9 \longrightarrow \mathbf{4.0\times 10^8}$ （真实暴跌 **`-90%`**！）。

## 口径匹配与内参限制（必看！）

1. **流式计数 `QMP`**：`Relative × Load` 要求分母口径一致——若总负荷是流式 `cells/g`，相对表必须是经过长度/拷贝校正的**细胞比例**（如 `MetaPhlAn4` 单拷贝估计，而非受长度/拷贝偏斜的原始读数；`16S qPCR` 则测的是拷贝数而非直接细胞数！）。
2. **外源定量 `Spike-in` 内参**：**纯 DNA 内参无法校准细胞裂解效率**，而整细胞内参亦不能自动抵消不同目标菌与内参菌之间的抽提回收率差异，换算前需确认 `spike_reads > 0` 并已统一特征口径。

## 延伸阅读

* 逆转公式与 `Spike-in` R 校准脚本：[06. 微生物组实验设计：绝对定量内参、去污染与稳健整合 · 第 1、4 节](../../09-宏基因组与微生物组全流程/06-微生物组实验设计绝对定量内参去污染与稳健整合.md)
* 关联词条：[核糖体 16S 拷贝数偏差与试剂盒污染 Decontam](核糖体16S拷贝数偏差与试剂盒污染Decontam.md) · [低生物量污染 RIDE 规范与 Mock 群落质控](低生物量污染RIDE规范与Mock群落质控.md) · [批次矫正 MMUPHin 与 16S 功能推断 PICRUSt2 边界](批次矫正MMUPHin与16S功能推断PICRUSt2边界.md)
