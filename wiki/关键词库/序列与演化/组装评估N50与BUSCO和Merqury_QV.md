---
title: "组装评估 N50 与 BUSCO 和 Merqury QV"
category: "序列与演化"
aliases: ["N50", "L50", "NG50", "BUSCO", "Merqury", "QV", "Hi-C contact map"]
updated: "2026-12-16"
summary: "N50 仅衡量连续长度分布（[40,30,20,10] 得 N50=30, L50=2），极易被假嵌合硬连虚高；完整评估必合看 BUSCO 单拷贝/重复比、Merqury k-mer QV（40=10^-4, 60=10^-6）与 Hi-C 热图。"
---

# 组装评估 `N50` 与 `BUSCO` 和 `Merqury QV`

## 一句话定义

**`N50` / `L50`** 仅仅是描述组装片段长度分布的中位加权统计量，**绝对不能证明拼接正确或无缺失**；严谨的现代基因组组装质控必须合用 **`BUSCO` 基因空间完整度**、**`Merqury` 无参考 $k$-mer `QV`** 及 **`Hi-C` 交互矩阵热图**四维验证。

## `[40, 30, 20, 10]` 算例与四维真值表

* **`N50 / L50` 算例**：总长 `100 Mb`（半数线 `50 Mb`）$\to$ 第 1 条 `40 < 50`，前两条 `40+30=70 >= 50` $\implies$ **`N50 = 30 Mb, L50 = 2`**。若强行错拼 `40` 与 `30` 成一条假嵌合体 `[70, 20, 10]`，则 `N50` 暴涨至 `70 Mb`！
* **`Merqury QV` 换算**：先由汇编独有 $k$-mer 比例估计 $\hat{e} = 1 - (1 - K_{\text{only}}/K_{\text{asm}})^{1/k}$，代入 $\mathrm{QV}=-10\log_{10}(\hat{e})$ $\implies$ **`QV 40 = 10⁻⁴`**、**`QV 50 = 10⁻⁵`**、**`QV 60 = 10⁻⁶`**。

| 异常指纹 | 背后隐藏的真实故障 | 纠偏操作 |
|---|---|---|
| **高 `N50` 但 `Hi-C` 热图现蝴蝶结 / 对角断裂** | 跨染色体错拼嵌合体或大片段倒位错误 | 用 `Juicebox / PretextView` 手工切开纠正后重新 `scaffolding` |
| **`BUSCO Duplicated` 异常 `> 5–10%`（无近期 WGD）** | 未彻底去冗余的杂合次单倍型（false haplotigs） | 复查 `Merqury` 2-copy 冗余峰并调整 `purge_dups` 或改跑 `Hi-C` 拆相 |
| **`BUSCO Fragmented/Missing` 高且 `QV < 35`** | 残余长读长 `Indel` 造成大范围移码断蛋白 | 用同批高精 HiFi / 短读长做 `NextPolish / Pilon / DeepPolisher` 精修抛光 |

## 延伸阅读

* `BUSCO / Merqury` 命令行质检骨架：[02. 索引结构 BWT 与从头基因组组装评估 · 第 3、4 节](../../06-序列比对组装与分子演化/02-索引结构BWT与从头基因组组装评估.md)
* 关联词条：[de Bruijn 图与 OLC 及三代单倍型分相](deBruijn图与OLC及三代单倍型分相.md) · [三代单分子长读长测序原理](../../01-测序技术与基因组变异/02-三代单分子长读长测序原理.md)
