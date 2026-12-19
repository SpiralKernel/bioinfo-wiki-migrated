---
title: "动态规划比对 NW 与 SW 及仿射空位"
category: "序列与演化"
aliases: ["Needleman-Wunsch", "Smith-Waterman", "dynamic programming", "affine gap penalty", "Gotoh"]
updated: "2026-12-16"
summary: "Needleman-Wunsch 做全长全局对齐并允许负值；Smith-Waterman 通过置零地板捕获局部高相似结构域（如 GATC vs AT 得峰值 4）；实际比对必用仿射空位罚分防止把单一长插缺拆成碎片。"
---

# 动态规划比对 `NW` 与 `SW` 及仿射空位

## 一句话定义

**`Needleman–Wunsch`（全局）**强制把两条序列从头到尾完整拉齐，而 **`Smith–Waterman`（局部）**通过在递推状态中加入 `0` 下限实现“随处起止、专抓局部保守片段”；**仿射空位罚分**则将“开启空位”与“延伸空位”区别定价以符合真实生物插缺机制。

## 算法状态对照与关键边界

| 算法 | 初始化与截零 | 回溯起点 | 适用情景 |
|---|---|---|---|
| **`Needleman–Wunsch` (全局)** | 首行/列按空位累加为负；允许负分 | 固定从右下角 $(m, n)$ 回到 $(0, 0)$ | 等长直系同源基因/蛋白全长精确比对 |
| **`Smith–Waterman` (局部)** | 首行/列全 `0`；$\max(0, \dots)$ 防负分拖累 | 整表最高分处回溯至首个 `0`（例 `GATC` vs `AT` 截出峰值 `4`） | **跨长度/多结构域蛋白局部同源搜索** |
| **线性 vs 仿射空位** | 线性 $k\cdot d$；仿射 $g_{\text{open}} + k\cdot g_{\text{extend}}$（部分软件记作 $g_{\text{open}} + (k-1)\cdot g_{\text{extend}}$） | Gotoh 三矩阵联动追踪 `M / I_x / I_y` | 真核外显子内含子或单次大型 Indel 事件惩罚更重于开端、更轻于延伸 |

## 高频误区与坑点

1. **拿全局比对去搜包含多结构域的远缘全蛋白**：非同源长侧翼积累成百上千空位负分，会把局部高度保守的激酶催化域全部淹没。
2. **用错配与线性小罚分硬跑长空位**：会把一次连续 `15 bp` 缺失强行扯成好几个带单碱基错配的破碎片段，干扰下游剪切与位点识别。

## 延伸阅读

* `NW / SW` 完整 $4\times 4$ 手算得分表与 Gotoh 仿射原理：[01. 双序列与多序列比对及远缘同源检索 · 第 1 节](../../06-序列比对组装与分子演化/01-双序列与多序列比对及远缘同源检索.md)
* 关联词条：[BLAST 的 E 值与 BLOSUM 和 HMMER 检索](BLAST的E值与BLOSUM和HMMER检索.md) · [直系同源 Ortholog 与旁系同源 Paralog](直系同源Ortholog与旁系同源Paralog.md)
