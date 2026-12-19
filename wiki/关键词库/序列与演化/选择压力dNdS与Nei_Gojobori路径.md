---
title: "选择压力 dNdS 与 Nei-Gojobori 路径"
category: "序列与演化"
aliases: ["dN/dS", "omega", "Nei-Gojobori", "purifying selection", "positive selection", "Kryazhimskiy Plotkin"]
updated: "2026-12-16"
summary: "Nei-Gojobori 按单突变非终止邻近数计算 S 与 N（TTT: S=1/3, N=8/3；ATG: S=0, N=3），ω<1 纯化、ω=1 中性、ω>1 正选择；严禁对单一群体内 SNP 多态性数据直接算 dN/dS。"
---

# 选择压力 `dN/dS` 与 `Nei–Gojobori` 路径

## 一句话定义

**`dN/dS`（记作 $\omega$）** 比较编码序列上实际发生的非同义替换率与中性基准同义替换率之比，用于推断蛋白在物种分化历程中承受纯化（$\omega < 1$）、中性（$\omega = 1$）还是适应性正选择（$\omega > 1$）。

## 密码子算例与最易踩红线边界

* **密码子计数实例**（只统计非终止单步突变）：
  * `ATG` $\implies$ $S = \mathbf{0},\; N = \mathbf{3}$；
  * `TTT` $\implies$ $S = \mathbf{1/3},\; N = \mathbf{8/3}$；
  * `CTG` $\implies$ $S = \mathbf{4/3},\; N = \mathbf{5/3}$。
* **整段对齐例子**：$p_S = 0.20, p_N = 0.02$ 按未舍入 $d_S = 0.232616, d_N = 0.020272$ 相除得 $\omega = \mathbf{0.0871}$（`0.087146`，强烈纯化选择）。

| 误用场景 | 为何彻底失效 | 正确替代方案 |
|---|---|---|
| **单物种“群体内个体 SNP”算 $\omega > 1$** | Kryazhimskiy & Plotkin (2008) 证实群体内多态未达固定态时，$\omega$ 与选择强度并不保单调 | 群内选择用 **`Tajima's D / iHS / XP-CLR`**；结合群间分化用 **`McDonald–Kreitman (MK)` 检验** |
| **只拿全长基因平均 $\omega$ 当没有正选择证据** | `5` 个（`1%`）正选择活性位点（$\omega = 5$）会被 **`495` 个（`99%`）** 保守骨架（$\omega = 0.05$）平摊成位点算术均值 **`0.0995` (`~0.10`)** | 改用允许位点与分枝分层的 **枝–位点模型**（`codeml` Model A） |

## 延伸阅读

* `Nei–Gojobori` 完整推导与防雷指南：[06. 分子演化选择压力 dN/dS 与基因家族扩张 · 第 1 节](../../06-序列比对组装与分子演化/06-分子演化选择压力dNdS与基因家族扩张.md)
* 关联词条：[PAML codeml 枝位点检验与 MSA 假阳性](PAML_codeml枝位点检验与MSA假阳性.md) · [全基因组复制 WGD 与 Ks 饱和失真](全基因组复制WGD与Ks饱和失真.md)
