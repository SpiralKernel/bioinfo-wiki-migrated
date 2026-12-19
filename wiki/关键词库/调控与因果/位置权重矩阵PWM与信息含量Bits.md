---
title: "位置权重矩阵 PWM 与信息含量 Bits"
category: "调控与因果"
aliases: ["PWM", "PFM", "PPM", "information content", "bits", "sequence logo", "log-odds"]
updated: "2026-12-17"
summary: "由 PFM 归一化得概率 PPM，再按背景频率取对数比得 PWM；香农信息含量 IC=2+Σp*log2(p) 给出保守位 2.0 bits、二态等频简并 1.0 bits、均匀随机 0.0 bits；背景 GC 决定同片段打分高低。"
---

# 位置权重矩阵 `PWM` 与信息含量 `Bits`

## 一句话定义

**位置权重矩阵（`PWM`）**用对数似然比 $\log_2(p_{i,b}/q_b)$ 刻画转录因子在结合位点每一碱基位置上对 `A/C/G/T` 的相对结合偏好，而 **信息含量（`IC`, bits）** 则度量该位置相对彻底随机有多强的序列保守度。

## 手算公式与关键性质

$$
\mathrm{IC}_i = 2 + \sum_{b \in \{A,C,G,T\}} p_{i,b} \log_2 p_{i,b}, \qquad W_{i,b} = \log_2 \frac{p_{i,b}}{q_b}.
$$

* **Logo 高度标尺**（取 $\epsilon=0, 0\log_2 0 = 0$，相对均匀分布 $2-H$；非均匀背景用 $D_{\mathrm{KL}}(p_i \parallel q)$）：绝对保守位（`[1,0,0,0]`）$\implies \mathbf{2.00\text{ bits}}$；50/50 简并位（`A/G`）$\implies \mathbf{1.00\text{ bits}}$；均匀 4 碱基 $\implies \mathbf{0.00\text{ bits}}$。
* **背景依赖性**：若某位 $p_{i,G}=0.80$，在 AT 丰富背景 ($q_G=0.20$) 下得分 $\mathbf{+2.00}$，但在高 GC 启动子区 ($q_G=0.35$) 下仅得分 $\mathbf{+1.19}$——背景碱基分布必须匹配待扫区域底色！

## 延伸阅读

* 矩阵转换演示与打分对比：[03. 顺式调控模体 PWM 富集与染色质足迹分析 · 第 1 节](../../07-转录调控网络剪接与因果推断/03-顺式调控模体PWM富集与染色质足迹分析.md)
* 关联词条：[顺式模体富集 HOMER 与 GC 背景匹配](顺式模体富集HOMER与GC背景匹配.md) · [ATAC 足迹分析 TOBIAS 与 Tn5 偏倚校正](ATAC足迹分析TOBIAS与Tn5偏倚校正.md)
