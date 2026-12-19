---
title: "BLAST 的 E 值与 BLOSUM 和 HMMER 检索"
category: "序列与演化"
aliases: ["BLAST", "E-value", "Bit-score", "BLOSUM62", "PAM250", "MMseqs2", "DIAMOND", "HMMER"]
updated: "2026-12-16"
summary: "E-value = K*m_eff*n_eff*e^(-λS) 随有效搜索空间 n_eff 线性放大，计分体系与同一比对固定时 Bit-score 跨库更稳定；BLOSUM 数字越小越搜远亲（与 PAM 刚好反向）；极远缘域检索首选 Profile HMM (HMMER3)。"
---

# `BLAST` 的 `E` 值与 `BLOSUM` 和 `HMMER` 检索

## 一句话定义

**`E-value`** 衡量给定当前数据库规模下纯粹靠随机撞出同等得分的期望假阳性次数，**`BLOSUM / PAM`** 刻画不同演化距离下的残基替换对数优势得分，而 **`HMMER3`** 则借多序列比对生成的位点特异 Profile HMM 捕捉远超单条序列极限的保守模式。

## 得分尺度 & 同源搜索引擎谱系

| 工具 / 参数 | 核心规律 | 最常被搞反的硬坑 |
|---|---|---|
| **`E-value` vs `Bit-score`** | $E = m_{\text{eff}}\cdot n_{\text{eff}}\cdot 2^{-S_{\text{bit}}}$ | **有效搜索空间越大 `E` 值越大**（同一条比对在 `nr` 里的 `E` 远大于 `Swiss-Prot`，而 `Bit-score` 固定不变）；仅凭低 `E` 值忽略序列覆盖度会被 `30 aa` 短域骗过 |
| **`BLOSUM` vs `PAM`** | `BLOSUM62`（62% 聚类）；`PAM250`（250 PAM 距离） | 两者**数字大小方向正反**：搜更远缘的远亲蛋白时，要选更**小**的 `BLOSUM45` 或更**大**的 `PAM250` |
| **`BLAST / DIAMOND / MMseqs2 / HMMER`** | `DIAMOND/MMseqs2` 提速百至万倍；`HMMER` 灵敏度登顶 | 搜远缘转录因子或 Pfam 保守域若只跑普通单序列 `blastp`，极易漏检一半同源家族成员 |

## 高频误区与坑点

1. **拿 `E-value < 1e-5` 不看覆盖度直接当全长同源**：两条仅共享 10% 长度常见 ATP 结合域或锌指域的无关蛋白即可给出极小 `E-value`，聚簇或搜全长同源时必须联合检查双向覆盖度（如在 `MMseqs2` 中用 `--cov-mode 0` 设双向覆盖 >= 50%–80%；搜局部结构域则按单侧覆盖口径）。
2. **用 `blastn / megablast` 搜索跨物种百百万年前分化的远缘编码区**：核酸第三位密码子已彻底饱和，远缘跨物种必须先翻译成蛋白跑 **`blastp / tblastn / mmseqs`**。

## 延伸阅读

* 公式推演与 `HMMER3 / MMseqs2` 实战指令：[01. 双序列与多序列比对及远缘同源检索 · 第 2、4 节](../../06-序列比对组装与分子演化/01-双序列与多序列比对及远缘同源检索.md)
* 关联词条：[动态规划比对 NW 与 SW 及仿射空位](动态规划比对NW与SW及仿射空位.md) · [直系同源 Ortholog 与旁系同源 Paralog](直系同源Ortholog与旁系同源Paralog.md)
