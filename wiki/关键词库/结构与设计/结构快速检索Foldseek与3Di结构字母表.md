---
title: "结构快速检索 Foldseek 与 3Di 结构字母表"
category: "结构与设计"
aliases: ["Foldseek", "3Di", "structural alphabet", "AFDB", "structure alignment"]
updated: "2026-12-17"
summary: "Foldseek 利用 20 个离散 3Di 状态对每个残基及其基于虚拟中心定义的空间最近邻几何做有损离散编码，并套用 MMseqs2 引擎比对，在基准测试中相比 Dali/TM-align 提速 4–5 个数量级。"
---

# 结构快速检索 `Foldseek` 与 `3Di` 结构字母表

## 一句话定义

**`Foldseek`** 通过离散结构编码将三维坐标检索转化成高速离散字母串比对问题，使研究团队能够在秒级时间跨度上以结构相似性扫遍整个 `AFDB / PDB / ESMAtlas` 数亿结构宇宙。

## `3Di` 字母表核心机制与防误判红线

* **为什么不是简单拿 $\phi/\psi$ 一维编码？** 因为仅靠主链自身局部二面角只能识别出是螺旋还是折叠，却丢失了长距离折叠臂互相咬合的**三级空间邻域（Tertiary contact）**！`Foldseek` 为每个残基定义**三维虚拟中心（Virtual center）**寻找空间最近接触邻居，将其 10 维相对位置几何特征**有损离散化**成 `20` 个 **`3Di`** 字母，并行搭配 `AA` 矩阵跑 `MMseqs2` 预过滤与局部比对（论文基准测试比传统 `TM-align/DALI` 快 `4–5` 个数量级，实际耗时视数据库与硬件规模而定）！
* **筛选结构同源候选铁律**：跑 `--alignment-type 2`（`3Di+AA`）时务必区分 `qtmscore`（按查询归一化）、`ttmscore`（按目标归一化）与 `alntmscore`，配合 **`E-value < 1e-3`** 与 **双向覆盖度 `qcov, tcov` (`-c 0.7 --cov-mode 0`)** 核查（若改 `--alignment-type 1` 则 `evalue` 含义改变不可沿用该阈！），严防短模体凑出低 E 值，且结构相似候选仍需演化/功能独立验证！

## 延伸阅读

* `Foldseek easy-search` 实操模板：[03. 蛋白语言模型 ESM 与百万级结构检索 Foldseek · 第 3、4 节](../../08-蛋白质结构预测与功能设计/03-蛋白语言模型ESM与百万级结构检索Foldseek.md)
* 关联词条：[结构相似性度量 RMSD 与 TM-score](结构相似性度量RMSD与TM_score.md) · [BLAST 的 E 值与 BLOSUM 和 HMMER 检索](../序列与演化/BLAST的E值与BLOSUM和HMMER检索.md)
