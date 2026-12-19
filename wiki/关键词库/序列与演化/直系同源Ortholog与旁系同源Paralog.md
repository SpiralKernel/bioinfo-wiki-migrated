---
title: "直系同源 Ortholog 与旁系同源 Paralog"
category: "序列与演化"
aliases: ["ortholog", "paralog", "hidden paralogy", "RBH", "OrthoFinder", "PAL2NAL", "codon alignment"]
updated: "2026-12-16"
summary: "物种分化分出 Ortholog，基因复制分出 Paralog；受差异拷贝丢失陷阱（Hidden Paralogy）影响，Top BLAST Hit 甚至双向 RBH 仍可错认远古旁系同源；进化分析必须先蛋白对齐再 PAL2NAL 转回密码子。"
---

# 直系同源 `Ortholog` 与旁系同源 `Paralog`

## 一句话定义

**直系同源（Orthologs）**源于**物种形成事件**（共同祖先同一基因随两物种分家），而**旁系同源（Paralogs）**源于**基因复制事件**（分为发生于物种分化前的 `Out-paralog` 与分化后的物种内 `In-paralog`）。

## 同源误判机制与密码子对齐红线

| 误判机制 / 步骤 | 发生原因与后果 | 工程正确路径 |
|---|---|---|
| **`Top BLAST Hit` / 双向 `RBH` 失灵** | 祖先复制成 `A/B` 后，物种 1 丢 `B`、物种 2 丢 `A`，造成 `A1` 与 `B2` 互相成为唯一最优 `RBH`（假直系同源 **Hidden Paralogy**） | 用 **`OrthoFinder`** 联合基因树与物种树拓扑调和（`Duplication–Loss` 推断），或结合共线性位置证据确认 |
| **直接对核酸做 `MSA`** | 插入/缺失易把三联体密码子切断造成伪移码与下游 `dN/dS` 假阳性暴表 | **铁律**：先对蛋白用 **`MAFFT (L-INS-i)`** 对齐，再用 **`PAL2NAL`** 严密回映为无移码密码子比对 |
| **`trimAl` 过度暴剪** | 如 `-strict` 过度剔除高变区但有益演化位点，削弱系统发育信号 | 温和按比对空位分布裁剪（如 `-automated1`），并检查保留位点比例 |

## 高频误区与坑点

1. **把“相似性最高”当成“演化亲缘最近 / 严格 1-to-1 直系同源”**：高拷贝旁系同源在基因转换或进化速率不均等时（长枝加速），序列一致性常常低于保守旁系，绝不能单凭 `identity %` 定亲疏。
2. **用多拷贝 `Paralog` 混充单拷贝基石去构建物种发育树**：单基因复制树记录的是复制历史而非物种分化节点（须选严格单拷贝正交群或用 `ASTRAL-Pro` 处理多拷贝基因树）。

## 延伸阅读

* 差异丢失图谱与 `MAFFT + PAL2NAL + OrthoFinder` 流水线：[01. 双序列与多序列比对及远缘同源检索 · 第 3、4 节](../../06-序列比对组装与分子演化/01-双序列与多序列比对及远缘同源检索.md)
* 关联词条：[BLAST 的 E 值与 BLOSUM 和 HMMER 检索](BLAST的E值与BLOSUM和HMMER检索.md) · [动态规划比对 NW 与 SW 及仿射空位](动态规划比对NW与SW及仿射空位.md)
