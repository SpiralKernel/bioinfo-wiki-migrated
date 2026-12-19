---
title: "建图流程 Minigraph-Cactus 与 PGGB 无参对比"
aliases: ["Minigraph-Cactus", "PGGB", "wfmash", "seqwish", "DAG"]
topic: "T2T与泛基因组"
updated: "2026-12-19"
---

# 建图流程 Minigraph-Cactus 与 PGGB 无参对比

## 一句话本质

**`Minigraph-Cactus`**（Hickey 等, *Nat Biotechnol*, 2024）以指定参考为中心渐进建图，严格强制有向无环（DAG）以保证与 `vg giraffe` 及传统坐标投射极佳兼容；**`PGGB`**（Garrison 等, *Nat Methods*, 2024）基于全对全 `wfmash+seqwish+smoothxg` 建图，保留复杂倒位环路、完全消除参考偏倚，但处理超重复毛球节点须谨慎。

## 两大建图框架技术权衡

| 对比维度 | `Minigraph-Cactus`（DAG 参考主导） | `PGGB`（全对全无偏） |
|---|---|---|
| **建图算法** | `minigraph` 先挂载 `≥50 bp` SV 骨架 $\to$ `Cactus` 补充碱基 SNP/Indel | `wfmash` 全两两比对 $\to$ `seqwish` 诱导变图 $\to$ `smoothxg` 1D 拉直 |
| **环路（Cycles）策略** | 裁剪高重复及反向回环，强制输出严格有向无环图 | **原汁原味保留有向倒位环与串联折叠自环** |
| **临床人群图实践** | 适合直接投射 `CHM13 / GRCh38` 传统 `VCF` 与极速短读比对 | 极度适合极多态无参考偏向物种演变及近缘结构重构解剖 |

## 关联概念与延伸阅读

* [泛基因组图拓扑 GFA 格式与 rGFA 坐标系](泛基因组图拓扑GFA格式与rGFA坐标系.md)
* [参考偏倚消除与单倍型路径压缩边界](参考偏倚消除与单倍型路径压缩边界.md)
* [图比对器 vg_giraffe 与 GraphAligner 长读长映射](图比对器vg_giraffe与GraphAligner长读长映射.md)
* 跨章延伸：[图泛基因组构建：Minigraph-Cactus vs PGGB 与图拓扑](../../12-T2T基因组与图泛基因组/04-图泛基因组构建MinigraphCactus与PGGB拓扑.md)
