---
title: "顺式模体富集 HOMER 与 GC 背景匹配"
category: "调控与因果"
aliases: ["HOMER", "MEME", "SEA", "motif enrichment", "GC matched background", "CpG bias"]
updated: "2026-12-17"
summary: "目标差异峰若多位于高 GC 的 CpG 岛启动子，拿全基因组背景或均匀背景对照易生假富集；必须用 narrowPeak 真实峰顶统一固定等宽窗口，并用非差异开放峰 -bg + GC 匹配或 MEME SEA --order 1 二核苷酸洗牌对照。"
---

# 顺式模体富集 `HOMER` 与 `GC` 背景匹配

## 一句话定义

**顺式调控模体富集**检验一组差异峰或启动子区域中出现特定转录因子结合基序的频率或打分是否显著高于预期；其可信度的第一生命线是**构造等宽度、等 `GC` 与二核苷酸（`CpG`）特征的严格匹配对照背景**。

## 四大防假阳性准则

| 风险根源 | 造成的伪影 | 标准修复措施 |
|---|---|---|
| **高 GC 启动子 vs 全基因组背景** | `SP1 / KLF / E2F` 等 GC 丰富基序常因底色差距出现假性富集 | 传入同批非差异开放峰 **`-bg`** 并保证 `HOMER` GC 配平，或用 **`MEME SEA --order 1`** 保二核苷酸洗牌对照 |
| **靶区序列远长于背景区间** | 长峰碰撞任何基序的概率成倍拉高 | 由 `.narrowPeak` 第 10 列 summit 用 `bedtools slop` 裁剪等宽窗口（如 **`400 bp`** 并设 `HOMER -size given`） |
| **忽视表达一致性与同族冗余** | 报出在目标组织根本不表达的 TF 家族成员 | 家族聚类归并冗余基序后，交集验证 **同批 RNA-seq 真实表达 TF > 门槛** |

## 延伸阅读

* `HOMER (-bg)` 与 `MEME SEA` 实战指令：[03. 顺式调控模体 PWM 富集与染色质足迹分析 · 第 2、4 节](../../07-转录调控网络剪接与因果推断/03-顺式调控模体PWM富集与染色质足迹分析.md)
* 关联词条：[位置权重矩阵 PWM 与信息含量 Bits](位置权重矩阵PWM与信息含量Bits.md) · [基因调控网络 GRNBoost2 与 GENIE3](基因调控网络GRNBoost2与GENIE3.md)
