---
title: "单细胞多组学 SCENIC+ 与 enhancer 调控"
category: "调控与因果"
aliases: ["SCENIC+", "eRegulon", "Multiome", "enhancer-driven GRN", "CellOracle", "Perturb-seq"]
updated: "2026-12-17"
summary: "纯 scRNA 受限于 TSS 固定窗口而遗漏远端增强子与染色质开闭态；SCENIC+ 联合 scATAC+scRNA 推断区域-基因相关性与重要度构建候选 eRegulon，并可衔接自有模拟或独立工具 CellOracle 做扰动预测。"
---

# 单细胞多组学 `SCENIC+` 与 `enhancer` 调控

## 一句话定义

**增强子驱动调控网络（`eRegulon / SCENIC+`）**融合配对单细胞 **`scATAC-seq` + `scRNA-seq`**，强制要求候选调控连边同时跨过“**TF 表达 $\times$ 峰内基序可及性 $\times$ 远端峰值–基因相关性**”三重逻辑门，彻底补齐纯转录组盲区。

## `pySCENIC` vs `SCENIC+` 能力跃迁

| 维度 | 传统单模态 `pySCENIC` | 多组学 `SCENIC+` (`eRegulon`) |
|---|---|---|
| **顺式搜寻区间** | 固定扫描基因 TSS 附近窗口 | **穿透远端动态增强子区（示意 `50–500 kb`，范围由配置决定）** |
| **染色质真实开关** | 仅假设该基序一直裸露可结合 | **结合峰可及性与区域–基因相关性/重要度推断候选激活** |
| **扰动模拟延伸** | 静态描述亚群调控子活性 `RSS` | 可运行 **`SCENIC+` 模拟或独立工具 `CellOracle`** 做 `in silico` TF 敲除预测（仍须实验验证） |

## 延伸阅读

* 增强子三元组原理与稀缺网络评估：[05. 基因调控网络推断 GRN 与单细胞 SCENIC 闭环 · 第 2、3 节](../../07-转录调控网络剪接与因果推断/05-基因调控网络推断GRN与单细胞SCENIC闭环.md)
* 关联词条：[SCENIC 调控子 Regulon 与 AUCell 活性](SCENIC调控子Regulon与AUCell活性.md) · [ATAC 足迹分析 TOBIAS 与 Tn5 偏倚校正](ATAC足迹分析TOBIAS与Tn5偏倚校正.md)
