---
title: "HUB 基因 kME 筛选与共表达假因果陷阱"
category: "调控与因果"
aliases: ["kME", "Module Membership", "Gene Significance", "modulePreservation", "Zsummary", "hub gene"]
updated: "2026-12-17"
summary: "高价值 Hub 基因需兼顾高模块连通度 |kME| 和高表型相关 |GS|；应在独立队列以 modulePreservation Zsummary > 10 验证保守性；绝不可把无向 WGCNA 共表达线解释为直接转录因子调控。"
---

# `HUB` 基因 `kME` 筛选与共表达假因果陷阱

## 一句话定义

**核心枢纽基因（Hub gene）**需同时占据模块内部最高中心位置（**`kME / MM`**）与外部临床表型高关联度（**`GS`**），并通过独立队列保守性验证（`$Z_{\text{summary}}$`）；但**任何共表达连接都不等于有向因果结合调控**。

## 筛选边界与四大误区

| 评估环节 | 判定参考与红线 | 常见错读与排雷 |
|---|---|---|
| **象限优先 (`MM` vs `GS`)** | 同时高 **`\lvert MM \rvert > 0.8`** 与高 **`\lvert GS \rvert > 0.5`**（区别于直接邻接度 `kWithin`） | 只看最高度而不看 `GS` 容易选出与表型无关的通用管家核蛋白 |
| **独立保守性 (`Z_summary`)** | `$Z_{\text{summary}} < 2$` 缺乏保守证据；`$2\text{–}10$` 弱中；**`$> 10$` 强保守** | 未做跨队列重现验证的模块极可能是单队列过拟合（务必搭配 `medianRank` 共看） |
| **相关 $\ne$ 直接靶向调控** | 无向统计相关性无法区分上游共同混杂因子与下游级联 | 若声称 “Hub TF 直接调控下游基因”，必须补 **顺式模体 / `ChIP-seq` / `CRISPRi`** 等多层次证据 |

## 延伸阅读

* 枢纽象限、BH-FDR 与验证代码：[01. 共表达网络 WGCNA 与模块性状关联 · 第 2–4 节](../../07-转录调控网络剪接与因果推断/01-共表达网络WGCNA与模块性状关联.md)
* 关联词条：[拓扑重叠矩阵 TOM 与模块特征基因 ME](拓扑重叠矩阵TOM与模块特征基因ME.md) · [SCENIC 调控子 Regulon 与 AUCell 活性](SCENIC调控子Regulon与AUCell活性.md)
