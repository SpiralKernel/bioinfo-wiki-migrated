---
title: "功能通路定量 HUMAnN3 分层贡献与 MinPath"
category: "宏基因组"
aliases: ["HUMAnN3", "ChocoPhlAn", "MinPath", "UniRef90", "stratified pathway", "CPM"]
updated: "2026-12-17"
summary: "HUMAnN3 须锁定配套 MetaPhlAn 库 (如 4.1.1 vJun23 配 v3.9) 按 ChocoPhlAn 核酸与 DIAMOND UniRef90 递进（区分 unclassified 与 UNMAPPED），用 MinPath 估算群落简约通路集与 CPM 标准化。"
---

# 功能通路定量 `HUMAnN3` 分层贡献与 `MinPath`

## 一句话定义

**`HUMAnN3`** 通过“物种专属泛基因组核酸匹配 + 翻译蛋白兜底 + `MinPath` 最小路径推理”，无需费时组装即可同时给出群落总通路丰度与**分菌种（Stratified）功能贡献拆分**。

## 三层检索机制与防误判红线

1. **核酸层 `ChocoPhlAn`（必锁兼容库）**：复用配套 `MetaPhlAn`（例 `v4.1.1 + vJun23` 配 `HUMAnN v3.9`）检出物种列表建小库比对，归属已知菌株功能；
2. **翻译层 `DIAMOND UniRef90 / UniRef50`**：未比中读段转译比对通用蛋白库——功能有命中但无物种归属入 **`unclassified` 分层**，**两层全未命中则记入 `UNMAPPED`**！
3. **`MinPath` 最小路径与 `CPM` 标准化**：`MinPath` 按简约原则解释群落整体反应证据（**不保证通路在单一菌株内完整**），且分层行之和未必严格等于总通路；`humann_renorm_table --units cpm` 默认按群落总量归一化（特殊行默认计入分母）。

## 延伸阅读

* `HUMAnN3` 命令与标准化参数：[04. 功能谱定量 HUMAnN3、基因目录与耐药毒力挖掘 · 第 1、4 节](../../09-宏基因组与微生物组全流程/04-功能谱定量HUMAnN3基因目录与耐药毒力挖掘.md)
* 关联词条：[标记基因 MetaPhlAn4 与序列丰度 vs 细胞丰度](标记基因MetaPhlAn4与序列丰度vs细胞丰度.md) · [非冗余基因目录 TPM 定量与 RNA_DNA 活性比](非冗余基因目录TPM定量与RNA_DNA活性比.md) · [耐药基因 CARD_RGI 质控与可移动元件共定位](耐药基因CARD_RGI质控与可移动元件共定位.md) · [批次矫正 MMUPHin 与 16S 功能推断 PICRUSt2 边界](批次矫正MMUPHin与16S功能推断PICRUSt2边界.md)
* 跨章延伸：[06. 微生物组实验设计：绝对定量内参、去污染与稳健整合](../../09-宏基因组与微生物组全流程/06-微生物组实验设计绝对定量内参去污染与稳健整合.md)
