---
title: "公共数据库 SRA/GEO 与功能证据等级"
category: "生信工程与数据库"
aliases: ["SRA", "ENA", "GEO", "BioSample", "SRR", "Swiss-Prot", "TrEMBL", "GO IEA"]
updated: "2026-12-16"
summary: "分清 BioProject -> BioSample -> Experiment(SRX) -> Run(SRR) 并按文库实验核对合并同类 SRR 防伪重复；区分 Swiss-Prot 人工审校与 GO 中 IEA 纯电子推断未经逐条核复边界。"
---

# 公共数据库 `SRA/GEO` 与功能证据等级

## 一句话定义

**SRA/ENA 与 GEO 层级关系**决定了如何把网上下载的多条测序文件准确还原回“真正独立的生物样本”，而 **UniProt/GO 证据等级**则标明了某一蛋白或基因功能注释背后究竟是做过湿实验验证还是仅由计算机比对自动猜测。

## 数据层级归并 & 功能证据警戒表

| 对象 / 代码 | 含义与正确归并尺度 | 绝不能踩的陷阱 |
|---|---|---|
| **`BioSample / SRX` vs `SRR`** | 同一文库实验（`SRX`）常分 Lane 测出**多个 `SRR`**（而同 `BioSample` 下也可能挂着不同组学文库） | **绝对不可直接按 `SRR` 数量当样本量！** 须先核实相同 `SRX` 与文库布局后再合并 FASTQ |
| **`GEO` 矩阵 vs 原始 `SRA`** | `GSE` 提供的表格可能经未知旧版本过滤或归一化 | 跨研究联合再分析应追溯原始 `SRR/ENA FASTQ`，统一参考与定量流程 |
| **`Swiss-Prot` vs `TrEMBL`** | `Swiss-Prot` 为专家人工审校；`TrEMBL` 为庞大自动翻译预测集合 | 搜库或作注释基准若不区分而全吃 `TrEMBL`，易放大冗余假命名 |
| **`GO` `EXP/IDA` vs `IEA`** | `EXP/IDA/IMP` 有直接湿实验依据；**`IEA`** 为纯电子序列推断、**未经逐条人工复核** | 不能把大批量 `IEA` 自动注释描述为“经实验确认具备某功能” |

## 高频误区与坑点

1. **忽略 `ENA` 直连并省去 `MD5` 校验**：从 `ENA` Portal API 可一步拿到按 `sample_accession` 对齐的直链和 `fastq_md5`，避免下载截断文件混入比对 silently 丢数据。
2. **以为在线跑一次 `enrichKEGG()` 几年后依然会一模一样**：部分在线数据库接口随更新悄悄变动，发表研究务必冻结日期并保存离线注释表副本。

## 延伸阅读

* 检索 API、归并脚本与完整图谱：[公共数据库检索与元数据审计](../../00-公共基座/格式与数据资源/公共数据库检索与元数据审计.md)
* 关联词条：[富集分析 ORA 背景与 GSEA](../转录组与多组学/富集分析ORA背景与GSEA.md) · [单细胞伪重复与 Pseudobulk 汇总](../转录组与多组学/单细胞伪重复与Pseudobulk汇总.md)
