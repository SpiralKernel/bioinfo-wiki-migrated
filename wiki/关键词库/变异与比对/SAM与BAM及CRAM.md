---
title: "SAM 与 BAM 及 CRAM"
category: "变异与比对"
aliases: ["SAM", "BAM", "CRAM", "CIGAR", "MAPQ", "FLAG", "Read Group", "@RG"]
updated: "2026-12-03"
summary: "SAM/BAM/CRAM 存储序列比对结果；理解 Primary/Secondary/Supplementary 记录、MAPQ=255 含义及 @RG 读组契约。"
---

# SAM 与 BAM 及 CRAM

## 一句话定义

**SAM**（文本）、**BAM**（BGZF 压缩二进制）与 **CRAM**（基于参考序列差分的高压缩格式）是存储测序读段比对信息的标准格式系列。每一行比对记录通过 `FLAG`、`MAPQ`、`CIGAR` 和 `@RG` 等字段描述了一条 read 在参考基因组上的落点与对齐细节。

## 核心格式与关键字段速查

| 格式 / 字段 | 核心作用与特点 | 常见坑点 |
|---|---|---|
| **SAM / BAM / CRAM** | CRAM 体积通常仅为 BAM 的 1/3～1/2 | 解码 CRAM 必须提供与比对时**完全一致的参考基因组 FASTA** |
| **Primary / Secondary / Supplementary** | 主比对 / 多重比对备选（`0x100`）/ 跨越断裂的补充比对（`0x800`） | 同一 read 可占多行；跨 SV 断点的补充比对不是重复 reads |
| **MAPQ（比对质量）** | 整条 read 放错参考位置的 Phred 误差概率 | **重复区 `MAPQ=0` 不代表碱基差**；规范中 **`MAPQ=255` 表示不可用**，不是极高质量 |
| **CIGAR** | 对齐操作符（`M/=/X/I/D/S/H`） | `S`（软剪切）保留序列但未比对；`H`（硬剪切）直接裁掉未比对部分 |
| **`@RG`（Read Group）** | Header 中的样本来源元信息（`ID` 泳道、`SM` 样本名） | 缺少 `@RG` 或 `SM` 写错会导致 GATK 报错或群体分型样本混淆 |

## 高频误区与坑点

1. **只建了 `.bai` 索引就以为不需要排序**：建立随机区间索引的前提是 BAM 已按参考坐标排序（`samtools sort`），按 read name 排序的 BAM 无法建立 `.bai`。
2. **用 `samtools quickcheck` 代替完整校验**：`quickcheck` 仅检查文件头和文件尾 EOF 标记，安静退出不能证明文件中间数十 GB 数据没有任何字节损坏。
3. **不加区分地过滤掉所有 `0x800` 补充比对**：这会直接抹除长读长和短读长分裂读段携带的结构变异断点信号。

## 延伸阅读

* 比对偏倚与核心字段详析：[04. 基因组变异全景与小变异检测 · 第 1 节](../../01-测序技术与基因组变异/04-基因组变异全景与小变异检测.md)
* 关联词条：[FASTA 与 FASTQ](../格式与质控/FASTA与FASTQ.md) · [测序深度与覆盖广度](../格式与质控/测序深度与覆盖广度.md)
