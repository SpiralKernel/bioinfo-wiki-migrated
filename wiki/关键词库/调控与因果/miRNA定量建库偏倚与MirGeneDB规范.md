---
title: "miRNA 定量建库偏倚与 MirGeneDB 规范"
category: "调控与因果"
aliases: ["miRNA", "small RNA-seq", "MirGeneDB", "miRBase", "ligation bias", "4N UMI", "miRDeep2"]
updated: "2026-12-17"
summary: "常规 T4 连接酶小 RNA 建库可造成显著偏好，4N 随机末端可摊平连接偏差（是否作 UMI 取决于文库与去重方案）；必在切接头后、长度过滤前查 21–24 nt 峰，并用原始整数计数喂入 DESeq2，动物参考推荐 MirGeneDB。"
---

# `miRNA` 定量建库偏倚与 `MirGeneDB` 规范

## 一句话定义

**小 RNA 定量与注释规范**强调切 3' 接头后**在长度过滤前**先查验 **`21–24 nt`（动物多集中 `21–23 nt`）长度峰**以排除降解，再结合 **`4N` 随机边缘接头**缓和连接偏倚、以原始整数计数输入差异分析，并优先参考 **`MirGeneDB`** 精选注释库。

## 三大实操防线

1. **T4 RNA 连接酶偏倚（Ligation Bias）与 `4N` / 计数矩阵**：固定末端接头可造成 `10–100×` 连接定量偏差；带 `4N` 随机退化碱基的接头可压平末端连接偏好，**但能否作 `UMI` 分子去重取决于文库设计与去重工具**（`DESeq2` 务必输入原始整数计数矩阵，勿直接拿 `RPM` 检验）。
2. **`MirGeneDB` vs `miRBase`**：Fromm 等（2020）报告多类后生动物 `miRBase` 注释中存在较高比例非发卡误收条目；动物研究优先采用严格验证的 **`MirGeneDB`**（确认 ID 映射与 5p/3p 规则），自建新 `miRNA` (`miRDeep2`) 须见成熟链与星号链及 `2 nt 3'` 悬垂。
3. **长度质控警报（须在 `cutadapt -m/-M` 滤除前执行！）**：大量 `15–17 nt` 短峰警示降解碎片，而 `30–35 nt` 峰需辨别合理 `piRNA/tRF` 信号 vs 碎裂污染。

## 延伸阅读

* `cutadapt + miRDeep2 + MirGeneDB` 流水线：[04. 小 RNA 定量、靶基因预测与 ceRNA 网络排雷 · 第 1、4 节](../../07-转录调控网络剪接与因果推断/04-小RNA定量靶基因预测与ceRNA网络排雷.md)
* 关联词条：[miRNA 种子区匹配与降解组 PARE 验证](miRNA种子区匹配与降解组PARE验证.md) · [ceRNA 海绵网络计量比门槛与假阳性](ceRNA海绵网络计量比门槛与假阳性.md)
