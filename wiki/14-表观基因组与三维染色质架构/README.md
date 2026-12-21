---
title: "14. 表观基因组学与三维染色质架构 · 专题导航"
topic: "14-表观基因组与三维染色质架构"
updated: "2026-12-21"
---

# 专题十四：表观基因组学与三维染色质架构

本专题补齐**从一维染色质开放、组蛋白/DNA 修饰到三维折叠构象乃至单细胞表观**的完整干湿全链路，围绕“**`ATAC-seq` Tn5 偏移与 `ENCODE` 质控 → `CUT&Tag / CUT&RUN` 稀疏信号与大肠杆菌 `Spike-in` → `WGBS` 酸降解 vs `EM-seq` 酶法保护与 `DMR` 检验 → `Hi-C` 矩阵均衡、`ICE` 与 `A/B` 区室定号 → `TAD` 绝缘、收敛 `CTCF` 环与 `ABC` 增强子模型 → 单细胞 `scATAC-seq` `LSI / SnapATAC2 / AMULET` 去双胞 → 组蛋白密码 `ChromHMM`、Polycomb 二价域与 `DiffBind / Pseudobulk` 差异定量**”展开，共 **7 篇核心长文**、**18 张对称关键词卡片**与 **18 张出版级 SVG 配图**。

> **跨专题衔接**：长读长直接甲基化 `Dorado MM/ML` 与 `Fiber-seq` 见[专题十二第 03 篇](../12-T2T基因组与图泛基因组/03-长读长原生表观修饰5mC_6mA与FiberSeq解码.md)；空间与 `RNA/ATAC WNN` 整合见[专题十第 04 篇](../10-空间组学与单细胞多模态整合/04-单细胞多组学联合表征WNN与RNA_ATAC模态桥接.md)；常规表观矩阵标准化边界见[专题四第 05 篇](../04-转录组与多组学定量/05-表观基因组与蛋白代谢微生物组定量.md)。

---

## 长文阅读主线（7 篇）

| 序号 | 篇目 | 核心解决的问题 | 状态 |
|---:|---|---|---|
| 01 | [`ATAC-seq` 染色质开放、`Tn5` 偏移与 `ENCODE` 质控](01-ATACseq染色质开放Tn5偏移与ENCODE质控.md) | **`Tn5` 9 bp 错位双链切口**与 `+4 bp / -5 bp` 精准偏移校准；核小体条带（`<100 bp` 核小体游离区与 `180–200 bp` 单核小体）；`ENCODE` **`TSS Enrichment > 7 / 10`** 与 `FRiP > 0.2`、线粒体 `chrM` 去污染与 `MACS2` 建峰参数 | **已完成（3 张配图）** |
| 02 | [`ChIP-seq` 与 `CUT&Tag / CUT&RUN` 低背景及 `Spike-in` 定量](02-ChIPseq与CUTTag_CUTRUN低背景及SpikeIn定量.md) | `ChIP-seq` 全基因组超声噪底 vs `pA-MNase` (`CUT&RUN`) 与 **`pA-Tn5` (`CUT&Tag`, Kaya-Okur 2019)**；稀疏背景呼吁 **`SEACR`** 取代窄峰假设；组蛋白全局下调下 **`E. coli` 残留 DNA (`1%–5%`) 内标**救回虚假标准化 | **已完成（3 张配图）** |
| 03 | [`DNA` 甲基化：`WGBS` vs `EM-seq` 酶法保护与 `DMR` 模型](03-DNA甲基化WGBS与EMseq差异区域DMR建模.md) | 重亚硫酸盐高温强酸断链与高 GC 缺失 vs **`EM-seq`（`TET2` 氧化保护 + `APOBEC3A` 脱氨，低至 `10 pg–10 ng` 适配 `cfDNA/FFPE`）**；`Bismark` 比对、`CHH` 不完全转化率审计、β-二项平滑 `DMR` (`DSS`) 与防逐点检验假阳性 | **已完成（3 张配图）** |
| 04 | [三维基因组 `Hi-C` 矩阵构建、`ICE` 均衡与 `A/B` 区室](04-三维基因组HiC矩阵构建ICE均衡与AB区室.md) | `Hi-C` / `Micro-C` 实验拓扑与顺/反式接触质控；**`Juicer (.hic)` vs `Cooler (.cool/.mcool)`**、接触幂律衰减 $P(s)$ 与 **`ICE / KR` 矩阵迭代均衡**；特征向量 **`PC1` 联合基因密度/H3K27ac 定号消除 `A/B` 符号反转错觉** | **已完成（3 张配图）** |
| 05 | [`TAD` 边界绝缘、染色质环 `Loop` 与增强子 `ABC` 模型](05-TAD边界绝缘分数染色质环Loop与增强子ABC模型.md) | `100 kb–2 Mb` **`TAD`** 与 **`Insulation Score`** 局部极小值划界；反向 **收敛 `CTCF` 基序**与 `Cohesin` 环挤出机制；`10–300 kb` **`Loop` 检测（`HiCCUPS` vs CPU 友好 `Mustache`）**；**`ABC` 模型**（活性 × 接触）连接非编码 SNP 与远端靶基因 | **已完成（3 张配图）** |
| 06 | [单细胞 `scATAC-seq` 稀疏 `LSI` 降维与多组学桥接](06-单细胞scATACseq矩阵稀疏性LSI降维与多组学桥接.md) | 二值超稀疏峰值矩阵剖析：**`TF-IDF` + `LSI`（必须核查并剔除高度关联测序深度的 `LSI_1`！）**；**`ArchR`（Iterative LSI）vs `SnapATAC2`（Jaccard 谱嵌入百万缩放）**；**`AMULET`** 凭单倍体位点超 2 片段捕获专有双胞体及基因活性评分 | **已完成（3 张配图）** |
| 07 | [组蛋白密码、`ChromHMM`、Polycomb 二价域与差异结合定量](07-组蛋白密码ChromHMM_Polycomb二价域与差异结合定量.md) | 六大组蛋白修饰组合与 **`ChromHMM`** 多元 HMM 分割；**`PRC1/PRC2` 二价染色质域（`H3K4me3 + H3K27me3`）** 真共占 vs 细胞异质性假象鉴别；**`DiffBind / csaw + edgeR`** 内标差异结合定量与 **`scATAC-seq` 供体 Pseudobulk** 防伪重复 | **已完成（独立长文）** |

---

## 本专题配套关键词库（18 张词卡）

* **染色质可及与 `ATAC`（第 01 篇）**：[ATACseq_Tn5九碱基错位与正四负五偏移](../关键词库/表观与三维染色质/ATACseq_Tn5九碱基错位与正四负五偏移.md) ｜ [核小体周期分布与ATAC线粒体污染剔除](../关键词库/表观与三维染色质/核小体周期分布与ATAC线粒体污染剔除.md) ｜ [ENCODE表观质控TSSEnrichment与FRiP标准](../关键词库/表观与三维染色质/ENCODE表观质控TSSEnrichment与FRiP标准.md)
* **组蛋白修饰与内标校准（第 02 篇）**：[CUTTag与CUTRUN低背景及pA_Tn5机理](../关键词库/表观与三维染色质/CUTTag与CUTRUN低背景及pA_Tn5机理.md) ｜ [表观全局丢失与大肠杆菌SpikeIn内标校准](../关键词库/表观与三维染色质/表观全局丢失与大肠杆菌SpikeIn内标校准.md) ｜ [稀疏峰调用SEACR与ChIP_Input假峰剔除](../关键词库/表观与三维染色质/稀疏峰调用SEACR与ChIP_Input假峰剔除.md)
* **`DNA` 甲基化与 `DMR`（第 03 篇）**：[WGBS亚硫酸盐降解偏倚与EMseq酶法转化](../关键词库/表观与三维染色质/WGBS亚硫酸盐降解偏倚与EMseq酶法转化.md) ｜ [甲基化比对Bismark与不完全转化率审计](../关键词库/表观与三维染色质/甲基化比对Bismark与不完全转化率审计.md) ｜ [差异甲基化区域DMR检验DSS与β二项模型](../关键词库/表观与三维染色质/差异甲基化区域DMR检验DSS与β二项模型.md)
* **三维接触矩阵与区室（第 04 篇）**：[HiC接触矩阵格式Cooler与Juicer平衡](../关键词库/表观与三维染色质/HiC接触矩阵格式Cooler与Juicer平衡.md) ｜ [矩阵均衡ICE与KR及接触距离衰减Ps](../关键词库/表观与三维染色质/矩阵均衡ICE与KR及接触距离衰减Ps.md) ｜ [三维AB区室PC1基因密度定号校准](../关键词库/表观与三维染色质/三维AB区室PC1基因密度定号校准.md)
* **`TAD`、环结构与 `ABC` 模型（第 05 篇）**：[TAD拓扑域与绝缘分数InsulationScore边界](../关键词库/表观与三维染色质/TAD拓扑域与绝缘分数InsulationScore边界.md) ｜ [染色质环Loop与收敛CTCF环挤出及Mustache](../关键词库/表观与三维染色质/染色质环Loop与收敛CTCF环挤出及Mustache.md) ｜ [增强子靶基因ABC模型活性与接触乘积](../关键词库/表观与三维染色质/增强子靶基因ABC模型活性与接触乘积.md)
* **单细胞 `scATAC-seq`（第 06 篇）**：[scATACseq极度稀疏TF_IDF与LSI降维陷阱](../关键词库/表观与三维染色质/scATACseq极度稀疏TF_IDF与LSI降维陷阱.md) ｜ [单细胞表观引擎ArchR与SnapATAC2谱嵌入](../关键词库/表观与三维染色质/单细胞表观引擎ArchR与SnapATAC2谱嵌入.md) ｜ [scATAC双胞体AMULET同位超二片段与基因活性](../关键词库/表观与三维染色质/scATAC双胞体AMULET同位超二片段与基因活性.md)

---

返回[知识库总览](../README.md) ｜ 返回[专题十三导航](../13-蛋鸡遗传育种与生信实战/README.md) ｜ 进入[关键词库总目录](../关键词库/README.md)
