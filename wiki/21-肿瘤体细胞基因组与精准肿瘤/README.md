---
title: "21. 肿瘤体细胞基因组与精准肿瘤 专题导航"
topic: "21-肿瘤体细胞基因组与精准肿瘤"
updated: "2026-12-21"
---

# 专题二十一：肿瘤体细胞基因组、突变特征与精准肿瘤学

本专题聚焦 **肿瘤体细胞基因组与临床精准肿瘤学（`Somatic Genomics, Clonality, Signatures, Structural Catastrophes, Liquid Biopsy, scCNA & Clinical Fusions/PGx`）** 的全链路定量方法——拆解配对/单肿瘤体细胞突变与 `FFPE` 伪影清洗、纯度倍性校正 `CCF` 与亚克隆演化重构、`COSMIC SBS/DBS/ID` 突变特征提取、染色体碎裂 `Chromothripsis` 与染色体外环状 **`ecDNA`** 架构、`TMB / MSI / HRD` 临床伴随诊断边界、超低频液体活检 **`Duplex UMI + ichorCNA`** 监测，并延伸至单细胞肿瘤克隆推断（`InferCNV / CopyKAT / Numbat`）、临床 RNA 融合基因（`Arriba / STAR-Fusion`）与药物基因组学（`PGx`），共 **8 篇核心长文**、**18 张对称关键词卡片**与 **18 张出版级 SVG 配图**。

> **跨专题衔接**：小变异与结构变异底层检测机理见[专题一第 04 篇](../01-测序技术与基因组变异/04-基因组变异全景与小变异检测.md)与[专题一第 05 篇](../01-测序技术与基因组变异/05-结构变异CNV与PAV.md)；`HLA LOHHLA` 等位丢失与临床肿瘤新抗原疫苗设计见[专题十九第 01 篇](../19-免疫信息学与适应性免疫组库/01-HLA高多态分型OptiType_arcasHLA与LOHHLA缺失.md)与[专题十九第 06 篇](../19-免疫信息学与适应性免疫组库/06-肿瘤新抗原疫苗筛选全流程与未表达突变假阳性.md)。

---

## 长文阅读主线（8 篇）

| 序号 | 篇目 | 核心解决的问题 | 状态 |
|---:|---|---|---|
| 01 | [体细胞变异检测：`Mutect2`、配对 `PoN` 与 `FFPE` 脱氨伪影](01-体细胞变异检测Mutect2配对PoN与FFPE脱氨伪影.md) | 为何不能直接套用种系单倍型算子 `HaplotypeCaller` 找癌症体细胞突变；**`Mutect2`**（Cibulskis 2013）对数似然与 `40+` 样本 `PoN`、`CalculateContamination` 污染监控及 `FFPE` 脱氨（`C>T`）与 `8-oxoG`（`C>A`）方向偏倚 **`LearnReadOrientationModel`** | **已完成（3 张配图）** |
| 02 | [肿瘤纯度与倍性：`ASCAT / PURPLE` 与 `PyClone-VI` 亚克隆重建](02-肿瘤纯度倍性ASCAT_PURPLE与亚克隆PyCloneVI.md) | **`ASCAT`（Van Loo, *PNAS* 2010）与 `PURPLE`（Priestley 2019）** 从 `BAF` 和 `LogR` 联合估纯度 `Purity` 与倍性 `Ploidy`；将误导人的裸测 `VAF` 准确还原成 **`CCF`**；**`PyClone-VI`（Gillis & Roth 2020）** 变分推断重构肿瘤克隆进化树 | **已完成（3 张配图）** |
| 03 | [体细胞突变特征：`COSMIC SBS/DBS/ID` 与 `SigProfiler` 提取](03-体细胞突变特征COSMIC_SBS_DBS_ID与SigProfiler.md) | **`COSMIC v3`（Alexandrov, *Nature* 2020）** 96 三联体 `SBS` / 78 `DBS` / 83 `ID` 标准矩阵；**`SigProfilerExtractor`（Islam 2022）** `de novo NMF` 与最小余弦分解 `Refitting`（避免小样本过拟合塞进无关虚假病因特征） | **已完成（3 张配图）** |
| 04 | [基因组灾难事件：`Chromothripsis` 与环状 `ecDNA` 重构](04-基因组灾难事件Chromothripsis与环状ecDNA解析.md) | **`ShatterSeek`（Cortés-Ciriano, *Nat Genet* 2020）** 判别局部拷贝数双态振荡、断裂聚簇与方向随机的 **`Chromothripsis`**；**`AmpliconArchitect`（Deshpande 2019）** 依据拷贝感知断点图区分致死耐药 **`ecDNA` 环** vs `BFB` | **已完成（3 张配图）** |
| 05 | [临床分子标志物：`TMB`、`MSI` 与 `HRD` 基因疤痕及 `HRDetect`](05-临床肿瘤免疫标志物TMB_MSI与HRD临床基因疤痕.md) | **`TMB ≥ 10 mut/Mb`**（FDA 泛癌指征）面临 `Panel` 小靶区方差与 `FFPE` 虚高坑；**`MSIsensor`（Niu 2014）** 定标 `dMMR/MSI-H`；同源重组缺陷 **`HRD ≥ 42` (`LOH + TAI + LST`)** 与全基因组 **`HRDetect`（Davies 2017）** | **已完成（3 张配图）** |
| 06 | [液体活检：`cfDNA / ctDNA` 双链 `UMI` 与 `ichorCNA` 追踪](06-液体活检cfDNA_ctDNA双链UMI与ichorCNA低深监测.md) | 识别 **`167 bp` 正常核小体 vs `145 bp` `ctDNA`** 片段组分布；**`Duplex UMI` 双链分子条形码** 将错误率压破 `< 10⁻⁵–10⁻⁶` 捕捉 `< 0.1% VAF` 及警惕 **克隆造血 `CHIP` 假阳**；**`ichorCNA`（Adalsteinsson 2017）** 约 `0.1× ULP-WGS` 无先验定量肿瘤组分 | **已完成（3 张配图）** |
| 07 | [单细胞肿瘤克隆推断：`InferCNV`、`CopyKAT` 与拷贝数异质性](07-单细胞肿瘤克隆推断InferCNV_CopyKAT与拷贝数异质性.md) | `InferCNV / CopyKAT` 滑动窗口平滑与同组织正常二倍体参考铁律；**`Numbat`（Gao 2023）** 联合定相 `BAF` + 表达 HMM 区分 `cnLOH` 与真二倍体；`scDNA-seq` 解耦遗传亚克隆与非遗传转录可塑性 | **已完成** |
| 08 | [临床 RNA 融合基因检测：`Arriba / STAR-Fusion` 与药物基因组学 `PGx`](08-临床RNA融合基因检测Arriba_STARFusion与药物基因组学PGx.md) | `STAR-Fusion / Arriba` 分裂与跨对读段证据分级、通读/假基因/RT 伪影清洗、框内与激酶结构域保留核查（`EML4-ALK / NTRK / BCR-ABL1`）；`CYP2D6/2D7` 杂交重组陷阱与 **`Aldy / PyPGx / PharmCAT`** 对接 CPIC 代谢分型 | **已完成** |

---

## 本专题配套关键词库（18 张词卡）

* **体细胞检出与伪影洗净（第 01 篇）**：[体细胞SNV检测Mutect2对数似然与配对正常对照](../关键词库/肿瘤体细胞与精准肿瘤/体细胞SNV检测Mutect2对数似然与配对正常对照.md) ｜ [样本污染估算CalculateContamination与CrossCheck](../关键词库/肿瘤体细胞与精准肿瘤/样本污染估算CalculateContamination与CrossCheck.md) ｜ [FFPE脱氨与8oxoG方向偏倚LearnReadOrientationModel](../关键词库/肿瘤体细胞与精准肿瘤/FFPE脱氨与8oxoG方向偏倚LearnReadOrientationModel.md)
* **纯度倍性与亚克隆（第 02 篇）**：[肿瘤纯度与倍性ASCAT_PURPLE等位基因特异性拷贝数](../关键词库/肿瘤体细胞与精准肿瘤/肿瘤纯度与倍性ASCAT_PURPLE等位基因特异性拷贝数.md) ｜ [癌症细胞分数CCF由原始VAF还原克隆主次](../关键词库/肿瘤体细胞与精准肿瘤/癌症细胞分数CCF由原始VAF还原克隆主次.md) ｜ [肿瘤亚克隆演化聚类PyClone_VI变分推断模型](../关键词库/肿瘤体细胞与精准肿瘤/肿瘤亚克隆演化聚类PyClone_VI变分推断模型.md)
* **突变特征印迹（第 03 篇）**：[突变特征矩阵COSMIC_96三联体SBS_DBS与ID分类](../关键词库/肿瘤体细胞与精准肿瘤/突变特征矩阵COSMIC_96三联体SBS_DBS与ID分类.md) ｜ [特征提取与拟合SigProfilerExtractor非负矩阵分解](../关键词库/肿瘤体细胞与精准肿瘤/特征提取与拟合SigProfilerExtractor非负矩阵分解.md) ｜ [内源外源突变特征APOBEC_dMMR与UV环境印迹](../关键词库/肿瘤体细胞与精准肿瘤/内源外源突变特征APOBEC_dMMR与UV环境印迹.md)
* **染色体灾难与环状 DNA（第 04 篇）**：[染色体碎裂Chromothripsis与ShatterSeek拷贝振荡判别](../关键词库/肿瘤体细胞与精准肿瘤/染色体碎裂Chromothripsis与ShatterSeek拷贝振荡判别.md) ｜ [染色体外环状ecDNA与AmpliconArchitect断点重构](../关键词库/肿瘤体细胞与精准肿瘤/染色体外环状ecDNA与AmpliconArchitect断点重构.md) ｜ [断裂融合桥循环BFB与复杂结构变异拓扑拆解](../关键词库/肿瘤体细胞与精准肿瘤/断裂融合桥循环BFB与复杂结构变异拓扑拆解.md)
* **临床伴随诊断边界（第 05 篇）**：[肿瘤突变负荷TMB阈值10mutMb与Panel偏差校准](../关键词库/肿瘤体细胞与精准肿瘤/肿瘤突变负荷TMB阈值10mutMb与Panel偏差校准.md) ｜ [微卫星不稳定性MSIsensor与错配修复dMMR检测](../关键词库/肿瘤体细胞与精准肿瘤/微卫星不稳定性MSIsensor与错配修复dMMR检测.md) ｜ [同源重组缺陷HRD三疤痕LOH_TAI_LST与HRDetect](../关键词库/肿瘤体细胞与精准肿瘤/同源重组缺陷HRD三疤痕LOH_TAI_LST与HRDetect.md)
* **无创液体活检与 MRD（第 06 篇）**：[游离肿瘤ctDNA片段组学167bp核小体与CH突变陷阱](../关键词库/肿瘤体细胞与精准肿瘤/游离肿瘤ctDNA片段组学167bp核小体与CH突变陷阱.md) ｜ [超低频纠错双链Duplex_UMI压低测序误差至十万分之一](../关键词库/肿瘤体细胞与精准肿瘤/超低频纠错双链Duplex_UMI压低测序误差至十万分之一.md) ｜ [超低深液体活检ichorCNA监测肿瘤组分与MRD追踪](../关键词库/肿瘤体细胞与精准肿瘤/超低深液体活检ichorCNA监测肿瘤组分与MRD追踪.md)

---

返回[知识库总览](../README.md) ｜ 返回[专题二十导航](../20-CRISPR功能筛选与PerturbSeq/README.md) ｜ 进入[关键词库总目录](../关键词库/README.md)
