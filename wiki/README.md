---
title: "现代生物信息学 Wiki（通用知识库）"
updated: "2026-12-19"
---

# 现代生物信息学 Wiki

面向生物信息学学习者与科研工作者的通用中文知识库。采用 **「主干长文（原理 + 工作流）× 关键词库」** 的双层架构，以可读性、数理直觉、可复现配图与工程严谨性为核心标准，逐条专题打穿，不堆砌碎片短页。

---

## 一、整体架构与建设路线

| 模块 | 定位与覆盖内容 | 状态 |
|---|---|---|
| **[00-公共基座](00-公共基座/README.md)** | 坐标/格式/图与同源映射、文本流与稀疏存储、统计功效/RRM反应规范/极偏斜校正、容器/HPC/GPU管线与防泄漏 | **已完成（18 篇）** |
| **[01-测序技术与基因组变异](01-测序技术与基因组变异/README.md)** | 一二三代测序原理、建库与质控、SNV/Indel、SV/CNV/PAV、STR/TE、VCF 后处理与注释 | **已完成（7 / 7 篇）** |
| **[02-群体遗传与选择信号](02-群体遗传与选择信号/README.md)** | 等位频率、HWE、漂变与多样性、LD 衰减、PCA/祖源、$F_{ST}$/ROH、选择扫描与群体历史 | **已完成（6 / 6 篇）** |
| **[03-GWAS 与 Post-GWAS](03-GWAS与Post-GWAS/README.md)** | 剂量与 RINT、LMM/LOCO、FarmCPU/BLINK、二分类 Firth/SPA、SKAT、COJO/SuSiE、coloc/SMR/TWAS、MAGMA/LDSC/PRS | **已完成（6 / 6 篇）** |
| **[04-转录组与多组学定量](04-转录组与多组学定量/README.md)** | Bulk RNA-seq 标准化与对比、scRNA-seq 质控聚类与 Pseudobulk/Milo、表观/蛋白/代谢/微生物组定量与 MOFA2/DIABLO 整合 | **已完成（6 / 6 篇）** |
| **[05-基因组预测与数量遗传](05-基因组预测与数量遗传/README.md)** | 育种值分解与 REML、系谱 BLUP、GBLUP≡RR-BLUP、单步 ssGBLUP、贝叶斯/RKHS、多性状/G×E/LR/OCS | **已完成（6 / 6 篇）** |
| **[06-序列比对组装与分子演化](06-序列比对组装与分子演化/README.md)** | NW/SW 与 HMMER、BWT/FM-index/HiFi 组装质控、软屏蔽与 BRAKER3、共线性与 WGD、IQ-TREE/ASTRAL、dN/dS 与 CAFE5 | **已完成（6 / 6 篇）** |
| **[07-转录调控网络剪接与因果推断](07-转录调控网络剪接与因果推断/README.md)** | WGCNA、rMATS 剪接与 WASP ASE、PWM/TOBIAS 足迹、miRNA/ceRNA 计量比、SCENIC+/GRN 与孟德尔随机化 MR | **已完成（6 / 6 篇）** |
| **[08-蛋白质结构预测与功能设计](08-蛋白质结构预测与功能设计/README.md)** | 拉氏构象与 TM-score、AF2/AF3 pLDDT/PAE/ipTM、ESM/Foldseek 3Di、对接 PoseBusters、MD PBC/FEP 与设计闭环 | **已完成（6 / 6 篇）** |
| **[09-宏基因组与微生物组全流程](09-宏基因组与微生物组全流程/README.md)** | 扩增子 DADA2 ASV、去宿主与 Kraken2/MetaPhlAn4、MAGs 分箱与 CheckM2/dRep、HUMAnN3/ARGs、StrainPhlAn/inStrain 与 QMP 绝对定量 | **已完成（6 / 6 篇）** |
| **[10-空间组学与单细胞多模态整合](10-空间组学与单细胞多模态整合/README.md)** | Visium HD/Xenium 与 RCTD/cell2location、Baysor 分割与 Squidpy 统计、SPARK-X/BayesSpace/PASTE、WNN/totalVI/GLUE、COMMOT/MISTy、IMC/MALDI/SpatialData | **已完成（6 / 6 篇）** |
| **[11-生物基础模型与 Transformer 应用](11-生物基础模型与Transformer应用/README.md)** | 序列分词与 RoPE/LoRA、Enformer/Borzoi 与个人 eQTL 符号反转、SpliceAI/RiNALMo、scGPT/Geneformer 现实基准、ESM3/UNI/SELFIES、防泄漏与可解释边界 | **已完成（6 / 6 篇）** |
| **[12-T2T 基因组与图泛基因组](12-T2T基因组与图泛基因组/README.md)** | Verkko/hifiasm --ul 与分相误差、Merqury QV/Flagger 与着丝粒 HOR、Dorado MM/ML 与 Fiber-seq、Minigraph-Cactus/PGGB、PanGenie/Liftoff、LiftOver 与图 GWAS | **已完成（6 / 6 篇）** |
| **[13-蛋鸡遗传育种与生信实战（附属专题）](13-蛋鸡遗传育种与生信实战/README.md)** | 鸡微染色体/`ZW` 不完全补偿、`1×` 填补与图泛 `ALVE`、`100` 周 `RRM`/致死扫描/`IGE`/`THI`、四系 `BOA`/`BLUPF90/OptiSel`、有核红细胞/`FLHS`/`ANP32A` | **已完成（15 / 15 篇）** |
| **[14-表观基因组与三维染色质架构](14-表观基因组与三维染色质架构/README.md)** | `ATAC` `Tn5` `+4/-5` 与 `ENCODE` 质控、`CUT&Tag` 与 `E. coli` 内标、`WGBS` vs `EM-seq` 与 `DSS`、`Hi-C` `ICE` 与 `A/B` 定号、`TAD`/收敛 `CTCF`/`ABC`、`scATAC` `LSI`/`SnapATAC2`/`AMULET` | **已完成（6 / 6 篇）** |
| **[15-质谱蛋白组与非靶向代谢组全流程](15-质谱蛋白组与非靶向代谢组全流程/README.md)** | `DDA` vs `DIA`、`MSFragger` 开放检索与 `DIA-NN`、目标诱饵膨胀与 `Razor` 规则、`MaxLFQ`/`SPS-MS3` 压缩、磷酸化 `0.75/FLR` 与母蛋白归一、`XCMS/CAMERA/Pooled QC`、`MSI 1-4`/`GNPS FBMN`/`SIRIUS/CANOPUS` | **已完成（6 / 6 篇）** |
| **[16-病毒基因组与流行病学实时追踪](16-病毒基因组与流行病学实时追踪/README.md)** | `rnaviralSPAdes / coronaSPAdes` `HMM` 组装、`ARTIC` `ivar trim` 与 `-m 10 -n N` 脱落掩蔽、`iVar 3%` 与 `LoFreq` `iSNV`、`Pangolin / UShER` 与 `Nextclade`、`Nextstrain / TreeTime` 与 `BEAST 2`、`8` 节段重配与污水 `Freyja` 解卷积 | **已完成（6 / 6 篇）** |
| **[17-全长异构体与表观转录组](17-全长异构体与表观转录组/README.md)** | `Iso-Seq lima/refine` 与内引发 `%A` 陷阱、`SQANTI3` `FSM/ISM/NIC/NNC` 与 `RT-Switching`、`IsoQuant / MAS-ISO-seq Kinnex`、异构体切换、`APA` `DaPars/QAPA/AAUAAA`、`m6Anet` 单分子计量与 `Ribo-seq` `3-nt` 周期/`TE` 交互模型 | **已完成（6 / 6 篇）** |
| **[18-系统生物学与代谢通量建模](18-系统生物学与代谢通量建模/README.md)** | `CarveMe / GPR` 与 `MEMOTE` 守恒/`EGC` 审计、`COBRApy` `FBA / pFBA / FVA` 简并与瓶颈、`OptKnock` 与无目标通量采样、`13C-MFA` 与 `EMU` 分解、`Tellurium / Antimony / COMBINE` 与 `Sloppy` 参数可辨识性 | **已完成（6 / 6 篇）** |
| **[19-免疫信息学与适应性免疫组库](19-免疫信息学与适应性免疫组库/README.md)** | `OptiType / arcasHLA` `4-digit` 与 `LOHHLA` 免疫逃逸、`MiXCR / TRUST4` 与 `AIRR`、`Immcantation Change-O` `SHM` 与 `Dandelion`、`NetMHCpan-4.1` `EL %Rank` 与 `DAI`、`GLIPH2 / TCRdist` 与未见表位墙、肿瘤新抗原五关筛选 | **已完成（6 / 6 篇）** |
| **[20-CRISPR 功能筛选与 Perturb-seq](20-CRISPR功能筛选与PerturbSeq/README.md)** | `KO / CRISPRi / CRISPRa` 与 `500× / Gini < 0.2`、`MAGeCK RRA/MLE` 与 `BAGEL2`、`CNV` `DSB` 毒性与 `CRISPRcleanR / Chronos`、`CROP-seq / Mixscape / SCEPTRE`、`DMS Enrich2` 与 `ACMG OddsPath`、碱基先导 `Sensor` 文库 | **已完成（6 / 6 篇）** |
| **[21-肿瘤体细胞基因组与精准肿瘤](21-肿瘤体细胞基因组与精准肿瘤/README.md)** | `Mutect2 PoN` 与 `FFPE / 8-oxoG F1R2` 偏倚、`ASCAT / PURPLE` 纯度倍性与 `PyClone-VI CCF`、`COSMIC SBS/DBS/ID` 与 `SigProfiler`、`ShatterSeek Chromothripsis` 与 `ecDNA AmpliconArchitect`、`TMB / MSIsensor / HRD / HRDetect`、`cfDNA` 片段组/`Duplex UMI`/`ichorCNA` | **已完成（6 / 6 篇）** |
| **[关键词库](关键词库/README.md)** | 测序原理、仪器厂商、数据格式、变异概念、群体遗传、GWAS、多组学、基因组预测、序列与演化、调控与因果、结构与设计、宏基因组、空间与多模态、生物大模型、T2T 与泛基因组、蛋鸡遗传育种、表观与 3D 染色质、质谱蛋白与代谢组、病毒流行病学、全长与表观转录、系统生物与代谢建模、免疫信息学与组库、CRISPR 功能筛选与扰动、肿瘤体细胞与精准肿瘤及统计工程词卡 | **持续扩展（441 张完成）** |

---

## 二、专题一进度：测序技术与基因组变异

* 上篇 · 测序技术
  * [x] [01. 一代与二代测序原理：从 Sanger 到高通量短读长](01-测序技术与基因组变异/01-一代与二代测序原理.md)
  * [x] [02. 三代单分子长读长测序原理：PacBio HiFi 与 Nanopore](01-测序技术与基因组变异/02-三代单分子长读长测序原理.md)
  * [x] [03. 从核酸样本到 FASTQ：建库、覆盖度与质控实战](01-测序技术与基因组变异/03-从核酸样本到FASTQ.md)
* 下篇 · 基因组变异
  * [x] [04. 基因组变异全景与小变异检测（SNV / Indel / MNV）](01-测序技术与基因组变异/04-基因组变异全景与小变异检测.md)
  * [x] [05. 结构变异（SV）、拷贝数（CNV）与存在缺失变异（PAV）](01-测序技术与基因组变异/05-结构变异CNV与PAV.md)
  * [x] [06. 重复区变异：串联重复（STR/VNTR）与转座子插入（TE）](01-测序技术与基因组变异/06-重复区变异STR与TE.md)
  * [x] [07. 变异后处理、基准评估与功能注释实战](01-测序技术与基因组变异/07-变异后处理基准评估与功能注释.md)

---

## 三、专题二进度：群体遗传与选择信号

* [x] [01. 群体遗传基石：等位频率、HWE、漂变与多样性度量](02-群体遗传与选择信号/01-群体遗传基石与多样性度量.md)
* [x] [02. 连锁不平衡（LD）、遗传距离与单倍型衰减分析](02-群体遗传与选择信号/02-连锁不平衡与单倍型衰减分析.md)
* [x] [03. 群体结构、祖源推断与低深度基因型似然模型](02-群体遗传与选择信号/03-群体结构祖源与低深度似然模型.md)
* [x] [04. 群体分化、亲缘关系与近交衰退：$F_{ST}$、$d_{XY}$、IBD 与 ROH](02-群体遗传与选择信号/04-群体分化亲缘关系与近交ROH.md)
* [x] [05. 自然选择信号扫描（上）：频谱检验与群体分化类方法](02-群体遗传与选择信号/05-自然选择信号扫描-频谱与分化篇.md)
* [x] [06. 自然选择信号扫描（下）：单倍型延伸与群体历史推断](02-群体遗传与选择信号/06-单倍型选择扫描与群体历史推断.md)

---

## 四、专题三进度：GWAS 与 Post-GWAS

* [x] [01. GWAS 基石：剂量编码、表型 RINT 预处理与混杂控制](03-GWAS与Post-GWAS/01-GWAS基石表型预处理与混杂控制.md)
* [x] [02. 混合模型、LOCO 近端污染与多位点 GWAS 架构](03-GWAS与Post-GWAS/02-混合模型LOCO与多位点GWAS架构.md)
* [x] [03. 二分类性状不平衡校正、稀有变异集合与 Meta 分析](03-GWAS与Post-GWAS/03-二分类性状稀有变异与跨队列Meta分析.md)
* [x] [04. 条件独立分解与贝叶斯精细定位（COJO 与 SuSiE）](03-GWAS与Post-GWAS/04-条件独立分解与贝叶斯精细定位SuSiE.md)
* [x] [05. 分子 QTL、贝叶斯共定位（coloc）与 SMR / TWAS 整合](03-GWAS与Post-GWAS/05-分子QTL共定位SMR与TWAS机制整合.md)
* [x] [06. 候选靶基因映射、基因集富集、LDSC 与多基因风险评分](03-GWAS与Post-GWAS/06-候选靶基因映射通路富集LDSC与多基因风险评分.md)

---

## 五、专题四进度：转录组与多组学定量

* [x] [01. Bulk RNA-seq 定量、文库尺度标准化与样本探索](04-转录组与多组学定量/01-BulkRNA定量标准化与样本探索.md)
* [x] [02. 差异表达建模：设计矩阵、效应收缩与通路富集](04-转录组与多组学定量/02-差异表达设计矩阵效应收缩与富集分析.md)
* [x] [03. 单细胞转录组（scRNA-seq）：质控、标准化与图聚类边界](04-转录组与多组学定量/03-单细胞转录组质控降维与聚类边界.md)
* [x] [04. 单细胞注释、伪批量差异表达与轨迹 / 丰度检验](04-转录组与多组学定量/04-单细胞注释伪批量差异与轨迹丰度.md)
* [x] [05. 表观（ATAC/ChIP/甲基化）、蛋白、代谢与微生物组定量边界](04-转录组与多组学定量/05-表观基因组与蛋白代谢微生物组定量.md)
* [x] [06. 跨组学整合、潜变量因子模型与实验验证闭环](04-转录组与多组学定量/06-跨组学整合潜变量模型与验证闭环.md)

---

## 六、专题五进度：基因组预测与数量遗传

* [x] [01. 数量遗传基石：育种值分解、方差组分与遗传力](05-基因组预测与数量遗传/01-数量遗传基石育种值与方差组分.md)
* [x] [02. 系谱 BLUP、Henderson 混合模型方程与 EBV 准确率](05-基因组预测与数量遗传/02-系谱BLUP混合模型与预测准确率.md)
* [x] [03. GBLUP 与 RR-BLUP 等价性：基因组关系矩阵构建与调校](05-基因组预测与数量遗传/03-GBLUP与RR-BLUP等价性及GRM构建.md)
* [x] [04. 单步法 ssGBLUP：未测序个体与系谱–基因组 H 融合](05-基因组预测与数量遗传/04-单步法ssGBLUP与H矩阵融合.md)
* [x] [05. 贝叶斯字母表（BayesA/B/Cπ/R）与核方法 RKHS](05-基因组预测与数量遗传/05-贝叶斯字母表与核方法RKHS.md)
* [x] [06. 多性状评估、G×E 交互、育种验证与最优贡献选择（OCS）](05-基因组预测与数量遗传/06-多性状育种GxE防泄漏验证与OCS.md)

---

## 七、专题六进度：序列比对、组装与分子演化

* [x] [01. 双序列与多序列比对及远缘同源检索](06-序列比对组装与分子演化/01-双序列与多序列比对及远缘同源检索.md)
* [x] [02. 索引结构 BWT 与从头基因组组装评估](06-序列比对组装与分子演化/02-索引结构BWT与从头基因组组装评估.md)
* [x] [03. 重复序列屏蔽与基因结构从头注释](06-序列比对组装与分子演化/03-重复序列屏蔽与基因结构从头注释.md)
* [x] [04. 比较基因组共线性与全基因组复制 WGD](06-序列比对组装与分子演化/04-比较基因组共线性与全基因组复制WGD.md)
* [x] [05. 系统发育树构建定年与不完全谱系分选](06-序列比对组装与分子演化/05-系统发育树构建定年与不完全谱系分选.md)
* [x] [06. 分子演化选择压力 dN/dS 与基因家族扩张](06-序列比对组装与分子演化/06-分子演化选择压力dNdS与基因家族扩张.md)

---

## 八、专题七进度：转录调控网络、剪接与因果推断

* [x] [01. 共表达网络 WGCNA 与模块性状关联](07-转录调控网络剪接与因果推断/01-共表达网络WGCNA与模块性状关联.md)
* [x] [02. 可变剪接定量 rMATS 与等位特异表达 ASE](07-转录调控网络剪接与因果推断/02-可变剪接定量rMATS与等位特异表达ASE.md)
* [x] [03. 顺式调控模体 PWM 富集与染色质足迹分析](07-转录调控网络剪接与因果推断/03-顺式调控模体PWM富集与染色质足迹分析.md)
* [x] [04. 小 RNA 定量、靶基因预测与 ceRNA 网络排雷](07-转录调控网络剪接与因果推断/04-小RNA定量靶基因预测与ceRNA网络排雷.md)
* [x] [05. 基因调控网络推断 GRN 与单细胞 SCENIC 闭环](07-转录调控网络剪接与因果推断/05-基因调控网络推断GRN与单细胞SCENIC闭环.md)
* [x] [06. 孟德尔随机化 MR 三大假设与多效性敏感性分析](07-转录调控网络剪接与因果推断/06-孟德尔随机化MR三大假设与多效性敏感性分析.md)

---

## 九、专题八进度：蛋白质结构预测与功能设计

* [x] [01. 蛋白质序列结构基础与同源建模原则](08-蛋白质结构预测与功能设计/01-蛋白质序列结构基础与同源建模原则.md)
* [x] [02. AlphaFold 原理与置信度 pLDDT 和 PAE 解构](08-蛋白质结构预测与功能设计/02-AlphaFold原理与置信度pLDDT和PAE解构.md)
* [x] [03. 蛋白语言模型 ESM 与百万级结构检索 Foldseek](08-蛋白质结构预测与功能设计/03-蛋白语言模型ESM与百万级结构检索Foldseek.md)
* [x] [04. 分子对接原理、打分函数与结合亲和力陷阱](08-蛋白质结构预测与功能设计/04-分子对接原理打分函数与结合亲和力陷阱.md)
* [x] [05. 分子动力学模拟 MD 核心原理与轨迹稳定分析](08-蛋白质结构预测与功能设计/05-分子动力学模拟MD核心原理与轨迹稳定分析.md)
* [x] [06. 理性蛋白功能设计与突变效应评估闭环](08-蛋白质结构预测与功能设计/06-理性蛋白功能设计与突变效应评估闭环.md)

---

## 十、专题九进度：宏基因组与微生物组全流程

* [x] [01. 扩增子 16S 与 ITS 降噪 ASV 原理和 DADA2 全流程](09-宏基因组与微生物组全流程/01-扩增子16S与ITS降噪ASV原理和DADA2全流程.md)
* [x] [02. 宏基因组质控、去宿主与物种分类 Kraken2 和 MetaPhlAn4](09-宏基因组与微生物组全流程/02-宏基因组质控去宿主与物种分类Kraken2和MetaPhlAn4.md)
* [x] [03. 宏基因组组装、分箱 MAGs 与 CheckM2 质量评估](09-宏基因组与微生物组全流程/03-宏基因组组装分箱MAGs与CheckM2质量评估.md)
* [x] [04. 功能谱定量 HUMAnN3、基因目录与耐药毒力挖掘](09-宏基因组与微生物组全流程/04-功能谱定量HUMAnN3基因目录与耐药毒力挖掘.md)
* [x] [05. 菌株级解析 StrainPhlAn 与宏基因组纵向因果设计](09-宏基因组与微生物组全流程/05-菌株级解析StrainPhlAn与宏基因组纵向因果设计.md)
* [x] [06. 微生物组实验设计：绝对定量内参、去污染与稳健整合](09-宏基因组与微生物组全流程/06-微生物组实验设计绝对定量内参去污染与稳健整合.md)

---

## 十一、专题十进度：空间组学与单细胞多模态整合

* [x] [01. 空间转录组测序平台原理、捕获分辨率与 Spot 解卷积](10-空间组学与单细胞多模态整合/01-空间转录组测序平台原理捕获分辨率与Spot解卷积.md)
* [x] [02. 原位成像空间组学、细胞分割误差与邻域微环境分析](10-空间组学与单细胞多模态整合/02-原位成像空间组学细胞分割误差与邻域微环境分析.md)
* [x] [03. 空间可变基因 SVG 与组织结构域空间聚类识别](10-空间组学与单细胞多模态整合/03-空间可变基因SVG与组织结构域空间聚类识别.md)
* [x] [04. 单细胞多组学联合表征：WNN 与 RNA/ATAC 模态桥接](10-空间组学与单细胞多模态整合/04-单细胞多组学联合表征WNN与RNA_ATAC模态桥接.md)
* [x] [05. 空间细胞通讯配受体推断与细胞微生态 Niche 建模](10-空间组学与单细胞多模态整合/05-空间细胞通讯配受体推断与细胞微生态Niche建模.md)
* [x] [06. 空间蛋白组、代谢组质谱成像与多模态临床转化闭环](10-空间组学与单细胞多模态整合/06-空间蛋白组代谢组质谱成像与多模态临床转化闭环.md)

---

## 十二、专题十一进度：生物基础模型与 Transformer 应用

* [x] [01. 生物序列 Transformer 核心机理、Tokenizer 与长上下文](11-生物基础模型与Transformer应用/01-生物序列Transformer核心机理Tokenizer与长上下文.md)
* [x] [02. DNA 基因组语言模型与顺式调控预测：`Enformer / Borzoi` 与 `Evo`](11-生物基础模型与Transformer应用/02-DNA基因组语言模型与顺式调控预测Enformer与Evo.md)
* [x] [03. RNA 语言模型、剪接调控与结构预测：`SpliceAI` 与 `RiNALMo`](11-生物基础模型与Transformer应用/03-RNA语言模型剪接调控与结构预测SpliceAI与RiNALMo.md)
* [x] [04. 单细胞基础模型（scFM）解剖与现实基准：`Geneformer` 与 `scGPT`](11-生物基础模型与Transformer应用/04-单细胞基础模型scGPT与Geneformer零样本基准真相.md)
* [x] [05. 跨模态生物大模型：分子图–蛋白交互、病理图像与 `ESM3`](11-生物基础模型与Transformer应用/05-跨模态生物大模型分子图病理图像与ESM3对齐.md)
* [x] [06. 生物大模型防泄漏评测、可解释性陷阱与湿实验闭环](11-生物基础模型与Transformer应用/06-生物大模型防泄漏评测可解释性陷阱与湿实验闭环.md)

---

## 十三、专题十二进度：T2T 基因组与图泛基因组

* [x] [01. T2T 超长组装架构：`Verkko / hifiasm` 与单倍型定相](12-T2T基因组与图泛基因组/01-T2T超长组装架构Verkko与hifiasm单倍型定相.md)
* [x] [02. T2T 抛光质控与着丝粒 `HOR / rDNA` 暗区解析](12-T2T基因组与图泛基因组/02-T2T抛光质控与着丝粒HOR_rDNA暗区解析.md)
* [x] [03. 长读长原生表观修饰：`5mC / 6mA` 与 `Fiber-seq` 解码](12-T2T基因组与图泛基因组/03-长读长原生表观修饰5mC_6mA与FiberSeq解码.md)
* [x] [04. 图泛基因组构建：`Minigraph-Cactus` vs `PGGB` 与图拓扑](12-T2T基因组与图泛基因组/04-图泛基因组构建MinigraphCactus与PGGB拓扑.md)
* [x] [05. 泛基因组图比对、复杂变异 `PanGenie` 分型与 `PAV` 统计](12-T2T基因组与图泛基因组/05-泛基因组图比对基因分型PanGenie与PAV统计.md)
* [x] [06. T2T 参考迁移 `LiftOver` 陷阱与 `SV-eQTL / 图 GWAS` 闭环](12-T2T基因组与图泛基因组/06-T2T参考迁移LiftOver陷阱与SV_eQTL图GWAS.md)

---

## 十四、专题十三进度（附属专题）：蛋鸡遗传育种与生信实战

> 采用与 `00-公共基座` 相同的「去序号稳定文件名 × 四大功能子仓」设计，按领域灵活增补。

* 基因组与纯系群体（`01-基因组与纯系群体/`）
  * [x] [蛋鸡参考基因组与微染色体结构陷阱](13-蛋鸡遗传育种与生信实战/01-基因组与纯系群体/蛋鸡参考基因组与微染色体结构陷阱.md)
  * [x] [ZW 性染色体与不完全剂量补偿解析](13-蛋鸡遗传育种与生信实战/01-基因组与纯系群体/ZW性染色体与不完全剂量补偿解析.md)
  * [x] [蛋鸡驯化起源与商用芯片低深度填补](13-蛋鸡遗传育种与生信实战/01-基因组与纯系群体/蛋鸡驯化起源与商用芯片低深度填补.md)
  * [x] [蛋鸡图泛基因组 `PAV` 与内源逆转录病毒 `ALVE` 图谱](13-蛋鸡遗传育种与生信实战/01-基因组与纯系群体/蛋鸡图泛基因组PAV与内源逆转录病毒ALVE图谱.md)
* 产蛋生理与蛋品质遗传（`02-产蛋生理与蛋品质遗传/`）
  * [x] [产蛋生理轴与 `100 周龄` 随机回归 `RRM` 曲线建模](13-蛋鸡遗传育种与生信实战/02-产蛋生理与蛋品质遗传/产蛋生理轴与100周龄RRM曲线建模.md)
  * [x] [蛋壳色素、自别雌雄与质量性状精确标记](13-蛋鸡遗传育种与生信实战/02-产蛋生理与蛋品质遗传/蛋壳色素自别雌雄与质量性状精确标记.md)
  * [x] [蛋壳生物矿化、内部品质与龙骨钙代谢平衡](13-蛋鸡遗传育种与生信实战/02-产蛋生理与蛋品质遗传/蛋壳生物矿化内部品质与龙骨钙代谢平衡.md)
  * [x] [孵化率遗传、隐性致死单倍型与孵前性别鉴定](13-蛋鸡遗传育种与生信实战/02-产蛋生理与蛋品质遗传/孵化率遗传隐性致死单倍型与孵前性别鉴定.md)
  * [x] [福利平养啄癖间接遗传效应 `IGE` 与热应激 `THI` 反应规范](13-蛋鸡遗传育种与生信实战/02-产蛋生理与蛋品质遗传/福利平养啄癖间接遗传效应IGE与热应激THI反应规范.md)
* 四系杂交与商业基因组育种（`03-四系杂交与商业基因组育种/`）
  * [x] [蛋鸡四系配套杂交与纯杂遗传相关 $r_{pc}$](13-蛋鸡遗传育种与生信实战/03-四系杂交与商业基因组育种/蛋鸡四系配套杂交与纯杂遗传相关r_pc.md)
  * [x] [公鸡限性 `ssGBLUP` 评估、`RFI` 与 `OCS` 保种控近交](13-蛋鸡遗传育种与生信实战/03-四系杂交与商业基因组育种/公鸡限性ssGBLUP评估RFI与OCS控近交.md)
  * [x] [`BLUPF90 / HIBLUP` 蛋鸡建模模板、`OptiSel` 选配与 `QTLdb` 注释](13-蛋鸡遗传育种与生信实战/03-四系杂交与商业基因组育种/BLUPF90_HIBLUP蛋鸡建模模板OptiSel选配与QTLdb注释.md)
* 多组学调控与抗病净化工程（`04-多组学调控与抗病净化工程/`）
  * [x] [`ChickenGTEx` 调控、肝卵黄偏斜与有核红细胞陷阱](13-蛋鸡遗传育种与生信实战/04-多组学调控与抗病净化工程/ChickenGTEx调控肝卵黄偏斜与有核红细胞陷阱.md)
  * [x] [极简 `MHC-B` 抗马立克病、`ALV` 净化与蛋鸡微生物组](13-蛋鸡遗传育种与生信实战/04-多组学调控与抗病净化工程/极简MHC_B抗马立克病ALV净化与蛋鸡微生物组.md)
  * [x] [蛋鸡脂肪肝出血综合征 `FLHS` 与 `IBV / ANP32A` 抗病新前沿](13-蛋鸡遗传育种与生信实战/04-多组学调控与抗病净化工程/蛋鸡脂肪肝出血综合征FLHS与IBV_ANP32A抗病新前沿.md)

---

## 十五、专题十四进度：表观基因组与三维染色质架构

* [x] [01. `ATAC-seq` 染色质开放、`Tn5` 偏移与 `ENCODE` 质控](14-表观基因组与三维染色质架构/01-ATACseq染色质开放Tn5偏移与ENCODE质控.md)
* [x] [02. `ChIP-seq` 与 `CUT&Tag / CUT&RUN` 低背景及 `Spike-in` 定量](14-表观基因组与三维染色质架构/02-ChIPseq与CUTTag_CUTRUN低背景及SpikeIn定量.md)
* [x] [03. `DNA` 甲基化：`WGBS` vs `EM-seq` 酶法保护与 `DMR` 模型](14-表观基因组与三维染色质架构/03-DNA甲基化WGBS与EMseq差异区域DMR建模.md)
* [x] [04. 三维基因组 `Hi-C` 矩阵构建、`ICE` 均衡与 `A/B` 区室](14-表观基因组与三维染色质架构/04-三维基因组HiC矩阵构建ICE均衡与AB区室.md)
* [x] [05. `TAD` 边界绝缘、染色质环 `Loop` 与增强子 `ABC` 模型](14-表观基因组与三维染色质架构/05-TAD边界绝缘分数染色质环Loop与增强子ABC模型.md)
* [x] [06. 单细胞 `scATAC-seq` 稀疏 `LSI` 降维与多组学桥接](14-表观基因组与三维染色质架构/06-单细胞scATACseq矩阵稀疏性LSI降维与多组学桥接.md)

---

## 十六、专题十五进度：质谱蛋白组与非靶向代谢组全流程

* [x] [01. 质谱采集模式 `DDA` 与 `DIA`、`MSFragger` 与 `DIA-NN` 检索](15-质谱蛋白组与非靶向代谢组全流程/01-质谱采集模式DDA与DIA_MSFragger与DIANN检索.md)
* [x] [02. 蛋白搜库 `FDR` 控制、目标诱饵库与蛋白推断 `Razor` 规则](15-质谱蛋白组与非靶向代谢组全流程/02-蛋白搜库FDR控制目标诱饵库与蛋白推断Razor规则.md)
* [x] [03. 定量蛋白组：`TMT` 比率压缩、`SPS-MS3` 与 `MaxLFQ` 延迟归一](15-质谱蛋白组与非靶向代谢组全流程/03-定量蛋白组TMT比率压缩SPS_MS3与MaxLFQ延迟归一.md)
* [x] [04. 修饰蛋白组：`PTM` 位点定位概率、`FLR` 与母蛋白背景校正](15-质谱蛋白组与非靶向代谢组全流程/04-修饰蛋白组PTM位点定位概率FLR与差异表达边界.md)
* [x] [05. 非靶向代谢组：`XCMS / MZmine` 峰提取、加合物去冗余与 `QC` 校正](15-质谱蛋白组与非靶向代谢组全流程/05-非靶向代谢组XCMS与MZmine峰提取加合物去冗余.md)
* [x] [06. 代谢物 `MSI` 四级置信、`GNPS FBMN` 网络与 `SIRIUS` 破译](15-质谱蛋白组与非靶向代谢组全流程/06-代谢物MSI四级置信标准GNPS分子网络与SIRIUS解析.md)

---

## 十七、专题十六进度：病毒基因组与流行病学实时追踪

* [x] [01. 病毒宏基因组 `de novo` 组装与参考偏差 `rnaviralSPAdes`](16-病毒基因组与流行病学实时追踪/01-病毒宏基因组de_novo组装与参考偏差_rnaviralSPAdes.md)
* [x] [02. 平铺扩增子 `ARTIC` 引物脱落、软裁剪与共识序列阈值](16-病毒基因组与流行病学实时追踪/02-平铺扩增子ARTIC引物脱落掩蔽与共识序列阈值.md)
* [x] [03. 宿主内准种 `iSNV` 检测：`iVar`、`LoFreq` 与双重复校验](16-病毒基因组与流行病学实时追踪/03-宿主内准种iSNV检测iVar_LoFreq与双重复校验.md)
* [x] [04. 病毒动态分型 `Pangolin / UShER` 与 `Nextclade` 突变质控](16-病毒基因组与流行病学实时追踪/04-病毒分型Pangolin_UShER与Nextclade突变质控.md)
* [x] [05. 实时演化追踪：`Nextstrain / TreeTime` 与 `BEAST 2` 动力学](16-病毒基因组与流行病学实时追踪/05-实时演化Nextstrain_Augur_TreeTime与分子钟及BEAST2.md)
* [x] [06. 分节段病毒重配追踪与污水混样 `Freyja` 谱系解卷积](16-病毒基因组与流行病学实时追踪/06-分节段病毒重配追踪与污水混样Freyja谱系解卷积.md)

---

## 十八、专题十七进度：全长异构体与表观转录组

* [x] [01. 全长 cDNA 建库：`PacBio Iso-Seq`、`ONT` 与内引发偏倚](17-全长异构体与表观转录组/01-全长cDNA建库PacBio_IsoSeq与ONT直接RNA反转录偏倚.md)
* [x] [02. 长读长转录本定性与伪影筛查：`SQANTI3`、`IsoQuant` 与 `FLAIR`](17-全长异构体与表观转录组/02-长读长转录本定性与剪接伪影SQANTI3_IsoQuant_FLAIR.md)
* [x] [03. 单细胞全长异构体：`MAS-ISO-seq / Kinnex` 与异构体切换](17-全长异构体与表观转录组/03-单细胞全长异构体测序MAS_IsoSeq_Kinnex与转换检验.md)
* [x] [04. 可变多聚腺苷酸化（`APA`）与 `3'` UTR 长度动力学](17-全长异构体与表观转录组/04-可变多聚腺苷酸化APA与3端UTR长度动力学算法.md)
* [x] [05. 表观转录组：`MeRIP-seq` 偏倚与 `Nanopore m6Anet` 单分子](17-全长异构体与表观转录组/05-表观转录组MeRIPseq峰调用与Nanopore直接RNA_m6A单分子.md)
* [x] [06. 核糖体足迹测序 `Ribo-seq`、翻译效率与 `uORF` 挖掘](17-全长异构体与表观转录组/06-核糖体足迹测序RiboSeq_TE翻译效率与uORF微肽挖掘.md)

---

## 十九、专题十八进度：系统生物学与代谢通量建模

* [x] [01. 基因组尺度代谢网络 `GEM` 构建、`GPR` 逻辑与 `MEMOTE` 质控](18-系统生物学与代谢通量建模/01-基因组尺度代谢网络GEM构建GPR逻辑与MEMOTE质控.md)
* [x] [02. 通量平衡分析：`FBA`、`pFBA` 简约解与 `FVA` 可变性区间](18-系统生物学与代谢通量建模/02-通量平衡分析FBA_pFBA简约解与FVA可变性区间.md)
* [x] [03. 代谢工程基因敲除、`OptKnock` 与通量采样空间解析](18-系统生物学与代谢通量建模/03-代谢工程基因敲除OptKnock与通量采样空间解析.md)
* [x] [04. `13C` 同位素代谢流分析（`13C-MFA`）与 `EMU` 基本代谢单元算法](18-系统生物学与代谢通量建模/04-13C同位素代谢流分析MFA与EMU基本代谢单元算法.md)
* [x] [05. 动态生化网络：`SBML / Antimony` 建模与 `Tellurium` 仿真](18-系统生物学与代谢通量建模/05-动态生化网络SBML_Antimony建模与Tellurium仿真.md)
* [x] [06. 系统生物模型参数可辨识性与 `Sloppiness` 刚柔敏感谱](18-系统生物学与代谢通量建模/06-系统生物模型参数可辨识性与Sloppiness刚柔敏感谱.md)

---

## 二十、专题十九进度：免疫信息学与适应性免疫组库

* [x] [01. `HLA` 高多态分型：`OptiType / arcasHLA` 与等位缺失 `LOHHLA`](19-免疫信息学与适应性免疫组库/01-HLA高多态分型OptiType_arcasHLA与LOHHLA缺失.md)
* [x] [02. `TCR / BCR` 重排：`MiXCR`、`TRUST4` 与 `AIRR` 克隆规范](19-免疫信息学与适应性免疫组库/02-TCR_BCR重排MiXCR与TRUST4重构及AIRR规范.md)
* [x] [03. `B` 细胞超突变 `SHM`：`Immcantation / Change-O` 与单细胞 `Dandelion`](19-免疫信息学与适应性免疫组库/03-B细胞超突变SHM_Immcantation_ChangeO与单细胞Dandelion.md)
* [x] [04. `pMHC` 递呈预测：`NetMHCpan-4.1` `EL %Rank` 与新抗原排序](19-免疫信息学与适应性免疫组库/04-pMHC递呈NetMHCpan41_EL百分位秩与新抗原排序.md)
* [x] [05. `TCR` 特异性聚类 `GLIPH2` 与 `TCRdist` 及未见表位墙](19-免疫信息学与适应性免疫组库/05-TCR特异性聚类GLIPH2与TCRdist及未见表位墙.md)
* [x] [06. 肿瘤新抗原疫苗筛选全流程与“未表达突变”假阳性](19-免疫信息学与适应性免疫组库/06-肿瘤新抗原疫苗筛选全流程与未表达突变假阳性.md)

---

## 二十一、专题二十进度：CRISPR 功能筛选与 Perturb-seq

* [x] [01. `CRISPR` 筛选模式、`500×` 文库质控与 `sgRNA` 设计](20-CRISPR功能筛选与PerturbSeq/01-CRISPR筛选原理Knockout与CRISPRi_a及文库设计.md)
* [x] [02. 富集枯竭检验：`MAGeCK RRA / MLE` 与 `BAGEL2`](20-CRISPR功能筛选与PerturbSeq/02-富集枯竭检验MAGeCK_RRA_MLE与BAGEL2.md)
* [x] [03. 基因独立偏倚：`CNV` 毒性与 `Chronos / CRISPRcleanR`](20-CRISPR功能筛选与PerturbSeq/03-基因独立假阳性CNV扩增偏倚与Chronos_CRISPRcleanR.md)
* [x] [04. 单细胞扰动：`CROP-seq`、`Mixscape` 与 `SCEPTRE`](20-CRISPR功能筛选与PerturbSeq/04-单细胞扰动PerturbSeq_CROPseq与Mixscape_SCEPTRE.md)
* [x] [05. 深层突变扫描：`DMS / MAVE`、`Enrich2` 与 `ACMG OddsPath`](20-CRISPR功能筛选与PerturbSeq/05-深层突变扫描DMS_MAVE_Enrich2与ACMG临床校准.md)
* [x] [06. 碱基与先导编辑筛选：`ABE / CBE` 与 `Sensor` 传感器](20-CRISPR功能筛选与PerturbSeq/06-碱基与先导编辑筛选ABE_CBE_pegRNA与Sensor文库.md)

---

## 二十二、专题二十一进度：肿瘤体细胞基因组与精准肿瘤

* [x] [01. 体细胞变异检测：`Mutect2`、`PoN` 与 `FFPE` 脱氨伪影](21-肿瘤体细胞基因组与精准肿瘤/01-体细胞变异检测Mutect2配对PoN与FFPE脱氨伪影.md)
* [x] [02. 肿瘤纯度与倍性：`ASCAT / PURPLE` 与 `PyClone-VI` 亚克隆](21-肿瘤体细胞基因组与精准肿瘤/02-肿瘤纯度倍性ASCAT_PURPLE与亚克隆PyCloneVI.md)
* [x] [03. 体细胞突变特征：`COSMIC SBS / DBS / ID` 与 `SigProfiler`](21-肿瘤体细胞基因组与精准肿瘤/03-体细胞突变特征COSMIC_SBS_DBS_ID与SigProfiler.md)
* [x] [04. 基因组灾难事件：`Chromothripsis` 与环状 `ecDNA` 解析](21-肿瘤体细胞基因组与精准肿瘤/04-基因组灾难事件Chromothripsis与环状ecDNA解析.md)
* [x] [05. 临床分子标志物：`TMB`、`MSI` 与 `HRD` 基因疤痕及 `HRDetect`](21-肿瘤体细胞基因组与精准肿瘤/05-临床肿瘤免疫标志物TMB_MSI与HRD临床基因疤痕.md)
* [x] [06. 液体活检：`cfDNA / ctDNA` 双链 `UMI` 与 `ichorCNA`](21-肿瘤体细胞基因组与精准肿瘤/06-液体活检cfDNA_ctDNA双链UMI与ichorCNA低深监测.md)

---

## 二十三、写作与工程约定

1. **双层分工**：长文负责按逻辑主线把“直觉 → 原理 → 推导/算例 → 实战与误区”讲透；关键词库由长文反向驱动，每张词卡控制在 450～1,000 字，避免与正文重复维护。
2. **全平台兼容链接**：全库统一使用标准 Markdown 相对路径链接与本地 SVG 矢量配图，零依赖兼容 Obsidian、GitHub、VitePress、MkDocs Material 与 Quarto。
3. **可复现配图**：所有定量曲线与原理示意图均通过 `scripts/` 目录下的脚本生成，方便统一配色与随时迭代。
