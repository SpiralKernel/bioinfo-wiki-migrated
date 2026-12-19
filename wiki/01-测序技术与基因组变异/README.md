---
title: "01. 测序技术与基因组变异 · 专题导航"
topic: "01-测序技术与基因组变异"
updated: "2026-12-03"
---

# 专题一：测序技术与基因组变异

本专题沿着“**分子物理信号 → 读段与质控 → 全类型基因组变异检测 → 标准化过滤与功能注释**”的完整科研主干，共分为 **7 篇核心长文**（上篇测序 3 篇，下篇变异 4 篇），并配套原理与仪器厂商关键词卡片。

---

## 上篇：测序技术（从物理信号到 FASTQ）

| 序号 | 篇目 | 核心解决的问题 | 状态 |
|---:|---|---|---|
| 01 | [一代与二代测序原理：从 Sanger 到高通量短读长](01-一代与二代测序原理.md) | 拆解 Sanger、Illumina SBS、华大 DNBSEQ、Ion Torrent 及新一代高精短读长的物理信号、数学模型与误差根源 | **已完成（4 张配图）** |
| 02 | [三代单分子长读长测序原理：PacBio HiFi 与 Nanopore](02-三代单分子长读长测序原理.md) | 拆解单分子实时荧光、SMRTbell 共识数学、纳米孔电流 Squiggle 与直接修饰，建立一二三代横向选型框架 | **已完成（4 张配图）** |
| 03 | [从核酸样本到 FASTQ：建库、覆盖度与质控实战](03-从核酸样本到FASTQ.md) | 打通 PCR 偏倚、UMI、接头/Index、双端插入片段、泊松覆盖分布与 FastQC/fastp/NanoPlot 异常图谱排错 | **已完成（4 张配图）** |

---

## 下篇：基因组变异（从比对到注释闭环）

| 序号 | 篇目 | 核心解决的问题 | 状态 |
|---:|---|---|---|
| 04 | [基因组变异全景与小变异检测（SNV / Indel / MNV）](04-基因组变异全景与小变异检测.md) | 全类型变异尺度与证据地图、比对原理、碱基似然/局部组装/深度学习调用范式与 GVCF 联合分型 | **已完成（4 张配图）** |
| 05 | [结构变异（SV）、拷贝数（CNV）与存在缺失变异（PAV）](05-结构变异CNV与PAV.md) | SV 四大信号与长短读长/组装对比、BND 与群体合并、CNV 深度校正与 BAF/LOH 判读、泛基因组 PAV | **已完成（4 张配图）** |
| 06 | [重复区变异：串联重复（STR/VNTR）与转座子插入（TE）](06-重复区变异STR与TE.md) | 重复区为何是常规调用器盲区，STR 短长读长分型原理（ExpansionHunter vs TRGT）与 TE/MEI 检测思路 | **已完成（4 张配图）** |
| 07 | [变异后处理、基准评估与功能注释实战](07-变异后处理基准评估与功能注释.md) | VCF 编码与左对齐标准化、`bcftools` 表达式与掩蔽大坑、GIAB 真值评估、GFF3/GTF 与 SnpEff/VEP 功能注释 | **已完成（4 张配图）** |

---

## 本专题配套关键词库

* **测序原理（12 篇）**：
  * [Sanger 链终止测序](../关键词库/测序原理/Sanger链终止测序.md)
  * [边合成边测序（SBS）](../关键词库/测序原理/边合成边测序-SBS.md)
  * [桥式扩增与 ExAmp](../关键词库/测序原理/桥式扩增与ExAmp.md)
  * [Phasing 与 Pre-phasing](../关键词库/测序原理/Phasing与Pre-phasing.md)
  * [滚环扩增 RCA 与 DNB](../关键词库/测序原理/滚环扩增RCA与DNB.md)
  * [cPAS 与 Avidity 亲合力测序](../关键词库/测序原理/cPAS与Avidity亲合力测序.md)
  * [同聚物与 Flowgram](../关键词库/测序原理/同聚物与Flowgram.md)
  * [Phred 质量值](../关键词库/测序原理/Phred质量值.md)
  * [ZMW 零模波导孔与 SMRTbell](../关键词库/测序原理/ZMW零模波导孔与SMRTbell.md)
  * [HiFi 与 CCS 同分子共识](../关键词库/测序原理/HiFi与CCS同分子共识.md)
  * [纳米孔 Squiggle 与碱基识别](../关键词库/测序原理/纳米孔Squiggle与碱基识别.md)
  * [直接 RNA 与表观修饰测序](../关键词库/测序原理/直接RNA与表观修饰测序.md)
* **格式与质控（7 篇）**：
  * [FASTA 与 FASTQ](../关键词库/格式与质控/FASTA与FASTQ.md)
  * [文库接头与 Index Hopping](../关键词库/格式与质控/文库接头与IndexHopping.md)
  * [插入片段与双端测序](../关键词库/格式与质控/插入片段与双端测序.md)
  * [UMI 与细胞条形码](../关键词库/格式与质控/UMI与细胞条形码.md)
  * [测序深度与覆盖广度](../关键词库/格式与质控/测序深度与覆盖广度.md)
  * [FastQC 与 fastp](../关键词库/格式与质控/FastQC与fastp.md)
  * [基因组坐标与 GFF3/GTF](../关键词库/格式与质控/基因组坐标与GFF3_GTF.md)
* **变异与比对（15 篇）**：
  * [SAM 与 BAM 及 CRAM](../关键词库/变异与比对/SAM与BAM及CRAM.md)
  * [SNV 与 Indel 与 MNV](../关键词库/变异与比对/SNV与Indel与MNV.md)
  * [基因型似然与 PL/GQ](../关键词库/变异与比对/基因型似然与PL_GQ.md)
  * [GVCF 与联合分型](../关键词库/变异与比对/GVCF与联合分型.md)
  * [小变异检测工具选型](../关键词库/变异与比对/小变异检测工具选型.md)
  * [结构变异 SV 信号与类型](../关键词库/变异与比对/结构变异SV信号与类型.md)
  * [VCF 中的 SVTYPE 与 BND](../关键词库/变异与比对/VCF中的SVTYPE与BND.md)
  * [CNV 与 Log2Ratio 及 LOH](../关键词库/变异与比对/CNV与Log2Ratio及LOH.md)
  * [PAV 与泛基因组比较](../关键词库/变异与比对/PAV与泛基因组比较.md)
  * [串联重复 STR 与 VNTR](../关键词库/变异与比对/串联重复STR与VNTR.md)
  * [转座子插入 TE 与 TSD](../关键词库/变异与比对/转座子插入TE与TSD.md)
  * [重复区检测工具选型](../关键词库/变异与比对/重复区检测工具选型.md)
  * [VCF 标准化与 bcftools 表达式](../关键词库/变异与比对/VCF标准化与bcftools表达式.md)
  * [变异基准评估与 GIAB](../关键词库/变异与比对/变异基准评估与GIAB.md)
  * [变异注释 SnpEff 与 VEP](../关键词库/变异与比对/变异注释SnpEff与VEP.md)
* **仪器与厂商（6 篇）**：
  * [Illumina](../关键词库/仪器与厂商/Illumina.md)
  * [华大智造（MGI）](../关键词库/仪器与厂商/华大智造-MGI.md)
  * [Thermo Fisher（ABI 与 Ion Torrent）](../关键词库/仪器与厂商/ThermoFisher-ABI与IonTorrent.md)
  * [Element Biosciences](../关键词库/仪器与厂商/Element-Biosciences.md)
  * [PacBio](../关键词库/仪器与厂商/PacBio.md)
  * [Oxford Nanopore Technologies](../关键词库/仪器与厂商/Oxford-Nanopore.md)

---

返回[知识库总览](../README.md) ｜ 进入[关键词库总目录](../关键词库/README.md)
