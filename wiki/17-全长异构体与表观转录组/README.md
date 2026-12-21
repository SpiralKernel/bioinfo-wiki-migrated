---
title: "17. 全长异构体与表观转录组 · 专题导航"
topic: "17-全长异构体与表观转录组"
updated: "2026-12-21"
---

# 专题十七：全长异构体测序、可变多聚腺苷酸化与表观转录组

本专题突破短读长 `RNA-seq` 把外显子切得支离破碎的极限，打通 **单分子全长异构体测序（`PacBio Iso-Seq / ONT DRS`）**、**转录本结构质控（`SQANTI3 / IsoQuant`）**、**单细胞串联长读长（`MAS-ISO-seq / Kinnex`）**、**3' UTR 可变加尾（`APA`）**、**无需抗体的直接 RNA 修饰定量（`m6Anet / Dorado`）** 到 **核糖体足迹翻译组（`Ribo-seq / TE / uORF`）→ `A-to-I` RNA 编辑（`REDItools2 / AEI`）与环状 RNA（`CIRI2 / CIRI-long`）** 的完整闭环，共 **7 篇核心长文**、**18 张对称关键词卡片**与 **18 张出版级 SVG 配图**。

> **跨专题衔接**：常规短读长局部剪接指数（`rMATS PSI`）与等位特异表达见[专题七第 02 篇](../07-转录调控网络剪接与因果推断/02-可变剪接定量rMATS与等位特异表达ASE.md)；常规单细胞短读长聚类与伪混池差异见[专题四第 03–04 篇](../04-转录组与多组学定量/03-单细胞转录组质控降维与聚类边界.md)。

---

## 长文阅读主线（7 篇）

| 序号 | 篇目 | 核心解决的问题 | 状态 |
|---:|---|---|---|
| 01 | [全长 cDNA 建库：`PacBio Iso-Seq`、`ONT` 与内引发偏倚](01-全长cDNA建库PacBio_IsoSeq与ONT直接RNA反转录偏倚.md) | `PacBio Iso-Seq`（`lima` + `isoseq refine`）vs `ONT` 直接 cDNA 与直接 RNA（`DRS`）；基因组富 `A` 区引起的 **oligo-dT 内部错误引发（Intrapriming）** 制造假短转录本 | **已完成（3 张配图）** |
| 02 | [长读长转录本定性与伪影筛查：`SQANTI3`、`IsoQuant` 与 `FLAIR`](02-长读长转录本定性与剪接伪影SQANTI3_IsoQuant_FLAIR.md) | **`SQANTI3`（Tardáguila / Pardo-Palacios）** 结构分类 **`FSM / ISM / NIC / NNC`**；揪出 **`RT-Switching`** 假模板切换剪接环；比较 **`IsoQuant`（Prjibelski 2023）** 内含子图、`Bambu` 与 `FLAIR` | **已完成（3 张配图）** |
| 03 | [单细胞全长异构体：`MAS-ISO-seq / Kinnex` 与异构体切换](03-单细胞全长异构体测序MAS_IsoSeq_Kinnex与转换检验.md) | **`MAS-ISO-seq / PacBio Kinnex`（Al’Khafaji 2023）** 编程串联 `8–16` 条 cDNA 使长读通量暴涨 `12–32×`；长读下细胞条码与 `UMI` 容错找回；**异构体切换（Isoform Switching）** 如何掩藏在零变化的基因总表达里 | **已完成（3 张配图）** |
| 04 | [可变多聚腺苷酸化（`APA`）与 `3'` UTR 长度动力学](04-可变多聚腺苷酸化APA与3端UTR长度动力学算法.md) | 近端 vs 远端 `poly(A)` 切割开关使癌细胞 `3' UTR` 缩短以逃逸 `miRNA/RBP` 抑制；短读长推算 **`DaPars`（Xia 2014）/`QAPA`（Ha 2018）/`APAlyzer`** 对比长读长直测 **`AAUAAA`** 信号定标 | **已完成（3 张配图）** |
| 05 | [表观转录组：`MeRIP-seq` 偏倚与 `Nanopore m6Anet` 单分子解码](05-表观转录组MeRIPseq峰调用与Nanopore直接RNA_m6A单分子.md) | 短读抗体富集 `MeRIP-seq` 的峰宽粗糙、交叉反应与高 Input 表达混淆；**`Nanopore DRS` + `m6Anet`（Hendra 2022）** 多实例学习（`MIL`）实现 **`DRACH` 基序单分子化学计量比（Stoichiometry）** 及 `Dorado pseU` | **已完成（3 张配图）** |
| 06 | [核糖体足迹测序 `Ribo-seq`、翻译效率与 `uORF` 挖掘](06-核糖体足迹测序RiboSeq_TE翻译效率与uORF微肽挖掘.md) | **`Ribo-seq`（Ingolia 2009）** 提取 `28–30 nt` 保护片段并检验 **`3-nt` 周期性**与 **`P-site` 偏移定标**；严禁裸算 `RPF / RNA` 比率，必用 **`anota2seq / Xtail / ~Assay+Condition+Assay:Condition`** 交互模型分离真实翻译调控与缓冲；`uORF / smORF` 发现 | **已完成（3 张配图）** |
| 07 | [RNA 编辑 `A-to-I` 检测与环状 RNA `circRNA` 全流程](07-RNA编辑A_to_I检测与环状RNA_circRNA全流程.md) | **`ADAR1/2` `A-to-I`** 表现为 `A>G` 错配机理、配对 DNA / 链特异性 / `Alu` 唯一比对剥离 `SNP`（`REDItools2 / JACUSA2`）与无深偏倚 **`Alu Editing Index (AEI)`**；**`circRNA`** 反向剪接 `BSJ`、`RNase R` 与 **`CIRI2 / CIRCexplorer2 / CIRIquant`** 假环排雷及 **`isoCirc / CIRI-long`** 长读长全长解析 | **已完成（独立长文）** |

---

## 本专题配套关键词库（18 张词卡）

* **全长建库与前处理（第 01 篇）**：[全长转录组IsoSeq流程lima与refine去嵌合](../关键词库/全长异构体与表观转录/全长转录组IsoSeq流程lima与refine去嵌合.md) ｜ [寡聚dT内引发假截断Intrapriming陷阱](../关键词库/全长异构体与表观转录/寡聚dT内引发假截断Intrapriming陷阱.md) ｜ [PacBio_IsoSeq与ONT直接RNA_DRS对比](../关键词库/全长异构体与表观转录/PacBio_IsoSeq与ONT直接RNA_DRS对比.md)
* **结构注释与伪影清洗（第 02 篇）**：[SQANTI3四类剪接分类FSM_ISM_NIC_NNC](../关键词库/全长异构体与表观转录/SQANTI3四类剪接分类FSM_ISM_NIC_NNC.md) ｜ [反转录模板切换假剪接RT_Switching](../关键词库/全长异构体与表观转录/反转录模板切换假剪接RT_Switching.md) ｜ [长读长转录本定量IsoQuant内含子图与Bambu](../关键词库/全长异构体与表观转录/长读长转录本定量IsoQuant内含子图与Bambu.md)
* **单细胞全长与异构体切换（第 03 篇）**：[串联单细胞长读长MAS_IsoSeq与Kinnex扩增](../关键词库/全长异构体与表观转录/串联单细胞长读长MAS_IsoSeq与Kinnex扩增.md) ｜ [单细胞长读长Barcode与UMI编辑距离找回](../关键词库/全长异构体与表观转录/单细胞长读长Barcode与UMI编辑距离找回.md) ｜ [异构体切换IsoformSwitching掩盖基因均值](../关键词库/全长异构体与表观转录/异构体切换IsoformSwitching掩盖基因均值.md)
* **可变加尾与 3' UTR（第 04 篇）**：[可变多聚腺苷酸化APA近端短UTR逃逸机制](../关键词库/全长异构体与表观转录/可变多聚腺苷酸化APA近端短UTR逃逸机制.md) ｜ [短读长APA推算DaPars_QAPA与APAlyzer比较](../关键词库/全长异构体与表观转录/短读长APA推算DaPars_QAPA与APAlyzer比较.md) ｜ [长读长直测PolyA加尾信号AAUAAA精准定标](../关键词库/全长异构体与表观转录/长读长直测PolyA加尾信号AAUAAA精准定标.md)
* **表观转录组直接测序（第 05 篇）**：[表观转录组MeRIPseq抗体富集与输入偏倚](../关键词库/全长异构体与表观转录/表观转录组MeRIPseq抗体富集与输入偏倚.md) ｜ [纳米孔直接RNA_m6Anet多实例化学计量比](../关键词库/全长异构体与表观转录/纳米孔直接RNA_m6Anet多实例化学计量比.md) ｜ [Dorado原生RNA修饰基序DRACH与假尿嘧啶](../关键词库/全长异构体与表观转录/Dorado原生RNA修饰基序DRACH与假尿嘧啶.md)
* **翻译组与微肽发现（第 06 篇）**：[核糖体足迹RiboSeq三核苷酸周期性与P位点偏移](../关键词库/全长异构体与表观转录/核糖体足迹RiboSeq三核苷酸周期性与P位点偏移.md) ｜ [翻译效率TE交互模型anota2seq与缓冲陷阱](../关键词库/全长异构体与表观转录/翻译效率TE交互模型anota2seq与缓冲陷阱.md) ｜ [上游开放阅读框uORF与微肽smORF核糖体停滞](../关键词库/全长异构体与表观转录/上游开放阅读框uORF与微肽smORF核糖体停滞.md)

---

返回[知识库总览](../README.md) ｜ 返回[专题十六导航](../16-病毒基因组与流行病学实时追踪/README.md) ｜ 进入[关键词库总目录](../关键词库/README.md)
