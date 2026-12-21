---
title: "09. 宏基因组与微生物组全流程 · 专题导航"
topic: "09-宏基因组与微生物组全流程"
updated: "2026-12-21"
---

# 专题九：宏基因组与微生物组全流程

本专题面向扩增子测序（`16S / ITS`）与全基因组鸟枪法宏基因组（`Shotgun Metagenomics`）工程实战，沿着“**扩增子单碱基降噪（`ASV / DADA2`）→ 鸟枪法去宿主与双路线物种定量（`Kraken2/Bracken` vs `MetaPhlAn4`）→ 无参考组装分箱与 `CheckM2 / dRep` 质量门控 → `HUMAnN3` 分层功能通路与 `ARGs` 耐药定位 → `StrainPhlAn4 / inStrain` 菌株传播与纵向混合模型 → `QMP / Spike-in` 绝对载量与低生物量 `RIDE` 质控闭环 → 病毒组噬菌体挖掘（`geNomad / VirSorter2 + CheckV + iPHoP`）**”的完整分析链条，共分为 **7 篇核心长文**，配套 18 张关键词卡片与 18 张出版级 SVG 配图。

> **前序数学基座衔接**：关于微生物组数据在单纯形上的组成封闭效应（Compositional Closure）、`CLR` 中心化对数比、伪计数敏感度以及 `Bray–Curtis / Aitchison / PERMANOVA + betadisper` 统计边界，详见 [专题四第 05 篇 · 第 3 节](../04-转录组与多组学定量/05-表观基因组与蛋白代谢微生物组定量.md) 与 [微生物组组成封闭与 CLR 距离](../关键词库/转录组与多组学/微生物组组成封闭与CLR距离.md)；本专题聚焦上游原始测序算法、组装分箱、菌株微演化与实验定量校准全工程流。

---

## 长文阅读主线（7 篇）

| 序号 | 篇目 | 核心解决的问题 | 状态 |
|---:|---|---|---|
| 01 | [扩增子 16S 与 ITS 降噪 ASV 原理和 DADA2 全流程](01-扩增子16S与ITS降噪ASV原理和DADA2全流程.md) | `97% OTU` vs `ASV`、单碱基误差模型、`PE250` 切引物后 `truncLen=(230,220)` 重叠 `30 bp`、`ITS` 变长切引物、`16S` 拷贝数偏差（`2 vs 10`）与 `Decontam` | **已完成（3 张配图）** |
| 02 | [宏基因组质控、去宿主与物种分类 Kraken2 和 MetaPhlAn4](02-宏基因组质控去宿主与物种分类Kraken2和MetaPhlAn4.md) | 双端去宿主屏蔽与理论非宿主深度、`Kraken2` (`35/31-mer`) 与 `Bracken`、`MetaPhlAn4` (`26,970` SGB) 序列vs细胞丰度 | **已完成（3 张配图）** |
| 03 | [宏基因组组装、分箱 MAGs 与 CheckM2 质量评估](03-宏基因组组装分箱MAGs与CheckM2质量评估.md) | 单样本 vs 共组装菌株冒泡（`MEGAHIT / spades.py --meta`）、`TNF +` 共丰度分箱（`MetaBAT2 / SemiBin2 / DAS Tool`）、`CheckM2` / `MIMAG`、`dRep --genomeInfo` 与 `GTDB-Tk` | **已完成（3 张配图）** |
| 04 | [功能谱定量 HUMAnN3、基因目录与耐药毒力挖掘](04-功能谱定量HUMAnN3基因目录与耐药毒力挖掘.md) | `HUMAnN3` 三级检索（`ChocoPhlAn + DIAMOND + MinPath`）与分层贡献、非冗余基因目录（`TPM / CPM`）、`RNA/DNA` 比值（`20×`）与 `CARD RGI` 潜在可移动性 | **已完成（3 张配图）** |
| 05 | [菌株级解析 StrainPhlAn 与宏基因组纵向因果设计](05-菌株级解析StrainPhlAn与宏基因组纵向因果设计.md) | `StrainPhlAn4` 与 `inStrain`（`popANI > 99.999%` 示例 vs `conANI`、单样本 `pNpS_variants`）、`SpiecEasi / SparCC`、纵向混合效应 `MaAsLin2 / LinDA` | **已完成（3 张配图）** |
| 06 | [微生物组实验设计：绝对定量内参、去污染与稳健整合](06-微生物组实验设计绝对定量内参去污染与稳健整合.md) | 流式 `QMP` 与 `Spike-in` 逆转相对假象（总菌降 `5×` 使 `40%→60%` 实为净跌 `-70%`）、`RIDE` 3 物理空白+UDI、`D6300 Mock`、`MMUPHin` 与 `PICRUSt2` 边界 | **已完成（3 张配图）** |
| 07 | [病毒组噬菌体挖掘：`VirSorter2`、`CheckV` 与宿主预测](07-病毒组噬菌体挖掘VirSorter2_CheckV与宿主预测.md) | `geNomad / VirSorter2` 游离与前噬菌体识别、`CheckV` `MIUViG` 分级与 `DTR` 环化及宿主侧翼边界修剪、`95% ANI / 85% AF` 聚类 `vOTU` 与 `iPHoP` 多证据宿主预测 | **已完成** |

---

## 本专题配套关键词库（18 张词卡）

* **扩增子降噪与去污染**：[扩增子 ASV 降噪 DADA2 与 OTU 对比](../关键词库/宏基因组/扩增子ASV降噪DADA2与OTU对比.md) ｜ [双端重叠合并与 ITS 变长引物切除](../关键词库/宏基因组/双端重叠合并与ITS变长引物切除.md) ｜ [核糖体 16S 拷贝数偏差与试剂盒污染 Decontam](../关键词库/宏基因组/核糖体16S拷贝数偏差与试剂盒污染Decontam.md)
* **鸟枪法去宿主与物种剖析**：[宏基因组去宿主 Bowtie2 与有效微生物深度](../关键词库/宏基因组/宏基因组去宿主Bowtie2与有效微生物深度.md) ｜ [物种分类 Kraken2 的 LCA 与 Bracken 贝叶斯重分配](../关键词库/宏基因组/物种分类Kraken2的LCA与Bracken贝叶斯重分配.md) ｜ [标记基因 MetaPhlAn4 与序列丰度 vs 细胞丰度](../关键词库/宏基因组/标记基因MetaPhlAn4与序列丰度vs细胞丰度.md)
* **组装、分箱与基因组质控**：[宏基因组共组装 MEGAHIT 与 DeBruijn 图菌株冒泡](../关键词库/宏基因组/宏基因组共组装MEGAHIT与DeBruijn图菌株冒泡.md) ｜ [分箱原理 TNF 与跨样本共丰度 SemiBin2](../关键词库/宏基因组/分箱原理TNF与跨样本共丰度SemiBin2.md) ｜ [基因组完整度 CheckM2_MIMAG 标准与 dRep 去冗余](../关键词库/宏基因组/基因组完整度CheckM2_MIMAG标准与dRep去冗余.md)
* **功能通路与耐药组挖掘**：[功能通路定量 HUMAnN3 分层贡献与 MinPath](../关键词库/宏基因组/功能通路定量HUMAnN3分层贡献与MinPath.md) ｜ [非冗余基因目录 TPM 定量与 RNA_DNA 活性比](../关键词库/宏基因组/非冗余基因目录TPM定量与RNA_DNA活性比.md) ｜ [耐药基因 CARD_RGI 质控与可移动元件共定位](../关键词库/宏基因组/耐药基因CARD_RGI质控与可移动元件共定位.md)
* **菌株追踪与纵向队列统计**：[菌株追踪 StrainPhlAn4 与 inStrain 的 popANI 区别](../关键词库/宏基因组/菌株追踪StrainPhlAn4与inStrain的popANI区别.md) ｜ [菌群共现网络 SparCC_SpiecEasi 与组成伪相关](../关键词库/宏基因组/菌群共现网络SparCC_SpiecEasi与组成伪相关.md) ｜ [纵向队列混合效应 MaAsLin2 防伪重复设计](../关键词库/宏基因组/纵向队列混合效应MaAsLin2防伪重复设计.md)
* **绝对定量与机制闭环**：[绝对定量 QMP 流式细胞与 SpikeIn 内参校准](../关键词库/宏基因组/绝对定量QMP流式细胞与SpikeIn内参校准.md) ｜ [低生物量污染 RIDE 规范与 Mock 群落质控](../关键词库/宏基因组/低生物量污染RIDE规范与Mock群落质控.md) ｜ [批次矫正 MMUPHin 与 16S 功能推断 PICRUSt2 边界](../关键词库/宏基因组/批次矫正MMUPHin与16S功能推断PICRUSt2边界.md)

---

返回[知识库总览](../README.md) ｜ 返回[专题八导航](../08-蛋白质结构预测与功能设计/README.md) ｜ 进入[关键词库总目录](../关键词库/README.md)
