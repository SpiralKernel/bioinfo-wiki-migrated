---
title: "20. CRISPR 功能筛选与 Perturb-seq 专题导航"
topic: "20-CRISPR功能筛选与PerturbSeq"
updated: "2027-01-01"
---

# 专题二十：CRISPR 功能筛选、Perturb-seq 与变异效应图谱

读筛选结果时，先说清比较对象和统计单位。接下来的例子分别讨论排名、共同背景、单细胞数据和变异效应图。

## 文章目录

| 篇目 | 读完后试着回答 |
| --- | --- |
| [功能筛选图中的变化是相对谁而言？](01-CRISPR筛选原理Knockout与CRISPRi_a及文库设计.md) | 把甲减乙换成乙减甲，原来的结果变了吗？ |
| [怎样区分筛选结果中的效应、排名和显著性？](02-富集枯竭检验MAGeCK_RRA_MLE与BAGEL2.md) | 排第一的条目一定比排第二的变化大很多吗？ |
| [拷贝数差异怎样影响筛选结果的解释？](03-基因独立假阳性CNV扩增偏倚与Chronos_CRISPRcleanR.md) | 相邻的五个条目方向一致，算五次独立重复吗？ |
| [单细胞扰动图里，细胞数和样本数差在哪？](04-单细胞扰动PerturbSeq_CROPseq与Mixscape_SCEPTRE.md) | 一位供体贡献了九成的点，整体均值更接近谁？ |
| [怎样读变异效应图上的颜色和分数？](05-深层突变扫描DMS_MAVE_Enrich2与ACMG临床校准.md) | 两篇文章都把一个格子涂成深红色，数值就接近吗？ |
| [编辑结果表里，计划和观测怎样对应？](06-碱基与先导编辑筛选ABE_CBE_pegRNA与Sensor文库.md) | 两张表分别写了 80% 和 60%，可以直接相减吗？ |

## 本专题配套关键词库（18 张词卡）

* **筛选模式与文库质控（第 01 篇）**：[基因编辑筛选CRISPR_KO_CRISPRi与CRISPRa机制差异](../关键词库/CRISPR功能筛选与扰动/基因编辑筛选CRISPR_KO_CRISPRi与CRISPRa机制差异.md) ｜ [混合文库覆盖度500x与Gini均匀度基线质控](../关键词库/CRISPR功能筛选与扰动/混合文库覆盖度500x与Gini均匀度基线质控.md) ｜ [sgRNA设计打分Azimuth靶向效率与CFD脱靶惩罚](../关键词库/CRISPR功能筛选与扰动/sgRNA设计打分Azimuth靶向效率与CFD脱靶惩罚.md)
* **富集枯竭与必备分类（第 02 篇）**：[筛选统计检验MAGeCK负二项方差与RRA排序聚合](../关键词库/CRISPR功能筛选与扰动/筛选统计检验MAGeCK负二项方差与RRA排序聚合.md) ｜ [多条件建模MAGeCK_MLE广义线性与Beta分数](../关键词库/CRISPR功能筛选与扰动/多条件建模MAGeCK_MLE广义线性与Beta分数.md) ｜ [必备基因分类BAGEL2贝叶斯因子与正负对照QC](../关键词库/CRISPR功能筛选与扰动/必备基因分类BAGEL2贝叶斯因子与正负对照QC.md)
* **CNV 纠偏与动力学建模（第 03 篇）**：[拷贝数扩增DSB毒性与基因独立假阳性偏倚](../关键词库/CRISPR功能筛选与扰动/拷贝数扩增DSB毒性与基因独立假阳性偏倚.md) ｜ [局域滑动窗校正CRISPRcleanR无监督除噪边界](../关键词库/CRISPR功能筛选与扰动/局域滑动窗校正CRISPRcleanR无监督除噪边界.md) ｜ [增殖动力学模型Chronos纠偏与DepMap基因效应度](../关键词库/CRISPR功能筛选与扰动/增殖动力学模型Chronos纠偏与DepMap基因效应度.md)
* **单细胞扰动与因果检验（第 04 篇）**：[单细胞扰动读取CROPseq与Feature_Barcoding双机制](../关键词库/CRISPR功能筛选与扰动/单细胞扰动读取CROPseq与Feature_Barcoding双机制.md) ｜ [单细胞逃逸剔除Mixscape混合高斯未扰动识别](../关键词库/CRISPR功能筛选与扰动/单细胞逃逸剔除Mixscape混合高斯未扰动识别.md) ｜ [低MOI单细胞检验SCEPTRE条件置换与零校准](../关键词库/CRISPR功能筛选与扰动/低MOI单细胞检验SCEPTRE条件置换与零校准.md)
* **DMS 与临床变异解读（第 05 篇）**：[深层突变扫描DMS与MAVE变异效应图谱设计](../关键词库/CRISPR功能筛选与扰动/深层突变扫描DMS与MAVE变异效应图谱设计.md) ｜ [多时间点随机效应回归Enrich2功能得分统计](../关键词库/CRISPR功能筛选与扰动/多时间点随机效应回归Enrich2功能得分统计.md) ｜ [临床功能证据ACMG_PS3_BS3与OddsPath贝叶斯校准](../关键词库/CRISPR功能筛选与扰动/临床功能证据ACMG_PS3_BS3与OddsPath贝叶斯校准.md)
* **精准单碱基与先导筛选（第 06 篇）**：[单碱基编辑筛选CBE_ABE编辑窗与旁观者突变解析](../关键词库/CRISPR功能筛选与扰动/单碱基编辑筛选CBE_ABE编辑窗与旁观者突变解析.md) ｜ [先导编辑pegRNA设计PBS_RTT与高效筛查策略](../关键词库/CRISPR功能筛选与扰动/先导编辑pegRNA设计PBS_RTT与高效筛查策略.md) ｜ [顺式靶向传感器Sensor文库与实测编辑效率矫正](../关键词库/CRISPR功能筛选与扰动/顺式靶向传感器Sensor文库与实测编辑效率矫正.md)

---

返回[知识库总览](../README.md) ｜ 返回[专题十九导航](../19-免疫信息学与适应性免疫组库/README.md) ｜ 进入[关键词库总目录](../关键词库/README.md)
