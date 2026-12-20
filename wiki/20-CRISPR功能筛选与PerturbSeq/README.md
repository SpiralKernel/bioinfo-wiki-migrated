---
title: "20. CRISPR 功能筛选与 Perturb-seq 专题导航"
topic: "20-CRISPR功能筛选与PerturbSeq"
updated: "2026-12-20"
---

# 专题二十：CRISPR 功能筛选、Perturb-seq 与变异效应图谱

本专题聚焦 **高通量功能基因组因果扰动（`Pooled CRISPR Screens + Perturb-seq + DMS/MAVE + Base/Prime Editing`）** 的实验设计与生信统计核心——打通从基因组尺度混合文库建库、`MAGeCK / BAGEL2 / Chronos` 计数建模与 `CNV` 基因独立毒性的去伪、到单细胞微扰 `Perturb-seq` 逃逸检测、蛋白质深层突变扫描临床 `OddsPath` 校准及碱基/先导编辑传感器文库的完整闭环，共 **6 篇核心长文**、**18 张对称关键词卡片**与 **18 张出版级 SVG 配图**。

> **跨专题衔接**：大规模批量差异检验的负二项广义线性模型基础见[专题四第 02 篇](../04-转录组与多组学定量/02-差异表达设计矩阵效应收缩与富集分析.md)；单细胞多模态整合与扰动基因程序表征见[专题十第 04 篇](../10-空间组学与单细胞多模态整合/04-单细胞多组学联合表征WNN与RNA_ATAC模态桥接.md)。

---

## 长文阅读主线（6 篇）

| 序号 | 篇目 | 核心解决的问题 | 状态 |
|---:|---|---|---|
| 01 | [`CRISPR` 筛选模式对比、`500×` 文库均匀度质控与 `sgRNA` 设计](01-CRISPR筛选原理Knockout与CRISPRi_a及文库设计.md) | `CRISPR KO / CRISPRi / CRISPRa` 机制与表型窗口差异；为什么混合文库全程死卡 **`300–500×` 覆盖度** 与低 `Gini < 0.1–0.2`；`Azimuth` 在靶活性 vs `CFD` 脱靶惩罚及 `4–6` 条独立 `sgRNA/基因` | **已完成（3 张配图）** |
| 02 | [富集枯竭检验：`MAGeCK RRA / MLE` 与 `BAGEL2` 贝叶斯因子](02-富集枯竭检验MAGeCK_RRA_MLE与BAGEL2.md) | **`MAGeCK`（Li et al., *Genome Biol* 2014）** 负二项均值-方差建模、稳健排序聚合 `RRA` 及多时间点广义线性 `MLE` `Beta` 分数；**`BAGEL2`（Kim & Hart, *Genome Med* 2021）** 基于核心必备/非必备金标准集计算 `Bayes Factor` 与 `PR-AUC` 质控 | **已完成（3 张配图）** |
| 03 | [拷贝数假阳性偏倚：`CRISPRcleanR` 与 `Chronos` 动力学纠偏](03-基因独立假阳性CNV扩增偏倚与Chronos_CRISPRcleanR.md) | 为何高拷贝扩增区在 `CRISPR KO` 下哪怕切非编码区也触发多 `DSB` 周期阻滞造假必杀信号；**`CRISPRcleanR`（Iorio 2018）** 染色体坐标滑动段无参校正与 **`Chronos`（Dempster, *Genome Biol* 2021）** 细胞动力学模型 | **已完成（3 张配图）** |
| 04 | [单细胞微扰：`CROP-seq`、`Mixscape` 逃逸与 `SCEPTRE` 零校准](04-单细胞扰动PerturbSeq_CROPseq与Mixscape_SCEPTRE.md) | `Feature Barcoding` 直接捕获 vs **`CROP-seq`（Datlinger, *Nat Methods* 2017）** Pol II 3′ UTR 巧妙设计；**`Mixscape`（Papalexi, *Nat Genet* 2021）** GMM 分离未扰动“逃逸细胞”；**`SCEPTRE`（Barry, *Genome Biol* 2021）** 条件重抽样消除稀疏混杂假阳性 | **已完成（3 张配图）** |
| 05 | [深层突变扫描 `DMS / MAVE`、`Enrich2` 与 `ACMG` 临床校准](05-深层突变扫描DMS_MAVE_Enrich2与ACMG临床校准.md) | 饱和突变构建全蛋白适应度景观；**`Enrich2`（Rubin, *Genome Biol* 2017）** 多时间点加权最小二乘回归与跨重复随机效应整合；**ClinGen SVI（Brnich 2019）** 基于已知致病/良性基准校准 `OddsPath` 赋予 `PS3/BS3` | **已完成（3 张配图）** |
| 06 | [碱基与先导编辑筛选：`ABE / CBE` 旁观者与 `Sensor` 传感器](06-碱基与先导编辑筛选ABE_CBE_pegRNA与Sensor文库.md) | 无 `DSB` 碱基编辑器 **`CBE (C→T)` / `ABE (A→G)`（Hanna & Cuella-Martin, *Cell* 2021）** 编辑窗（`4–8 nt`）与旁观者突变混淆；先导编辑 `pegRNA（PBS + RTT）` 及 **`cis Sensor` 传感器文库** 实测真实编辑率纠偏 | **已完成（3 张配图）** |

---

## 本专题配套关键词库（18 张词卡）

* **筛选模式与文库质控（第 01 篇）**：[基因编辑筛选CRISPR_KO_CRISPRi与CRISPRa机制差异](../关键词库/CRISPR功能筛选与扰动/基因编辑筛选CRISPR_KO_CRISPRi与CRISPRa机制差异.md) ｜ [混合文库覆盖度500x与Gini均匀度基线质控](../关键词库/CRISPR功能筛选与扰动/混合文库覆盖度500x与Gini均匀度基线质控.md) ｜ [sgRNA设计打分Azimuth靶向效率与CFD脱靶惩罚](../关键词库/CRISPR功能筛选与扰动/sgRNA设计打分Azimuth靶向效率与CFD脱靶惩罚.md)
* **富集枯竭与必备分类（第 02 篇）**：[筛选统计检验MAGeCK负二项方差与RRA排序聚合](../关键词库/CRISPR功能筛选与扰动/筛选统计检验MAGeCK负二项方差与RRA排序聚合.md) ｜ [多条件建模MAGeCK_MLE广义线性与Beta分数](../关键词库/CRISPR功能筛选与扰动/多条件建模MAGeCK_MLE广义线性与Beta分数.md) ｜ [必备基因分类BAGEL2贝叶斯因子与正负对照QC](../关键词库/CRISPR功能筛选与扰动/必备基因分类BAGEL2贝叶斯因子与正负对照QC.md)
* **CNV 纠偏与动力学建模（第 03 篇）**：[拷贝数扩增DSB毒性与基因独立假阳性偏倚](../关键词库/CRISPR功能筛选与扰动/拷贝数扩增DSB毒性与基因独立假阳性偏倚.md) ｜ [局域滑动窗校正CRISPRcleanR无监督除噪边界](../关键词库/CRISPR功能筛选与扰动/局域滑动窗校正CRISPRcleanR无监督除噪边界.md) ｜ [增殖动力学模型Chronos纠偏与DepMap基因效应度](../关键词库/CRISPR功能筛选与扰动/增殖动力学模型Chronos纠偏与DepMap基因效应度.md)
* **单细胞扰动与因果检验（第 04 篇）**：[单细胞扰动读取CROPseq与Feature_Barcoding双机制](../关键词库/CRISPR功能筛选与扰动/单细胞扰动读取CROPseq与Feature_Barcoding双机制.md) ｜ [单细胞逃逸剔除Mixscape混合高斯未扰动识别](../关键词库/CRISPR功能筛选与扰动/单细胞逃逸剔除Mixscape混合高斯未扰动识别.md) ｜ [低MOI单细胞检验SCEPTRE条件置换与零校准](../关键词库/CRISPR功能筛选与扰动/低MOI单细胞检验SCEPTRE条件置换与零校准.md)
* **DMS 与临床变异解读（第 05 篇）**：[深层突变扫描DMS与MAVE变异效应图谱设计](../关键词库/CRISPR功能筛选与扰动/深层突变扫描DMS与MAVE变异效应图谱设计.md) ｜ [多时间点随机效应回归Enrich2功能得分统计](../关键词库/CRISPR功能筛选与扰动/多时间点随机效应回归Enrich2功能得分统计.md) ｜ [临床功能证据ACMG_PS3_BS3与OddsPath贝叶斯校准](../关键词库/CRISPR功能筛选与扰动/临床功能证据ACMG_PS3_BS3与OddsPath贝叶斯校准.md)
* **精准单碱基与先导筛选（第 06 篇）**：[单碱基编辑筛选CBE_ABE编辑窗与旁观者突变解析](../关键词库/CRISPR功能筛选与扰动/单碱基编辑筛选CBE_ABE编辑窗与旁观者突变解析.md) ｜ [先导编辑pegRNA设计PBS_RTT与高效筛查策略](../关键词库/CRISPR功能筛选与扰动/先导编辑pegRNA设计PBS_RTT与高效筛查策略.md) ｜ [顺式靶向传感器Sensor文库与实测编辑效率矫正](../关键词库/CRISPR功能筛选与扰动/顺式靶向传感器Sensor文库与实测编辑效率矫正.md)

---

返回[知识库总览](../README.md) ｜ 返回[专题十九导航](../19-免疫信息学与适应性免疫组库/README.md) ｜ 进入[关键词库总目录](../关键词库/README.md)
