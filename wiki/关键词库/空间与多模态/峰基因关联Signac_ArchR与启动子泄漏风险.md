---
title: "峰基因关联 Signac / ArchR 与启动子泄漏风险"
aliases: ["Peak2Gene", "LinkPeaks", "Promoter Leakage", "fragments.tsv.gz"]
topic: "空间与多模态"
updated: "2026-12-17"
---

# 峰基因关联 Signac / ArchR 与启动子泄漏风险

## 一句话本质

在单细胞多组学中推断顺式染色质峰（Peak）与靶基因转录的关系（如 `ArchR::addPeak2GeneLinks` 与 `Signac::LinkPeaks`），必须准确解析去重片段文件与 Tn5 切口差异，借助 Metacell 平滑缓解零膨胀稀疏，并剔除被“基因自身或共表达邻居启动子”物理污染引起的虚假增强子关联。

## 三大工程与统计雷区

1. **`fragments.tsv.gz` 第 5 列 `readSupport` 与 Tn5 切口错位**：
   * `10x` 片段文件中每行本身已是 PCR 去重后唯一的染色质切出片段（第 5 列仅为重复读对数 `readSupport`）；不应直接用第 5 列做加权定量以免放大 PCR 偏倚。此外需严格区分片段全长重叠与精准转座酶双端切口（`start + 4 bp`, `end - 5 bp`）计数。
2. **极度稀疏与 Metacell 伪重复边界**：
   * 二倍体单细胞每位点信号几乎呈 `0/1/2` 极度离散，逐细胞算 Pearson 相关多为噪声；`ArchR` 按 `k=100` 聚类聚合 Metacell，而高度重叠的 Metacell 样本之间失去严格独立性，其标称 $p$ 值不可当作独立大样本自由度检验。
   * 使用 `Signac` 时必须固定主版本记录环境信息：`Signac v2` 对 `LinkPeaks()` 默认背景检验与 Z 分数算法行为与旧版存在变动。
3. **启动子泄漏（Promoter Leakage）与共开放伪影**：
   * 当候选远端峰物理覆盖了目标基因（或邻近共表达基因）的启动子区域（`TSS ± 2 kb`）或共处同一开放超级增强子结构域时，峰可及性与转录表达的高相关性主要只是反映“启动子自身随基因转录而打开”，不能直接当成远端增强子特异物理成环因果；发表前须显式剔除启动子内重叠峰并以 `HiChIP / CRISPRi` 正交核验。

## 关联概念与延伸阅读

* [加权最近邻 Seurat WNN 模态权重与拼接陷阱](加权最近邻Seurat_WNN模态权重与拼接陷阱.md)
* [联合潜变量 totalVI 蛋白背景与 MultiVI_GLUE](联合潜变量totalVI蛋白背景与MultiVI_GLUE.md)
* 跨章延伸：[单细胞多组学联合表征：WNN 与 RNA/ATAC 模态桥接](../../10-空间组学与单细胞多模态整合/04-单细胞多组学联合表征WNN与RNA_ATAC模态桥接.md)
