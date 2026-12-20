---
title: "低 MOI 单细胞检验：SCEPTRE 条件置换与零校准"
tags: [SCEPTRE, Perturb-seq, 校准, 条件置换]
topic: "20-CRISPR功能筛选与PerturbSeq"
updated: "2026-12-20"
---

# 低 `MOI` 单细胞检验：`SCEPTRE` 条件置换与零校准

> **核心定位**：直接拿常规 **`Wilcoxon` 或朴素负二项 `GLM`** 检验低 `MOI` 单细胞 `Perturb-seq`，连阴性空靶点对照（`NTC`）也会大规模喷涌假阳性；**`SCEPTRE`（Barry et al., *Genome Biol* 2021）** 以条件重抽样彻底校准零假设 `QQ Plot`。

## 为什么传统方法狂喷假阳以及 `SCEPTRE` 破解机制

1. **隐形测序深度与批次混淆（Technical Confounding）**：某液滴总抓到的基因 `UMI` 数越高、裂解质量越好，同一液滴里能抓到特定条码 `sgRNA` 的几率本身也就同步飙高！这导致“是否抓出某条 `sgRNA`”与成千上万只普通基因的绝对深度相关，哪怕该向导根本毫无生物学活性。
2. **模型误设陷阱**：单细胞基因表达高度零膨胀、极大过度离散，写错任何一句负二项分布方差结构参数，`p` 值分位数尾部立刻严重抬高失真。
3. **`SCEPTRE` 条件重抽样置换（Conditional Resampling）**：反其道而行，先用极稳健的条件逻辑回归估计出**每颗液滴基于其测序深度、线粒体比例及反应批次检出该 `sgRNA` 的倾向概率 $\hat{p}_i$**，再保持细胞基因表达矩阵不动，按照这套倾向率高频重抽样生成虚拟打乱向量构造真正无参数依赖的经验零分布。因此即便是极端稀疏调控区，阴性对照 **`QQ Plot` 依旧精准紧贴 `y = x` 对角线**！

## 关联条目

* **主讲长文**：[04｜单细胞扰动：Perturb-seq、CROP-seq 与 Mixscape / SCEPTRE](../../20-CRISPR功能筛选与PerturbSeq/04-单细胞扰动PerturbSeq_CROPseq与Mixscape_SCEPTRE.md)
* **对称词卡**：[单细胞扰动读取CROPseq与Feature_Barcoding双机制](单细胞扰动读取CROPseq与Feature_Barcoding双机制.md) ｜ [单细胞逃逸剔除Mixscape混合高斯未扰动识别](单细胞逃逸剔除Mixscape混合高斯未扰动识别.md)
