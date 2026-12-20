---
title: "单细胞逃逸剔除：Mixscape 混合高斯未扰动识别"
tags: [Mixscape, Perturb-seq, 逃逸细胞, GMM]
topic: "20-CRISPR功能筛选与PerturbSeq"
updated: "2026-12-20"
---

# 单细胞逃逸剔除：`Mixscape` 混合高斯未扰动识别

> **核心定位**：**`Mixscape`（Papalexi et al., *Nat Genet* 2021）** 解决 `Perturb-seq` 中最大信号稀释元凶——在明明检测出某条 `sgRNA` 的液滴里，高达 **`30%–70%`** 竟是由框内修复或切割失败导致的 **未扰动逃逸细胞（Escapers）**。

## 算法分步分解

1. **提取纯净局部微扰签名（Perturbation Signature）**：先从每颗液滴总转录表达中剥离技术混杂，在最接近的 **`K = 20`** 个阴性非靶向对照细胞（`NT`）背景流形上求其表达差异矢量，抵消细胞周期位置和捕获深度带来的自然起伏。
2. **双峰高斯混合模型划分（`GMM`）**：将同一目标靶点下所有细胞投影至 `Perturbation Axis`，假定它们实际由“仍然重叠于 `NT` 分布中心的 **未扰动逃逸分群 (`NP`)**”以及“显性偏离出表达状态新稳态的 **真成功敲除分群 (`KO`)**”两个高斯成分混叠。
3. **提纯后重新定义下游特征基因**：直接剔除被后验概率定为 `NP` 的伪装者再进行差异表达与拟时序分析，真实目标下游靶基因检出统计功效成倍恢复！但注意：**只有目标细胞本身具有高维转录响应的基因（非纯代谢或无表达变化沉默位点）才可被可靠分群，切忌对着零差异基因硬切双峰产生过拟合幻觉**。

## 关联条目

* **主讲长文**：[04｜单细胞扰动：Perturb-seq、CROP-seq 与 Mixscape / SCEPTRE](../../20-CRISPR功能筛选与PerturbSeq/04-单细胞扰动PerturbSeq_CROPseq与Mixscape_SCEPTRE.md)
* **对称词卡**：[单细胞扰动读取CROPseq与Feature_Barcoding双机制](单细胞扰动读取CROPseq与Feature_Barcoding双机制.md) ｜ [低MOI单细胞检验SCEPTRE条件置换与零校准](低MOI单细胞检验SCEPTRE条件置换与零校准.md)
