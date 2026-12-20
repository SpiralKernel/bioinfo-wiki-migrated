---
title: "单细胞扰动读取：CROP-seq 与 Feature Barcoding 双机制"
tags: [Perturb-seq, CROP-seq, FeatureBarcoding, 单细胞]
topic: "20-CRISPR功能筛选与PerturbSeq"
updated: "2026-12-20"
---

# 单细胞扰动读取：`CROP-seq` 与 `Feature Barcoding` 双机制

> **核心定位**：标准 `Pol III U6` 启动的 `sgRNA` 压根不带 **`Poly(A)`** 尾巴，导致普通单细胞 `Oligo(dT)` 磁珠根本捞不到干扰身份；**`CROP-seq`** 与 **`Direct Capture`** 用两种绝妙设计打通了这一读出闭环。

## 双轨工程比较与陷阱预防

1. **`CROP-seq`（Datlinger et al., *Nat Methods* 2017）**：把整个 `U6-sgRNA` 表达框搬到慢病毒载体右端 **3′ `LTR`** 内。病毒逆转录整合进宿主人基因组时，它会自动复制回 5′ `LTR`，且上游 `Pol II` 抗性筛选启动子顺路一直向右转录穿过 3′ `LTR`，顺便生出一份携带相同间隔区 sequence 又戴着正经 `Poly(A)` 帽子的长读本！天然兼容任意最平价的标准 `3' scRNA-seq` 平台。
2. **`Direct Capture`（10x Feature Barcoding `CS1/CS2`）**：直接在成熟 `sgRNA` 骨架发卡末端插进一小段专用捕获序列（Capture Sequence），让液滴内自带特异性捕捉探针与 `Oligo(dT)` 原地双路共抓！既免除了长载体距离在联合包装慢病毒时 **`10%–50%` 反转录模板切换（Template Switching）错配失真**，还大幅推高低表达细胞的 `sgRNA` 分配回收率。
3. **高 `MOI` vs 低 `MOI` 控制**：常规 `Perturb-seq` 坚持低 `MOI < 0.1–0.3`；而高通量增强子调控筛选（如 Gasperini 模式）有意提升至 **`MOI = 10–30`** 每细胞并结合多重协变量回归把测序费用砍降 `10` 倍。

## 关联条目

* **主讲长文**：[04｜单细胞扰动：Perturb-seq、CROP-seq 与 Mixscape / SCEPTRE](../../20-CRISPR功能筛选与PerturbSeq/04-单细胞扰动PerturbSeq_CROPseq与Mixscape_SCEPTRE.md)
* **对称词卡**：[单细胞逃逸剔除Mixscape混合高斯未扰动识别](单细胞逃逸剔除Mixscape混合高斯未扰动识别.md) ｜ [低MOI单细胞检验SCEPTRE条件置换与零校准](低MOI单细胞检验SCEPTRE条件置换与零校准.md)
