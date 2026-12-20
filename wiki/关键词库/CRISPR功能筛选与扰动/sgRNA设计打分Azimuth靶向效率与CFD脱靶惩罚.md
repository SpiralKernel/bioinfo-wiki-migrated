---
title: "sgRNA 设计打分：Azimuth 靶向效率与 CFD 脱靶惩罚"
tags: [CRISPR, sgRNA, Azimuth, CFD]
topic: "20-CRISPR功能筛选与PerturbSeq"
updated: "2026-12-20"
---

# `sgRNA` 设计打分：`Azimuth` 靶向效率与 `CFD` 脱靶惩罚

> **核心定位**：如果同一基因只配 1–2 条瞎选的 `sgRNA`，即使有完美的靶点也会因切割失灵漏网或偶发脱靶造成误判；规范设计靠 `Azimuth` 保切割效力、`CFD` 截断脱靶并借 `4–6` 条独立向导冗余交叉护航。

## 打分原则与设计指标

1. **在靶活性 (`Azimuth` / Rule Set 2 & 3)**：机器学习提取紧邻 `PAM`（`-1` 位最偏爱 `G`、极厌 `C`）、`GC` 平衡（严禁 `< 35%` 或 `> 75%`）、避免含有四个连续胸腺嘧啶 **`TTTT`（Pol III U6 启动子提前终止符！）** 及切口处核苷酸热力学构型特征。
2. **脱靶穿透评估（`CFD` 矩阵）**：`Cas9` 对远离 `PAM` 的第 `1–8 nt` 错配极为宽容，但极严厉惩罚靠近 `PAM` 的 **`Seed` 区（`8–12 nt`）** 错配及 `NAG/NCG` 替代 `PAM`。使用实测拟合的 **`CFD` 惩罚分数**（推荐踢掉在非目标编码外显子 `CFD > 0.2` 的引物）显著优于简单的“错配数目统计”。
3. **冗余与阴性对照基准池**：全基因组优质文库要求单基因配置 **`4–6` 条独立 `sgRNA`**，并植入 **`500–1,000` 条无靶向阴性对照（`NTC`）** 或基因间安全区切口对照，支撑后续 `MAGeCK / SCEPTRE` 零假设建模。

## 关联条目

* **主讲长文**：[01｜CRISPR 筛选原理：Knockout 与 CRISPRi/a 及文库设计](../../20-CRISPR功能筛选与PerturbSeq/01-CRISPR筛选原理Knockout与CRISPRi_a及文库设计.md)
* **对称词卡**：[基因编辑筛选CRISPR_KO_CRISPRi与CRISPRa机制差异](基因编辑筛选CRISPR_KO_CRISPRi与CRISPRa机制差异.md) ｜ [混合文库覆盖度500x与Gini均匀度基线质控](混合文库覆盖度500x与Gini均匀度基线质控.md)
