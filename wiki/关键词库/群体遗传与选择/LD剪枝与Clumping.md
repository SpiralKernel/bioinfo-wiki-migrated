---
title: "LD 剪枝与 Clumping"
category: "群体遗传与选择"
aliases: ["LD pruning", "clumping", "indep-pairwise", "Lead SNP", "Tag SNP"]
updated: "2026-12-14"
summary: "LD 剪枝（Pruning）是不看表型的局部结构去冗余，专供 PCA/ADMIXTURE 使用；Clumping 则是围绕 GWAS 最显著 P 值聚类识别信号峰；二者绝不可用于多样性或选择扫描。"
---

# LD 剪枝与 Clumping

## 一句话定义

**LD 剪枝（Pruning）**是在不看任何表型关联的前提下，通过滑动窗口把彼此 $r^2$ 超过阈值的冗余标记删剩代表位点；**Clumping** 则是明确读取 GWAS 关联结果的 **`P` 值**，把高 $r^2$ 邻近位点归拢到每个局部最显著的 **Lead SNP** 簇下。两者工作目标、输入依赖与下游适用范围完全不同。

## 工程选型与下游禁用边界速查

| 方法 | 核心工具命令 | 是否依赖表型 $P$ 值 | 核心用途 | 严禁用于的场景 |
|---|---|---|---|---|
| **LD Pruning** | `plink2 --indep-pairwise 500kb 0.2` | **否**（纯基因型图/MAF优先级） | **PCA、ADMIXTURE**、部分结构评估 | $\pi$、$\theta_W$、Tajima's D、EHH/iHS、精细定位全集 |
| **Clumping** | `plink2 --clump` | **是**（按最小 $P$ 值选 Lead SNP） | 汇总 GWAS 独立候选峰清单 | 推断群体历史、计算单倍型选择与多样性 |

## 高频误区与坑点

1. **认为 Pruning 结果是唯一客观真理**：假设 `A–B` 与 `B–C` 的 $r^2=0.64$、`A–C` 为 `0.36`、阈值 `0.5`：留 `B` 会一口气删光 `A` 和 `C`（剩 1 个），先留 `A` 则只会删掉 `B` 而保留 `A, C`（剩 2 个）；换句话说，被剪掉的位点只代表“统计冗余”，**不代表它没有生物学功能**，也不能用剪完剩余数直接当作有效独立检验数 $M_{\text{eff}}$。
2. **用基于 SNP 个数的固定窗口跑密度不均的数据，或混用物理窗口参数**：按 SNP 数滑窗（`50 5 0.2`）在密区跨几 kb、稀区跨几 Mb；改用物理宽度 `500kb` 时在 PLINK 2 中步长只能为 1（写 `--indep-pairwise 500kb 0.2` 并确保已用 `--set-all-var-ids` 赋唯一 ID）。
3. **把 GWAS Clumping 的 Lead SNP 当作因果突变或把 clump 数当独立信号数**：clump 数量只是候选关联簇数，同一 clump 内完全可能并存多个条件独立信号，进一步拆解需要 `COJO` 条件检验或 `SuSiE` 贝叶斯精细定位。

## 延伸阅读

* 完整机制拆解与过滤实战命令：[02. 连锁不平衡（LD）、遗传距离与单倍型衰减分析 · 第 4、5 节](../../02-群体遗传与选择信号/02-连锁不平衡与单倍型衰减分析.md)
* 关联词条：[连锁不平衡 D、r² 与 D′](连锁不平衡D_r2与D撇.md) · [核苷酸多样性 $\pi$ 与 Watterson $\theta_W$](核苷酸多样性pi与Watterson_theta.md)
