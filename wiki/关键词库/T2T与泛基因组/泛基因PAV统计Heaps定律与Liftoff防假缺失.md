---
title: "泛基因 PAV 统计 Heaps 定律与 Liftoff 防假缺失"
aliases: ["Heaps Law", "PAV", "Core Genome", "Dispensable", "Liftoff"]
topic: "T2T与泛基因组"
updated: "2026-12-19"
---

# 泛基因 PAV 统计 Heaps 定律与 Liftoff 防假缺失

## 一句话本质

**`Heaps` 定律**描述随着纳入基因组数 $N$ 增加泛基因总数 $P(N) \approx \kappa N^\gamma$ 的扩张快慢（开放 $\gamma > 0$ vs 闭合趋饱）；而在群体分析存在/缺失（**`PAV`**）基因集时，最常见的重大错误是把“注释工具漏预测某基因”当作“真实基因缺失”，必须用 **`Liftoff`** 同源重映射与原始测序深度验证排查。

## 核心统计与 PAV 去伪流程

1. **开放 vs 闭合评估与随机置乱包络**：画 Core / Dispensable 增长曲线时必须抽样数十次样本加入顺序组合并汇报上下波动带，避免单一顺序造成假饱和幻觉。
2. **杜绝“注释差异冒充真 PAV”两重门**：
   * 第一关 **`Liftoff`**（Shumate & Salzberg, *Bioinformatics*, 2021）或 `miniprot`：拿泛基因编码序列重新比对回个体组装 DNA；如能 `>90%` 覆盖且完整编码框复原，它只是原本从头注释漏标，非真缺失；
   * 第二关 **原始读段深度交集校验**：即便是组装留有缺口，查原始未经组装短/长读段依然满深度命中外显子则判为组装遗漏而非遗传学缺失。

## 关联概念与延伸阅读

* [图比对器 vg_giraffe 与 GraphAligner 长读长映射](图比对器vg_giraffe与GraphAligner长读长映射.md)
* [参考迁移 GRCh38 与 CHM13 的 LiftOver 分裂陷阱](参考迁移GRCh38与CHM13的LiftOver分裂陷阱.md)
* [T2T 泛基因组工程闭环与跨版本复现审计](T2T泛基因组工程闭环与跨版本复现审计.md)
* 跨章延伸：[泛基因组图比对、复杂变异 PanGenie 分型与 PAV 统计](../../12-T2T基因组与图泛基因组/05-泛基因组图比对基因分型PanGenie与PAV统计.md)
