---
title: "结构变异 SV-eQTL 与泛基因组图 GWAS 关联"
aliases: ["SV-eQTL", "Graph GWAS", "Missing Heritability", "k-mer GWAS"]
topic: "T2T与泛基因组"
updated: "2026-12-19"
---

# 结构变异 SV-eQTL 与泛基因组图 GWAS 关联

## 一句话本质

传统基于 SNP 芯片或短读的 GWAS 经常漏掉多等位拷贝数变异、串联重复（VNTR）与转座子插入引发的重要表达调控，根因在于这些多态变异与周围任何单个两态 SNP 均呈现极低连锁不平衡（Low LD tagging）；结合 `PanGenie` 分型或图路径 / $k$-mer 直接入模可有效捕回缺失遗传力。

## 两条升级关联策略

1. **三代建图 + `PanGenie` `SV-eQTL / SV-GWAS`**：先在千百份廉价二代测序群体上准确解码大结构插入、缺失和倒位的多等位基因型，再将精确 `SV` 编码投入 `MatrixEQTL` 或 `GEMMA` 混合模型检验表达及表型因果，常见大量主导性远端强调控落在非 SNP 变异身上。
2. **图节点深度与 $k$-mer GWAS（跳过扁平化失真）**：针对极端超变抗病簇或极难化简成双等位 VCF 的嵌套气泡，直接用图上每条单倍型分支路径存在矩阵或共享特定 $k$-mer 矩阵做关联检验（配合亲缘 Kinship 矩阵严格控制群体分层伪阳）。

## 关联概念与延伸阅读

* [非比对分型 PanGenie 与多态复杂 SV 解码](非比对分型PanGenie与多态复杂SV解码.md)
* [参考迁移 GRCh38 与 CHM13 的 LiftOver 分裂陷阱](参考迁移GRCh38与CHM13的LiftOver分裂陷阱.md)
* [T2T 泛基因组工程闭环与跨版本复现审计](T2T泛基因组工程闭环与跨版本复现审计.md)
* 跨章延伸：[T2T 参考迁移 LiftOver 陷阱与 SV-eQTL / 图 GWAS 闭环](../../12-T2T基因组与图泛基因组/06-T2T参考迁移LiftOver陷阱与SV_eQTL图GWAS.md)
