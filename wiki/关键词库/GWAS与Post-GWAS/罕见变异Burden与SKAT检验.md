---
title: "罕见变异 Burden 与 SKAT 检验"
category: "GWAS与Post-GWAS"
aliases: ["Burden test", "SKAT", "SKAT-O", "rare variant aggregation", "gene-based test"]
updated: "2026-12-14"
summary: "Burden 直接加总基因内稀有等位剂量，效应一正一负会互相抵消；SKAT 对各点得分先平方再加权求和保留双向证据；SKAT-O 在两者间自适应权衡。"
---

# 罕见变异 `Burden` 与 `SKAT` 检验

## 一句话定义

在单点稀少变异功效不足时，集合检验把同一基因或功能掩膜（Mask）内的多枚稀有突变联合评估：**`Burden`** 将剂量按权重相加成单变量 $B_i = \sum w_j G_{ij}$ 进行方向一致检验；**`SKAT`** 则属于方差分量检验，先计算各位点得分 $U_j$ 再平方加总 $Q = \sum w_j^2 U_j^2$ 保留异向效应；**`SKAT-O`** 则沿 $\rho\in[0,1]$ 自适应组合两者。

## 单携带者反向得分算例

设 4 名个体两枚稀有变异（各仅 1 例携带）的中心化剂量向量为 $\boldsymbol{g}_1=(0.75,-0.25,-0.25,-0.25)^\top$、$\boldsymbol{g}_2=(-0.25,0.75,-0.25,-0.25)^\top$，残差 $\boldsymbol{r}=(2,-2,0,0)^\top$，权重为 1：
* 各自边际得分 $U_1 = \mathbf{+2}$，$U_2 = \mathbf{-2}$（反向偏离，具体效应意义须结合等位编码解读）；
* **`Burden` 负荷总分** $= U_1 + U_2 = \mathbf{0}$（互相抵消！）；
* **`SKAT` 平方统计量** $= 2^2 + (-2)^2 = \mathbf{8}$（`SKAT-O` $Q_\rho = 8(1-\rho)$；具体 $P$ 值需从相关核矩阵特征值混合 $\chi^2$ 零分布算得）。

## 高频误区与坑点

1. **跑 `REGENIE` 基因集时误以为 `--aaf-bins` 会限制 `SKAT`**：`--aaf-bins` 约束的是 Burden 掩膜，**`--vc-maxAAF`** 才约束 `SKAT/ACAT` 方差分量检验；此外集合显著不等于成员全是致病变异。
2. **在病例组与对照组用不同测序深度或平台跑基因级检验**：稀有负荷对单只样本的测序/分型敏感极高，轻微覆盖差或批次误差就能制造虚假基因峰。
3. **测试多套功能掩膜与多组频率上限却不校正多重检验**：每测试一套 `Mask × MAF` 就是一次额外检验，常用 ACAT 等组合方法汇总单一基因最终 $P$ 值。

## 延伸阅读

* 理论核对比与 `REGENIE --vc-tests skat,skato` 实战：[03. 二分类性状不平衡校正、稀有变异集合与 Meta 分析 · 第 2、4 节](../../03-GWAS与Post-GWAS/03-二分类性状稀有变异与跨队列Meta分析.md)
* 关联词条：[等位基因频率与 MAF/MAC](../群体遗传与选择/等位基因频率与MAF_MAC.md) · [二分类 OR 与 Firth 和 SPA 校正](二分类OR与Firth和SPA校正.md)
