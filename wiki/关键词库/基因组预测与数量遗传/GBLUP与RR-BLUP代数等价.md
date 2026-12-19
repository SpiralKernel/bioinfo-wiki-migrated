---
title: "GBLUP 与 RR-BLUP 代数等价"
category: "基因组预测与数量遗传"
aliases: ["GBLUP", "RR-BLUP", "ridge regression", "equivalence", "dual representation"]
updated: "2026-12-16"
summary: "当 GBLUP 与标记岭回归 RR-BLUP 采用完全一致的中心化频率、固定效应和惩罚转换关系 λa = s·λG 时，两者在数学上严格等价（20/27≈0.7407），仅仅在 n×n 与 m×m 计算维度间互换。"
---

# `GBLUP` 与 `RR-BLUP` 代数等价

## 一句话定义

**`GBLUP`** 在“个体关系空间”求解（$n\times n$ 矩阵 $\mathbf{G}$），而 **`RR-BLUP`** 在“标记效应空间”求解（$m\times m$ 惩罚 $\lambda_a \mathbf{I}$）；只要所有 SNP 假定同方差且使用完全一致的频率基准、固定效应及惩罚尺度 $\lambda_a = s\,\lambda_G$（$s = \sum 2p_j(1-p_j)$），两模型的预测育种值在机器精度容差（`< 1e-12`）下数值相等。

## 严格等价转换链与算例检验

* **方差映射**：由 $\mathbf{u} = \mathbf{Z}\mathbf{a}$ 与 $\mathrm{Var}(\mathbf{u}) = \mathbf{Z}\mathbf{Z}^\top\sigma_a^2 = \frac{\mathbf{Z}\mathbf{Z}^\top}{s}\sigma_u^2$，立得 $\sigma_a^2 = \sigma_u^2 / s$，于是标记岭惩罚等于 **$\lambda_a = s\,\lambda_G$**。
* **2×2 手算验证**：$Z = \begin{bmatrix} -1 & -0.5 \\ 1 & 0.5 \end{bmatrix}$、$s=0.875$、$\mathbf{y}=(-1, 1)^\top$、$\lambda_G=1$：
  * `GBLUP` ($\lambda_G=1$) 解得 **$\pm 20/27 \approx \pm 0.740741$**；
  * `RR-BLUP` ($\lambda_a=0.875$) 得出标记效应 $\hat{\mathbf{a}} = (16/27, 8/27)^\top$，回乘 $\mathbf{Z}\hat{\mathbf{a}}$ 精确给出同解 **$\pm 20/27$**！

## 高频误区与坑点

1. **直接把 `GBLUP` 的惩罚超参数数值当成 `RR-BLUP` 的 `lambda`**：二者天然相差基因型总方差尺度因子 $s$（5 万个 SNP 时 $s$ 可达上万倍！），不乘 $s$ 会彻底破坏正则平衡。
2. **以为 `GBLUP` 比 `RR-BLUP` 准确率高（或相反）**：二者本来是同一模型对偶表达；真实项目选择仅取决于 $n$（个体数）与 $m$（SNP 数）谁小就选哪边求解，以及软件默认处理缺失/REML 差异。

## 延伸阅读

* Woodbury 转换细节与 R 等价检验脚本：[03. GBLUP 与 RR-BLUP 等价性：基因组关系矩阵构建与调校 · 第 2、4 节](../../05-基因组预测与数量遗传/03-GBLUP与RR-BLUP等价性及GRM构建.md)
* 关联词条：[VanRaden 基因组关系矩阵 GRM](VanRaden基因组关系矩阵GRM.md) · [基因组关系矩阵正定性与基准调校](基因组关系矩阵正定性与基准调校.md)
