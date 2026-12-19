---
title: "成分数据 CLR 变换与 Aitchison 伪相关"
aliases: ["Compositional Data", "CLR", "Aitchison Distance", "Simplex"]
topic: "统计与实验设计"
updated: "2026-12-17"
---

# 成分数据 CLR 变换与 Aitchison 伪相关

## 一句话本质

总和恒定为 1（或 `10^6`）的相对丰度与 `TPM` 位于封闭的 Aitchison 单纯形上，任意一个物种/基因扩增都会被动压低其他所有成员的比例；必须经中心对数比（`CLR`）变换消除封闭缩放约束后再度量距离或建模型。

## 核心公式与示例验证

$$\operatorname{CLR}(x_j) = \ln\!\left(\frac{x_j}{g(\mathbf{x})}\right), \qquad g(\mathbf{x}) = \left(\prod_{k=1}^D x_k\right)^{1/D}$$

- **尺度不变算例**：样本 1 `(A=20%, B=40%, C=40%)` vs 样本 2（`C` 暴涨）`(A=10%, B=20%, C=70%)`。表面看 `A`、`B` 均腰斩，但在 `CLR` 空间中 $\operatorname{CLR}(B)-\operatorname{CLR}(A)=\ln(2)\approx 0.6931$ **严格恒定不变**。
- **零值伪计数告警**：`CLR` 不可直接输入 `0`，填充小常数 `1` 与 `10⁻⁶` 会剧烈影响低丰度特征对数的几何均值中心，必须验证主结论对伪计数不敏感或改用贝叶斯零替换。

## 关联概念与延伸阅读

* [降维几何 PCA_UMAP 与距离失真陷阱](降维几何PCA_UMAP与距离失真陷阱.md)
* [微生物组组成封闭与 CLR 距离](../转录组与多组学/微生物组组成封闭与CLR距离.md)
* 跨章延伸：[成分数据、生存分析 KM/Cox 与线性混合效应模型](../../00-公共基座/实验设计与统计基础/成分数据_生存分析KM_Cox与线性混合效应模型.md)
