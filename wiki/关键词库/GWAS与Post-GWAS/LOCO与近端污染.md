---
title: "LOCO 与近端污染"
category: "GWAS与Post-GWAS"
aliases: ["LOCO", "leave one chromosome out", "proximal contamination", "近端污染"]
updated: "2026-12-14"
summary: "当待检 SNP 及其同染色体 LD 邻居同时进入随机 GRM 背景时，局部分信号被当成多基因背景吸收导致功效骤降（近端污染）；LOCO 检验第 c 染色体时排除第 c 染色体构建背景。"
---

# `LOCO` 与近端污染

## 一句话定义

**近端污染（Proximal Contamination）**是指待检验位点及其周围高 LD 邻域同时参与了随机关系矩阵 $K$ 或背景预测的构建，导致局部关联信号一部分被当成随机遗传背景吸收而损失统计功效；**`LOCO`（Leave-One-Chromosome-Out）**即在扫描第 $c$ 号染色体上的 SNP 时，动态改用排除第 $c$ 号染色体其余位点构成的背景（$K_{-c}$ 或预测偏移）。

## 特征值算例与正确矩阵反解

* **信息量损失算例**（固定 $\sigma_g^2=\sigma_e^2=1$，$\boldsymbol{g}^\top \boldsymbol{g}=100$）：全基因组 GRM 受同染色体吸收特征值 $\kappa=4$ 时，信息量 $\boldsymbol{g}^\top V^{-1}\boldsymbol{g} = 100/(4+1) = \mathbf{20}$（$\mathrm{SE}=0.224$）；排除同染色体降回 $\kappa=1$ 后恢复至 $100/(1+1) = \mathbf{50}$（$\mathrm{SE}=0.141$）。
* **严格按位点数重归一化反解**：若总位点数为 $M$、第 $c$ 染色体有 $M_c$ 个建模位点，则

$$K_{-c} = \frac{M K_{\text{all}} - M_c K_c}{M - M_c},$$

切忌把各自平均后的两个矩阵直接相减导致方差组分尺度变形！

## 高频误区与坑点

1. **以为只把“当前待检的这 1 个 SNP”从 GRM 里去掉就消除了污染**：附近上百个高度 LD 的邻居仍在里面提供相同方差方向；必须以整条染色体（LOCO）或足够宽的高 LD 窗口为单位剔除。
2. **把 `LOCO` 误解为“按样本留一的独立交叉验证（LOOCV）”**：`LOCO` 留出的是**染色体标记列**，所有测试样本和表型仍全部留在训练集里，只服务于无偏关联定位，绝不能用来宣称建立了独立泛化验证集。
3. **看到某个未开 `LOCO` 模型的峰偏低就盲目下结论“LOCO 永远产生更小 P 值且更好”**：$P$ 值大小还受多基因架构与跨染色体结构相关影响，须结合整体 QQ 曲线与多软件一致性审计。

## 延伸阅读

* 数学推演与 `GCTA --mlma-loco` / `REGENIE` 实战：[02. 混合模型、LOCO 近端污染与多位点 GWAS 架构 · 第 2、5 节](../../03-GWAS与Post-GWAS/02-混合模型LOCO与多位点GWAS架构.md)
* 关联词条：[线性混合模型 LMM 与 REML](线性混合模型LMM与REML.md) · [FarmCPU 与 BLINK 多位点模型](FarmCPU与BLINK多位点模型.md)
