---
title: "拉氏构象图 Ramachandran 与结构暮光区"
category: "结构与设计"
aliases: ["Ramachandran plot", "phi psi angles", "twilight zone", "steric clash", "secondary structure"]
updated: "2026-12-17"
summary: "骨架二面角 φ/ψ 受范德华碰撞约束只允许落在特定螺旋/折叠区域（Gly/Pro 为物理特例）；由于空间结构比序列保守得多，序列一致性掉到 20–35% 结构暮光区后序列比对易失灵。"
---

# 拉氏构象图 `Ramachandran` 与结构暮光区

## 一句话定义

**拉氏构象图（Ramachandran Plot）**描绘蛋白主链每段肽单位的两个可转二面角 **$\phi$（$\mathrm{N–C}_\alpha$）** 与 **$\psi$（$\mathrm{C}_\alpha\text{–C}$）** 的二维分布，是检出非物理立体冲突的最经典几何底线；而 **结构暮光区（Twilight Zone）** 则指 `20%–35%` 以下单纯序列一致性失效、必须靠结构比对接力的同源区间。

## 关键构象位置与进化推论

* **核心允许区**：右手 $\alpha$-螺旋集中在约 $(-57^\circ, -47^\circ)$，反平行/平行 $\beta$-折叠集中在约 $(-130^\circ, +135^\circ)$，须按残基类型（General、Gly、Pro、Pre-Pro）参照对应分布：缺乏 $\beta$-碳的甘氨酸 `Gly` 允许广域转角，五元环锁死 $\phi \approx -60^\circ$ 的脯氨酸 `Pro` 范围极窄，且 `X–Pro` 等处偶见 **`cis` 顺式肽键（$\omega \approx 0^\circ$）**。
* **暮光区规律（Rost, 1999）**：序列一致性跌入 **`20%–35%`** 暮光区且比对长度较短、覆盖度不足时，仅凭成对序列一致性和 `E-value` 难以可靠判别同源（须联合比对长度、覆盖度与模板状态评估），但空间折叠常依然保守。

## 高频误区与坑点

1. **拿满图红点（Ramachandran outliers > 2%）的粗预测去对接**：骨架扭曲伴随原子碰撞（Clash），对接盒子里的假空腔往往只是非物理变形！
2. **仅凭序列一致性 `15%` 判定两蛋白绝无演化同源性**：远缘蛋白（如病毒衣壳蛋白、蛋白酶超家族）必须通过 `HMMER` 或 `Foldseek` 结构相似性判定！

## 延伸阅读

* 拉氏分布图解与进化暮光曲线：[01. 蛋白质序列结构基础与同源建模原则 · 第 1 节](../../08-蛋白质结构预测与功能设计/01-蛋白质序列结构基础与同源建模原则.md)
* 关联词条：[结构相似性度量 RMSD 与 TM-score](结构相似性度量RMSD与TM_score.md) · [同源建模 MODELLER 与 MolProbity 质检](同源建模MODELLER与MolProbity质检.md)
