---
title: "结合自由能转换 Kd 与打分函数失灵陷阱"
category: "结构与设计"
aliases: ["binding affinity", "Kd", "Gibbs free energy", "scoring function", "desolvation", "entropy"]
updated: "2026-12-17"
summary: "298.15 K 下标准态 C°=1 M 归一化 ΔG°_bind = RT ln(Kd/C°) (RT=0.59248368≈0.5925 kcal/mol)，Kd 相差 1,000 倍 (1 μM=-8.1855 vs 1 nM=-12.2782 kcal/mol) 仅差 4.0927 kcal/mol，不同候选各自 ±2–3 kcal/mol 打分误差易反转排名。"
---

# 结合自由能转换 `Kd` 与打分函数失灵陷阱

## 一句话定义

在热力学平衡中，解离常数 $K_d$ 与结合自由能 $\Delta G$ 呈对数关系；然而常规快速**分子对接打分函数（Scoring Function）** 严重简化溶剂化能与柔性熵代价，其输出仅作粗糙相对排序，绝不能当成真实 $\Delta G$ 或 $K_d$。

## 热力学换算算例与打分失灵根源

$$
\Delta G^\circ_{\text{bind}} = RT \ln \left(\frac{K_d}{C^\circ}\right) \qquad (T = 298.15\text{ K},\; C^\circ = 1\,\mathrm{M},\; RT = 0.59248368 \approx \mathbf{0.5925\text{ kcal/mol}}).
$$

* **关键直觉**（以未舍入 $RT$ 计算后四舍五入）：$K_d = 1\,\mu\text{M} \implies \mathbf{-8.1855\text{ kcal/mol}}$；$K_d = 1\,\text{nM} \implies \mathbf{-12.2782\text{ kcal/mol}}$。**$K_d$ 整整相差 `1,000` 倍，但自由能差仅 `4.0927 kcal/mol`——当两候选各自携带相反方向约 `±2–3 kcal/mol` 打分误差时，真实排序便极易反转！**
* **四大失灵黑洞**：① 漏算结合后柔性单键锁死的构象熵损失；② 水网络重排与去溶剂化代价近似粗暴；③ 缺少显式桥接水分子与金属极化效应；④ 跨不同靶蛋白对比绝对分数。

## 延伸阅读

* 换算推导与误差图谱：[04. 分子对接原理、打分函数与结合亲和力陷阱 · 第 2 节](../../08-蛋白质结构预测与功能设计/04-分子对接原理打分函数与结合亲和力陷阱.md)
* 关联词条：[分子对接 AutoDock Vina 与 DiffDock 扩散](分子对接AutoDock_Vina与DiffDock扩散.md) · [结合能计算 MMGBSA 与自由能微扰 FEP](结合能计算MMGBSA与自由能微扰FEP.md)
