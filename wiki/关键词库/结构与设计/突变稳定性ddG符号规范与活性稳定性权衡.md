---
title: "突变稳定性 ddG 符号规范与活性稳定性权衡"
category: "结构与设计"
aliases: ["ddG", "FoldX", "Rosetta", "thermostability", "activity-stability trade-off", "catalytic triad"]
updated: "2026-12-17"
summary: "热力学定义 ΔΔG = ΔG_mut - ΔG_wt（FoldX/Rosetta 中负值 -2.5 kcal/mol 代表更稳定，+3.5 代表失稳，使用任何工具必先核查是否符号相反！）；改造须绕开活性中心 5–8 Å 防止活性稳定性权衡归零。"
---

# 突变稳定性 `ddG` 符号规范与活性稳定性权衡

## 一句话定义

**折叠自由能变化 $\Delta\Delta G_{\text{fold}} = \Delta G_{\text{mut}} - \Delta G_{\text{wt}}$**（先约定 $\Delta G_{\text{fold}} = G_{\text{folded}} - G_{\text{unfolded}} < 0$ 代表更稳定）定量突变对稳定性的增减；**活性–稳定性权衡**则警告无保护降自由能常会破坏天然能量“憋屈”的催化中心。

## 符号手算对照与两大死亡陷阱

* **热力学标准正负号**（设野生型 $\Delta G_{\text{wt}} = -8.0\text{ kcal/mol}$）：
  * 稳定化增强（$\Delta G_{\text{mut}} = -10.5$）$\implies$ **$\Delta\Delta G_{\text{fold}} = \mathbf{-2.5\text{ kcal/mol} < 0}$**（稳定！`FoldX / Rosetta` 皆遵循负号稳定，Rosetta 原生输出为模型能量单位 `REU`）；
  * 失稳致变性（$\Delta G_{\text{mut}} = -4.5$）$\implies$ **$\Delta\Delta G_{\text{fold}} = \mathbf{+3.5\text{ kcal/mol} > 0}$**（失稳！）。
* **反号灾难预警**：部分文献直接报**去折叠自由能 $\Delta\Delta G_{\text{unfold}} = -\Delta\Delta G_{\text{fold}}$**，恰好以正号代表更稳定！（而 $\Delta T_m$ 与 `ESM LLR` 各具独立量纲与语义，切莫混等同 `-ΔΔG`。）跑批前必须先拿同一条件已测稳定对照突变核验方向，且 `FoldX` 必先跑 **`RepairPDB`**！
* **保护催化核心**：设计稳定突变前常对底物口袋与催化三联体周边画定示例保护区（如 **`5–8 Å`**）冻结禁止突变！

## 延伸阅读

* `FoldX RepairPDB + BuildModel` 指令：[06. 理性蛋白功能设计与突变效应评估闭环 · 第 2、4 节](../../08-蛋白质结构预测与功能设计/06-理性蛋白功能设计与突变效应评估闭环.md)
* 关联词条：[蛋白语言模型 ESM2 与零样本 LLR 预测](蛋白语言模型ESM2与零样本LLR预测.md) · [自洽筛选 scRMSD 与 DMS 高通量实验验证](自洽筛选scRMSD与DMS高通量实验验证.md)
