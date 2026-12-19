---
title: "分子动力学力场 AMBER 与 NVT_NPT 系综"
category: "结构与设计"
aliases: ["molecular dynamics", "AMBER", "CHARMM", "PME", "NVT", "NPT", "LINCS", "SHAKE"]
updated: "2026-12-17"
summary: "全原子 MD 用 AMBER/CHARMM 力场与 PME 长程静电模拟溶液动力学；因 O-H/C-H 振动周期仅 ~10 fs，必开 LINCS/SHAKE 约束氢键才可设 2 fs 步长（100 ns = 5e7 步），并严谨走过 EM→NVT→NPT→Prod。"
---

# 分子动力学力场 `AMBER` 与 `NVT_NPT` 系综

## 一句话定义

**分子动力学（`MD`）**在经验分子力学势能面（键合项 + `Lennard-Jones` + `PME` 长程静电）下按微步长数值积分牛顿运动方程，需经过 **能量最小化 $\to$ `NVT`（控温） $\to$ `NPT`（控压调水密度）** 才进入正式采样。

## 时间步长极限与系综参数要点

* **为什么常规多设 `2 fs` 步长？** 轻原子氢参与的共价伸缩振动周期约 **`10 fs`**，无约束时超过约 `1 fs` 易出现积分失稳；开启 **`SHAKE / LINCS` (`HBonds`)** 约束氢键后经验常设 **`2 fs`**（充分检验下 `HMR` 可放大至 `4 fs`）。跑 **`100 ns`** 生产需 **`5 × 10⁷` 步**！
* **盒子与平衡**：盒壁距蛋白表面至少 **`1.0–1.2 nm`**；先以抗衡离子**中和净电荷**再补充 **`0.15 M NaCl`**；`NVT` 与 `NPT` 平衡阶段均保留重原子位置约束调好温压密度后，方撤位置约束（全程保留 `HBonds`！）进生产期。

## 延伸阅读

* `OpenMM` 显式水控温控压骨架：[05. 分子动力学模拟 MD 核心原理与轨迹稳定分析 · 第 1、4 节](../../08-蛋白质结构预测与功能设计/05-分子动力学模拟MD核心原理与轨迹稳定分析.md)
* 关联词条：[MD 轨迹质控 PBC 去周期与 RMSD_RMSF](MD轨迹质控PBC去周期与RMSD_RMSF.md) · [结合能计算 MMGBSA 与自由能微扰 FEP](结合能计算MMGBSA与自由能微扰FEP.md)
