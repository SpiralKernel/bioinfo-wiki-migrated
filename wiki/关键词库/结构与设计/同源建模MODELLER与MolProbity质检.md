---
title: "同源建模 MODELLER 与 MolProbity 质检"
category: "结构与设计"
aliases: ["homology modeling", "MODELLER", "SWISS-MODEL", "DOPE", "MolProbity", "Clashscore"]
updated: "2026-12-17"
summary: "当存在高一致性且含共晶辅因子/配体 Holo 构象模板时，MODELLER/SWISS-MODEL 同源建模仍具独特优势；任何来源 3D 模型（含 AF2/设计）必过 MolProbity 立体化学体检（favored >98%、低 Clashscore）。"
---

# 同源建模 `MODELLER` 与 `MolProbity` 质检

## 一句话定义

**同源建模（Template-Based Modeling）**以序列同源的已知实验晶体为模板推演靶蛋白三维构象；而 **`MolProbity`** 则是检验任何实验或预测三维结构物理立体化学合规性（键长、键角、二面角、原子非重叠碰撞）的统一质检门。

## 建模分工与核心质检红线

| 工具 / 指标 | 核心定位 | 关键合格门槛与陷阱 |
|---|---|---|
| **`MODELLER / SWISS-MODEL`** | 基于高序列一致模板（如 `> 50%`）复制骨架并精细补全缺失环区 | **核心优势**：可直接继承模板中的金属离子、血红素或抑制剂 `Holo` 活性构象；`< 30%` 暮光区易错套模板；评估同靶标候选可用 `DOPE`（不可跨序列横比）及 `SWISS-MODEL` 的 `GMQE` / `QMEANDisCo` |
| **`MolProbity` 几何审计** | 全原子评估结构立体化学物理真实度 | 不同研究精度下的常用参考：**Ramachandran favored `> 98%`**、outliers **`< 0.2%`**、**`Clashscore < 5`**；发现异常须先定位并局部修复再复检（单靠全局 `Relax` 无法保证修对配体口袋！） |

## 延伸阅读

* `phenix.molprobity` 质检指令与边界：[01. 蛋白质序列结构基础与同源建模原则 · 第 3、4 节](../../08-蛋白质结构预测与功能设计/01-蛋白质序列结构基础与同源建模原则.md)
* 关联词条：[拉氏构象图 Ramachandran 与结构暮光区](拉氏构象图Ramachandran与结构暮光区.md) · [分子对接 AutoDock Vina 与 DiffDock 扩散](分子对接AutoDock_Vina与DiffDock扩散.md) · [虚拟筛选富集因子 EF 与 PoseBusters 质检](虚拟筛选富集因子EF与PoseBusters质检.md)
