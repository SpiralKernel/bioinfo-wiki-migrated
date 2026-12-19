---
title: "虚拟筛选富集因子 EF 与 PoseBusters 质检"
category: "结构与设计"
aliases: ["virtual screening", "enrichment factor", "EF1%", "PAINS", "PoseBusters", "decoy"]
updated: "2026-12-17"
summary: "虚拟筛选须以已知活性+诱饵测试集的富集因子 EF1%（例：万库50活性在前100捞20个得 40.0x）评价；对 PAINS 子结构打标预警并补正交对照，对接构象须经 PoseBusters 区分重对接(-l)与新筛选(-p)物理合规审查。"
---

# 虚拟筛选富集因子 `EF` 与 `PoseBusters` 质检

## 一句话定义

**富集因子（`EF`）**度量虚拟筛选流把已知活性化合物推向排序最前端的能力；**`PAINS` 过滤**清除泛分析假阳性干扰结构；而 **`PoseBusters`** 则是专门审计对接（尤其是 AI 扩散模型）构象物理与有机化学真实性的安检门。

## 计算实例与三道工程关卡

1. **`EF_1%` 算例**：总库 `10,000` 分子含 `50` 真活性（随机期望 `0.5%`）；前 `1%`（`100` 个）命中 `20` 个真活性 $\implies$ **$\mathrm{EF}_{1\%} = \frac{20/100}{50/10000} = \mathbf{40.0\times}$**（若报 `BEDROC` 或早期 `AUC` 须显式标注指数参数 $\alpha$、截断范围及并列分数处理）。
2. **`PAINS` 警示过滤（`RDKit FilterCatalog`）**：诸如醌类、若丹宁、邻苯二酚等 `PAINS` 子结构常提示氧化还原或共价干扰风险，实操上应对命中化合物**打标记录模式并搭配去垢剂/正交检测实验排除非特异干扰**，而非对所有靶点一律盲删。
3. **`PoseBusters`（Buttenschoen et al., 2024）**：审计键长、键角、环平面性、手性保持及**配体–蛋白原子非碰撞**：筛选全新未知配体用 `-p` 检查，仅当复核已知共晶同配体重对接时才追加真值 `-l` 核对身份与 RMSD！

## 延伸阅读

* `RDKit PAINS + Smina + bust` 流水线：[04. 分子对接原理、打分函数与结合亲和力陷阱 · 第 3、4 节](../../08-蛋白质结构预测与功能设计/04-分子对接原理打分函数与结合亲和力陷阱.md)
* 关联词条：[分子对接 AutoDock Vina 与 DiffDock 扩散](分子对接AutoDock_Vina与DiffDock扩散.md) · [同源建模 MODELLER 与 MolProbity 质检](同源建模MODELLER与MolProbity质检.md)
