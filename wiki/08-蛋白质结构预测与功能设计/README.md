---
title: "08. 蛋白质结构预测与功能设计 · 专题导航"
topic: "08-蛋白质结构预测与功能设计"
updated: "2026-12-21"
---

# 专题八：蛋白质结构预测与功能设计

本专题沿着“**肽链几何与同源度量 → `AlphaFold2/3` 与置信度拆解 → 语言模型 `ESM` 与 `Foldseek` 极速检索 → 分子对接与物理质检 → 显式水动力学 `MD` 与自由能微扰 → 逆向折叠、稳定性改造与湿实验验证 → 扩散生成模型 `RFdiffusion / LigandMPNN` 与 $\Delta\Delta G$ 反对称定量**”的完整结构生物信息学链条，共分为 **7 篇核心长文**，配套 18 张关键词卡片与 18 张出版级 SVG 配图。

> **核心研究边界**：结构 AI 时代最容易触发的五大虚假结论——① 拿一条游离柔性尾巴把整体 `RMSD` 推爆就误判折叠失败，或把 `< 50 pLDDT` 橙色飘带与 `PAE > 25 Å` 铰链当成固定三维结构去对接；② 看到复合物总体 `pTM = 0.85` 却忽视界面 `ipTM = 0.25` 就把低界面置信模型当成真结合；③ 把对接打分值或终点 `MM/GBSA` 直译为实验 $\Delta G^\circ_{\text{bind}}$ 与解离常数 $K_d$，忽略 `PoseBusters` 物理碰撞与诱导契合；④ `MD` 轨迹未验证拓扑键连与参考中心就做 `PBC` 归位或被跨越盒界 `45 Å` 假飞跳误导；⑤ 没核查 $\Delta\Delta G_{\text{fold}}$ 正负符号方向、也没锁死催化中心周边保护区造成活性–稳定性双输！

---

## 长文阅读主线（7 篇）

| 序号 | 篇目 | 核心解决的问题 | 状态 |
|---:|---|---|---|
| 01 | [蛋白质序列结构基础与同源建模原则](01-蛋白质序列结构基础与同源建模原则.md) | 拉氏构象图 $\phi/\psi$、结构暮光区（`<20–35%`）、`RMSD` (`4.49 Å`) vs `TM-score` (`0.761`)、`GDT_TS`、`MODELLER` 与 `MolProbity` | **已完成（3 张配图）** |
| 02 | [`AlphaFold` 原理与置信度 `pLDDT` 和 `PAE` 解构](02-AlphaFold原理与置信度pLDDT和PAE解构.md) | `AF2 (Evoformer/IPA)` vs `AF3 (Pairformer/Diffusion)`、`pLDDT` 四区间、`PAE` 块、`ipTM` 低界面置信陷阱与 `MSA` 子采样 | **已完成（3 张配图）** |
| 03 | [蛋白语言模型 `ESM` 与百万级结构检索 `Foldseek`](03-蛋白语言模型ESM与百万级结构检索Foldseek.md) | `ESM-2` 掩码模型与零样本 `LLR`（`-2.7726` vs `+0.6931`）、`ESMFold` 破局孤儿基因、`Foldseek 3Di` 极速检索 | **已完成（3 张配图）** |
| 04 | [分子对接原理、打分函数与结合亲和力陷阱](04-分子对接原理打分函数与结合亲和力陷阱.md) | 采样 vs 打分、`Vina/Smina` vs `DiffDock`、$\Delta G^\circ=RT\ln(K_d/1\,\mathrm{M})$（`1μM` vs `1nM` 差 `4.0927 kcal/mol`）、`EF1%=40×`、`PAINS` 与 `PoseBusters` | **已完成（3 张配图）** |
| 05 | [分子动力学模拟 `MD` 核心原理与轨迹稳定分析](05-分子动力学模拟MD核心原理与轨迹稳定分析.md) | `AMBER/CHARMM` 力场、`2 fs LINCS` 步长（`5×10⁷` 步）、`NVT→NPT`、`PBC` 去周期归位、`RMSD/RMSF/Rg` 与 `MM/GBSA` vs `FEP` | **已完成（3 张配图）** |
| 06 | [理性蛋白功能设计与突变效应评估闭环](06-理性蛋白功能设计与突变效应评估闭环.md) | `RFdiffusion` $\to$ `ProteinMPNN` $\to$ `scRMSD < 2 Å`、`ΔΔG` 正负符号规范、活性–稳定性保护半径与 `DMS/nanoDSF/SPR` 门控 | **已完成（3 张配图）** |
| 07 | [扩散生成模型 `RFdiffusion`、`ProteinMPNN` 与突变稳定性 `ΔΔG`](07-扩散生成模型RFDiffusion_ProteinMPNN与突变稳定性ddG.md) | $\mathrm{SE}(3)$ 骨架扩散（无条件/Motif/Binder）、`ProteinMPNN / LigandMPNN` 温度 $T$ 权衡、`scRMSD < 2.0 Å / pLDDT > 80 / pAE_interaction < 10` 漏斗、`FoldX / ThermoMPNN` 与 $\Delta\Delta G$ 反对称校验 | **已完成** |

---

## 本专题配套关键词库（18 张词卡）

* **蛋白基础与结构度量**：[拉氏构象图 Ramachandran 与结构暮光区](../关键词库/结构与设计/拉氏构象图Ramachandran与结构暮光区.md) ｜ [结构相似性度量 RMSD 与 TM-score](../关键词库/结构与设计/结构相似性度量RMSD与TM_score.md) ｜ [同源建模 MODELLER 与 MolProbity 质检](../关键词库/结构与设计/同源建模MODELLER与MolProbity质检.md)
* **AlphaFold 与置信度解构**：[AlphaFold2 演化矩阵 Evoformer 与 AF3 扩散](../关键词库/结构与设计/AlphaFold2演化矩阵Evoformer与AF3扩散.md) ｜ [置信度 pLDDT 区间与 PAE 相对误差矩阵](../关键词库/结构与设计/置信度pLDDT区间与PAE相对误差矩阵.md) ｜ [复合体界面评估 ipTM 与构象异质性](../关键词库/结构与设计/复合体界面评估ipTM与构象异质性.md)
* **蛋白语言模型与结构检索**：[蛋白语言模型 ESM2 与零样本 LLR 预测](../关键词库/结构与设计/蛋白语言模型ESM2与零样本LLR预测.md) ｜ [单序列折叠 ESMFold 与孤儿基因建模](../关键词库/结构与设计/单序列折叠ESMFold与孤儿基因建模.md) ｜ [结构快速检索 Foldseek 与 3Di 结构字母表](../关键词库/结构与设计/结构快速检索Foldseek与3Di结构字母表.md)
* **分子对接与虚拟筛选**：[分子对接 AutoDock Vina 与 DiffDock 扩散](../关键词库/结构与设计/分子对接AutoDock_Vina与DiffDock扩散.md) ｜ [结合自由能转换 Kd 与打分函数失灵陷阱](../关键词库/结构与设计/结合自由能转换Kd与打分函数失灵陷阱.md) ｜ [虚拟筛选富集因子 EF 与 PoseBusters 质检](../关键词库/结构与设计/虚拟筛选富集因子EF与PoseBusters质检.md)
* **分子动力学与自由能**：[分子动力学力场 AMBER 与 NVT_NPT 系综](../关键词库/结构与设计/分子动力学力场AMBER与NVT_NPT系综.md) ｜ [MD 轨迹质控 PBC 去周期与 RMSD_RMSF](../关键词库/结构与设计/MD轨迹质控PBC去周期与RMSD_RMSF.md) ｜ [结合能计算 MMGBSA 与自由能微扰 FEP](../关键词库/结构与设计/结合能计算MMGBSA与自由能微扰FEP.md)
* **蛋白设计与突变验证**：[逆向折叠 ProteinMPNN 与 RFdiffusion 从头设计](../关键词库/结构与设计/逆向折叠ProteinMPNN与RFdiffusion从头设计.md) ｜ [突变稳定性 ddG 符号规范与活性稳定性权衡](../关键词库/结构与设计/突变稳定性ddG符号规范与活性稳定性权衡.md) ｜ [自洽筛选 scRMSD 与 DMS 高通量实验验证](../关键词库/结构与设计/自洽筛选scRMSD与DMS高通量实验验证.md)

---

返回[知识库总览](../README.md) ｜ 返回[专题七导航](../07-转录调控网络剪接与因果推断/README.md) ｜ 进入[关键词库总目录](../关键词库/README.md)
