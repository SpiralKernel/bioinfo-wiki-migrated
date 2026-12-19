---
title: "自洽筛选 scRMSD 与 DMS 高通量实验验证"
category: "结构与设计"
aliases: ["scRMSD", "DMS", "deep mutational scanning", "ProteinGym", "nanoDSF", "SPR"]
updated: "2026-12-17"
summary: "评估蛋白设计与突变预测不能单靠序列或能量单指标，须融合 FoldX 物理稳定性与 ESM LLR/AlphaMissense 进化约束；最终设计体应通过 DMS Spearman 排序及可溶表达、nanoDSF Tm、SPR Kd 四维湿实验闭环。"
---

# 自洽筛选 `scRMSD` 与 `DMS` 高通量实验验证

## 一句话定义

**自洽均方根偏差（`scRMSD`）**衡量设计序列重折叠骨架（通常以对应骨架原子如 $\mathrm{C}_\alpha$ / `N–CA–C–O` 叠合；若是 Binder 还须另评按靶标对齐的结合子偏差）与设计骨架的吻合度；而 **深度突变扫描（`DMS`）** 与 **湿实验门控（可溶产量/SEC/`nanoDSF`/`SPR`）** 则是设计验证的终审标准。

## 正交计算模态与四维湿实验门控

1. **计算模态定位互补**：`FoldX / Rosetta` 擅长局部碰撞与折叠热力学稳定；`ESM-2 LLR` 仅凭序列分布捕捉进化受约束；**`AlphaMissense`** 属基于 `AlphaFold` 的人类临床错义致病性专用模型（非通用酶耐热打分！）。在 `DMS`（`ProteinGym`）评测中应**先统一得分方向后再算 Spearman $\rho$**，依任务具体评估。
2. **干实验到湿实验四道闭环门控**：
   * ① **可溶表达与聚集检查**：由上清可溶组分产量/纯度测表达，并用 **`SEC`（分子排阻色谱）检查聚集、寡聚体与单分散均一性**；
   * ② **热稳定性 `Tm`（`nanoDSF` / DSF）**：验证真实热变性熔点提升；
   * ③ **亲和动力学（`SPR / BLI`）**：实测解离常数 $K_d$ 与结合/解离速率 $k_{\text{on}}/k_{\text{off}}$；
   * ④ **功能与催化效率（$k_{\text{cat}} / K_m$）**：确保稳定化改造未以牺牲催化活性为代价。

## 延伸阅读

* 设计过滤漏斗与实验室验证闭环：[06. 理性蛋白功能设计与突变效应评估闭环 · 第 1、3 节](../../08-蛋白质结构预测与功能设计/06-理性蛋白功能设计与突变效应评估闭环.md)
* 关联词条：[逆向折叠 ProteinMPNN 与 RFdiffusion 从头设计](逆向折叠ProteinMPNN与RFdiffusion从头设计.md) · [突变稳定性 ddG 符号规范与活性稳定性权衡](突变稳定性ddG符号规范与活性稳定性权衡.md) · [单序列折叠 ESMFold 与孤儿基因建模](单序列折叠ESMFold与孤儿基因建模.md) · [复合体界面评估 ipTM 与构象异质性](复合体界面评估ipTM与构象异质性.md)
