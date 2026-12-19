---
title: "纵向队列混合效应 MaAsLin2 防伪重复设计"
category: "宏基因组"
aliases: ["longitudinal microbiome", "MaAsLin2", "LinDA", "mixed effects model", "pseudoreplication"]
updated: "2026-12-17"
summary: "同一患者多次采样构成重复测量，直接做横断面检验会因伪重复放大假阳性；MaAsLin2 设 random_effects=(1|Subject_ID) 拟合随机截距，LinDA 用公式 ~ Group*Timepoint+(1|Subject_ID) 同时检交互。"
---

# 纵向队列混合效应 `MaAsLin2` 防伪重复设计

## 一句话定义

**纵向混合效应建模（`MaAsLin2 / LinDA`）** 通过把受试者（`Subject_ID`）设为**随机截距 `(1 | Subject)`** 控制个体内重复测量基线相关性，避免把重复采样错当独立样本的**伪重复（Pseudoreplication）**。

## 伪重复对比与关键实操规范

* **典型踩坑场景**：只有 `5` 名应答与 `5` 名不应答者，每人采 `8` 次得 `80` 份样本——若粗暴按 `n=40 vs 40` 跑独立检验，个体基线极值会被不当放大为显著假阳性！
* **模型区别与尺度匹配**：`MaAsLin2` 默认拟合 `fixed_effects` 主效应（检验 `Group*Timepoint` 交互需自行构建交互列），而 `MicrobiomeStat::linda` 支持直接写混合公式 **`~ Group * Timepoint + (1 | Subject_ID)`**；**若输入已完成 CLR 变换的表须设 `normalization="NONE", transform="NONE"`，且切勿对绝对载量开启 `TSS`！**

## 延伸阅读

* `MaAsLin2` 与 `LinDA` 纵向交互脚本：[05. 菌株级解析 StrainPhlAn 与宏基因组纵向因果设计 · 第 3、4 节](../../09-宏基因组与微生物组全流程/05-菌株级解析StrainPhlAn与宏基因组纵向因果设计.md)
* 关联词条：[菌株追踪 StrainPhlAn4 与 inStrain 的 popANI 区别](菌株追踪StrainPhlAn4与inStrain的popANI区别.md) · [菌群共现网络 SparCC_SpiecEasi 与组成伪相关](菌群共现网络SparCC_SpiecEasi与组成伪相关.md)
* 跨章延伸：[06. 微生物组实验设计：绝对定量内参、去污染与稳健整合](../../09-宏基因组与微生物组全流程/06-微生物组实验设计绝对定量内参去污染与稳健整合.md)
