---
title: "孟德尔随机化 MR 三大工具变量假设"
category: "调控与因果"
aliases: ["Mendelian Randomization", "MR", "instrumental variable", "relevance", "independence", "exclusion restriction", "horizontal pleiotropy"]
updated: "2026-12-17"
summary: "MR 借减数分裂随机分配 SNP 逼近自然实验，成立前提是严守 IV1 相关性 (F>10)、IV2 独立无混杂、IV3 排他性（零水平多效性）；区别于 SMR 单基因定位，Two-sample MR 聚合全基因组独立信号。"
---

# 孟德尔随机化 `MR` 三大工具变量假设

## 一句话定义

**孟德尔随机化（`MR`）**以生殖细胞形成时随机分配的遗传变异作工具变量（IV），在无须实施人工干预实验的条件下推断可变暴露 $X$ 对疾病结局 $Y$ 的净因果效应——其有效性完全悬系于**三大工具变量核心假设**。

## 三大假设与破坏后果

| 假设 | 数学/因果约束 | 违背造成的假因果 | 核心排雷手段 |
|---|---|---|---|
| **IV1 相关性** | $Z$ 强关联暴露 $X$ | 弱工具偏倚（经验诊断门槛常设单 SNP $F \approx (\hat{\beta}_{ZX}/\mathrm{SE}_{ZX})^2 > 10$） | 全基因组 $P < 5\times 10^{-8}$ + 严格 `clump r² < 0.001` |
| **IV2 独立性** | $Z \perp U$（独立于所有混杂因素） | 群体分层、选型交配或王朝效应 | 控制祖源 `PCA`、使用同胞家系内（Within-family）设计 |
| **IV3 排他性** | $Z \to Y$ **仅经 $X$ 垂直介导** | **水平多效性（Horizontal pleiotropy）** 直接扭曲整体斜率 | `MR-Egger` 截距 + `Weighted Median` + `MR-PRESSO` + `Leave-one-out` |

## 与 `SMR / coloc`（专题三）分工边界
`SMR/coloc` 针对**单基因位点高密 LD 区间**辨析共享因果变体 vs 连锁假象；而 **`Two-sample MR`** 指暴露与结局源于两套独立样本的设计——最常跨全基因组收集数十个独立位点组合推断（若将其用于单区相关 `cis-MR`，必须显式建模位点间 LD 相关性，不可直接按独立假设套默认 `IVW`）！

## 延伸阅读

* `DAG` 因果图、边界对比与完整 R 代码：[06. 孟德尔随机化 MR 三大假设与多效性敏感性分析 · 第 1、4 节](../../07-转录调控网络剪接与因果推断/06-孟德尔随机化MR三大假设与多效性敏感性分析.md)
* 关联词条：[Wald 比值 IVW 与 Egger 多效性检验](Wald比值IVW与Egger多效性检验.md) · [SMR、HEIDI 与 TWAS 统计边界](../GWAS与Post-GWAS/SMR_HEIDI与TWAS统计边界.md)
