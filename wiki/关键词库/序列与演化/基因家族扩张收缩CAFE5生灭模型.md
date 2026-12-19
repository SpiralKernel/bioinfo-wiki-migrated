---
title: "基因家族扩张收缩 CAFE5 生灭模型"
category: "序列与演化"
aliases: ["CAFE5", "birth-death", "gene family expansion", "ultrametric tree", "Viterbi", "lambda error model"]
updated: "2026-12-16"
summary: "CAFE5 基于有根二叉定年超度量树和生灭参数 λ 检出显著家族演化；须备 Desc/Family ID 整数表、滤除极端高拷贝(max_copy>100)稳健估 λ、加 -e 误差模型，并按家族筛选后联合分支条件概率表与变化量表判读。"
---

# 基因家族扩张收缩 `CAFE5` 生灭模型

## 一句话定义

**`CAFE5`** 将物种树上的基因家族拷贝数变化建模为随机生灭（Birth–Death）马尔可夫过程，给定同源聚类计数表与绝对定年超度量树，评估每个分枝发生扩张或收缩事件是否显著超出随机速率期望。

## 建模前提与三大防崩要点

| 环节 | 为什么极其关键 | 正确操作规范 |
|---|---|---|
| **输入要求与树规范** | 必须为有根二叉定年超度量树，表格含 `Desc`、`Family ID` 与整数计数 | 不可喂替换枝长非超度量树；物种名须严格匹配且先经定年校准 |
| **过滤极端大拷贝家族（如 `max_copy > 100`）** | 区分 `max_copy > 100` 与极差 `max-min >= 100`；默认会排除在根部缺失的家族 | 先滤高方差家族稳健估 $\lambda$ 与误差模型；回算独立候选家族须满足根存在等假设，勿期望全零根单枝极高家族必然有效 |
| **误差模型 `-e` 与三表联合判读** | 传入 `-e` 校正残余漏注；源码仅对家族预筛通过者算分支 Viterbi 条件概率 | 联合 `Gamma_family_results.txt`、`Gamma_branch_probabilities.tab` 与 `Gamma_change.tab` 判读扩张/收缩（勿以总变化数当显著数） |

## 延伸阅读

* `CAFE5` 实战命令与 `OrthoFinder` 衔接：[06. 分子演化选择压力 dN/dS 与基因家族扩张 · 第 3、4 节](../../06-序列比对组装与分子演化/06-分子演化选择压力dNdS与基因家族扩张.md)
* 关联词条：[基因注释质控 BUSCO 蛋白模式与 AED](基因注释质控BUSCO蛋白模式与AED.md) · [基因复制命运 Ohnolog 与串联重复](基因复制命运Ohnolog与串联重复.md)
