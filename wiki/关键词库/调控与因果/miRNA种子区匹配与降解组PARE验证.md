---
title: "miRNA 种子区匹配与降解组 PARE 验证"
category: "调控与因果"
aliases: ["miRNA seed", "8mer", "7mer-m8", "7mer-A1", "TargetScan", "degradome", "PARE-seq", "AGO-CLIP"]
updated: "2026-12-17"
summary: "动物 miRNA 靶标调控效能呈 8mer > 7mer-m8 > 7mer-A1 > 6mer 梯度；不可仅凭多软件交集定靶基因，可靠金线须依赖 AGO HITS-CLIP / CLASH 物理交联或降解组 PARE-seq 切割 T-plot。"
---

# `miRNA` 种子区匹配与降解组 `PARE` 验证

## 一句话定义

动物 **`miRNA`** 主要借助 5' 端 **第 `2–8` 位“种子区（Seed）”** 配对结合靶标 mRNA 3' UTR 介导降解/抑制，其结合与切割验证须在种子层级权重之外叠加物理交联（`AGO-CLIP`）或切割位点实测（`Degradome / PARE-seq`）。

## 种子配对层级与验证证据金字塔

* **TargetScan 经典效能梯度**：**`8mer`**（第 2–8 位完全互补 + 靶链第 1 位腺苷 `A1`） $>$ **`7mer-m8`**（2–8 位互补） $>$ **`7mer-A1`**（2–7 位互补 + 靶链 `A1`） $>$ **`6mer`**（2–7 位互补）。
* **切忌“软件交集万能论”，并严格区分结合、切割与功能**：`6mer` 软件盲筛易产生数千条假阳性；证据链须明确区分：**① `AGO HITS-CLIP / CLASH`（蛋白物理结合/嵌合体）与 `Degradome / PARE-seq`（精确断裂位点切割 `T-plot`） $\to$ ② `mimic/inhibitor` 扰动转录组响应 + 荧光素酶点突变验证 $\to$ ③ 保守 `8mer/7mer-m8` 且同样本真实共表达**。

## 延伸阅读

* 种子效能图示与降解组机制：[04. 小 RNA 定量、靶基因预测与 ceRNA 网络排雷 · 第 2 节](../../07-转录调控网络剪接与因果推断/04-小RNA定量靶基因预测与ceRNA网络排雷.md)
* 关联词条：[miRNA 定量建库偏倚与 MirGeneDB 规范](miRNA定量建库偏倚与MirGeneDB规范.md) · [ceRNA 海绵网络计量比门槛与假阳性](ceRNA海绵网络计量比门槛与假阳性.md)
