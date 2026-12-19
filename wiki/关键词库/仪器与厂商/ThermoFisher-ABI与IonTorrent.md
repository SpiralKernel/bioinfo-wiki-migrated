---
title: "Thermo Fisher（ABI 与 Ion Torrent）"
category: "仪器与厂商"
aliases: ["Thermo Fisher", "赛默飞", "Applied Biosystems", "ABI 3730xl", "SeqStudio", "Ion Torrent", "Ion S5", "Genexus"]
updated: "2026-12-03"
summary: "同时覆盖第一代 Sanger 毛细管电泳（Applied Biosystems）与第二代半导体离子测序（Ion Torrent）的经典厂商。"
---

# Thermo Fisher（ABI 与 Ion Torrent）

## 一句话定位

**赛默飞世尔（Thermo Fisher Scientific）**旗下同时拥有两条极具历史与临床代表性的测序产品线：代表第一代测序金标准的 **Applied Biosystems（ABI）毛细管电泳系列**，以及代表无光学二代测序路线的 **Ion Torrent 半导体测序系列**。

## 代表机型谱系（概览）

> 注：参数随芯片与试剂盒版本更新，实际规格请以厂商最新官方资料为准。

| 产品线与机型 | 技术路线 | 特点与典型读长 | 典型应用场景 |
|---|---|---|---|
| **ABI 3730xl / 3500xl** | 一代 [Sanger 链终止](../测序原理/Sanger链终止测序.md) | 48/96 道或 8/24 道毛细管电泳；单次 600–1,000 bp | 变异金标准验证、质粒/编辑位点复核、法医 STR 分型 |
| **SeqStudio / SeqStudio Flex** | 一代 Sanger 链终止 | 一体化卡盒式桌面毛细管测序仪，维护门槛低 | 常规分子实验室日常测序与片段分析 |
| **Ion GeneStudio S5 系列** | 二代半导体 ISFET 离子检测 | 多档通量硅芯片、免激光光学、200–600 bp 较长短读长 | 肿瘤靶向 Panel（Oncomine）、微生物 16S/扩增子、遗传病靶向检测 |
| **Ion Torrent Genexus** | 二代半导体自动化一体机 | 整合建库、模板制备、测序与分析，主打极速周转（约 1 天出报告） | 医院病理科肿瘤伴随诊断与快速临床靶向测序 |

## 优势、短板与生信注意点

* **核心优势**：
  * **ABI 毛细管系列**：单基因位点复核无可替代的直观金标准，兼顾片段分析（如法医和微卫星检测）。
  * **Ion Torrent 半导体系列**：无需激光光学系统、单次运行速度极快、对低起始量 FFPE 临床靶向样本优化成熟，且单端读长可达 400–600 bp。
* **生信分析注意点**：
  1. **同聚物 Indel 误差特征**：Ion Torrent 非终止流式机制导致其在长同聚物区域（如 `AAAAA`）较易出现 1 bp 长度误判，使用通用短读长调用器时需谨慎过滤，或优先使用兼容原生 flow 信号的调用流程（如 Torrent Variant Caller）。
  2. **常规非全基因组主力**：Ion Torrent 主战场在临床靶向 Panel 与扩增子，而非大规模人类或动植物全基因组重测序。

## 延伸阅读

* Sanger 峰图与半导体同聚物贝叶斯模型：[01. 一代与二代测序原理 · 第 1、5 节](../../01-测序技术与基因组变异/01-一代与二代测序原理.md)
* 关联原理：[Sanger 链终止测序](../测序原理/Sanger链终止测序.md) · [同聚物与 Flowgram](../测序原理/同聚物与Flowgram.md)
