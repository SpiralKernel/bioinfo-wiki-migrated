---
title: "10. 空间组学与单细胞多模态整合 · 专题导航"
topic: "10-空间组学与单细胞多模态整合"
updated: "2026-12-17"
---

# 专题十：空间组学与单细胞多模态整合

本专题沿着“**空间捕获分辨率与 Spot 解卷积（`Visium HD / Stereo-seq / Xenium` + `RCTD / cell2location`）→ 原位成像细胞分割、边界溢漏与空间统计（`Cellpose / Baysor / Proseg` + `Squidpy Moran I / Geary C / Ripley L`）→ 空间可变基因与结构域及跨切片对齐（`SPARK-X / BayesSpace / STAGATE / BANKSY / PASTE`）→ 单细胞多组学联合表征（`Seurat v5 WNN` / `totalVI / MultiVI / GLUE`）→ 空间细胞通讯与微生态 Niche（`COMMOT / CellChat v2 / MISTy / NicheCompass`）→ 空间蛋白/质谱成像与 `SpatialData` 临床转化闭环**”的完整空间与多模态链条，共分为 **6 篇核心长文**，配套 18 张关键词卡片与 18 张出版级 SVG 配图。

> **前序基座衔接**：关于单细胞基础质控（双胞体、环境 RNA）、伪批量（Pseudobulk）差异表达防伪重复及跨组学潜变量 `MOFA2 / DIABLO` 基石，详见 [专题四 · 转录组与多组学定量](../04-转录组与多组学定量/README.md)；单细胞增强子调控推断 `SCENIC+` 见 [专题七第 05 篇](../07-转录调控网络剪接与因果推断/05-基因调控网络推断GRN与单细胞SCENIC闭环.md)。本专题把所有二维基因矩阵推进到**亚微米物理坐标、细胞膜溢漏、跨模态权重与空间组织生态尺度**。

---

## 长文阅读主线（6 篇）

| 序号 | 篇目 | 核心解决的问题 | 状态 |
|---:|---|---|---|
| 01 | [空间转录组测序平台原理、捕获分辨率与 Spot 解卷积](01-空间转录组测序平台原理捕获分辨率与Spot解卷积.md) | `Visium v1/v2/HD (2/8/16 µm)`、`Stereo-seq (220/500 nm)`、`Slide-seqV2`、`Xenium / MERSCOPE / CosMx` 物理口径区分；`RCTD` 算例（期望计数 `18.6`）、`cell2location` NB 层级模型与 `Tangram` | **已完成（3 张配图）** |
| 02 | [原位成像空间组学、细胞分割误差与邻域微环境分析](02-原位成像空间组学细胞分割误差与邻域微环境分析.md) | `Cellpose` 形态学掩膜 vs `Baysor / Proseg` 转录本级分割；`Voronoi / 5–15 µm` 扩核“邻近溢漏假共表达”；`Squidpy` 图与 `Moran I (1/3)` / `Geary C (1/2)` / `Ripley L` 实现口径 | **已完成（3 张配图）** |
| 03 | [空间可变基因 SVG 与组织结构域空间聚类识别](03-空间可变基因SVG与组织结构域空间聚类识别.md) | `SPARK-X` 无参投影协方差与 `SpatialDE` 高斯过程；常规 `Leiden` 椒盐散点 vs `BayesSpace` MRF / `STAGATE` / `GraphST` / `BANKSY (λ=0.2 vs 0.8)`；`PASTE / STitch3D` 切片对齐 | **已完成（3 张配图）** |
| 04 | [单细胞多组学联合表征：WNN 与 RNA/ATAC 模态桥接](04-单细胞多组学联合表征WNN与RNA_ATAC模态桥接.md) | 线性拼接特征碾压陷阱；`Seurat v5 WNN` 细胞特异模态权重（算例 `0.7310 vs 0.2690`）；`totalVI` ADT 背景双组分模型；`MultiVI`、`GLUE` 与 `ArchR/Signac` 启动子泄漏 | **已完成（3 张配图）** |
| 05 | [空间细胞通讯配受体推断与细胞微生态 Niche 建模](05-空间细胞通讯配受体推断与细胞微生态Niche建模.md) | 非空间 `CellChat/CellPhoneDB` 跨空间假阳；`COMMOT` 非平衡最优传输物理距离截断（`20 vs 120 µm`）；`CellChat v2` 接触/分泌模式；`MISTy` 多视野方差（`+15% R²`）与 `NicheCompass` | **已完成（3 张配图）** |
| 06 | [空间蛋白组、代谢组质谱成像与多模态临床转化闭环](06-空间蛋白组代谢组质谱成像与多模态临床转化闭环.md) | `CODEX / PhenoCycler`、金属 `IMC`（`1 µm` 溢漏矩阵 `compCytof`）、`MALDI/DESI-MSI`（`Cardinal v3`、`SpaceM`、基质离子抑制与 MSI 分级）、`SpatialData Zarr` 与 `6 患者×12,000 Spot` 队列防伪重复 | **已完成（3 张配图）** |

---

## 本专题配套关键词库（18 张词卡）

* **空间平台与解卷积**：[空间捕获平台 VisiumHD 与原位成像 Xenium_MERSCOPE](../关键词库/空间与多模态/空间捕获平台VisiumHD与原位成像Xenium_MERSCOPE.md) ｜ [空间解卷积 RCTD 泊松与 cell2location 层级模型](../关键词库/空间与多模态/空间解卷积RCTD泊松与cell2location层级模型.md) ｜ [单细胞空间映射 Tangram 与测序分辨率混淆](../关键词库/空间与多模态/单细胞空间映射Tangram与测序分辨率混淆.md)
* **分割溢漏与空间统计**：[细胞分割 Cellpose_Baysor_Proseg 与边界溢漏污染](../关键词库/空间与多模态/细胞分割Cellpose_Baysor_Proseg与边界溢漏污染.md) ｜ [空间自相关 MoranI_GearyC 与置换检验边界](../关键词库/空间与多模态/空间自相关MoranI_GearyC与置换检验边界.md) ｜ [空间点模式 RipleyL 与邻域富集 Z 分数陷阱](../关键词库/空间与多模态/空间点模式RipleyL与邻域富集Z分数陷阱.md)
* **空间基因域与跨切片**：[空间可变基因 SPARKX 投影与 SpatialDE 长度尺度](../关键词库/空间与多模态/空间可变基因SPARKX投影与SpatialDE长度尺度.md) ｜ [空间域识别 BayesSpace_STAGATE 与 BANKSY 平滑](../关键词库/空间与多模态/空间域识别BayesSpace_STAGATE与BANKSY平滑.md) ｜ [切片对齐 PASTE 融合传输与 STitch3D 重建](../关键词库/空间与多模态/切片对齐PASTE融合传输与STitch3D重建.md)
* **单细胞多模态整合**：[加权最近邻 Seurat_WNN 模态权重与拼接陷阱](../关键词库/空间与多模态/加权最近邻Seurat_WNN模态权重与拼接陷阱.md) ｜ [联合潜变量 totalVI 蛋白背景与 MultiVI_GLUE](../关键词库/空间与多模态/联合潜变量totalVI蛋白背景与MultiVI_GLUE.md) ｜ [峰基因关联 Signac_ArchR 与启动子泄漏风险](../关键词库/空间与多模态/峰基因关联Signac_ArchR与启动子泄漏风险.md)
* **空间通讯与微生态 Niche**：[空间通讯 COMMOT 最优传输与 CellChat_v2 距离截断](../关键词库/空间与多模态/空间通讯COMMOT最优传输与CellChat_v2距离截断.md) ｜ [多视野空间归因 MISTy 局域与远距效应](../关键词库/空间与多模态/多视野空间归因MISTy局域与远距效应.md) ｜ [细胞微生态 NicheCompass 基因程序与结构域界定](../关键词库/空间与多模态/细胞微生态NicheCompass基因程序与结构域界定.md)
* **空间蛋白/质谱与临床架构**：[空间蛋白成像 CODEX 循环与 IMC 溢漏补偿](../关键词库/空间与多模态/空间蛋白成像CODEX循环与IMC溢漏补偿.md) ｜ [空间质谱成像 MALDI_SpaceM 与离子抑制伪影](../关键词库/空间与多模态/空间质谱成像MALDI_SpaceM与离子抑制伪影.md) ｜ [空间多模态架构 SpatialData_Zarr 与患者级队列检验](../关键词库/空间与多模态/空间多模态架构SpatialData_Zarr与患者级队列检验.md)

---

返回[知识库总览](../README.md) ｜ 返回[专题九导航](../09-宏基因组与微生物组全流程/README.md) ｜ 进入[关键词库总目录](../关键词库/README.md)
