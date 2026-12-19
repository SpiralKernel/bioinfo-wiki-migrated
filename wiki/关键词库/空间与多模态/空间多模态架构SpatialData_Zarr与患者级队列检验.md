---
title: "空间多模态架构 SpatialData Zarr 与患者级队列检验"
aliases: ["SpatialData", "OME-NGFF Zarr", "Pseudoreplication", "Patient-level Validation"]
topic: "空间与多模态"
updated: "2026-12-17"
---

# 空间多模态架构 SpatialData Zarr 与患者级队列检验

## 一句话本质

`SpatialData` 基于分块并行存储的 `OME-NGFF Zarr` 将不同分辨率的图像、细胞掩膜、亚细胞点坐标、形状多边形与量化矩阵纳入显式仿射变换参考系；而在多中心临床验证中，**患者（Patient）永远是唯一独立的统计自由度与交叉验证分组边界**，绝不可将海量 Spot 或切片当作独立样本引发伪重复坍塌。

## 核心工程架构与统计法则

1. **`SpatialData` 五大统一元素与坐标变换（Marconato 等, *Nat Methods*, 2025）**：
   * `images`（WSI / CODEX 多通道金字塔图像）、`labels`（整型细胞掩膜）、`points`（单分子转录本）、`shapes`（Visium 圆点或 ROI 多边形）与 `tables`（`AnnData` 定量矩阵）；
   * 通过 `get_transformation(element, to_coordinate_system="global")` 与 `sdata.transform_to_coordinate_system("global")` 显式管理物理仿射变换，工程上必须核对矩阵变换方向、坐标轴 `(y, x)` vs `(x, y)` 顺序及高倍与低倍金字塔层级的像素/微米比例尺。
2. **临床队列防伪重复的硬数字底线（Zimmerman 等, *Nat Commun*, 2021）**：
   * 设想队列包含 **`6` 名患者 × 每人 `2` 张切片 × 每切片 `1,000` 个 Spot**：虽然表面表格共有 **`12,000` 个 Spot 观测行**，真实独立生物学患者样本量依然只有 **$n = 6$**！
   * 若直接以 Spot（或切片）作为样本做 Wilcoxon 检验或划分 Spot-level K-fold 交叉验证：同一人内部的高度自相关不仅制造出 $p < 10^{-50}$ 的虚假极显著差异，更会让预测模型靠“背诵患者底色”刷出高达 `0.98` 的幻觉 AUC，在全新病人外推测试中彻底失效。
   * **唯一合规做法**：训练/测试划分严格执行 **Patient-grouped Cross-Validation**；临床分组统计检验在患者-微生态/细胞亚群层面聚合成 **Pseudobulk**，或以 `Patient_ID / Slide_ID` 建立嵌套随机效应混合模型。

## 关联概念与延伸阅读

* [切片对齐 PASTE 融合传输与 STitch3D 重建](切片对齐PASTE融合传输与STitch3D重建.md)
* [细胞微生态 NicheCompass 基因程序与结构域界定](细胞微生态NicheCompass基因程序与结构域界定.md)
* [空间蛋白成像 CODEX 循环与 IMC 溢漏补偿](空间蛋白成像CODEX循环与IMC溢漏补偿.md)
* [空间质谱成像 MALDI_SpaceM 与离子抑制伪影](空间质谱成像MALDI_SpaceM与离子抑制伪影.md)
* 跨章延伸：[空间蛋白组、代谢组质谱成像与多模态临床转化闭环](../../10-空间组学与单细胞多模态整合/06-空间蛋白组代谢组质谱成像与多模态临床转化闭环.md)
