---
title: "单细胞空间映射 Tangram 与测序分辨率混淆"
aliases: ["Tangram", "Single-cell Mapping", "Spatial Resolution Conflation"]
topic: "空间与多模态"
updated: "2026-12-17"
---

# 单细胞空间映射 Tangram 与测序分辨率混淆

## 一句话本质

`Tangram` 通过最优/软概率对齐矩阵 $M$ 把高深度的单细胞转录组分配投射到空间坐标系，用以补全缺失基因或迁移空间注释；但其输出精度受限于训练基因集交集规模与底层物理 Spot 分辨率。

## 核心工作流与致命混淆

1. **`Tangram` 对齐映射矩阵（Biancalani 等, *Nat Methods*, 2021）**：
   * 构造非负细胞-空间分配矩阵 $M \in [0,1]^{n_{\text{cells}} \times n_{\text{spots}}}$（按行做 Softmax 约束每颗参考细胞概率落位到空间点上），通过最大化映射重建矩阵 $M^T S$ 与真实测量空间矩阵 $G$ 在**交集训练基因**（`training_genes`）上的余弦相似度来优化 $M$。
   * 当参考细胞数与空间单元匹配时，`map_cells_to_space(..., mode="cells")` 追踪单细胞分配；面对多个细胞混杂的 Visium Spot，应配合 `mode="clusters"` 或显式加入 `density_prior`（空间细胞核计数先验）。
2. **四大分辨率与插补红线**：
   * **禁止把非训练基因的线性预测当真金实测**：对于原位成像面板中原本完全未测量的 18,000 个基因，Tangram `project_genes` 给出的值本质上是“邻近已知参考细胞的加权平均插补”，一旦参考图谱未涵盖局部微环境特异诱导转录，插补就会全面平滑掉真实微生态响应；
   * **禁止把解卷积或映射后的高分比例直接说成“单细胞原位精度验证”**，Spot 级捕获物理上无法绕开同一 `55 µm` 孔内混合 mRNA 的混叠局限。

## 实战核查要点

- 在跑 `tg.pp_adatas(ad_sc, ad_sp, genes=markers)` 后检查真正纳入训练的有效基因数量与覆盖类型，确保保留足够高的基因交集比例（如覆盖主要谱系标志物），并留出 10–20% 的测试空间基因验证重构相关性（Leave-out gene validation）。

## 关联概念与延伸阅读

* [空间捕获平台 Visium HD 与原位成像 Xenium_MERSCOPE](空间捕获平台VisiumHD与原位成像Xenium_MERSCOPE.md)
* [空间解卷积 RCTD 泊松与 cell2location 层级模型](空间解卷积RCTD泊松与cell2location层级模型.md)
* [细胞分割 Cellpose_Baysor_Proseg 与边界溢漏污染](细胞分割Cellpose_Baysor_Proseg与边界溢漏污染.md)
* 跨章延伸：[空间转录组测序平台原理、捕获分辨率与 Spot 解卷积](../../10-空间组学与单细胞多模态整合/01-空间转录组测序平台原理捕获分辨率与Spot解卷积.md)
