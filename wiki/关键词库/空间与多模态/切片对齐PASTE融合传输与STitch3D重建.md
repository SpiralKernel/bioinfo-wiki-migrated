---
title: "切片对齐 PASTE 融合传输与 STitch3D 重建"
aliases: ["PASTE", "STitch3D", "Fused Gromov-Wasserstein", "Slice Alignment"]
topic: "空间与多模态"
updated: "2026-12-17"
---

# 切片对齐 PASTE 融合传输与 STitch3D 重建

## 一句话本质

当连续切片存在旋转、切片折痕形变或局部缺损时，单纯基于欧氏刚体平移旋转的图像配准极易失灵；`PASTE` 借融合 Gromov-Wasserstein（FGW）最优传输同时锁住**特征表达相似性**与**片内成对几何距离结构**实现跨切片对齐，`STitch3D` 则进一步在统一潜空间完成三维结构域重建。

## 核心机制与边界

1. **`PASTE` 双视角协同对齐（Zeira 等, *Nat Methods*, 2022）**：
   * 目标函数由两项加权（权衡因子 $\alpha$）：第一项匹配两张相邻切片 Spot 间基因表达剖面的 Kullback-Leibler 散度或欧氏差异；第二项（Gromov-Wasserstein 结构项）要求源切片里相距 $d_{ij}$ 的两点映射过去后与目标点之间的内部距离 $d'_{kl}$ 也尽量保距一致；
   * 支持 **`pairwise_align`**（逐对输出最优转移矩阵 $\Pi$ 并解出精准 2D 刚性叠加旋转矩阵 `stack_slices_pairwise`）和 **`center_align`**（融合多张重复相邻低深度切片降噪生成“中心共识切片”）。
2. **`STitch3D`（Wang 等, *Nat Biotechnol*, 2023）**：
   * 依托多张连续对齐的二维切片构建跨域三维图卷积空间潜空间并同步输入 scRNA-seq 参考，克服单张切片薄层噪声并辨识跨切面连续三维组织域。

## 失效边界与警惕事项

- **非刚性严重形变必须先用解剖地标锚定**：`PASTE` 仅假设刚性欧氏空间变换（平移 + 旋转）或点对点软匹配；面对冰冻切片制作中常见的局部拉伸撕裂、皱折翻转（非刚性剪切形变），直接全切片强配准会造成对应区域大幅度漂移误对齐，此时必须前置基于组织学图像地标的非线性薄板样条 / Diffeomorphic 配准（如结合 `SpatialData` 坐标变换管道）。
- **切勿跨独立个体强做刚体对齐**：PASTE 仅适用**同一组织块连续切片或高度对称标准解剖器官**，对于不同患者形状迥异的实体肿瘤强做 `pairwise_align` 只会把无解剖对应关系的病灶生硬重合。

## 关联概念与延伸阅读

* [空间可变基因 SPARK-X 投影与 SpatialDE 长度尺度](空间可变基因SPARKX投影与SpatialDE长度尺度.md)
* [空间域识别 BayesSpace_STAGATE 与 BANKSY 平滑](空间域识别BayesSpace_STAGATE与BANKSY平滑.md)
* [空间多模态架构 SpatialData Zarr 与患者级队列检验](空间多模态架构SpatialData_Zarr与患者级队列检验.md)
* 跨章延伸：[空间可变基因 SVG 与组织结构域空间聚类识别](../../10-空间组学与单细胞多模态整合/03-空间可变基因SVG与组织结构域空间聚类识别.md)
