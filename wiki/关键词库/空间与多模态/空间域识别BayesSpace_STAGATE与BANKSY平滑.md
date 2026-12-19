---
title: "空间域识别 BayesSpace / STAGATE 与 BANKSY 平滑"
aliases: ["BayesSpace", "STAGATE", "BANKSY", "Spatial Domain"]
topic: "空间与多模态"
updated: "2026-12-17"
---

# 空间域识别 BayesSpace / STAGATE 与 BANKSY 平滑

## 一句话本质

传统非空间聚类（如 `Leiden`）因忽略物理邻接往往产生充满孤立散点的“椒盐图”；`BayesSpace` 依赖网格隐马尔可夫平滑先验，`STAGATE` 利用图注意力聚合近邻特征，而 `BANKSY` 通过拼接“自身表达 + 可调权重 $\lambda$ 邻域平均/梯度特征”兼顾域划分与精细单细胞边界保留。

## 算法对比与平滑代价

| 算法家族 | 核心机制 | 适用情景与核心缺陷 |
|---|---|---|
| **`BayesSpace`**（Zhao 等, *Nat Biotechnol*, 2021） | 马尔可夫随机场（Potts 空间先验）鼓励规则阵列 Spot 共享邻居标签，并支持 Spot 拆分到高分辨子网格（`spatialEnhance`） | 极度依赖规则网格几何（传统 Visium 六边形/矩形阵列）；在散乱分布的 `Xenium` 细胞或强异质侵袭前缘易强行“抹平”孤立浸润免疫细胞 |
| **`STAGATE` / `GraphST`** | 基于空间近邻图建构图注意力自编码器（GAT）或图对比学习 | 能适应不规则原位坐标并可结合预分割边界权重 `prune_spatial_Net`，但深层图卷积若无正则约束容易引发过平滑（Over-smoothing） |
| **`BANKSY`**（Singhal 等, *Nat Genet*, 2024） | 直接把加权特征矩阵拼成 $[(1-\lambda)X,\, \lambda N_{\text{mean}},\, \lambda N_{\text{grad}}]$，无须繁重深度训练即可无缝跑标准 PCA + Leiden | 参数 $\lambda$ 直观调控身份归属：**低 $\lambda$（如 `0.2`）偏向分出“同一细胞类型在不同位置的状态分化”；高 $\lambda$（如 `0.8`）主导融合出连贯的宏观组织微生态空间域** |

## 实战排雷红线

- **平滑掩盖真正稀疏渗入者**：在肿瘤间质交界区或研究孤立浸润单细胞（如零星游走的 `CD8+` 耗竭 T 细胞）时，一味调大平滑权重或强力空间后处理会把它们强制吸并入周围庞大的肿瘤空间域标签中，进而彻底丢失抗肿瘤杀伤局部信号。必须分别呈现未平滑的细胞类型注释与空间结构域轮廓并交叉核对边界重合。

## 关联概念与延伸阅读

* [空间可变基因 SPARK-X 投影与 SpatialDE 长度尺度](空间可变基因SPARKX投影与SpatialDE长度尺度.md)
* [切片对齐 PASTE 融合传输与 STitch3D 重建](切片对齐PASTE融合传输与STitch3D重建.md)
* [细胞微生态 NicheCompass 基因程序与结构域界定](细胞微生态NicheCompass基因程序与结构域界定.md)
* 跨章延伸：[空间可变基因 SVG 与组织结构域空间聚类识别](../../10-空间组学与单细胞多模态整合/03-空间可变基因SVG与组织结构域空间聚类识别.md)
