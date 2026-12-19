---
title: "03. 空间可变基因 SVG 与组织结构域空间聚类识别"
topic: "10-空间组学与单细胞多模态整合"
order: 3
depth: "SPARK-X 投影协方差与 SpatialDE、BayesSpace/STAGATE/BANKSY、PASTE/STitch3D"
prerequisites: ["01. 空间转录组测序平台原理、捕获分辨率与 Spot 解卷积", "02. 原位成像空间组学、细胞分割误差与邻域微环境分析"]
updated: "2026-12-17"
---

# 03. 空间可变基因 `SVG` 与组织结构域空间聚类识别

> **本篇定位**：在空间转录组里，很多人还是习惯套用单细胞那套流程：“选 `Top 2,000` 高变基因（HVG） $\to$ 跑常规 `Leiden` 聚类”，结果画到组织切片上到处都是孤零零的“**椒盐碎点（Salt-and-pepper noise）**”，明明连续的大脑皮层 `L1–L6` 或免疫浸润边缘被切得支离破碎；又或者把沿载玻片倾斜梯度漏水造成的总 UMI 测序深度渐变当成成百上千个“显著空间可变基因（SVG）”！本篇讲透无参/高斯过程 SVG 检验、马尔可夫随机场与图神经网络空间域划分，以及跨连续切片三维配准。
> **读完你将能**：① 理解常规 `HVG` 的空间盲区，掌握 **`SPARK-X`** 非参投影协方差（`11` 组坐标核投影 + Cauchy 合并）与 **`SpatialDE`** 高斯过程长度尺度 $\ell$；② 对比纯表达聚类碎点与 **`BayesSpace`（Potts MRF）**、**`STAGATE`（图注意力自编码器）**、**`GraphST`（注意 `refinement` 可能抹掉狭窄边界！）** 及 **`BANKSY`（$\lambda=0.2$ 分型 vs $\lambda=0.8$ 划域）** 原理与适用边界；③ 掌握 **`PASTE` / `PASTE2`** 连续切片部分最优传输与 **`STitch3D`** 显式截面间距三维重建。

---

## 1. 空间可变基因检测（`SVG`）：`SPARK-X` 投影协方差 vs `SpatialDE`

传统高变基因 `HVG` 只统计全切片方差相对均值的超额幅度，对细胞在物理平面上的坐标排布视而不见（如果某个基因在皮层第 4 层高表达、其它层低表达，但该区域仅占全切片 5%，总体方差可能并不惊艳，却具备极强的空间定位特异性！）。代表性空间可变基因（Spatially Variable Genes, SVG）统计引擎有两大家（详参 [空间可变基因 SPARKX 投影与 SpatialDE 长度尺度](../关键词库/空间与多模态/空间可变基因SPARKX投影与SpatialDE长度尺度.md)）：

1. **非参数无分布投影协方差——`SPARK-X`（Zhu et al., 2021）**：
   针对动辄上万至十万级空间点（如 `Stereo-seq / Visium HD`）的超大规模算力瓶颈，`SPARK-X` 完全无需拟合成千上万次高维协方差逆矩阵！令中心化投影阵 $H = I - \mathbf{1}\mathbf{1}^\mathsf{T}/n$，归一化基因表达向量 $y$ 的投影矩阵为 $P_y = y(y^\mathsf{T}y)^{-1}y^\mathsf{T}$（支持在 $X_{\text{in}}$ 中提前投影回归协变量 $Z$！），坐标矩阵 $S$ 的投影矩阵为 $P_S = S(S^\mathsf{T}S)^{-1}S^\mathsf{T}$，核心检验统计量优雅得惊人：
   $$
   T = \frac{1}{n}\operatorname{tr}\!\left[(H P_y H)(H P_S H)\right].
   $$
   实战默认 `option = "mixture"` 组合原始线性坐标加上 **`5` 个不同尺度高斯变换核与 `5` 个余弦周期核（共 `11` 个核检验）**，最后通过 Cauchy 组合法则输出单一稳健 $P$ 值——**对极端稀疏空间计数的非正态假阳免疫度远高于参数法！**
2. **高斯过程协方差建模——`SpatialDE`（Svensson et al., 2018）**：
   将稳定方差并回归去除总深度后的残差表达建模为总协方差 $\Sigma = \sigma_s^2 K_\ell + \sigma_e^2 I$（如平方指数核 $K_{\ell,ij} = \exp(-\|s_i - s_j\|^2 / (2\ell^2))$），比较空间成分方差 $\sigma_s^2 > 0$ 相对纯噪声模型的似然比。优势是能直接返回特征长度尺度 $\ell$ 区分“宽区带渐变（长 $\ell$）”与“点状微灶（短 $\ell$）”；**务必先运行方差稳定与总计数回归（`NaiveDE.stabilize` + `regress_out`）并写清 $\ell$ 所继承的物理坐标单位（如 $\mu\text{m}$ vs 像素）！**
* **最重要防线**：任何组织里的**空间基因变化，往往只是“某区域细胞构成比例改变”或“切片边缘脱水导致的 UMI 测序深度梯度”**——若不把区域细胞比例/总 UMI 当协变量输入 `X_in`，`SPARK-X` 与 `SpatialDE` 都会诚实地把成片普通管家基因报成极显著 SVG！

![传统HVG空间盲区 vs SPARK-X 11核投影协方差与SpatialDE高斯过程特征长度尺度图](assets/10-03-svg-detection-sparkx-vs-spatialde.svg)

---

## 2. 空间结构域识别：从“椒盐聚类”到 `MRF / 图注意力 / BANKSY`

只把基因表达向量丢进 `Leiden` 做图聚类，切片上的细胞亚型分布往往呈现高频跳变的“椒盐碎点”（无法聚合成连续的组织学结构如肿瘤核心区、纤维包膜、三级淋巴滤泡 TLS 或皮层分层）。现代**空间结构域（Spatial Domain）**算法通过把“空间位置紧邻关系”编进表达表示，还原出边界连贯的功能微区（详参 [空间域识别 BayesSpace_STAGATE 与 BANKSY 平滑](../关键词库/空间与多模态/空间域识别BayesSpace_STAGATE与BANKSY平滑.md)）：

| 代表算法与发表 | 核心平滑/聚图机制 | 参数敏感点与核心避坑提示 |
|---|---|---|
| **`BayesSpace`**（Zhao et al., 2021） | 主成分上采用 Student-$t$ 混合模型 + **Potts 马尔可夫随机场（MRF）** 奖励邻点共享同标签 | 邻接构建高度绑定传统**六边形 `Visium` 规则排布**；`qTune()` 比对平均伪对数似然选域数 $q$；注意 `spatialEnhance()` 的亚 Spot 表达属于**模型插值推算产物而非物理实测！** |
| **`STAGATE`**（Dong et al., 2022） | 空间邻接图上用**图注意力自编码器（Graph Attention Autoencoder）**动态学习邻域细胞表达权重 | `rad_cutoff` 继承原始空间坐标单位，须检查构图平均度及切片断裂裂隙处是否出现错误跨缝连边！ |
| **`GraphST`**（Long et al., 2023） | 图自监督对比学习区分真实空间邻域表征与打乱干扰表征 | 末尾 `clustering(..., refinement = True)` 标签平滑可能会**把狭窄细长但真实的肿瘤浸润前沿或单层细胞边界一并擦平**——务必留档对比 `refinement = False` 原嵌入聚类！ |
| **`BANKSY`**（Singhal et al., 2024） | 把细胞自身表达与**邻域均值及方位角 Gabor 梯度特征**按混合权重 $\lambda$ 拼接扩维再跑 PCA/聚类 | **同一算法靠改变单个参数切换目标**：示例经验 **`λ = 0.2` 侧重精细细胞分型**，**`λ = 0.8` 强力放大微环境归属划分空间结构域**！跨密度陡变组织须核查 $k$-NN 引发的实际物理半径膨胀 |

![非空间聚类椒盐噪点 vs BayesSpace Potts MRF / STAGATE注意力 / BANKSY(λ=0.2 vs 0.8)连续结构域图](assets/10-03-spatial-domains-mrf-gnn-banksy.svg)

---

## 3. 连续组织切片二维对齐与三维重建：`PASTE / PASTE2` 与 `STitch3D`

拿同一块器官连续切的 3–10 张组织切片做三维重构时，每张切片贴上载玻片时的平移、旋转甚至折叠缺角都不尽相同（详参 [切片对齐 PASTE 融合传输与 STitch3D 重建](../关键词库/空间与多模态/切片对齐PASTE融合传输与STitch3D重建.md)）：
* **`PASTE`（Zeira et al., 2022）与部分传输 `PASTE2`（Liu et al., 2023）**：
  `PASTE` 构造融合 Gromov–Wasserstein 最优传输耦合阵 $\pi$，以权重 $(1-\alpha)$ 惩罚两片间基因表达 KL 散度、以权重 $\alpha$（如默认 `alpha = 0.1`）约束切片内部点对距离矩阵几何结构保形！
  * **核心陷阱**：初代 `PASTE` 属于**全量平衡传输（Balanced OT）**——如果第 2 张切片在边缘缺损了一个角落或者组织解剖面略有缩放，它仍会把缺失区的多余点**硬拉强行配对**到第 1 张切片上！只要样本出现局部覆盖不对称，就应升级至支持部分匹配的 **`PASTE2`**，且连续串联 `stack_slices_pairwise` 后必人工核对组织学特征点（Landmarks）防镜像翻转与累积漂移！
* **`STitch3D`（Wang et al., 2023）三维联合解析**：
  利用 `align_spots()` 对齐坐标后再依据实际物理切片间隔 **`slice_dist_micron`** 构建跨层三维邻域图与基因基准联合建模细胞类型三维分布（注意跳切丢片时须准确填入真实间距微米数，且切片与切片中间并未物理测序的空隙推演携带模型插值不确定性！）。

![PASTE融合Gromov-Wasserstein对齐缺失强配缺陷 vs PASTE2部分对齐及STitch3D切片间距三维重建图](assets/10-03-slice-alignment-paste-and-stitch3d.svg)

---

## 4. 实战工作流模板：`SPARK-X` + `BayesSpace` + `GraphST / BANKSY` + `PASTE`

```r
# --- 模块 A：R 语言 SPARK-X (无参投影协方差 SVG) + BayesSpace (Potts MRF 空间域) ---
library(SPARK)
library(BayesSpace)

# 1. SPARK-X 输入矩阵必须是 genes x locations，xy 坐标为 locations x dimensions 且行名严格一致；可传入协变量 X_in (如 log_UMI)
sparkx_res <- sparkx(count_in = raw_counts_mat, locus_in = coords_mat,
                     X_in = covariates_mat, numCores = 8, option = "mixture")
svg_sig <- subset(sparkx_res$res_mtest, adjustedPval < 0.05)

# 2. BayesSpace 针对传统 Visium 六边形网格运行 MRF 平滑聚域
sce <- spatialPreprocess(sce, platform = "Visium", n.PCs = 15, n.HVGs = 2000)
sce <- qTune(sce, qs = 3:8, platform = "Visium", d = 15)  # 先查伪对数似然拐点选 q
sce <- spatialCluster(sce, q = 6, platform = "Visium", d = 15, model = "t", nrep = 10000)

# 3. BANKSY 快速切换细胞分型 (lambda=0.2) vs 空间结构域 (lambda=0.8)
# library(Banksy)
# se <- computeBanksy(se, assay_name = "logcounts", k_geom = 18)
# se <- runBanksyPCA(se, lambda = c(0.2, 0.8), npcs = 20)
```

```python
# --- 模块 B：Python GraphST 空间域对比 + PASTE 连续切片融合最优化对齐 ---
from GraphST import GraphST
from GraphST.utils import clustering
import paste as pst

# 1. GraphST 对比自监督嵌入式划分（默认关闭 refinement 先看原簇，防止抹除狭窄肿瘤边界！）
model = GraphST.GraphST(adata, device="cuda:0")
adata = model.train()
clustering(adata, n_clusters=7, radius=50, method="mclust", refinement=False)

# 2. PASTE 成对对齐连续切片 A 和 B (alpha=0.1 兼具表达与内部几何一致；若切片局部缺损请改用 PASTE2！)
pi_ab = pst.pairwise_align(slice_A, slice_B, alpha=0.1, dissimilarity="kl", norm=False)
aligned_slices = pst.stack_slices_pairwise([slice_A, slice_B], [pi_ab])
```

---

## 5. 配套关键词与参考文献

### 本篇关联关键词卡片
* **空间基因域与跨切片（本篇新增）**：[空间可变基因 SPARKX 投影与 SpatialDE 长度尺度](../关键词库/空间与多模态/空间可变基因SPARKX投影与SpatialDE长度尺度.md) · [空间域识别 BayesSpace_STAGATE 与 BANKSY 平滑](../关键词库/空间与多模态/空间域识别BayesSpace_STAGATE与BANKSY平滑.md) · [切片对齐 PASTE 融合传输与 STitch3D 重建](../关键词库/空间与多模态/切片对齐PASTE融合传输与STitch3D重建.md)
* **前序衔接**：[空间捕获平台 VisiumHD 与原位成像 Xenium_MERSCOPE](../关键词库/空间与多模态/空间捕获平台VisiumHD与原位成像Xenium_MERSCOPE.md) · [空间自相关 MoranI_GearyC 与置换检验边界](../关键词库/空间与多模态/空间自相关MoranI_GearyC与置换检验边界.md)

### 参考文献
1. **Zhu J, Sun S, Zhou X (2021).** *SPARK-X: non-parametric modeling enables scalable and robust detection of spatial expression patterns for large spatial transcriptomic studies.* Genome Biology 22:184.
2. **Svensson V, Teichmann SA, Stegle O (2018).** *SpatialDE: identification of spatially variable genes.* Nature Methods 15:343–346.
3. **Zhao E, Stone MR, Ren X, et al. (2021).** *Spatial transcriptomics at subspot resolution with BayesSpace.* Nature Biotechnology 39:1375–1384.
4. **Dong K, Zhang S (2022).** *Deciphering spatial domains from spatially resolved transcriptomics with an adaptive graph attention auto-encoder (STAGATE).* Nature Communications 13:1739.
5. **Long Y, Ang KS, Li M, et al. (2023).** *Spatially informed clustering, integration, and deconvolution of spatial transcriptomics with GraphST.* Nature Communications 14:1155.
6. **Singhal V, Chou N, Lee J, et al. (2024).** *BANKSY unifies cell typing and tissue domain segmentation for scalable spatial omics data analysis.* Nature Genetics 56:431–441.
7. **Zeira R, Land M, Strzalkowski A, Raphael BJ (2022).** *Alignment and integration of spatial transcriptomics data (PASTE).* Nature Methods 19:567–575.
8. **Wang G, Zhao J, Yan Y, et al. (2023).** *Construction of a 3D whole organism spatial atlas by joint modelling of multiple slices with deep neural networks (STitch3D).* Nature Machine Intelligence 5:1200–1213.
