---
title: "01. 空间转录组测序平台原理、捕获分辨率与 Spot 解卷积"
topic: "10-空间组学与单细胞多模态整合"
order: 1
depth: "Visium HD / Stereo-seq / Xenium 物理尺度、RCTD 泊松模型与 cell2location / Tangram"
prerequisites: ["单细胞转录组（scRNA-seq）：质控、标准化与图聚类边界", "单细胞注释、伪批量差异表达与轨迹 / 丰度检验"]
updated: "2026-12-17"
---

# 01. 空间转录组测序平台原理、捕获分辨率与 Spot 解卷积

> **本篇定位**：迈入空间组学时代，初学者最常被各种“纳米级 / 亚微米级”营销指标带偏节奏——拿到 `55 µm` 的 `10x Visium` 数据直接当单细胞跑 `Leiden` 聚类找“既有上皮又有 T 细胞标志的神秘杂交细胞”、分不清 **`Stereo-seq` 的 `220 nm` DNA 纳米球半径与实际分析常用的 `bin20 (10 µm)` 聚合网格**、或者拿到 `Visium HD` 顺手拿极其稀疏的 `2 µm` 原始方格去硬跑差异表达！本篇拆解两大主流空间路线硬件规格与 Spot 细胞组成解卷积（Deconvolution）计数模型。
> **读完你将能**：① 严格区分 **捕获特征尺寸、特征中心距（Pitch）、光学定位精度与最终分析单元大小** 四组物理量，精确对照 `Visium v1/v2/HD`、`Stereo-seq`、`Slide-seqV2` 与 `Xenium / MERSCOPE / CosMx SMI`；② 掌握 **`RCTD`（`spacexr`）泊松对数线性模型** 并手算检验 **`N = 1,000, β = (0.75, 0.25) ⟹ 期望计数 18.6`**；③ 区分 **`cell2location`**（Gamma–Poisson/负二项加性背景 + 保守分位数 `q05`）与 **`Tangram`** 矩阵映射边界及 `density_prior` 无权重陷阱。

---

## 1. 两大路线物理规格拆解：捕获点、间距（Pitch）与分析单元

理解一切空间平台的第一铁律是**把四个常被混为一谈的量拆开记录**（详参 [空间捕获平台 VisiumHD 与原位成像 Xenium_MERSCOPE](../关键词库/空间与多模态/空间捕获平台VisiumHD与原位成像Xenium_MERSCOPE.md)）：① 单个探针/像素的**捕获特征尺寸（Feature size）**；② 相邻特征**中心间距（Pitch）**；③ 显微镜的**图像采样或分子定位精度（Localization precision）**；④ 生信分析时合并出的**分析单元（Analysis bin / segmented cell）**！

| 平台类别与型号 | 捕获几何、间距与有效面积 | 化学机制与基因面板通量（须随批次与方案写清版本！） |
|---|---|---|
| **`10x Visium v1`** | 直径 **`55 µm`** 圆形 Spot，**`100 µm`** 中心距，每区 **`4,992`** 个条形码（`6.5 × 6.5 mm`，单玻片 4 区） | 新鲜冰冻 `3'` 依赖 `poly(dT)` 捕获全转录组；直接上片 `FFPE` 版则用成对探针连接，**仅看玻片代次不足以区分化学法！** |
| **`10x Visium v2 CytAssist`** | 同 **`55 µm` / `100 µm`** 间距，单片 2 区；`6.5 × 6.5 mm` 含 `4,992` 点，**`11 × 11 mm`** 含 **`14,336`** 点 | `CytAssist` 把标准切片杂交连接后的探针转移至捕获片；人全转录组探针组 `v2` 靶向 **`>18,000` 个基因**（约 `54,000` 对探针） |
| **`10x Visium HD`** | 连续铺满 **`2 × 2 µm`** 无间隙方格（`2 µm` pitch），标准输出合并为 **`2 µm`、`8 µm`（4×4）与 `16 µm`（8×8）** 方格；`6.5×6.5 mm` 逾 **`1,100 万`** 条形码（`HD WT` 亦供 `11×11 mm`） | 明确分 **`HD WT Panel`**（探针连接法，深度随组织覆盖比缩放到全片 `2.75 亿` / `8.25 亿` 读对）与 **`HD 3'`**（polyA 全捕获，`6.5×6.5 mm`，需 `Space Ranger ≥ 4.0` 且不加 `--probe-set`） |
| **`Stereo-seq`**（华大） | **`~220 nm`** DNA 纳米球（DNB），`Chen et al. (2022)` 报道 **`500 nm`** 或 `715 nm` 中心距（500 nm 下约 `400` 特征/`100 µm²`）；常见 **`1 × 1 cm`** 乃至分段至 `13.2 × 13.2 cm` 芯片 | `poly(T)` 捕获全转录组；在 `500 nm` 间距下常规合并分析采用 **`bin20`（`10 × 10 µm`）** 等尺度——**务必同步报告间距、合并 bin 尺度与芯片代次！** |
| **`Slide-seqV2`** | 约 **`10 µm`** 条形码微珠不规则铺满直径约 **`3 mm`** 圆形载片（Stickels et al., 2021） | 全转录组捕捉；论文基准评测显示约比初代 `Slide-seq` 提升 `10` 倍捕获率、达到液滴单细胞约 `50%` 水平 |
| **`10x Xenium`**（原位成像） | 亚细胞光学坐标，形态学全分辨像素 **`0.2125 µm/pixel`**；每片可成像 **`12 × 24 mm`**（建议放样区 **`10.45 × 22.45 mm`**） | 锁式探针（Padlock）连接 + 滚环扩增 + 循环荧光解码：早年乳腺癌示范 **`313` 基因**，现代 **`Prime 5K`** 达 **`5,000` 基因**（支持额外加选至多 `100` 定制）；**以实测 `codebook` 为准** |
| **`Vizgen MERSCOPE`**（MERFISH） | 原版 **`1 cm²`**（`~100 nm` 商报定位尺度）；**`Ultra`** 流通池提供 **`1.25 / 3.0 cm²`** | 抗错组合荧光编码顺序读出：早期商业文档 **`≤ 500` 基因**，**`Ultra`** 定制面板可达 **`1,000` 基因** |
| **`Bruker/NanoString CosMx SMI`** | 光学选定视野（FOV）原位成像；商报 **`~50 nm` XY 分子定位精度**（注意定位精度 $\ne$ 光学可分开间距或细胞边界准确度！） | 核酸探针循环解码 + 可选高重蛋白面板：区分 **`1,000-plex`** 与 **`WTX ~19,000`** 靶点两个截然不同面板，须记录实际成像总面积与 FOV 布局 |

![空间组学测序捕获(Visium/HD/Stereo-seq/Slide-seqV2)与原位光学成像(Xenium/MERSCOPE/CosMx)物理尺度对比图](assets/10-01-spatial-platforms-resolution-and-capture.svg)

---

## 2. Spot 解卷积数理核心：`RCTD` 泊松随机效应 vs `cell2location` NB 模型

在 `55 µm` 的常规 `Visium` 捕获点里通常混压着 **`1–10+` 个多种类型的细胞**，直接对混合 Spot 做硬聚类只会得到无法分辨谁贡献了哪个信号的表观混杂结果。必须引入匹配的 `scRNA-seq` 参考图谱执行计数层面**细胞组成解卷积（Deconvolution）**（详参 [空间解卷积 RCTD 泊松与 cell2location 层级模型](../关键词库/空间与多模态/空间解卷积RCTD泊松与cell2location层级模型.md)）：

### 2.1 `RCTD`（`spacexr`, Cable et al., 2022）公式与手算核验
设 Spot $i$ 的总 UMI 深度为 $N_i$、观测基因为 $g$ 的原始计数 $Y_{ig}$，单细胞参考中细胞类型 $k$ 的预期表达率（相对单细胞参考总表达比例）为 $\mu_{kg}$，非负混合物占比 $\beta_{ik}$ 满足 $\sum_k \beta_{ik} = 1$：

$$
Y_{ig} \mid \lambda_{ig} \sim \operatorname{Poisson}(N_i \lambda_{ig}), \qquad
\log \lambda_{ig} = \alpha_i + \log\left(\sum_k \beta_{ik} \mu_{kg}\right) + \gamma_g + \epsilon_{ig}.
$$

其中 $\alpha_i$ 为 Spot 特异截距，$\gamma_g$ 捕获单细胞与空间平台之间的基因级测序偏倚效应，$\epsilon_{ig}$ 吸收剩余的对数尺度过离散。
* **手算核验算例**：设某 Spot 深度 **$N_i = 1,000$**，两种成分占比 **$\beta = (0.75,\; 0.25)$**，参考表达率 **$\mu = (0.020,\; 0.002)$**，平台乘子 **$e^\gamma = 1.2$**，简化置 $\alpha_i = \epsilon_{ig} = 0$：
  $$\mathbb{E}[Y_{ig}] = 1,000 \times (0.75 \times 0.020 + 0.25 \times 0.002) \times 1.2 = 1,000 \times 0.0155 \times 1.2 = \mathbf{18.6}$$
  （真实观测计数 $Y_{ig}$ 则是围绕该期望均值 `18.6` 抽取的离散整数泊松随机变量！）。
* **工程运行模式红线**：`run.RCTD(..., doublet_mode = "doublet")` 仅搜索每个点含 `1` 种或 `2` 种主型（常适用于高分辨 **`Slide-seq / 8 µm Visium HD`**），而常规多细胞混合的 `55 µm Visium` 常含 `3` 种以上细胞，必须使用 **`doublet_mode = "full"`**（注：Bioconductor 接口则对应 `createRctd()` 与 `runRctd(..., rctd_mode = "full")`）！

### 2.2 `cell2location`（Kleshchevnikov et al., 2022）：Gamma–Poisson（NB）+ 加性背景
`cell2location` 在地点 $s$、基因 $g$、批次 $b(s)$ 下直接对原始计数的负二项（Gamma–Poisson 混合）分布拟合**绝对细胞数尺度潜变量 $w_{sf}$**：

$$
\mu_{sg} = y_s \left(m_g \sum_f w_{sf} g_{fg} + a_{b(s)g}\right), \qquad \operatorname{Var}(Y_{sg}) = \mu_{sg} + \frac{\mu_{sg}^2}{\phi_{b(s)g}}.
$$

其中 $a_{bg}$ 吸收游离基因环境 RNA 背景噪声，先验通过隐式因子分组共享位置丰度。**关键防误用**：`N_cells_per_location` 必须结合配对 H&E 组织学核密度（并随选定的 `8/16/55 µm` bin 尺寸按面积实测缩放！），**`detection_alpha`** 正则强度（官方指南常用 `20` 较弱与 `200` 较强正则化对比）严控细胞检测敏感度跨点波动，下游推荐采用更保守稳健的 **`obsm["q05_cell_abundance_w_sf"]`（后验 5% 分位数）** 汇报存在信号！

![55μm混合Spot解卷积原理及RCTD泊松算例(18.6)与cell2location负二项背景模型对比图](assets/10-01-spot-deconvolution-rctd-and-cell2location.svg)

---

## 3. `Visium HD` 多尺度分箱陷阱与 `Tangram` 细胞空间映射

拿到 `Visium HD` 等高密度网格数据时，初学者常被 `2 µm` 分辨率诱惑而忽略统计功效与软件边界（详参 [单细胞空间映射 Tangram 与测序分辨率混淆](../关键词库/空间与多模态/单细胞空间映射Tangram与测序分辨率混淆.md)）：
* **`Visium HD` `2 / 8 / 16 µm` 三档分析尺度陷阱**：单个 **`2 × 2 µm`** 方格截获的转录本往往只有几十个 UMI、零值极高且细胞仅切中一小角（远小于常规细胞截面 `8–15 µm`），**绝对不可直接拿 `2 µm` 稀疏矩阵当完整单细胞跑常规 `Leiden` 或差异表达**；官方标准将 `4 × 4` 合为 **`8 µm`** 近细胞尺度分析（或结合核染色分割把属于同一个细胞的 `2 µm` 小方格聚合成细胞轮廓！），而需要更稳健通路与区域特征时常汇总至 `16 µm`。
* **`Tangram`（Biancalani et al., 2021）映射与 `density_prior` 无效坑**：
  对于单细胞表达阵 $S$（细胞 $\times$ 基因）与行 Softmax 概率映射阵 $M$（细胞 $\times$ Spot），空间重投射表达为 $\widehat{G} = M^\mathsf{T} S$。**`Tangram 0.4.0` 实战中两个高发翻车点**：① `map_cells_to_space()` 默认 **`lambda_d = 0`**——哪怕你特意传进了 `density_prior` 细胞密度先验，只要不显式调正权重 `lambda_d > 0`，密度惩罚项系数为 0 完全不生效！② 映射基因集必须切分保留一部分 **未参与拟合优化的测试基因（Held-out genes）** 检验重投射余弦相关性是否过拟合！

![Visium HD 2/8/16μm多尺度分箱稀疏性差异与Tangram行Softmax映射及lambda_d陷阱图](assets/10-01-tangram-mapping-and-binning-pitfalls.svg)

---

## 4. 实战工作流模板：`Space Ranger` 定量 + `spacexr/RCTD` (`full`) 与 `cell2location`

```bash
# --- 模块 A：10x Space Ranger 计数对齐 (严格区分 CytAssist探针法 vs HD 3' polyA 化学！) ---
# 1. Visium CytAssist / Visium HD WT Probe Panel：必须传 --cytaimage 与对应的 --probe-set
spaceranger count \
  --id=sample_visium_hd \
  --transcriptome=refdata-gex-GRCh38-2024-A \
  --probe-set=Visium_Human_Transcriptome_Probe_Set_v2.0_GRCh38-2024-A.csv \
  --cytaimage=cytaimage.tif --image=hd_he.btf \
  --slide=H1-XXXX --area=A1 --fastqs=fastqs/ --create-bam=false

# 2. 若使用 Visium HD 3' (polyA 捕获，须 Space Ranger >= 4.0)，则省略 --probe-set！
#    实际分析务必按输出矩阵分辨率 (binned_outputs/square_008um vs square_016um 或细胞分割输出) 存档口径！
```

```r
# --- 模块 B：R 语言 spacexr (RCTD full 模式) 对 55 μm Visium Spot 执行泊松计数解卷积 ---
library(spacexr)
# reference: 原始整数 UMI counts, 匹配 cell_types 命名因子, nUMI 向量
ref <- Reference(counts = sc_raw_counts, cell_types = sc_cell_types, nUMI = colSums(sc_raw_counts))
puck <- SpatialRNA(coords = sp_coords, counts = sp_raw_counts, nUMI = colSums(sp_raw_counts))

myRCTD <- create.RCTD(puck, ref, max_cores = 8)
# 常规 55 μm Visium 常混有 >2 种细胞，必须使用 "full"（Slide-seq / 8 μm HD 可按情况选 "doublet"）
myRCTD <- run.RCTD(myRCTD, doublet_mode = "full")
weights_norm <- normalize_weights(myRCTD@results$weights)  # 每 Spot 细胞组成占比行和 = 1
```

```python
# --- 模块 C：Python cell2location 分步参考回归与空间负二项定位 (取保守 q05 后验!) ---
import scanpy as sc
from cell2location.models import RegressionModel, Cell2location

# 1. 从匹配的 scRNA-seq 原始计数训练跨批次细胞类型特征表达谱
RegressionModel.setup_anndata(adata_sc, labels_key="cell_type", batch_key="batch")
mod_ref = RegressionModel(adata_sc)
mod_ref.train(max_epochs=250)
adata_sc = mod_ref.export_posterior(adata_sc, sample_kwargs={"num_samples": 1000, "batch_size": 2500})
inf_aver = mod_ref.export_genes_signatures(adata_sc)  # 或按官方导出 factor/means_per_cluster

# 2. 空间映射：依据配对 HE 图像每点估计细胞总数 N_cells_per_location，设检测正则化超参
Cell2location.setup_anndata(adata_sp, batch_key="sample")
mod_sp = Cell2location(adata_sp, cell_state_df=inf_aver,
                       N_cells_per_location=8, detection_alpha=20)
mod_sp.train(max_epochs=30000)
adata_sp = mod_sp.export_posterior(adata_sp)
# 使用保守的后验 5% 分位数代表高可信丰度，避免高估低表达稀少型细胞
conservative_abund = adata_sp.obsm["q05_cell_abundance_w_sf"]
```

---

## 5. 配套关键词与参考文献

### 本篇关联关键词卡片
* **空间平台与解卷积（本篇新增）**：[空间捕获平台 VisiumHD 与原位成像 Xenium_MERSCOPE](../关键词库/空间与多模态/空间捕获平台VisiumHD与原位成像Xenium_MERSCOPE.md) · [空间解卷积 RCTD 泊松与 cell2location 层级模型](../关键词库/空间与多模态/空间解卷积RCTD泊松与cell2location层级模型.md) · [单细胞空间映射 Tangram 与测序分辨率混淆](../关键词库/空间与多模态/单细胞空间映射Tangram与测序分辨率混淆.md)
* **前序衔接**：[单细胞转录组（scRNA-seq）：质控、标准化与图聚类边界](../04-转录组与多组学定量/03-单细胞转录组质控降维与聚类边界.md) · [单细胞注释、伪批量差异表达与轨迹 / 丰度检验](../04-转录组与多组学定量/04-单细胞注释伪批量差异与轨迹丰度.md)

### 参考文献
1. **Cable DM, Murray E, Zou LS, et al. (2022).** *Robust decomposition of cell type mixtures in spatial transcriptomics (RCTD).* Nature Biotechnology 40:517–526.
2. **Kleshchevnikov V, Shmatko A, Dann E, et al. (2022).** *Cell2location maps fine-grained cell types in spatial transcriptomics.* Nature Biotechnology 40:661–671.
3. **Biancalani T, Scalia G, Buffoni L, et al. (2021).** *Deep learning and alignment of spatially resolved single-cell transcriptomes with Tangram.* Nature Methods 18:1352–1362.
4. **Chen A, Liao S, Cheng M, et al. (2022).** *Spatiotemporal transcriptomic atlas of mouse organogenesis using DNA nanoball-patterned arrays (Stereo-seq).* Cell 185(10):1777–1792.e21.
5. **Stickels RR, Murray E, Kumar P, et al. (2021).** *Highly sensitive spatial transcriptomics at near-cellular resolution with Slide-seqV2.* Nature Biotechnology 39:313–319.
6. **Janesick A, Shelansky R, Gottscho AD, et al. (2023).** *High resolution mapping of the tumor microenvironment using integrated single-cell, spatial and in situ analysis (Xenium).* Nature Communications 14:8353.
7. **You Y, Fu Y, Li L, et al. (2024).** *Systematic comparison of sequencing-based spatial transcriptomic methods.* Nature Methods 21:1743–1754.
