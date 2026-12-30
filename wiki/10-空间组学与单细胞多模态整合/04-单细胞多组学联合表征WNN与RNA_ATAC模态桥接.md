---
updated: "2026-12-30"
aliases: ["单细胞多组学联合表征：WNN 与 RNA/ATAC 模态桥接"]
---

# 单细胞多组学的邻域加权与跨模态对应

> 在同一批细胞中，RNA 和表面蛋白都可以帮助区分细胞类型。不过，对甲细胞最有用的信号未必也适合乙细胞。能否让两种数据在不同细胞中各有不同的权重？

RNA 和蛋白质是两种测量方式，也叫两个模态。[加权最近邻](../关键词库/空间与多模态/加权最近邻Seurat_WNN模态权重与拼接陷阱.md)比较同一细胞在不同模态下的邻居。如果两份数据来自不同细胞，还要区分模型推测的对应关系和实际配对。

相关阅读　[细胞注释、供体差异与拟时序](../04-转录组与多组学定量/04-单细胞注释伪批量差异与轨迹丰度.md) · [多组学结果不一致时，怎样解释和验证？](../04-转录组与多组学定量/06-跨组学整合潜变量模型与验证闭环.md) · [从序列模体富集到转录因子结合证据](../07-转录调控网络剪接与因果推断/03-顺式调控模体PWM富集与染色质足迹分析.md) · [如何读懂基因调控网络与 SCENIC 评分](../07-转录调控网络剪接与因果推断/05-基因调控网络推断GRN与单细胞SCENIC闭环.md)

## 一、为什么不能直接横向拼接模态矩阵？

假设某个 `CITE-seq` 数据集对同一批免疫细胞测得了 $2{,}000$ 个高变基因（RNA）和 $50$ 种表面蛋白抗体标签（ADT）。如果直接对标准化后的 RNA 与 ADT 矩阵做横向拼接，或者简单地把两套降维矩阵拼成 `[RNA_PC1..30, ADT_PC1..18]` 再建 kNN 图：

1. **方差与维度碾压**：欧氏距离平方 $D^2 = \sum_{j=1}^{p_{\text{RNA}}} \Delta x_j^2 + \sum_{k=1}^{p_{\text{ADT}}} \Delta y_k^2$ 随高维噪声累积线性膨胀。若某群细胞的 `CD4 / CD8` 表面蛋白差异极大而转录组差异微弱，高维 RNA 的随机噪声很容易淹没关键 ADT 蛋白分裂信号。
2. **细胞状态异质性信息量（模态效用不均）**：同一样本内，增殖期祖细胞的分裂态特征主要由细胞周期基因（RNA）决定，而记忆性 T 细胞亚群之间的界限却主要刻画在 `CD45RA / CD45RO` 剪切异构体表面蛋白（ADT）上。固定的全局拼接权重无法逐细胞适应“谁信息量更大”。

---

## 二、加权最近邻 Seurat WNN：基于互预测的逐细胞模态权重

[Hao 等提出的 WNN](https://pubmed.ncbi.nlm.nih.gov/34062119/)给每个细胞分别估计模态权重。以 RNA 为例，先问用 RNA 选出的邻居能多好地预测这个细胞的 RNA 表征，再问改用蛋白选出的邻居会怎样。若第一种明显更好，说明 RNA 在这里提供了另一种模态没有充分捕捉的信息。

所以某个细胞的 RNA 权重为 0.8，不能解释为它“有 80% 是 RNA”，也不能解读为这次测量的准确率达到 80%。[Seurat 的示例](https://satijalab.org/seurat/articles/weighted_nearest_neighbor_analysis)展示了不同细胞的权重差异。

### 1. 核心亲和度与 Softmax 模态权重公式

对单个细胞 $i$，分别在模态 $m$（如 RNA）与模态 $u$（如 ADT）各自降维空间中寻找最近邻集合：
- 模态内局部自预测距离：$D_i^{m \mid m}$ 为细胞 $i$ 在模态 $m$ 的表达与其在模态 $m$ 自身 kNN 邻居均值之间的 $L_2$ 距离；
- 跨模态局部预测距离：$D_i^{m \mid u}$ 为细胞 $i$ 在模态 $m$ 的表达与其在模态 $u$ 选出的 kNN 邻居在模态 $m$ 上均值的 $L_2$ 距离。

通过细胞特异性局部带宽 $\sigma_i^m$ 将距离转化为预测亲和度（Affinity）：

$$A_i^{m \mid m} = \exp\!\left(-\frac{\max(D_i^{m \mid m} - d_{\text{min},i}^m,\, 0)}{\sigma_i^m - d_{\text{min},i}^m}\right), \qquad A_i^{m \mid u} = \exp\!\left(-\frac{\max(D_i^{m \mid u} - d_{\text{min},i}^m,\, 0)}{\sigma_i^m - d_{\text{min},i}^m}\right)$$

随后计算模态相对信息比率 $s_i^m$ 并截断（防止分母趋零数值爆炸），经 Softmax 归一化即得到逐细胞模态权重 $w_i^m$：

$$s_i^m = \operatorname{clip}_{[0, 200]}\!\left(\frac{A_i^{m \mid m}}{A_i^{m \mid u} + 10^{-4}}\right), \qquad w_i^m = \frac{\exp(s_i^m)}{\exp(s_i^m) + \exp(s_i^u)}$$

> [!NOTE]
> **手算核对示例**：若某细胞 $i$ 的 RNA 亲和度为 $(A_i^{\text{RNA}\mid\text{RNA}}=0.8,\, A_i^{\text{RNA}\mid\text{ADT}}=0.4)$，而 ADT 亲和度为 $(A_i^{\text{ADT}\mid\text{ADT}}=0.6,\, A_i^{\text{ADT}\mid\text{RNA}}=0.6)$，则：
> - RNA 比率 $s_i^{\text{RNA}} = 0.8 / (0.4 + 10^{-4}) \approx 1.9995$；
> - ADT 比率 $s_i^{\text{ADT}} = 0.6 / (0.6 + 10^{-4}) \approx 0.9998$；
> - 经 Softmax：$w_i^{\text{RNA}} = \frac{e^{1.9995}}{e^{1.9995} + e^{0.9998}} \approx \mathbf{0.7310}$，对应 $w_i^{\text{ADT}} \approx \mathbf{0.2690}$。
> 这说明当 RNA 邻域预测 RNA 本身远胜于用 ADT 邻域跨模态预测 RNA，而 ADT 在两边邻域表现持平时，WNN 自动将近四分之三的权重交给信息量更锐利的 RNA 模态。

最终构造统一的加权相似度内核，并构建 `wsnn` 共享最近邻图用于聚类与 `RunUMAP(..., nn.name = "weighted.nn")`。

![Seurat WNN 跨模态近邻预测权重机制图解](assets/10-04-seurat-wnn-modality-weights-math.svg)

### 2. Seurat v5.3.0 工程细节与 RNA+ATAC 深度相关 LSI 维度剔除陷阱

```r
# CITE-seq (RNA + ADT)
obj <- FindMultiModalNeighbors(
  object = obj,
  reduction.list = list("pca", "apca"),
  dims.list = list(1:30, 1:18),
  modality.weight.name = "RNA.weight"
)
obj <- RunUMAP(obj, nn.name = "weighted.nn", reduction.name = "wnn.umap")
obj <- FindClusters(obj, graph.name = "wsnn", algorithm = 3)

# 10x Multiome (RNA + scATAC-seq): 先用 DepthCor() 检查各 LSI 维与测序深度相关性，
# 按 |r| > 0.5–0.7 动态剔除深度主轴（最常见为 LSI_1），切忌不看相关性而无脑硬写死跳过第 1 维
DepthCor(multi)
atac_dims <- 2:40  # 示例：仅当 DepthCor 确认 LSI_1 与测序深度高度相关（|r| > 0.5–0.7）时剔除第 1 维
multi <- FindMultiModalNeighbors(
  object = multi,
  reduction.list = list("pca", "lsi"),
  dims.list = list(1:50, atac_dims),
  modality.weight.name = "RNA.weight"
)
```

> [!WARNING]
> **Multiome 必踩陷阱**：在 scATAC-seq TF-IDF + SVD 降维（`RunSVD`）中，**常有某一主成分（最常见为 `LSI_1`）高度相关于每颗细胞的测序深度（总片段数）而非生物学染色质差异**。在传入 `FindMultiModalNeighbors` 前，务必先用 `DepthCor(obj)` 检查各 `LSI` 维与测序深度的相关系数，**按 $|r| > 0.5\text{–}0.7$ 动态剔除深度主轴**（而非不经检验直接纳入 `1:40`，也不要无脑硬写死跳过第 1 维），否则深度偏差会直接扭曲 ATAC 局部邻域及其 WNN 权重分配。

---

## 三、联合潜变量建模与无配对跨模态桥接：totalVI、MultiVI 与 GLUE

WNN 建立在各自已经完成线性降维的局部邻域之上，遇到**游离抗体背景噪声、样本间单模态缺失或完全没有同细胞配对的多组学图谱**时，就需要深层生成式概率框架（图 10-04-2）。

![totalVI 双成分抗体背景剥离与 MultiVI / GLUE 跨模态桥接对比图](assets/10-04-totalvi-multivi-and-glue-integration.svg)

### 1. `totalVI`：用双成分负二项混合模型分离 ADT 真实前体与环境游离背景

CITE-seq 中即使细胞表面不表达某种蛋白，未洗净的游离抗体也会在液滴中产生持续的背景 UMI 计数（尤其是极高浓度抗体池中的非特异吸附）。`totalVI`（Gayoso 等, *Nat Methods*, 2021）在统一的变分自编码器（VAE）潜变量 $z_n$ 下联合生成 RNA 与 ADT：
- **RNA 模块**：遵循典型负二项分布（NB），拟合基因表达与批次效应；
- **ADT 模块**：创新性地建立**双成分负二项混合模型（Two-component NB Mixture）**：
  - **背景成分（Background）**：建模抗体游离液滴噪声（均值 $\mu_{nt}^{\text{bg}}$ 受细胞大小、液滴总计数及批次主导）；
  - **前景成分（Foreground）**：反映细胞表面真实抗体结合量（均值乘以倍数增量 $\alpha_{nt} > 1$）。
由此模型可以直接输出每颗细胞、每种蛋白的前景概率 `get_protein_foreground_probability()`，在不设僵硬硬阈值的前提下剥离游离抗体污染。

```python
import scvi

scvi.model.TOTALVI.setup_anndata(
    adata,
    protein_expression_obsm_key="protein_counts",
    layer="counts",
    batch_key="batch",
)
vae = scvi.model.TOTALVI(adata)
vae.train()
adata.obsm["X_totalVI"] = vae.get_latent_representation()
protein_fg_prob = vae.get_protein_foreground_probability(return_mean=True)
```

### 2. `MultiVI`：兼容“同细胞双测 + 单模态独立样本”的混合对齐

临床队列常常既有少量昂贵的 `10x Multiome` 配对数据，又有大量廉价的单测 scRNA-seq 或单测 scATAC-seq。`MultiVI`（Ashuach 等, *Nat Methods*, 2023）为 RNA（负二项分布）和 ATAC 峰（伯努利可及性概率分布）各自配备独立的编码器与解码器：
- **单模态细胞**：仅通过对应模态编码器推算潜空间后验均值与方差；
- **配对双模态细胞**：将其 RNA 与 ATAC 潜分布做对称 KL 散度对齐惩罚（或分布乘积融合），从而强迫两套潜空间在统一坐标系中对齐。单模态细胞因此得以平滑“借用”配对细胞桥接起跨模态注释。

```python
scvi.model.MULTIVI.setup_mudata(
    mdata,
    rna_layer="counts",
    atac_layer="counts",
    batch_key="batch",
    modalities={"rna_layer": "rna", "atac_layer": "atac"},
)
model = scvi.model.MULTIVI(mdata)
model.train()
```

### 3. `GLUE`：当完全没有同细胞配对样本时，以生物学先验引导图跨越模态鸿沟

如果 RNA 和染色质可及性来自两批不同的细胞，就没有逐细胞的天然配对。GLUE（Cao 与 Gao，2022）利用特征之间已有的联系帮助两批数据进入共同的表示空间。图上靠近的点对应相似的细胞状态，不能直接当作对同一个细胞的两次测量。
- **核心机制**：在传统的“细胞潜空间”之外，`GLUE` 为所有特征（基因 + 染色质峰）额外构建特征嵌入图空间 $V$。利用基因组坐标重叠或 Hi-C 拓扑关联生成的调控引导图（Guidance Graph, $\mathcal{G}$）约束基因节点与峰节点在特征图自编码器中的位置；
- 最终数据解码矩阵由“细胞嵌入 $U$”与“图关联特征嵌入 $V$”的内积重构完成，天然打通跨模态特征空间的同时，还能通过余弦相似度提取**顺式调控关系（Peak-Gene Regulatory Inference）**。

```python
import scglue

guidance = scglue.genomics.rna_anchored_guidance_graph(rna, atac)
scglue.graph.check_graph(guidance, [rna, atac])
scglue.models.configure_dataset(rna, "NB", use_highly_variable=True, use_layer="counts", use_rep="X_pca")
scglue.models.configure_dataset(atac, "NB", use_highly_variable=True, use_rep="X_lsi")
glue = scglue.models.fit_SCGLUE({"rna": rna, "atac": atac}, guidance)
```

---

## 四、峰-基因关联（Peak2Gene / LinkPeaks）与启动子泄漏陷阱

获得联合表征后，连接远端增强子峰（Peak）与靶基因转录本（Gene）几乎是所有多组学论文的核心发现。无论使用 `ArchR` 的 `addPeak2GeneLinks(..., maxDist = 250000)`（默认探索窗 `250 kb`，Granja 等, *Nat Genet*, 2021）还是 `Signac` 的 `LinkPeaks(..., distance = 5e5)`（默认 `500 kb`，Stuart 等, *Nat Methods*, 2021），工程实现与统计解释上均有三大致命雷区（图 10-04-3）：

![Peak2Gene 关联机制、fragment 计数差异与启动子泄漏陷阱](assets/10-04-atac-peak2gene-and-promoter-leakage.svg)

### 1. `fragments.tsv.gz` 第 5 列 `readSupport` 与 Tn5 切口错位

在 `10x Cell Ranger ATAC / ARC` 产出的 `fragments.tsv.gz` 中，**每一行代表一条经过 PCR 去重后的唯一染色质切出片段**（列 1–4 为 `chrom, start, end, barcode`），第 5 列是该唯一片段支持的原始 PCR 重复读对数（`readSupport`）。
- 切勿用 `readSupport` 直接当作片段可及性加权定量，否则会直接引入 PCR 扩增偏倚；
- 区分“片段区间重叠（Fragment overlap）”与“Tn5 转座酶切口双端计数（Insertion sites）”，并严防**二次偏移**：从**原始未校正的 BAM/BED 比对片段**提取 Tn5 切口时，需按转座酶 9 bp 错位做 `+4 bp / -5 bp` 偏移；而 **10x Cell Ranger ATAC / ARC 输出的 `fragments.tsv.gz` 本身已经完成了 `+4 bp / -5 bp` 的 Tn5 偏移校正**，直接输入 `Signac / ArchR` 做峰定量或单碱基足迹分析（Footprinting）时**切勿二次偏移**。此外，紧密峰定量与足迹分析依赖片段双端的精确切口坐标，而粗略的片段全长重叠会把数百 bp 的长片段铺满相邻区域。

### 2. 单细胞 ATAC 极度稀疏下的假相关性（Metacell 聚合必要性与伪重复警告）

单颗细胞中一个二倍体位点最多只有 0、1 或 2 条染色质片段，直接逐细胞计算峰信号与基因表达的 Pearson 相关系数几乎完全被零膨胀主导。
- `ArchR` 与 `Cicero` 采用 **kNN Metacell（如 `k = 100` 邻域细胞聚合，限制相邻细胞群最大重叠比例 `maxOverlap = 0.8`）** 来平滑稀疏性后再做相关性拟合；
- **关键区分**：`LinkPeaks` 内部往往用固定 GC 含量和长度匹配的背景峰池计算置换 Z-score（注意：**固定 `Signac` 主版本！`Signac v2` 对 `LinkPeaks()` 的默认背景检验逻辑与早期版本存在差异**），但 Metacell 重叠样本之间不再相互独立，切勿把 $1{,}000$ 个高重叠 Metacell 的 $p$ 值当作自由度为 $1{,}000$ 的严格独立检验。

### 3. 启动子泄漏（Promoter Leakage）与共染色质开放伪影

这是目前多组学论文审稿人最敏锐指出的偏差之一：
1. **启动子信号泄漏**：当计算一个基因的 `GeneScore / GeneActivity`（或分析距离基因 TSS 上下游数 kb 内的 Peak）时，该 Peak 本身就物理覆盖在该基因或其邻近共表达基因的启动子区；或同一个开放染色质大域（Super-enhancer / TAD）同时包含共转录的基因簇。此时 Peak 与该基因表达高度相关，本质上只是**基因自身启动子开放伴随着转录活性，或是染色质局域共可及性**，并不能证明该远端峰存在特异性增强子物理成环调控；
2. **排查规范**：在报告远端增强子调控对时，务必**显式剔除位于目标基因及任何其他高相关性基因启动子区（如 TSS $\pm 2\text{ kb}$）内的峰**，同时结合外部 `HiChIP / Promoter Capture Hi-C` 物理互作或 `CRISPRi` 扰动实验进行正交验证，禁止仅凭相关系数下因果调控结论。

---

## 五、实战排查清单（Multi-omics Audit Checklist）

- [ ] **WNN / Multiome 降维**：已用 `DepthCor(obj)` 检查 `scATAC-seq` 各 `LSI` 维与测序深度的相关性，并按 $|r| > 0.5\text{–}0.7$ 动态剔除深度主轴（最常见为 `LSI_1`，避免不看相关性而无脑硬写死跳过第 1 维）；核对逐细胞 `RNA.weight / ATAC.weight` 分布是否符合已知生物学边界（例如红系/髓系/淋巴系标志性分离）。
- [ ] **CITE-seq ADT 背景剥离**：检查 `isotype` 阴性对照抗体表达基线及 `totalVI` 前景概率分布，确认高丰度标签（如 `CD45`）未因液滴环境游离抗体被整体判为阳性。
- [ ] **无配对跨模态融合 (`GLUE / MultiVI`)**：先验检查基因与峰的特征匹配率（`check_graph` 连通度），确认跨模态混淆矩阵（如用配对数据集隐藏一侧模态评估细胞类型迁移准确率）达标后再推论单模态。
- [ ] **Peak2Gene 防泄漏底线**：核查软件主版本（如 `Signac` 版本锁定），统计显著 Peak-Gene 对中位于目标或相邻基因启动子区（`TSS ± 2 kb`）的比例，并将距离、相关性阈值与 GC/可及性匹配背景置换一并公开。

---

## 延伸阅读（本专题关键词卡）

- [加权最近邻 Seurat WNN 模态权重与拼接陷阱](../关键词库/空间与多模态/加权最近邻Seurat_WNN模态权重与拼接陷阱.md)
- [联合潜变量 totalVI 蛋白背景与 MultiVI_GLUE](../关键词库/空间与多模态/联合潜变量totalVI蛋白背景与MultiVI_GLUE.md)
- [峰基因关联 Signac_ArchR 与启动子泄漏风险](../关键词库/空间与多模态/峰基因关联Signac_ArchR与启动子泄漏风险.md)
- 跨专题回顾：[基因调控网络推断 GRN 与单细胞 SCENIC 闭环](../07-转录调控网络剪接与因果推断/05-基因调控网络推断GRN与单细胞SCENIC闭环.md)
