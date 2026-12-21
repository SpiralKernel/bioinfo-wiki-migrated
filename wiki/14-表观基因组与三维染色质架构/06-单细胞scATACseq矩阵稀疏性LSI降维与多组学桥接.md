---
title: "单细胞scATACseq矩阵稀疏性LSI降维与多组学桥接"
topic: "14-表观基因组与三维染色质架构"
updated: "2026-12-19"
---

# `06｜单细胞 scATAC-seq` 稀疏 `LSI` 降维、去双胞与多组学桥接

> **本篇定位**：进入单细胞表观维度（`10x scATAC` / `Multiome`），每颗细胞物理上最多只有 `2` 份二倍体 DNA 拷贝，不像单细胞转录组那样同一基因有上千份 mRNA。结果产生了一个**超过 `95%–99%` 元素全为零、几十万列特征维度的极端二值稀疏矩阵**！照搬 `scRNA-seq` 的 `LogNormalize + HVG + PCA` 当场崩盘——必须切入专为表观稀疏度设计的 **`TF-IDF + LSI`**、**`ArchR / SnapATAC2`** 及单细胞表观专有防污染算法 **`AMULET`**。

---

## 一、`scATAC-seq` 极度二值稀疏性挑战与 `TF-IDF + LSI` 降维陷阱

在 `scRNA-seq` 里一个基因一行有 `0..500` UMI；而在 `scATAC-seq` 里，特征是全基因组打出的 `200,000–500,000` 个开放峰（Peaks），单颗细胞通常只捕到 **`3,000–15,000`** 个碎片——每个峰落在一个细胞里基本只有 `0`（关）或 `1`（开，偶见 `2`）（图 14-06-1）：

![scATAC极度稀疏特征矩阵经TF-IDF重权重与LSI降维及剔除与深度强相关LSI_1](assets/14-06-scatac-sparsity-tfidf-lsi.svg)

1. **为什么直接借用文本检索的 `TF-IDF` + 潜语义索引（`LSI`）？**
   * **`TF`（Term Frequency，词频归一化）**：校正不同单细胞总测序碎片数差异（按单细胞总碎片归一化）；
   * **`IDF`（Inverse Document Frequency，逆文档频率）**：**惩罚“所有细胞都一致开放的普遍看家启动子”**，大幅拔高“只在少数特定神经元或免疫细胞才特异打开的远端细胞类型特异性增强子”权重！
   * 随后直接对高维稀疏矩阵运行 **奇异值分解（SVD）得到 `LSI` 低维成分**（避开构建稠密中心化协方差阵带来的内存爆仓）。
2. **头号分析翻车现场：忘了核查并踢掉与“测序深度高度相关”的 **`LSI_1`！**
   * 在极大比例的 `scATAC-seq` 数据集里，第一主轴 **`LSI_1` 往往与单细胞总碎片数（`nFrags / depth`）的相关系数高达 `r > 0.85–0.98`**！也就是说 `LSI_1` 代表的是纯粹的技术测序深浅而非任何生物学差异。
   * **绝对红线**：运行 `UMAP` 与图聚类前，**必须绘制 `LSI_k` vs `log10(nFrags)` 相关图，凡相关 $|r| > 0.5–0.7$ 的维度（绝大多数情况下就是第 1 维 `LSI_1`）必须从聚类特征列表强制剔除！**

---

## 二、主流单细胞表观分析双引擎：`ArchR` vs `SnapATAC2`

因为原始 `Peak × Cell` 矩阵往往在合并全部细胞前根本打不出稀有的稀有细胞群特异峰，现代单细胞分析架构已全面超越早期粗糙管线（图 14-06-2）：

![ArchR外存Arrow与Iterative LSI对比SnapATAC2谱嵌入与百万细胞缩放优势](assets/14-06-archr-vs-snapatac2.svg)

| 核心设计维度 | **`ArchR`**（R 生态主流旗舰） | **`SnapATAC2`**（Python/Rust 新生代极速引擎） |
|---|---|---|
| **特征空间构筑策略** | 跳过早期盲目先用混群 call peak，先对全基因组按 **`500 bp` 固定窗口分箱**粗聚，再分群内建峰合并去重叠！ | 直接按 **`500 bp` 基因组区间矩阵** 运算，支持在任意规模下保留精细细胞稀有峰差异 |
| **降维底层数学算法** | **Iterative LSI**：多轮迭代反复锁定跨簇最高变分 bin 重算 TF-IDF 避免稀有群被淹没 | **余弦 / Jaccard 相似度 + 基于图的拉普拉斯谱嵌入（Spectral Embedding）**——数学证明对测序深度波动比传统 TF-IDF 更鲁棒且可无需调复杂启发参数缩放到上百万细胞！ |
| **内存与计算效率** | 把片段压入磁盘列存 `.arrow` 文件，减少 R 语言全内存爆炸风险 | Rust 底层无全局稠密化实现极快速度及原生兼容 **`AnnData (.h5ad)` / `scverse`** |

---

## 三、单细胞表观专有质控：`AMULET` 捕获双胞体与 `Gene Activity Score`

单细胞转录组常拿细胞间基因共同高表达来猜 Doublet（`DoubletFinder / Scrublet`）；但染色质是**静态可数二倍体 DNA 拷贝**——这反而给了 `scATAC-seq` 一个极妙的专属物理学排雷利器（图 14-06-3）：

![AMULET依据二倍体同位点出现超2个重叠碎片抓出Doublet及Gene Activity Score桥接](assets/14-06-amulet-doublets-and-gene-score.svg)

1. **`AMULET`（Automated Removal of Multiplets）：物理铁律捕获真双胞体**
   * **原理极简且威力惊人**：正常二倍体单个体细胞在基因组的任意一个特定单碱基位置，物理上最多只有母源与父源 **`2` 条同源染色质**！即便两条等位基因都在那个峰里被 `Tn5` 同时切了一刀（除去相同 PCR 扩增重复），在同一个 `UMI / Barcode` 细胞条形码下、同一条位点重叠的不同起止片段最多也**不可能超出 `2` 个**！
   * 如果某颗细胞条形码下频频测出同坐标叠着 `3` 个或 `4` 个来源截然不同的独立片段（`overlap > 2`），唯一解释就是**同一个油滴里误包进去了两颗甚至多颗细胞（哪怕这两颗刚好属于同一种细胞类型，`Scrublet` 根本抓不出来的“同型双胞体 Homotypic Doublet”照样被 `AMULET` 当场擒获！）**。*(注：若在研究已知的极高频多倍体肝细胞或肿瘤严重非整倍体区需慎重排除扩增区再运行！)*
2. **用 `Gene Activity Score` 与 `chromVAR` 连接转录组与调控因子**：
   * 当手头没有 `10x Multiome` 配对 RNA 而只有纯 `scATAC` 时，利用基因主体及启动子上游（按距 TSS 指数衰减加权求和开放片段）算出伪表达矩阵 **`Gene Activity Score`**，借此在 UMAP 上投射经典 Marker 基因（如 `CD3D / MS4A1 / EPCAM`）完成初始细胞注释（随后再用 Seurat / GLUE 与独立 scRNA 图谱锚定对齐，见[专题十第 04 篇](../10-空间组学与单细胞多模态整合/04-单细胞多组学联合表征WNN与RNA_ATAC模态桥接.md)），并跑 **`chromVAR` 偏差 Z-score** 挖掘细胞类型特异激活的转录因子基序（如 `GATA1 / SPI1 / SOX2`）！

---

## 四、`scATAC-seq`（`SnapATAC2 + AMULET`）稀疏降维与基因活性实战工作流模板

```bash
# 1. AMULET 物理双胞体检测（基于二倍体同位点重叠片段 > 2 铁律，连同型双胞体也能精准擒获）
# 参数依次为：<fragments.tsv.gz> <singlecell.csv> <常染色体列表> <重复/高拷贝屏蔽BED> <输出目录> <AMULET脚本目录>
bash /opt/AMULET/AMULET.sh \
  fragments.tsv.gz singlecell.csv \
  /opt/AMULET/human_autosomes.txt \
  /opt/AMULET/RestrictionRepeatLists/restrictionlist_repeats_segdups_rmsk_hg38.bed \
  amulet_out/ /opt/AMULET
# 产出 amulet_out/MultipletBarcodes_01.txt（q <= 0.01 双胞体条形码清单）
```

```python
import numpy as np
import snapatac2 as snap
from scipy.stats import pearsonr

# 2. 导入 10x fragments（10x 已含 +4/-5 偏移，勿重复偏移）并执行细胞质控 + 剔除 AMULET 双胞体
data = snap.pp.import_fragments(
    "fragments.tsv.gz", chrom_sizes=snap.genome.hg38,
    file="scatac_sample.h5ad", sorted_by_barcode=False
)
snap.metrics.tsse(data, snap.genome.hg38)
snap.pp.filter_cells(data, min_counts=3000, min_tsse=7, max_counts=100000)

with open("amulet_out/MultipletBarcodes_01.txt") as fh:
    amulet_doublets = {line.strip() for line in fh if line.strip()}
keep_mask = ~data.obs_names.isin(amulet_doublets)
data.subset(obs_indices=np.where(keep_mask)[0])

# 3. 构建 500 bp 全基因组固定分箱矩阵 -> 高变特征选择 -> 拉普拉斯谱嵌入降维
snap.pp.add_tile_matrix(data, bin_size=500)
snap.pp.select_features(data, n_features=250000)
snap.tl.spectral(data, n_comps=30)

# 4. 强制核查各降维轴与测序深度 log10(n_fragment) 的相关性，剔除 |r| > 0.5 的技术深度维！
emb = data.obsm["X_spectral"]
log_depth = np.log10(data.obs["n_fragment"].to_numpy() + 1.0)
keep_dims = []
for k in range(emb.shape[1]):
    r, _ = pearsonr(emb[:, k], log_depth)
    if abs(r) <= 0.5:
        keep_dims.append(k)
    else:
        print(f"剔除深度高度相关维度 comp_{k}: r = {r:.3f}")

data.obsm["X_spectral_clean"] = emb[:, keep_dims]
snap.pp.knn(data, use_rep="X_spectral_clean")
snap.tl.leiden(data, resolution=0.8)
snap.tl.umap(data, use_rep="X_spectral_clean")

# 5. 计算 Gene Activity Score 矩阵，桥接 Marker 注释与独立 scRNA-seq 跨模态整合
gene_mat = snap.pp.make_gene_matrix(data, gene_anno=snap.genome.hg38)
gene_mat.write("scatac_gene_activity.h5ad")
```

---

## 五、`scATAC-seq` 降维、双胞清洗与跨模态桥接常见排障自查表

| 异常表现 | 底层原因剖析 | 排查与纠正举措 |
|---|---|---|
| **`UMAP` 呈一条细长渐变带，分群几乎完全由总碎片深度主导** | 未核查并剔除与 `log10(nFrags)` 强相关的技术维度（常见于 `LSI_1` 达到 `|r| > 0.85`） | 在构图聚类前强制计算每一维与测序深度的 Pearson $r$，一律剔除 `|r| > 0.5–0.7` 的深度主轴后再跑 `KNN / UMAP` |
| **稀有细胞亚群（`< 1%`）在聚类中完全失踪或被吞并进大群** | 沿用旧式流程先混群 bulk call peak 再建矩阵，稀有群特异峰被背景淹没未能进入特征集 | 改用 `SnapATAC2 / ArchR` 先基于 `500 bp` 全基因组固定分箱完成粗聚，再在各分群内部合并调用群特异峰（MACS3） |
| **在肿瘤非整倍体或高倍体肝细胞样本中，`AMULET` 误杀大批正常单细胞** | 多倍体或局部拷贝数扩增区物理上天然存在 `> 2` 条染色体拷贝，触发 `AMULET` 超二片段报警 | 运行 `AMULET` 前在 `repeatfilter.bed` 中一并屏蔽已知体细胞扩增区，并与 `Scrublet` 模拟双胞分数双轨交叉校验 |
| **仅凭 `Gene Activity Score` 给细胞定型后，与同组织 `scRNA-seq` 比例严重冲突** | 染色质预先开放（Priming）并不等同于 mRNA 同步转录，且远端增强子未计入简单基因体窗口 | 将 `Gene Activity` 仅作初始粗注释与跨模态桥接锚点，进一步结合 `chromVAR` TF 基序活性及 `GLUE / Seurat` 联合整合确认 |

---

## 关联关键词卡

* [scATACseq极度稀疏TF_IDF与LSI降维陷阱](../关键词库/表观与三维染色质/scATACseq极度稀疏TF_IDF与LSI降维陷阱.md)
* [单细胞表观引擎ArchR与SnapATAC2谱嵌入](../关键词库/表观与三维染色质/单细胞表观引擎ArchR与SnapATAC2谱嵌入.md)
* [scATAC双胞体AMULET同位超二片段与基因活性](../关键词库/表观与三维染色质/scATAC双胞体AMULET同位超二片段与基因活性.md)
