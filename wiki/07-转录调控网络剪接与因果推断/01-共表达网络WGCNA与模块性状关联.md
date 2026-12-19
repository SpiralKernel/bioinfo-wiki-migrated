---
title: "01. 共表达网络 WGCNA 与模块性状关联"
topic: "07-转录调控网络剪接与因果推断"
order: 1
depth: "软阈值幂律、TOM 拓扑与 Hub 筛选边界"
prerequisites: ["Bulk RNA-seq 定量、文库尺度标准化与样本探索", "生物学重复、伪重复与批次混杂控制"]
updated: "2026-12-17"
---

# 01. 共表达网络 `WGCNA` 与模块性状关联

> **本篇定位**：拿到几十例病例对照或跨发育时期转录组矩阵后，很多研究习惯跑完差异基因（DEG）就立刻套上 **`WGCNA`** 画一棵彩色模块树，然后把最高 `kME` 的 Hub 基因直接写成“核心转录调控因子”。然而 `WGCNA` 极其敏感——拿裸 `TPM` 或仅 `6` 个样本强行构网、选 `unsigned` 把正负拮抗基因硬揉进同一个模块、或者把相关当成直接因果调控，全都是审稿人一眼打回的重灾区！本篇拆透 `WGCNA` 从表达预处理、软阈值缩放、拓扑重叠矩阵（`TOM`）到模块保守性与假因果防线的全部数学底座。
> **读完你将能**：① 从公式对比 **`unsigned`（$|r_{ij}|^\beta$）与 `signed`（$\bigl((1+r_{ij})/2\bigr)^\beta$）**在 $r = \pm 0.9, \beta = 6$ 下的巨大差别（`-0.9` 被从 `0.5314` 压至 `1.56×10⁻⁸`），理解硬截断丢失连续信息的原因与无尺度拟合 $R^2$ 权衡；② 手算 4 节点玩具邻接矩阵的**拓扑重叠矩阵 `TOM`（`0.7409`）**，掌握 **`Module Eigengene (ME)`**、**`MM / kME`** 与 **`GS`** 象限优先策略；③ 严守 **`VST / rlog`** 输入规范、**`n ≥ 15–20` 样本下限**、`modulePreservation` ($Z_{\text{summary}}$) 验证，并彻底杜绝“把 `WGCNA` 共表达边当成 TF→靶基因直接结合”的误读。

---

## 引言：为什么做差异分析之外还要建“基因共表达网络”？

单基因逐个检验（`DESeq2`）虽然能抓出单个基因的大幅变化，但在面对上万个彼此协同波动的基因或连续临床性状（体重、血压、抗病评分）时存在两道先天短板：**① 成千上万次多重校正会直接掩埋掉大量“单基因幅度温和（如 `1.2 倍`）、但几十个同路基因同步微调”的信号**；**② 无法回答“哪些基因总是抱团同起同落、哪个共表达团整体最贴合表型”**。将高维基因压缩为少数互相近正交的**共表达模块（Modules）**再与性状关联，不仅大幅降低多重检验维度，也成为寻找表型枢纽模块的标准范式。

---

## 1. 表达矩阵预处理与软阈值：为什么必须选 `signed` 与 `VST`？

构建共表达网络之前，输入矩阵决定生死：
* **绝不直接喂原始计数、原始 `TPM` 或少于 `15` 个样本的矩阵！**
  * **方差稳定性与尺度**：未做方差稳定化的极高表达与极低表达基因在皮尔逊相关中存在严重异方差与少数高读段样本主导偏倚——对于 Bulk RNA-seq 必须先以 **`DESeq2::vst()`（或 `rlog` / `edgeR::cpm(log=TRUE)`）** 变换，剔除跨样本均接近零表达的低信息基因与离群样本（样本树 `hclust` 剪切），且若有已知批次必须在构网前评估并合理去除技术批次（切勿把研究分组效应一起抹掉！）；
  * **样本量红线**：只有 `6–8` 个样本时，随机噪声产生 $|r| > 0.8$ 虚假相关的概率极高，根本无法稳定拟合无尺度拓扑——常规 **`WGCNA` 强烈建议总样本数 $N \ge 15$（推荐 $N \ge 20$）**（Langfelder & Horvath, 2008）。

### 1.1 硬阈值 vs 软阈值，$\beta = 6$ 下 `signed` vs `unsigned` 手算比较

传统做法直接给相关性画“硬一刀”（如 $|r| > 0.8$ 连边 `1`，$0.79$ 变 `0`），破坏连续信息流。`WGCNA` 改用幂次软阈值 $\beta \ge 1$ 连续放大强相关、压低弱噪声，使网络度分布 $P(k)$ 逼近无尺度幂律分布（$\log_{10} P(k) \propto -\gamma \log_{10} k$，即少数高度连接的中心基因 + 大量外围基因）（详参 [共表达网络 WGCNA 与软阈值无尺度](../关键词库/调控与因果/共表达网络WGCNA与软阈值无尺度.md)）：

$$
\text{Unsigned: } a_{ij} = |r_{ij}|^{\beta}, \qquad \text{Signed: } a_{ij} = \left(\frac{1 + r_{ij}}{2}\right)^{\beta}.
$$

代入 $\beta = 6$ 看两种网络对正相关 $r = +0.9$ 与强负相关 $r = -0.9$ 的截然处理：
* **`r = +0.9`（同向协同激活）**：`unsigned` 为 `0.9^6 = 0.5314`，`signed` 为 `((1+0.9)/2)^6 = 0.95^6 = 0.7351`——两者皆保留强连接；
* **`r = -0.9`（反向完全拮抗）**：**`unsigned` 依然给出高达 `|-0.9|^6 = 0.5314`**，硬把互相抑制的两群基因揉进同一个共表达模块（后续第一主成分 `ME` 正负相抵，完全失去清晰生物学方向！）；而 **`signed` 给出 `0.05^6 = 1.56 × 10⁻⁸`（几乎完全归零切断！）**——完美保护了上调模块与下调抑制模块各自纯洁的表达语义！

* **选幂原则**：`pickSoftThreshold` 应与后续构网保持一致相关口径（设 `corFnc = WGCNA::bicor`），在满足无尺度拓扑拟合指标 **`SFT.R.sq ≥ 0.80–0.85` 且平均连接度 $\langle k \rangle$ 不至于跌近零** 的条件下人工选定最小 $\beta$（注意函数内自带的 `powerEstimate` 仅按 `SFT.R.sq > RsquaredCut` 判定而不会替你审视平均连接度与负斜率！若按经验建议，`signed` 网络常用 $\beta \in [10, 18]$，官方 FAQ 在 `N < 20` / `20 ≤ N < 30` 且拟合受强全局混杂拖累时也提供过 `18 / 16` 等备用经验值；本篇实战模板扫网格 `[1..10, 12..24]` 并示范选取 `power = 14`）。

![WGCNA 软阈值β与signed/unsigned邻接函数数学对比图](assets/07-01-wgcna-signed-vs-unsigned-beta.svg)

---

## 2. `TOM` 拓扑重叠矩阵、`Module Eigengene` 与枢纽基因筛选

拿到连续邻接矩阵 $\mathbf{A} = [a_{ij}]$ 后，`WGCNA` 并不直接用 $1 - a_{ij}$ 聚类，而是再计算 **拓扑重叠矩阵（Topological Overlap Matrix, `TOM`）**（详参 [拓扑重叠矩阵 TOM 与模块特征基因 ME](../关键词库/调控与因果/拓扑重叠矩阵TOM与模块特征基因ME.md)）：

$$
\mathrm{TOM}_{ij} = \frac{l_{ij} + a_{ij}}{\min(k_i, k_j) + 1 - a_{ij}}, \qquad l_{ij} = \sum_{u \ne i,j} a_{iu} a_{uj}, \qquad k_i = \sum_{u \ne i} a_{iu}.
$$

### 2.1 极简 4 节点手算：共享邻居如何把一对连接“托举”成稳固模块？

设某子网含 4 个基因（对角线 $a_{ii}=0$）：基因 `1, 2, 3` 抱团紧密连接（$a_{12}=0.8,\; a_{13}=0.7,\; a_{23}=0.6$），外围游离基因 `4` 与它们均仅微弱相连（$a_{14}=a_{24}=a_{34}=0.05$）：
* 各节点度：$k_1 = 0.8+0.7+0.05 = \mathbf{1.55}$，$k_2 = 0.8+0.6+0.05 = \mathbf{1.45}$，$k_3 = \mathbf{1.35}$，$k_4 = \mathbf{0.15}$；
* 考察节点 `1` 与 `2` 的共同邻居加权乘积之和：$l_{12} = a_{13}a_{32} + a_{14}a_{42} = 0.7 \times 0.6 + 0.05 \times 0.05 = 0.4225$；
* 代入公式：
  $$
  \mathrm{TOM}_{12} = \frac{0.4225 + 0.80}{\min(1.55, 1.45) + 1 - 0.80} = \frac{1.2225}{1.65} = \mathbf{0.7409}!
  $$
因为节点 `1` 和 `2` 共同拥抱强邻居 `3`（在分子中额外贡献了 **`0.4200`**，外围节点 `4` 仅贡献 `0.0025`，共享邻居合计贡献 **`0.4225`**），使整套子网邻接拓扑结构在抗单边测度扰动时具有更高重叠支撑（注：若退化到完全没有共享邻居的孤立 2 节点网络，`TOM` 则直接等于直连权重 `0.80`，实际模块归属由整张相异度矩阵 $d^{\mathrm{TOM}}_{ij} = 1 - \mathrm{TOM}_{ij}$ 层次聚类与 **`dynamicTreeCut` 动态剪枝**共同决定，并合并 `ME` 相关度 `> 0.75–0.80` 的极相似模块）。

### 2.2 `ME`、`kME (MM)` 与 `GS` 双指标筛选真正关键 Hub 基因

* **模块特征基因 `Module Eigengene (ME)`**：对模块内标准化表达矩阵做主成分分析，**`ME` 即第一主成分（PC1，注意任何主成分符号本身均可翻转——`unsigned` 模块内正负基因可用异号载荷描述，而 `signed` 模块务必按模块多数成员表达方向对齐 `ME` 符号！）**，它把整模块几百个基因压缩成一条特征曲线，直接与连续/二分类临床性状做相关分析及 FDR 校正；
* **双维优先筛选（`MM / kME` vs `GS`）**：
  * **模块成员度（Module Membership, `MM` / $k_{\mathrm{ME}}$）**：基因 $i$ 表达向量与该模块 `ME` 的相关系数 $k_{\mathrm{ME}}(i) = \mathrm{cor}(x_i, \mathrm{ME})$（区别于直接在邻接矩阵上累加权重的模块内连接度 **`kWithin`**）；
  * **基因性状显著性（Gene Significance, `GS`）**：基因 $i$ 与目标外部性状的关联强度 $\lvert \mathrm{cor}(x_i, \text{Trait}) \rvert$；
  * 在 **`|MM|` 高（如 `> 0.8`）且 `|GS|` 高（如 `> 0.5`）** 的右上象限基因，可优先作为兼顾“模块高度连通”与“外部表型显著关联”的候选 Hub 基因（详参 [HUB 基因 kME 筛选与共表达假因果陷阱](../关键词库/调控与因果/HUB基因kME筛选与共表达假因果陷阱.md)）！

![TOM 共享邻居增强原理及 kME vs GS 枢纽基因筛选四象限图](assets/07-01-tom-clustering-and-hub-genes.svg)

---

## 3. 共表达网络三大死亡红线：样本量、模块保守性与“无向相关 $\ne$ 因果调控”

1. **红线 1：拿小样本或只挑差异基因（DEGs）子集输入 `WGCNA`**
   * **绝对禁止先用 `DESeq2` 筛选出几百个 DEG 再单独丢进 `WGCNA`！** 人为剔除大部分背景基因会人为破坏全转录组相关结构，直接使无尺度幂律检验失去统计基础且触发循环选择偏差——正确做法是按方差或平均表达过滤掉低噪声死区基因后，保留 **`5,000–15,000` 个全基因组高变表达基因** 整体构网！
2. **红线 2：把 `WGCNA` 共表达高权重边当成“TF 直接调控靶基因”写进调控网络**
   * `WGCNA` 输出的是**完全无方向（Undirected）、不区分直接结合 vs 共同上游驱动（Confounding）的统计共变化**！两个毫无结合关系的基因只要共同响应同一个上游炎症信号或细胞比例变化，一样能在 `TOM` 里连出高权重边！若要提供方向与结合/功能支撑，必须结合第 03 篇顺式模体分析、第 05 篇 `SCENIC` 推断以及物理占据（`ChIP-seq / CUT&Tag`）与扰动实验（`CRISPRi` / 过表达）验证！
3. **红线 3：不经过跨队列检验直接宣称“发现疾病核心模块”**
   * 强烈建议在独立外部验证队列上跑 **`WGCNA::modulePreservation()`**（与构网统一 `corFnc = "bicor"`）：一般以组合统计量 **`$Z_{\text{summary}} < 2$`** 视为**缺乏保守证据**，**`2 ≤ $Z_{\text{summary}}$ ≤ 10`** 为中弱保守，**`$Z_{\text{summary}} > 10$`** 方代表连接拓扑与密度在外部独立数据集上稳定重现（因 $Z_{\text{summary}}$ 受模块大小影响，务必配合 `medianRank` 一同判断）！

![WGCNA 小样本假相关膨胀、预筛 DEG 陷阱与 Z_summary 模块保守性验证图](assets/07-01-wgcna-sample-size-and-correlation-trap.svg)

---

## 4. 实战工作流模板：`DESeq2 VST + 一步建 Signed WGCNA + modulePreservation`

```r
library(DESeq2)
library(WGCNA)
allowWGCNAThreads(nThreads = 8)

# 1. 严守输入规范：从原始计数做 VST 变换并过滤低表达噪声基因（绝不拿裸 TPM 或仅挑 DEG 构网！）
dds <- DESeqDataSetFromMatrix(countData = raw_counts, colData = meta, design = ~ condition)
dds <- dds[rowSums(counts(dds) >= 10) >= floor(ncol(raw_counts) * 0.5), ]
vsd_mat <- assay(vst(dds, blind = TRUE))

# 按中位绝对偏差 (MAD) 保留全基因组 top 10,000 高变基因，并转置为 [样本 x 基因]
keep_genes <- order(apply(vsd_mat, 1, mad), decreasing = TRUE)[1:min(10000, nrow(vsd_mat))]
datExpr <- t(vsd_mat[keep_genes, ])

# 检查离群样本与可用基因（goodSamplesGenes），必要时通过样本聚类树剪除极度离群样本
gsg <- goodSamplesGenes(datExpr, verbose = 3)
stopifnot(gsg$allOK)

# 2. 扫描 signed 软阈值 power（严格统一为 bicor + signed，并核对 sft$fitIndices 的 SFT.R.sq 与 mean.k. 人工选幂）
powers <- c(1:10, seq(12, 24, by = 2))
sft <- pickSoftThreshold(
  datExpr, powerVector = powers, networkType = "signed",
  corFnc = WGCNA::bicor, corOptions = list(use = "p", maxPOutliers = 0.05), verbose = 5
)
# 例：若选定 power = 14，随后用完全一致的 bicor 口径构建 signed TOM 模块（避免跨步骤相关估计口径漂移）
net <- blockwiseModules(
  datExpr,
  power = 14,
  networkType = "signed",
  TOMType = "signed",
  corType = "bicor",
  maxPOutliers = 0.05,
  minModuleSize = 30,
  mergeCutHeight = 0.25,
  numericLabels = TRUE,
  maxBlockSize = 12000,
  verbose = 3
)

# 4. 计算模块特征基因 ME（剔除未分入模块的 MEgrey）并严格按样本 ID 对齐性状，再计算相关与 BH-FDR
MEs_all <- orderMEs(moduleEigengenes(datExpr, labels2colors(net$colors))$eigengenes)
MEs <- MEs_all[, colnames(MEs_all) != "MEgrey", drop = FALSE]
common_ids <- intersect(rownames(MEs), rownames(trait_df))
MEs <- MEs[common_ids, , drop = FALSE]
trait_aligned <- trait_df[common_ids, , drop = FALSE]
# 完整样本矩阵直接以 bicor 计算相关，避免 pairwise 缺失样本数不一导致 corPvalueStudent 单一 n 失真
mod_trait_r <- bicor(MEs, trait_aligned, use = "all.obs", maxPOutliers = 0.05)
mod_trait_p <- corPvalueStudent(mod_trait_r, nrow(MEs))
mod_trait_fdr <- matrix(p.adjust(mod_trait_p, method = "BH"), nrow = nrow(mod_trait_p),
                        dimnames = dimnames(mod_trait_p))

gene_MM <- bicor(datExpr[common_ids, ], MEs, use = "all.obs", maxPOutliers = 0.05)
gene_GS <- bicor(datExpr[common_ids, ], trait_aligned[, "severity", drop = FALSE],
                 use = "all.obs", maxPOutliers = 0.05)

# 5. 在独立验证队列 datExpr_val 上以同一 bicor 口径验证 Z_summary 保守性（参考 Zsummary > 10 并兼看 medianRank）
# multiExpr <- list(Discovery = list(data = datExpr), Validation = list(data = datExpr_val))
# mp <- modulePreservation(multiExpr, list(Discovery = labels2colors(net$colors)),
#                          networkType = "signed", corFnc = "bicor",
#                          corOptions = "use = 'p', maxPOutliers = 0.05",
#                          nPermutations = 200, randomSeed = 42)
```

---

## 5. 配套关键词与参考文献

### 本篇关联关键词卡片
* **共表达与网络枢纽（本篇新增）**：[共表达网络 WGCNA 与软阈值无尺度](../关键词库/调控与因果/共表达网络WGCNA与软阈值无尺度.md) · [拓扑重叠矩阵 TOM 与模块特征基因 ME](../关键词库/调控与因果/拓扑重叠矩阵TOM与模块特征基因ME.md) · [HUB 基因 kME 筛选与共表达假因果陷阱](../关键词库/调控与因果/HUB基因kME筛选与共表达假因果陷阱.md)
* **前序衔接**：[负二项离散度与 VST 变换](../关键词库/转录组与多组学/负二项离散度与VST变换.md) · [生物学重复与统计功效及批次混杂](../关键词库/统计与实验设计/生物学重复与统计功效及批次混杂.md)

### 参考文献
1. **Zhang B, Horvath S (2005).** *A general framework for weighted gene co-expression network analysis.* Statistical Applications in Genetics and Molecular Biology 4(1):Article 17.
2. **Langfelder P, Horvath S (2008).** *WGCNA: an R package for weighted correlation network analysis.* BMC Bioinformatics 9:559. DOI: [10.1186/1471-2105-9-559](https://doi.org/10.1186/1471-2105-9-559)
3. **Langfelder P, Luo R, Oldham MC, Horvath S (2011).** *Is my network module preserved and reproducible?* PLOS Computational Biology 7(1):e1001057.
