---
title: "读懂 WGCNA 共表达模块与性状关联"
topic: "07-转录调控网络剪接与因果推断"
order: 1
depth: "软阈值幂律、TOM 拓扑与 Hub 筛选边界"
prerequisites: ["Bulk RNA-seq 定量、文库尺度标准化与样本探索", "生物学重复、伪重复与批次混杂控制"]
updated: "2026-12-30"
aliases: ["共表达网络 WGCNA 与模块性状关联"]
---

# 读懂 WGCNA 共表达模块与性状关联

> 两个基因总是一个升高、另一个降低，它们算不算关系密切？无符号网络只看相关有多强，有符号网络还区分方向。同一组数据放在两种网络里，两个基因的连接强度会很不一样。

把模块理解成一组表达变化有共同特征的基因。读到“模块与性状相关”时，可以先看[模块特征向量](../关键词库/调控与因果/共表达网络WGCNA与软阈值无尺度.md)如何概括这一组基因，再看这个关联能否在另一批样本中重复。

## 单个基因的变化和一组基因的共同变化

假设有 50 个基因都随体重升高而略微升高。逐个检验时，每个基因都有自己的效应估计和不确定性，多重校正后可能没有哪一个特别突出。另一种问法是，这 50 个基因是否在不同样本间一起变化？描述这一组变化的分数和体重有没有关系？

WGCNA 关注后一类问题。它把共表达结构概括成若干模块，再比较模块与性状。不同模块的分数仍可能相关，同时比较多个模块和性状时也要考虑多重检验。

---

## 1. 表达矩阵预处理与软阈值：为什么必须选 `signed` 与 `VST`？

相关系数由不同样本之间的共同变化估计。极端样本、批次和样本组成差异都可能影响它。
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
共同邻居 3 贡献了 $0.7\times0.6=0.42$，邻居 4 只贡献了 $0.05\times0.05=0.0025$。因此，即使节点 1、2 都连到这两个邻居，两个邻居对结果的影响也相差很大。

注意算出的 0.7409 比直接连接的权重 0.80 还要小。**共同邻居多，不保证 TOM 比直接连接的权重大**，因为分母也取决于整个邻域。模块划分还要综合所有节点对的相异度 $d^{\mathrm{TOM}}_{ij}=1-\mathrm{TOM}_{ij}$，再进行层次聚类、动态剪枝（`dynamicTreeCut`）和相近模块合并。合并阈值会影响最终模块数。

### 2.2 `ME`、`kME (MM)` 与 `GS` 双指标筛选真正关键 Hub 基因

* **模块特征基因 `Module Eigengene (ME)`**：对模块内标准化表达矩阵做主成分分析，**`ME` 即第一主成分（PC1，注意任何主成分符号本身均可翻转——`unsigned` 模块内正负基因可用异号载荷描述，而 `signed` 模块务必按模块多数成员表达方向对齐 `ME` 符号！）**，它把整模块几百个基因压缩成一条特征曲线，直接与连续/二分类临床性状做相关分析及 FDR 校正；
* **双维优先筛选（`MM / kME` vs `GS`）**：
  * **模块成员度（Module Membership, `MM` / $k_{\mathrm{ME}}$）**：基因 $i$ 表达向量与该模块 `ME` 的相关系数 $k_{\mathrm{ME}}(i) = \mathrm{cor}(x_i, \mathrm{ME})$（区别于直接在邻接矩阵上累加权重的模块内连接度 **`kWithin`**）；
  * **基因性状显著性（Gene Significance, `GS`）**：基因 $i$ 与目标外部性状的关联强度 $\lvert \mathrm{cor}(x_i, \text{Trait}) \rvert$；
  * 在 **`|MM|` 高（如 `> 0.8`）且 `|GS|` 高（如 `> 0.5`）** 的右上象限基因，可优先作为兼顾“模块高度连通”与“外部表型显著关联”的候选 Hub 基因（详参 [HUB 基因 kME 筛选与共表达假因果陷阱](../关键词库/调控与因果/HUB基因kME筛选与共表达假因果陷阱.md)）！

![TOM 共享邻居增强原理及 kME vs GS 枢纽基因筛选四象限图](assets/07-01-tom-clustering-and-hub-genes.svg)

---

## 3. 读一张模块与性状的相关热图

1. **这些基因是怎么选出来的？** 小样本的相关估计容易受个别观测影响。若先用某性状筛出差异基因，再把得到的模块与同一性状比较，就重复使用了分组信息。热图上很强的关联，部分可能来自先前的筛选。参见 [WGCNA 作者关于样本量和筛选的说明](https://edo98811.github.io/WGCNA_official_documentation/faq.html)。
2. **连线代表什么？** 共表达网络中的连线没有方向。两个基因可能都在同一种细胞里表达量高，样本中这种细胞的比例变动，就足以让二者看起来密切相关。联系[调控网络](05-基因调控网络推断GRN与单细胞SCENIC闭环.md)时要区分这种相关和直接调控。
3. **换一批样本，哪些结果还能重复？** `modulePreservation()` 评价模块结构在另一批数据中保留到什么程度。常用的经验解释是 $Z_{\text{summary}}<2$ 时缺少保留证据，2 到 10 之间为弱到中等，高于 10 时支持较强。这个统计量受模块大小影响，可结合 `medianRank` 阅读。结构保留和模块与性状的关联得到重复，需要分别报告。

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
