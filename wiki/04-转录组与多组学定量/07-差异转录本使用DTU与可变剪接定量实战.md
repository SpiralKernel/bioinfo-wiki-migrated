---
title: "总表达量没变，转录本比例能变吗？"
topic: "04-转录组与多组学定量"
order: 7
depth: "原理与实战工作流（含完整手算推导）"
prerequisites: ["01. Bulk RNA-seq 定量、文库尺度标准化与样本探索", "02. 差异表达建模：设计矩阵、效应收缩与通路富集"]
updated: "2026-12-30"
aliases: ["差异转录本使用（DTU）与可变剪接定量实战"]
---

# 总表达量没变，转录本比例能变吗？

> 把同一个基因产生的几种 RNA 看作不同的转录本。甲组里每十份有八份是 A 型，乙组里却只有两份。即便两组总量相同，主要采用的转录本也已经换了。只看按基因加总的那一行，会错过这个变化。

先把一个基因的总量写下来，再看各转录本分别有多少，最后算各自占总量的比例。第三个问题就是差异转录本使用（DTU）。它和[局部剪接事件](../关键词库/调控与因果/可变剪接PSI计算与有效长度归一化.md)相关，但统计单位不同。

相关阅读　[可变剪接与等位基因特异性表达](../07-转录调控网络剪接与因果推断/02-可变剪接定量rMATS与等位特异表达ASE.md) · [单细胞中的异构体比例与切换](../17-全长异构体与表观转录组/03-单细胞全长异构体测序MAS_IsoSeq_Kinnex与转换检验.md)

## 1. 把总量、单个转录本和组成分别算一次

### 1.1 `DGE` vs `DTE` vs `DTU` 三概念手算对照

用一个只有 A 和 B 两种转录本的假想基因。为了只看算术关系，假设两组文库尺度一致，表中的数值已经可以比较。它们是教学用的汇总量，不代表独立重复，也不来自某项具体实验。

| 比较的量 | 对照组 | 处理组 | 从数字能读出什么 |
|---|---:|---:|---|
| 转录本 A | 800 | 200 | 变为原来的四分之一，$\log_2\mathrm{FC}=-2$ |
| 转录本 B | 200 | 800 | 变为原来的四倍，$\log_2\mathrm{FC}=+2$ |
| 基因总量（DGE） | 1,000 | 1,000 | 两者之和相同，$\log_2\mathrm{FC}=0$ |
| 各转录本的量（DTE） | A 为 800，B 为 200 | A 为 200，B 为 800 | A 减少，B 增加 |
| 转录本占比（DTU） | A 占 80%，B 占 20% | A 占 20%，B 占 80% | A 下降 60 个百分点，B 上升 60 个百分点 |

![基因总量都是 1000，转录本 A 的占比从 80% 降至 20%](assets/reading-04-transcript-proportions.svg)

*先比较整条色带的长度，再比较其中 A 的长度。总量不变，A 的占比仍可下降 60 个百分点。要判断这种变化能否重复，还需要各独立样本的计数。*

> [!TIP]
> **如果两个转录本都增加一倍呢？**
> A 从 800 增到 1,600，B 从 200 增到 400，基因总量和两个转录本的量都变了，但 A 仍占 80%。这时有总量变化，没有比例变化。两组各一个汇总数不足以计算可靠的组间 P 值。关于可重复的比例差异，可看 [DRIMSeq 的统计说明](https://bioconductor.org/packages/release/bioc/vignettes/DRIMSeq/inst/doc/DRIMSeq.pdf)。

---

## 2. 短读长 `DTU` 标准统计链路：`Salmon → scaledTPM → DEXSeq/DRIMSeq → stageR`

Love、Soneson 与 Patro（*F1000Research*, 2018）系统基准评测确立了短读长 `RNA-seq` 开展 `DTU` 分析的黄金范式，包含三个常被新手踩错的统计关键：

1. **为什么 `tximport` 在 `DTU` 中必须设 `countsFromAbundance = "scaledTPM"`（而非直接取原始估算计数）？**
   * 设想同一基因的两条异构体：长异构体 `4 kb`、短异构体 `1 kb`，在细胞内真实分子摩尔比例均为 `50% : 50%`。
   * 测序时 `4 kb` 长分子被打断后产生的短读段数天然是 `1 kb` 短分子的 **`4 倍`**！如果不做有效长度校正而直接拿原始读段计数算比例，模型会错以为二者占比是 `80% : 20%`；若不同样本间的平均片段长度分布略有差异，甚至会捏造出虚假的 `DTU` 偏移！
   * `countsFromAbundance = "scaledTPM"`（或 `"dtuScaledTPM"`）先按各异构体有效长度还原成**无长度偏倚的分子摩尔比例**，再按样本总测序深度放大回计数尺度，既保证模型看到真实比例，又保留了低深度测量的正确抽样方差。
2. **`DRIMSeq`（Dirichlet-Multinomial）vs `DEXSeq`（Negative Binomial 交互项）**
   * **`DRIMSeq`**：直接把同一基因内全部异构体的计数向量建模为**狄利克雷–多项分布（Dirichlet-Multinomial）**，天然尊重“同一基因内各异构体比例之和恒为 1”的成分约束，且提供极好用的 `dmFilter` 低表达/低占比预过滤接口。
   * **`DEXSeq`**：将各转录本视作“外显子槽位”，在负二项广义线性模型里检验交互项 **`~ sample + exon + condition:exon`**（其中 `sample` 吸收基因整体表达量与文库深度，`condition:exon` 专门捕捉各异构体相对其它异构体的比例偏离）。在多组模拟基准中，`DEXSeq` 在大样本与小样本下的灵敏度与 FDR 控制最为稳健。
3. **为什么要加 `stageR` 两阶段分层多重检验校正（Van den Berge 等, *Genome Biology* 2017）？**
   * 直接把 `100,000` 条转录本的 $p$ 值塞进一次 BH 校正，会导致“同一基因下两条互补异构体高度相关”而使基因层面的总体假发现率（OFDR）失控。
   * **`stageR`** 分两步严控：**第一阶段（Screening Stage）** 以“每个基因”为单位用综合 $p$ 值筛出确实发生 `DTU` 的显著基因（控制基因级 OFDR $\le 0.05$）；**第二阶段（Confirmation Stage）** 仅在通过第一关的基因内部检验具体哪几条转录本发生了比例变化，兼顾统计检验力与严格错误率边界。

---

## 3. 方法学全景选型：`DTU`（全转录本）vs `LeafCutter`（内含子聚簇）vs `rMATS`（经典事件）

| 技术路线与代表工具 | 建模基本单元 | 依赖参考转录本注释程度 | 最大不可替代优势 | 最致命盲区 |
|---|---|---|---|---|
| **全转录本 `DTU`**（`Salmon` + `DEXSeq / DRIMSeq` + `stageR`） | 参考 GTF 中的完整异构体（Isoform） | **强依赖**（未收录的新异构体无法定量） | 直接衔接到完整蛋白编码框（ORF）、NMD 命运与结构域变化（如 `IsoformSwitchAnalyzeR`） | 短读长 `150 bp` 面对高度重叠的 `10+` 条复杂异构体时存在 EM 分配不确定性（推断方差大） |
| **内含子剪接聚簇**（**`LeafCutter`**, Li 等, *Nat Genet* 2018） | 共享同一 `5'` 或 `3'` 剪接位点的**剪接内含子簇（Intron Cluster）** | **无需已知转录本注释**（仅靠 `STAR` 跨剪接 Junction 读段！） | 极擅长捕捉**新隐蔽剪接位点（Cryptic Splice Sites）**与临床稀有剪接突变（直接对接 `sQTL`！） | 无法直接检测不产生新剪接接头的 **内含子滞留（IR）** 或纯 3' UTR 长度变化 |
| **局部五类经典事件**（**`rMATS-turbo`**, Shen 等 2014） | 局部五类经典模式（`SE / A5SS / A3SS / MXE / RI`） | 中等（可结合新剪接读段） | 生物学语义极直观（直接输出外显子纳入率 $\Delta\Psi$，如“外显子 7 跳读 35%”） | 面对超过两个以上互相竞争的复杂多外显子联动剪接时拆分过细、难以还原全长因果 |

---

## 4. 实战工作流模板：`DRIMSeq + DEXSeq + stageR` 与 `LeafCutter` 剪接聚簇

```r
# --- 模块 A：短读长 DTU 黄金流水线（Salmon -> tximport dtuScaledTPM -> DRIMSeq 过滤 -> DEXSeq -> stageR） ---
library(tximport)
library(DRIMSeq)
library(DEXSeq)
library(stageR)

# 1. 读入 Salmon quant.sf（必须使用 countsFromAbundance = "dtuScaledTPM" 或 "scaledTPM" 消除异构体长度偏倚！）
txi <- tximport(quant_files, type = "salmon", txOut = TRUE,
                countsFromAbundance = "dtuScaledTPM", tx2gene = tx2gene_df)
cts <- txi$counts
cts <- cts[rowSums(cts) > 0, ]

# 2. 借助 DRIMSeq::dmFilter 剔除极低丰度与占比微弱的噪音转录本（提升检验力并稳定拟合）
counts_df <- data.frame(gene_id = tx2gene_map[rownames(cts)],
                        feature_id = rownames(cts), cts, check.names = FALSE)
d <- dmDSdata(counts = counts_df, samples = sample_meta) # sample_meta 含 sample_id, condition, batch
n_small <- min(table(sample_meta$condition))
d <- dmFilter(d,
              min_samps_feature_expr = n_small, min_feature_expr = 10,
              min_samps_feature_prop = n_small, min_feature_prop = 0.1,
              min_samps_gene_expr = nrow(sample_meta), min_gene_expr = 10)

# 3. 载入 DEXSeq 检验交互项 condition:exon（将每条转录本视为一个特征槽位）
sample_data_dex <- DRIMSeq::samples(d)
count_mat <- round(as.matrix(counts(d)[, -(1:2)]))
dxd <- DEXSeqDataSet(countData = count_mat,
                     sampleData = sample_data_dex,
                     design = ~ sample + exon + condition:exon,
                     featureID = counts(d)$feature_id,
                     groupID = counts(d)$gene_id)
dxd <- estimateSizeFactors(dxd)
dxd <- estimateDispersions(dxd, quiet = TRUE)
dxd <- testForDEU(dxd, reducedModel = ~ sample + exon)
dxr <- DEXSeqResults(dxd, independentFiltering = FALSE)

# 4. stageR 两阶段分层 FDR 控制（基因筛选 + 转录本确认，总体 OFDR <= 0.05）
qval_gene <- perGeneQValue(dxr)
p_screen  <- qval_gene
p_confirm <- matrix(dxr$pvalue, ncol = 1, dimnames = list(dxr$featureID, "transcript"))
tx2g_sub  <- data.frame(txID = dxr$featureID, geneID = dxr$groupID)

stageRObj <- stageRTx(pScreen = p_screen, pConfirmation = p_confirm,
                      pScreenAdjusted = TRUE, tx2gene = tx2g_sub)
stageRObj <- stageWiseAdjustment(stageRObj, method = "dtu", alpha = 0.05)
dtu_padj  <- getAdjustedPValues(stageRObj, order = FALSE, onlySignificantGenes = TRUE)
head(dtu_padj)
```

```bash
# --- 模块 B：无参考转录本依赖的 LeafCutter 内含子剪接聚簇流程（承接 STAR --outSAMstrandField intronMotif BAM） ---
# 1. 使用 regtools 从每个样本的排序 BAM 提取高精度剪接内含子坐标（-a 8 锚定长度, -m 50 -M 500000 内含子范围）
for bam in star_out/*.Aligned.sortedByCoord.out.bam; do
  base=$(basename "$bam" .Aligned.sortedByCoord.out.bam)
  regtools junctions extract -a 8 -m 50 -M 500000 -s RF "$bam" -o "junc/${base}.junc"
done
ls junc/*.junc > juncfiles.txt

# 2. 跨样本聚类共享端点的内含子簇（至少 50 条支持读段，最大内含子 500 kb）
python leafcutter_cluster_regtools.py -j juncfiles.txt -m 50 -o results/lc_clusters -l 500000

# 3. 运行 Dirichlet-Multinomial 差异内含子使用检验（groups_file.txt 两列：样本名<TAB>分组，支持附加协变量列）
Rscript leafcutter_ds.R \
  --num_threads 8 \
  --min_samples_per_intron 3 \
  --min_samples_per_group 3 \
  --exon_file gencode_exons.txt.gz \
  --output_prefix results/lc_diff \
  results/lc_clusters_perind_numers.counts.gz groups_file.txt
```

---

## 5. `DTU` 与可变剪接定量常见排障自查表

| 异常现象 | 底层原因剖析 | 排查与修正方案 |
|---|---|---|
| **同一基因下所有转录本全被判显著，但画出来总表达量涨了 5 倍、内部占比毫无变化** | 误把 `DTE`（单转录本绝对变化）当成 `DTU`，或把单样本 `DESeq2` 公式漏掉了 `sample` 主效应项 | 确认 `DEXSeq` 完整公式包含 `~ sample + exon + condition:exon` 且对比零模型为 `~ sample + exon`；始终绘制并核验组间 $\Delta\text{Usage}$（占比差） |
| **过滤后只剩寥寥几个基因，或者短读长在同源旁系基因上大量报假阳性 `DTU`** | `min_feature_prop` 门槛设过高砍掉了多亚型基因，或 `Salmon` 建索引时未加全基因组诱饵序列（Decoy）导致读段错配 | `Salmon` 索引务必使用 **Decoy-aware（gentrome）** 构建；对 >5 条异构体的基因将 `min_feature_prop` 调至 `0.05–0.1` |
| **`LeafCutter` 跑完发现几乎所有内含子簇都被标为 `Not tested` 或链向全错** | `regtools junctions extract -s` 链特异性参数（`XS`/`RF`/`FR`）与真实建库方向写反，导致正负链剪接位点全部失配 | 先用 `RSeQC infer_experiment.py` 核定链特异性（dUTP 反向链特异性设 `-s RF`，无链特异性设 `-s XS` 并确保 `STAR` 带 `--outSAMstrandField intronMotif`） |
| **短读长 `DTU` 与 `RT-PCR` 湿实验验证对不上（实际是未知新亚型切换）** | 目标基因存在参考 GTF 未收录的新剪接外显子或内含子滞留，`Salmon` 只能把读段硬塞进最接近的旧注释转录本 | 与无注释依赖的 **`LeafCutter`** 交叉印证；对核心关键基因直接补测 **长读长全长转录组（`PacBio Iso-Seq / ONT DRS`）** 实证全长外显子链（见[专题十七第 02 篇](../17-全长异构体与表观转录组/02-长读长转录本定性与剪接伪影SQANTI3_IsoQuant_FLAIR.md)） |

---

## 参考文献与前置衔接

1. Love MI, Soneson C, Patro R (2018). Swimming downstream: statistical analysis of differential transcript usage following Salmon quantification. *F1000Research*, 7:952.
2. Van den Berge K, Soneson C, Robinson MD, Clement L (2017). stageR: a general stage-wise method for controlling the gene-level false discovery rate in differential expression and differential transcript usage. *Genome Biology*, 18:151.
3. Li YI, Knowles DA, Humphrey J, et al. (2018). Annotation-free quantification of RNA splicing using LeafCutter. *Nature Genetics*, 50(1):151–158.
4. Anders S, Reyes A, Huber W (2012). Detecting differential usage of exons from RNA-seq data. *Genome Research*, 22(10):2008–2017.

* **前置与延伸关联**：[01. Bulk RNA-seq 定量、文库尺度标准化与样本探索](01-BulkRNA定量标准化与样本探索.md) ｜ [02. 差异表达建模：设计矩阵、效应收缩与通路富集](02-差异表达设计矩阵效应收缩与富集分析.md) ｜ [专题七第 02 篇：可变剪接定量 rMATS 与 ASE](../07-转录调控网络剪接与因果推断/02-可变剪接定量rMATS与等位特异表达ASE.md) ｜ [专题十七第 03 篇：单细胞全长异构体与转换检验](../17-全长异构体与表观转录组/03-单细胞全长异构体测序MAS_IsoSeq_Kinnex与转换检验.md)
