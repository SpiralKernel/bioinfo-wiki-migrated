---
title: "单细胞全长异构体：MAS-ISO-seq / Kinnex 与异构体切换"
topic: "17-全长异构体与表观转录组"
updated: "2026-12-19"
---

# `03｜单细胞全长异构体`：`MAS-ISO-seq / Kinnex` 与异构体切换

> **本篇定位**：普通 `10x Chromium` `3'` 或 `5'` 端短读测序把每个单细胞的 mRNA 仅砍下靠近尾巴的那 `90 bp` 拿去定量——**哪怕同一基因在 T 细胞与 B 细胞之间偷偷切换了截然不同的蛋白质功能域异构体，在短读长单细胞 `UMAP` 上显示的总基因表达量却完全一模一样！** 本篇解析 `PacBio MAS-ISO-seq / Kinnex` 如何把长读长通量暴力翻涨十几倍攻克单细胞成本壁垒，以及在单细胞精度下找回 `Barcode/UMI` 与诊断 **异构体切换（Isoform Switching）** 的全部算法关节。

---

## 一、`MAS-ISO-seq / PacBio Kinnex`（Al’Khafaji 2023）：把短小 cDNA 串联起来“拼车测序”

过去做单细胞全长最大障碍是“太贵太浪费”：单细胞 cDNA 平均全长仅 ~`1.0–1.5 kb`，然而一台 `PacBio Sequel II / Revio` 测序芯片里的长读聚合酶每次完全能够稳稳连续吐出 `15–20 kb` 超长高准读段！只测区区 `1.2 kb` 就好比拿十节高铁货车厢每次只运一根小香肠（图 17-03-1）：

![MAS-ISO-seq / Kinnex编程cDNA串联把8-16个短转录本拼成长阵列使HiFi通量暴增12-32倍](assets/17-03-mas-isoseq-kinnex-concatenation.svg)

1. **编程有序串联原理（`MAS-ISO-seq` / Al’Khafaji 等, *Nature Biotechnology* 2023; 商业化为 **`PacBio Kinnex`**）**：
   * 利用携带特定互补粘性末端序列的接头引物通过 **USER 酶消化与定向多路连接（Programmed cDNA Concatenation）**，精准把 **`8` 至 `16` 个**单细胞全长 cDNA 分子头尾依次串联组装成一条长达 **`12–20 kb` 的 `MAS` 超级阵列（Concatenated Array）**，恰好完美填满 `HiFi CCS` 的最优环形工作长度黄金区间！
2. **生信拆分与 **`12×–32×`** 通量红利**：
   * 上机跑出超长 `HiFi` 阵列后，下游算法（如 `skera` 去串联拆分）依据预设好的每一处粘性接头标签坐标，在毫秒间无损把每条阵列精准解连成原本独立的 `8–16` 条全长分子读段，完整保留每条序列携带的 `10x` 细胞条码（`CB`）与唯一分子标识符（`UMI`）。
   * 这一“拼车架构”使单次运行产出有效单细胞全长转录本读段通量直接跃升 **`12–32` 倍**，正式把高覆盖深度的单细胞异构体图谱拖进百万级常规研究预算范围！

---

## 二、高误差长读下的 `Barcode` 与 `UMI` 容错找回与细胞去混杂（`wf-single-cell / FLAMES / Isosceles`）

哪怕拿到了串联或 `ONT` 单细胞长读长，在提取 **`16 bp 细胞条码 (Cell Barcode)`** 与 **`10–12 bp 唯一分子标签 (UMI)`** 时也会撞上独有的坑——`10x` 试剂盒里的条码原本是为每错不到千分之一的 `Illumina` 设计的，如果直接套死零容错精确匹配，错误率稍高的长读段会把一半甚至八成数据丢进废纸篓！（图 17-03-2）：

![单细胞长读长编辑距离Edit Distance容错纠偏找回Cell Barcode与UMI及与短读白名单交集配对](assets/17-03-sc-longread-barcode-umi-rescue.svg)

1. **必须引入短读长“同伴白名单（Guided Whitelist）”或内部白名单纠偏**：
   * 实战中绝大多数单细胞项目会拿同一份 `10x cDNA` 划分出一小部分跑便宜的常规短读长 `Illumina` 建细胞数轮廓；利用短读产出的高可信真实细胞 `Barcode Whitelist`，长读流（如 **`ONT wf-single-cell`、`FLAMES`、`Sicelore`、`IsoQuant` 单细胞模式**）计算编辑距离（`Levenshtein / Hamming Edit Distance ≤ 1–2`），以 **短读白名单作为靶心强力精确“召回”并修正带微弱 Indel 滑移的条码**！
2. **`UMI` 去重边界**：长读下的 `UMI` 同理需运行方向聚簇与定向编辑距离合并（`directional UMI deduplication`, 容忍 1–2 mismatches/indels）避免同一个扩增分子因长读随机错 1 个碱基被双算成两个 UMI 虚高定量。

---

## 三、重磅生物学发现：“总基因表达不变”，内部却上演了生死反转的 `Isoform Switching`！

为什么花几倍预算费劲测单细胞/组织全长异构体？最迷人的答案在于捕捉 **常规基因水平差异表达分析完全看不见的“异构体切换（Isoform Switching）”**（图 17-03-3）：

![基因总表达量为零差异假象下正反功能异构体此消彼长的Isoform Switching机制与Swish/satuRn检验](assets/17-03-isoform-switching-masks-gene-fc.svg)

1. **完全相互抵消的“静默切换”经典剧本**：
   * 假设调控凋亡的核心基因 `BCL2L1 (Bcl-x)` 在休眠正常细胞里表达 `100` 份促进存活的 **`Bcl-xL` 长蛋白型**，而促进细胞凋亡的短剪接 **`Bcl-xS`** 几乎为 `0`（总基因计数 = `100`）；
   * 受到药物或分化刺激后，细胞把 `80` 份切去了 **`Bcl-xS`**（现存 `20 Bcl-xL + 80 Bcl-xS`），**汇总到基因级总表达依然稳稳等于 `100`（`log2FC = 0.0`, `DESeq2 padj = 0.98` 完全忽略！）**——然而细胞命运其实已经彻底从“永生耐药”翻转成“加速凋亡”！
2. **专用异构体使用率检验（`DTU`, Differential Transcript Usage）与防假阳流**：
   * 验证同一基因内部亚型比例是否发生真实置换，**切忌直接套普通 `DESeq2` 基因定量检验（因受总基因波动污染混淆）**；应调用专业 `DTU` 与功能领域映射生态（如 **`IsoformSwitchAnalyzeR`、`satuRn`、`DEXSeq` 或单细胞伪混池 `Swish / DTUrtle`**）。
   * 下游同步将切换出的优势亚型编码框对接 `Pfam` 蛋白结构域、`SignalP` 信号肽与 `NMD` 无义介导降解敏感预测，真正实现“剪切变化 $\to$ 蛋白功能域丢失/增补”的因果机械闭环！

---

## 四、实战工作流模板：长读长定量与 `DRIMSeq + DEXSeq + stageR` 两阶段 DTU 检验

### 1. 长读长异构体定量（`IsoQuant` 基因组比对路线 & `oarfish` 转录组比对路线）

```bash
# 若为 PacBio Kinnex / MAS-ISO-seq 单细胞串联阵列，上游先用 skera 解连再提取并校正 CB/UMI：
# skera split hifi_reads.bam mas16_primers.fasta segmented.bam -j 16
# lima --isoseq -> isoseq tag -> isoseq refine --require-polya -> isoseq correct --barcodes 10x_whitelist.txt -> isoseq groupdedup

# 路线 A：IsoQuant 直接从基因组比对 BAM 定量（产出 transcript_counts.tsv；单细胞可按细胞类型汇聚为 pseudobulk BAM）
isoquant.py \
  --reference GRCh38.primary_assembly.genome.fa \
  --genedb gencode.v44.annotation.gtf \
  --complete_genedb \
  --bam ctrl_1.bam ctrl_2.bam ctrl_3.bam trt_1.bam trt_2.bam trt_3.bam \
  --labels ctrl_1 ctrl_2 ctrl_3 trt_1 trt_2 trt_3 \
  --data_type pacbio_ccs \
  --threads 16 \
  -o isoquant_dtu

# 路线 B：oarfish 极速 EM 定量（需先将长读长比对到转录组 FASTA，保留多比对 -N 100 与 --eqx）
# PacBio HiFi 用 -ax map-hifi；ONT 用 -ax map-ont
for s in ctrl_1 ctrl_2 ctrl_3 trt_1 trt_2 trt_3; do
  minimap2 -ax map-hifi -N 100 --eqx -t 16 gencode.v44.transcripts.fa ${s}.fastq.gz \
    | samtools view -@ 4 -bh -o ${s}.tx.bam
  oarfish --alignments ${s}.tx.bam --output oarfish_out/${s} \
    --threads 16 --model-coverage
done
```

### 2. R 实战：`DRIMSeq` 预过滤 + `DEXSeq` 检验 + `stageR` 两阶段 FDR 控制（OFDR）

```r
library(DRIMSeq)
library(DEXSeq)
library(stageR)

# 1) 读入样本信息与异构体计数矩阵（列：gene_id, feature_id 及各样本计数；
#    若是单细胞数据，建议按“生物学重复 × 细胞类型”汇总为伪混池 Pseudobulk 矩阵）
samps <- data.frame(
  sample_id = c("ctrl_1", "ctrl_2", "ctrl_3", "trt_1", "trt_2", "trt_3"),
  condition = factor(c("ctrl", "ctrl", "ctrl", "trt", "trt", "trt"), levels = c("ctrl", "trt"))
)
counts_df <- read.delim("isoform_counts_with_gene_id.tsv", check.names = FALSE)

# 2) 用 DRIMSeq::dmFilter 剔除低表达噪声与单异构体基因（单异构体基因不可能发生切换）
d <- dmDSdata(counts = counts_df, samples = samps)
n_total <- nrow(samps)
n_small <- min(table(samps$condition))
d <- dmFilter(
  d,
  min_samps_feature_expr = n_small, min_feature_expr = 10,
  min_samps_feature_prop = n_small, min_feature_prop = 0.1,
  min_samps_gene_expr    = n_total, min_gene_expr    = 10
)

# 3) 构建 DEXSeq 对象并以交互项 condition:exon 检验组间异构体使用比例变化（DTU）
count_mat <- round(as.matrix(counts(d)[, -c(1, 2)]))
dxd <- DEXSeqDataSet(
  countData = count_mat,
  sampleData = samps,
  design = ~ sample + exon + condition:exon,
  featureID = counts(d)$feature_id,
  groupID   = counts(d)$gene_id
)
dxd <- estimateSizeFactors(dxd)
dxd <- estimateDispersions(dxd, quiet = TRUE)
dxd <- testForDEU(dxd, reducedModel = ~ sample + exon)
dxr <- DEXSeqResults(dxd, independentFiltering = FALSE)

# 4) stageR 两阶段统计控制：先基因级筛选 (Screening)，再转录本级确认 (Confirmation)
pScreen <- perGeneQValue(dxr)
pScreen[is.na(pScreen)] <- 1

tx_pvals <- dxr$pvalue
tx_pvals[is.na(tx_pvals)] <- 1
pConfirmation <- matrix(tx_pvals, ncol = 1)
rownames(pConfirmation) <- dxr$featureID
tx2gene <- as.data.frame(dxr[, c("featureID", "groupID")])

stageRObj <- stageRTx(
  pScreen = pScreen,
  pConfirmation = pConfirmation,
  pScreenAdjusted = TRUE,
  tx2gene = tx2gene
)
stageRObj <- stageWiseAdjustment(stageRObj, method = "dtu", alpha = 0.05)
dtu_padj  <- getAdjustedPValues(stageRObj, order = FALSE, onlySignificantGenes = TRUE)
head(dtu_padj)
```

---

## 五、常见排障自查表

| 异常现象 | 根因定位 | 排查与修正动作 |
|---|---|---|
| `skera split` 拆分效率低、平均每条 HiFi 阵列远少于 `8–16` 条片段 | 串联引物文件与试剂盒规格（8-mer vs 16-mer Kinnex）不匹配，或湿实验连接效率不足 | 核对 `mas_adapters.fasta` 版本并查看 `skera` 报告中的阵列长度分布直方图 |
| 长读长 `Cell Barcode` 召回率偏低（`< 40%`） | `10x` 细胞白名单链向未取反向互补，或未与同源短读长真实细胞白名单配对 | 校验读段里 `CB` 相对 `poly(A)` 尾的位置与方向，将白名单替换为同批次短读 `Cell Ranger` 过滤后条码列表 |
| `DEXSeq` 计算耗时过长甚至内存溢出 | 未经 `dmFilter` 过滤掉海量低计数转录本与仅含单一异构体的基因 | 严格先执行 `DRIMSeq::dmFilter`（要求异构体占比 `≥ 0.1` 且基因至少保留 `2` 个异构体），可缩减 `> 70%` 冗余计算 |
| `stageRTx` 报错 ID 不匹配或输出大面积 `NA` | `dxr$pvalue` 含未收敛产生的 `NA`，或传入的转录本名误用了 `DEXSeq` 拼接后的 `gene:tx` 行名 | 将 `NA` p 值置为 `1`；始终用 `dxr$featureID`（而非 `rownames(dxr)`）构建 `pConfirmation` 与 `tx2gene` 映射 |

---

## 关联关键词卡

* [串联单细胞长读长MAS_IsoSeq与Kinnex扩增](../关键词库/全长异构体与表观转录/串联单细胞长读长MAS_IsoSeq与Kinnex扩增.md)
* [单细胞长读长Barcode与UMI编辑距离找回](../关键词库/全长异构体与表观转录/单细胞长读长Barcode与UMI编辑距离找回.md)
* [异构体切换IsoformSwitching掩盖基因均值](../关键词库/全长异构体与表观转录/异构体切换IsoformSwitching掩盖基因均值.md)