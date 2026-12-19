---
title: "01. 扩增子 16S 与 ITS 降噪 ASV 原理和 DADA2 全流程"
topic: "09-宏基因组与微生物组全流程"
order: 1
depth: "OTU vs ASV、DADA2 单碱基误差模型、双端重叠与 16S 拷贝数/Decontam 污染"
prerequisites: ["从核酸样本到 FASTQ：建库、覆盖度与质控实战", "表观（ATAC/ChIP/甲基化）、蛋白、代谢与微生物组定量边界"]
updated: "2026-12-17"
---

# 01. 扩增子 `16S` 与 `ITS` 降噪 `ASV` 原理和 `DADA2` 全流程

> **本篇定位**：过去十年里，大量微生物组论文因为直接对扩增子序列按 **`97%` 相似度聚簇成 `OTU`（Operational Taxonomic Unit）**、或者在 **`DADA2` `filterAndTrim` 时没扣除引物长度就盲目设大 `truncLen`、拿处理 `16S` 的固定长度脚本硬切真菌 `ITS`**，导致不同批次数据无法合并、大量真实读对被无故剪废、或者把试剂盒残留的杂菌当成样本里的“重大发现生物标志物”！本篇筑牢扩增子测序单碱基降噪、精确合并与去污染工程全防线。
> **读完你将能**：① 讲清 `97% OTU` 与 **扩增子精确序列变体（`ASV`）** 的算法区别及 `DADA2` 如何按测序质量分数替换率与泊松丰度 $p$-value 检验把真实 `1-SNP` 变体同测序错配区分开；② 掌握 **`PE250` 切除 V3–V4 引物（理论保留上限 `233/229 bp`）** 后设 `truncLen=(230, 220)` 保 **`30 bp` 重叠**的精确边界与真菌变长 **`ITS`** 禁设固定截断铁律；③ 手算 **`16S rRNA` 基因拷贝数偏差（`1:1` 细胞混合因 `2 vs 10` 拷贝数偏斜为 `16.7% vs 83.3%`）** 并用 **`Decontam`** 阴性对照清洗低生物量试剂盒污染。

---

## 1. 为什么放弃 `97% OTU` 走向精确单碱基 `ASV`？

早年受限于短读长测序错误难以精确分辨，扩增子软件（`UPARSE / Mothur / UCLUST`）习惯把相似度 $\ge 97\%$ 的序列直接打包成一个模糊的 **`OTU`** 代表序列（详参 [扩增子 ASV 降噪 DADA2 与 OTU 对比](../关键词库/宏基因组/扩增子ASV降噪DADA2与OTU对比.md)）：
* **`97% OTU` 的三大死结**：① 把真实只差 `1–2 bp` 却具有截然不同生态/致病特征的同属近缘变体强制合并成同一个黑盒；② **样本集依赖性（De novo OTU）**——新添 `50` 个样本重新聚簇，`OTU_12` 的边界就变了，**跨研究完全不能直接拼合**；
* **`ASV`（Amplicon Sequence Variant，代表软件 `DADA2` / `Deblur`）如何做到单碱基精度？**
  * 真实的微生物模板经过反应体系 PCR 扩增与测序，在高丰度唯一母本周围出现的随机碱基替换错误（依赖于 Phred 质量分数 $Q$），其错配读数分布可近似由误差期望驱动的**泊松模型（Poisson）**刻画；
  * **`DADA2`（Callahan et al., 2016）** 先从当前测序运行（Run）自身数据用 **Loess 拟合学习各碱基转换随质量分数 $Q$ 变化的条件错配概率表**，由任意两个序列之间的各错配位点概率之积算出整条候选序列源自母本的错误生成概率，再乘以潜在母本总读数得出泊松预期出错读数 $\lambda$，最后计算零截断泊松尾概率 **$p$-value = $P(X \ge n \mid X \ge 1)$（`OMEGA_A` 阈值，默认 $10^{-40}$）**：若显著低于阈值则判定为**独立真 `ASV`**（注意：同一菌体内部也可能存在多套略有差异的 `16S` 拷贝，因此 `ASV` 与经典菌株并非严格一一等价！），否则平滑吸收回母本；当扩增靶区、引物切除边界与测序方向完全可比时，跨批次可直接按精确序列合并！
* **工程铁律**：由于不同测序上机批次（Flowcell / Lane）的光学错配曲线各异，**`learnErrors` 必须按测序批次（Per-run）独立建模降噪，最后再在同靶区/同修剪边界下合并（`mergeSequenceTables`）去嵌合体！**

![97% OTU 聚类盲区 vs ASV 单碱基分辨与 DADA2 质量错配误差模型降噪图](assets/09-01-otu-vs-asv-and-dada2-error-model.svg)

---

## 2. 双端截断重叠几何与 `16S` vs `ITS` 引物处理边界

运行 `DADA2` 新手最常碰到的报错是 **`mergePairs` 合并掉光（Loss > 80%）**，根本原因几乎全部出在没算清楚**切除引物后的生物扩增子长度 $L_{\text{amp}}$** 与**双端截断长度 `(F_len, R_len)`** 的算术不等式（详参 [双端重叠合并与 ITS 变长引物切除](../关键词库/宏基因组/双端重叠合并与ITS变长引物切除.md)）：

$$
\text{Overlap} = \text{truncLen}_F + \text{truncLen}_R - L_{\text{amp}} \ge \text{minOverlap} \;(\text{默认 } 12\text{ bp，建议预留 } \ge 20\text{–}40\text{ bp}).
$$

### 2.1 `16S V3–V4`（定长）双端重叠算例
设 `PE250`（每端原始 `250 bp`）测序经典 `16S V3–V4` 区（例如 Klindworth 配对 `341F` 17 nt + `785R/805R` 21 nt，常与 Earth Microbiome 口径 `806R` 区分使用，未去引物约 `464 bp`；扣除两端引物 `464 − 17 − 21 = 426 bp`，且先用 `cutadapt` 完整切除引物后 **R1/R2 理论长度上限分别为 `233 bp` 与 `229 bp`**！若实际建库存在 `420 bp` 代表性插入长度为例，且质控后多数保留 `229–233 bp` 读段）：
* **安全设置 `truncLen = c(230, 220)`（必须依据剪除引物后真实长度分布与质量下降曲线设定！注：`DADA2` 会直接丢弃长度严格小于 `truncLen` 的读段，因此绝不能设高于剪后可读上限的 `240`！）**：有效拼接跨度 `230 + 220 = 450 bp`，对 `420 bp` 生物区净重叠 **`450 - 420 = +30 bp`**（即使遇到长至 `435 bp` 的变体仍留出 `15 bp` 扎实重叠，远超默认 `minOverlap = 12`，实际通过率仍需核查质控统计表！）；
* **灾难设置 `truncLen = c(220, 190)`**：跨度仅 `220 + 190 = 410 bp < 420 bp`，针对上述 **`420 bp` 代表区段存在 `-10 bp` 物理断口**（仅有实际插片 `≤ 398 bp` 的极短变体才有机会过 12 bp 门槛）$\implies$ 在 `420 bp` 主峰附近 `mergePairs()` 将几乎全部无法拼接！

### 2.2 为什么真菌 `ITS`（以及 `ITS1/ITS2`）严禁设固定 `truncLen`？
不同真菌物种的 **`ITS` 长度天然差异极大（常跨 `200–600+ bp`！）**：如果照搬固定长度切法，不仅短片段 `200 bp` 读段达不到截断值会被整条丢光，超短分子还会发生“读穿（Read-through）”带入尾部反向互补引物与测序接头！
* **正确流水线**：**① 必先用 `cutadapt`（推荐采用 Linked Adapters `-g FWD...RC_REV` / `-G REV...RC_FWD` 或分两步检验切净正反向及尾部读穿反向互补引物！）$\to$ ② `filterAndTrim` 中禁设固定截长（设 `truncLen = c(0, 0)`，仅配 `truncQ = 2` + `minLen = 50`）$\to$ ③ 长于 `PE250/PE300` 合并极限的极长 ITS 片段，必要时评估稳健单端回退策略。**

![PE250 剪后 V3-V4 (230, 220) 保留 30 bp 重叠 vs (220, 190) -10 bp 断口失败及 ITS 变长流程图](assets/09-01-paired-end-truncation-merge-and-its.svg)

---

## 3. 隐藏两大陷阱：`16S` 基因拷贝数偏差与试剂盒污染（`Decontam`）

哪怕降噪出完美的 `ASV` 丰度表，仍有两个生物与实验误差决定生物学解释真伪（详参 [核糖体 16S 拷贝数偏差与试剂盒污染 Decontam](../关键词库/宏基因组/核糖体16S拷贝数偏差与试剂盒污染Decontam.md)）：

1. **`16S rRNA` 基因拷贝数偏差（GCN Bias）**：
   不同细菌基因组中携带的 `16S` 操纵子拷贝数跨度高达 **`1–15` 个拷贝**！
   * **手算冲击**：在等 PCR 扩增效率的理想假设下，若样本中细菌 `A`（`2` 拷贝）与细菌 `B`（`10` 拷贝）真实细胞个数比为 **`1 : 1`**，共产生 `2 + 10 = 12` 份 `16S` 模板——测序相对丰度会偏斜为 **`2/12 = 16.7%` vs `10/12 = 83.3%`**（相差 `5` 倍！）。此外同一株菌内也可能存在多套微差异 `16S` 拷贝吐出多条 `ASV`，而参考拷贝数校正在未培养分支中误差较大——**因此不可将 `16S` 相对百分比当作精确细胞个体比！**
2. **低生物量污染清除（`Decontam`, Davis et al., 2018）**：
   在粪便等高生物量样本里微量试剂残 DNA 可忽略不计；但在 **肺泡灌洗液、皮肤拭子、血浆、组织活检或低浓度水体** 中，提取试剂盒与水中的背景残留菌（**`Kitome`**）可能占满文库！必须配对 **空白提取/PCR 阴性对照（Negative controls）** 与抽提定量记录，运行 **`decontam`** 双指标筛查（以下 `5/6`、`24/c` 等比例仅作教学模型示意）：
   * **流行度检验（Prevalence）**：污染物在阴性对照中的检出率显著高于真生物样本（在极低生物量接近背景噪声下，**应优先审查流行度证据，并在不同批次分开评估**！）；
   * **频率检验（Frequency）**：模型假设污染 DNA 与样本总浓度成反比（越稀占比越高；注意在极低生物量或总 DNA 大半源自人类宿主而非细菌时，该反比假设可能失真！）。

![16S 拷贝数 2 vs 10 造成 16.7% vs 83.3% 教学偏斜及 Decontam 阴性对照清洗原理示意图](assets/09-01-16s-copy-number-bias-and-decontam.svg)

---

## 4. 实战工作流模板：`Cutadapt` 切引物 + `DADA2` 降噪 + `SILVA` 注释 + `Decontam`

```bash
# --- 模块 A：DADA2 前硬规则——用 cutadapt 严格切除正反扩增引物 ---
# 示例为 Klindworth V3-V4 引物 (341F: 17 nt, 785R/805R: 21 nt；如实际用 EMP 806R 请替换为实际建库引物序列！)
mkdir -p trimmed_fastq
for r1 in raw_fastq/*_R1.fastq.gz; do
  base=$(basename "$r1" _R1.fastq.gz)
  r2="raw_fastq/${base}_R2.fastq.gz"
  cutadapt -g ^CCTACGGGNGGCWGCAG -G ^GACTACHVGGGTATCTAATCC \
    --discard-untrimmed -j 8 \
    -o "trimmed_fastq/${base}_R1.cut.fastq.gz" \
    -p "trimmed_fastq/${base}_R2.cut.fastq.gz" \
    "$r1" "$r2"
done
# 若为真菌 ITS 存在读穿，须改用 Linked Adapters (-a FWD...RC_REV -A REV...RC_FWD) 或二次剪切并检验残留；随后 filterAndTrim 设 truncLen = c(0, 0)！
```

```r
# --- 模块 B：R 语言 DADA2 单测序批次降噪 + 去嵌合体 + SILVA 注释 + Decontam 去污染 ---
library(dada2)
library(decontam)

fnFs <- sort(list.files("trimmed_fastq", pattern = "_R1.cut.fastq.gz", full.names = TRUE))
fnRs <- sort(list.files("trimmed_fastq", pattern = "_R2.cut.fastq.gz", full.names = TRUE))
sample.names <- sub("_R1\\.cut\\.fastq\\.gz$", "", basename(fnFs))
stopifnot(identical(sample.names, sub("_R2\\.cut\\.fastq\\.gz$", "", basename(fnRs))))

filtFs <- file.path("filtered", paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path("filtered", paste0(sample.names, "_R_filt.fastq.gz"))
names(filtFs) <- sample.names; names(filtRs) <- sample.names

# 1. 截断并质量过滤（切引物后上限 233/229 bp -> 设 truncLen=c(230, 220) 保约 30 bp 重叠；ITS 请改为 truncLen=c(0, 0) + minLen=50）
out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs,
                     truncLen = c(230, 220), maxN = 0, maxEE = c(2, 2),
                     truncQ = 2, rm.phix = TRUE, compress = TRUE, multithread = 8)

# 关键防御：仅保留 reads.out > 0 且输出文件存在的样本传入下游，防止空白对照全过滤空后 learnErrors 报错！
keep <- out[, "reads.out"] > 0 & file.exists(filtFs) & file.exists(filtRs)
filtFs_pass <- filtFs[keep]; filtRs_pass <- filtRs[keep]

# 2. 按测序批次学习误差 -> ASV 推断 -> 双端合并 -> 去嵌合体 -> SILVA 物种分类注释
errF <- learnErrors(filtFs_pass, multithread = 8)
errR <- learnErrors(filtRs_pass, multithread = 8)
dadaFs <- dada(filtFs_pass, err = errF, multithread = 8)
dadaRs <- dada(filtRs_pass, err = errR, multithread = 8)
mergers <- mergePairs(dadaFs, filtFs_pass, dadaRs, filtRs_pass, minOverlap = 12, verbose = TRUE)

seqtab <- makeSequenceTable(mergers)
seqtab.nochim <- removeBimeraDenovo(seqtab, method = "consensus", multithread = 8, verbose = TRUE)
taxa <- assignTaxonomy(seqtab.nochim, "silva_nr99_v138.2_toGenus_trainset.fa.gz", multithread = 8)

# 3. 按矩阵行名严格对齐样本元数据 (含总 DNA 浓度 DNA_conc 与是否阴性空白 is_neg 列) 并执行 Decontam
meta <- read.csv("sample_metadata.csv", row.names = 1)
meta_aligned <- meta[rownames(seqtab.nochim), , drop = FALSE]
stopifnot(!anyNA(meta_aligned$DNA_conc), !anyNA(meta_aligned$is_neg))
contamdf <- isContaminant(seqtab.nochim, conc = meta_aligned$DNA_conc,
                          neg = meta_aligned$is_neg, method = "combined")
seqtab.clean <- seqtab.nochim[, !contamdf$contaminant, drop = FALSE]
```

---

## 5. 配套关键词与参考文献

### 本篇关联关键词卡片
* **扩增子降噪与去污染（本篇新增）**：[扩增子 ASV 降噪 DADA2 与 OTU 对比](../关键词库/宏基因组/扩增子ASV降噪DADA2与OTU对比.md) · [双端重叠合并与 ITS 变长引物切除](../关键词库/宏基因组/双端重叠合并与ITS变长引物切除.md) · [核糖体 16S 拷贝数偏差与试剂盒污染 Decontam](../关键词库/宏基因组/核糖体16S拷贝数偏差与试剂盒污染Decontam.md)
* **前序衔接**：[从核酸样本到 FASTQ：建库、覆盖度与质控实战](../01-测序技术与基因组变异/03-从核酸样本到FASTQ.md) · [微生物组组成封闭与 CLR 距离](../关键词库/转录组与多组学/微生物组组成封闭与CLR距离.md)

### 参考文献
1. **Callahan BJ, McMurdie PJ, Rosen MJ, et al. (2016).** *DADA2: High-resolution sample inference from Illumina amplicon data.* Nature Methods 13(7):581–583.
2. **Callahan BJ, McMurdie PJ, Holmes SP (2017).** *Exact sequence variants should replace operational taxonomic units in marker-gene data analysis.* ISME Journal 11(12):2639–2643.
3. **Bolyen E, Rideout JR, Dillon MR, et al. (2019).** *Reproducible, interactive, scalable and extensible microbiome data science using QIIME 2.* Nature Biotechnology 37:852–857.
4. **Kembel SW, Wu M, Eisen JA, Green JL (2012).** *Incorporating 16S gene copy number information improves estimates of microbial diversity and abundance.* PLoS Computational Biology 8(10):e1002743.
5. **Davis NM, Proctor DM, Holmes SP, Relman DA, Callahan BJ (2018).** *Simple statistical identification and removal of contaminant sequences in marker-gene and metagenomics data (decontam).* Microbiome 6:226.
