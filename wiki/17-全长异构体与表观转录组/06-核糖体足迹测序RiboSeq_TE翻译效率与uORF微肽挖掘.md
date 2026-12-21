---
title: "核糖体足迹测序 Ribo-seq、翻译效率与 uORF 挖掘"
topic: "17-全长异构体与表观转录组"
updated: "2026-12-19"
---

# `06｜核糖体足迹测序 Ribo-seq`、翻译效率与 `uORF` 挖掘

> **本篇定位**：mRNA 表达量大增绝不等于蛋白质真被翻译生产出来了——大量基因受困于核滞留或翻译停滞！**核糖体图谱分析（`Ribo-seq`, Ingolia 等 *Science* 2009）** 通过消化掉所有裸露区域、只测正在工作中的核糖体紧紧护住的那截 `~28–30 nt` 足迹（`RPFs`），直接拍下全基因组活体翻译现场。但初学者常把“普通小 RNA 降解垃圾当核糖体足迹”，更普遍犯“裸拿 `Ribo / RNA` 硬算翻译效率比值”的统计学灾难。

---

## 一、鉴定真·核糖体足迹（`RPFs`）的黄金试金石：`28–30 nt` 与 `3-nt` 三联周期性

在细胞裂解并用核酸酶（如 `RNase I`）消化暴露 mRNA 后，一个真核 `80S` 核糖体像头盔一样物理覆盖护住约 **`28–30 nt`** 长度的片段（少数特定停滞状态呈现 `~21 nt` 短构象）（图 17-06-1）：

![核糖体足迹Ribo-seq核心质控：28-30 nt长度主峰、5端到P-site约12 nt偏移校正与Frame 0强烈3-nt三联周期性](assets/17-06-riboseq-28nt-3nt-periodicity-psite.svg)

1. **为什么光有长度落在 `28–30 nt` 还远远不够？检验 `3-nt` 周期性（Triplet Periodicity）！**
   * 正在主动延伸合成多肽的核糖体并不是随机无规律滑动的，而是严格顺着密码子 **每步精确向前推进整整 `3` 个核苷酸（一个三联密码子步长）**！
   * 相反，死掉脱落的无规律小 RNA 降解片段、与非核糖体结合蛋白（RNP）粘在一起的非特异性复合物，即使片段大小碰巧也是 `29 nt`，贴回编码区（`CDS`）时却会**等概率均匀糊在密码子第 1、第 2、第 3 个碱基位（`Frame 0 ≈ 33%, Frame 1 ≈ 33%, Frame 2 ≈ 33%`）**！
   * **合格门禁**：高质量 `Ribo-seq` 文库映射回规范蛋白 `CDS` 后，经过精确定位校准的片段必须显现极强的 **单阅读框富集（`Frame 0 占比常 > 60%–80%+`）与从 `AUG` 起始密码子瞬间拉起、至终止密码子骤然跌零** 的尖锐节律阶梯！
2. **`P-site` 偏移精确校准（`P-site Offset Calibration` via `riboWaltz / RiboCode`）**：
   * 整条 `29 nt` 片段的 `5'` 端距离核糖体正中央正在配对解码的 **肽酰位密码子（`P-site`）** 约偏左 **`12–13 nt`**（具体因片段长短和不同批次 `RNase` 消化深浅会浮动 `11–14 nt`！）。
   * 上游分析必须按“不同长度读段组别（`27, 28, 29, 30 nt`）各自统计起始密码子 `AUG` 偏移距离”分别校正出每组各自精确 `P-site Offset`，再行汇总编码框周期性。

---

## 二、严禁“裸除 `RPF / RNA` 算倍数”：`TE` 差异表达交互建模与翻译缓冲陷阱

测完配对的 **`Ribo-seq`（核糖体占据 `RPF`）** 与同源样本 **`RNA-seq`（背景转录本丰度 `mRNA`）**，全行都在追逐的核心指标叫 **翻译效率（`TE`, Translation Efficiency = 单位 mRNA 上平均载有的正在翻译核糖体密度）**（图 17-06-2）：

![翻译效率TE统计学分析交互模型：~ Assay + Condition + Assay:Condition精准区分真实翻译重编vs转录缓冲vs假TE比值](assets/17-06-translation-efficiency-interaction-glm.svg)

1. **为什么直接计算 $\text{Ratio}_i = (\text{RPF}_i + 1) / (\text{RNA}_i + 1)$ 再做 `t` 检验是灾难性的错误？**
   * **方差不齐与低丰度分母爆发**：当分母 `RNA` 本身计数只有区区 `5–10` 条时，随机采样的 2 条读段偏差就能令直接比值飙飞十倍，制造满榜高噪伪阳性；
   * **回归均值偏误与“转录缓冲（Translational Buffering）”混淆**：很多时候转录 `RNA` 突然涨了 `3` 倍，细胞为了维持蛋白总量稳定故意让核糖体装船比例保持平稳（即 `RPF` 只微涨 `1.2` 倍——这属于抗波动缓冲，还是真翻译效率下调，需要明确隔离出交互效应与残差部分方差！）。
2. **标准统计学解法——联合交互广义线性模型（`DESeq2 / edgeR GLM Interaction` 或 `anota2seq / Xtail`）**：
   * 在 **`DESeq2`** 中构造联合双因素交互设计公式：`design = ~ Condition + Assay + Condition:Assay`（`Assay` 两档为 `RNA` 与 `Ribo`）。
   * 检验交互项 **`Condition:Assay`** 的本质即为严格的对数比率差检验：$\Delta\log_2\text{TE} = (\log_2\text{RPF}_{\text{trt}} - \log_2\text{RPF}_{\text{ctrl}}) - (\log_2\text{RNA}_{\text{trt}} - \log_2\text{RNA}_{\text{ctrl}})$，同时精确传递来自两套测序各自的离散度估计方差！
   * 专用软件 **`anota2seq`**（Oertlin 等 *Nucleic Acids Res*）进一步利用局部方差分析（`APV`）严密将差异基因清晰拆分成四类互不混杂的调控模式：① `mRNA abundance`（纯转录驱动同步变）、② **`Translation`（纯粹翻译效率 TE 驱动变）**、③ **`Buffering`（转录变了但翻译效率逆向稳住蛋白产量的翻译缓冲）**、④ 协同放大。

---

## 三、掘金非规范暗阅读框：`uORF` 上游微肽与核糖体停滞（`Pausing`）

除了看已知基因的 `TE` 升降，经过高精 `P-site` 校准与 `3-nt` 周期性检验后，`Ribo-seq` 最大的宝藏在于从曾经被注释为“非编码区”的地带挖出真正活生生正在制造功能微肽（`Microproteins / smORF`）的隐藏可读框（图 17-06-3）：

![uORF上游开放阅读框抑制下游主CDS及借助RiboCode_ORFquant周期性挖掘lncRNA功能微肽smORF](assets/17-06-uorf-ribosome-stalling-smorf.svg)

1. **`uORF`（上游开放阅读框）与精准停滞指纹分析**：
   * 位于经典 `5' UTR` 前导区的短小 **`uORF`**（常采用 `AUG` 或非经典近同源起始 `CUG / GUG / UUG`）会提前拦截扫描中的 `40S/80S` 核糖体，充当调控下游主体蛋白开关的“分子减速带”！应激状态下核糖体跳过 `uORF` 直达主阅读框（例如经典 `ATF4` 整合应激响应开关）。
   * 停滞分析（`Ribosome Pausing Score`）测量单个密码子处的相对足迹峰高，精准抓出特定罕见 tRNA 耗竭、脯氨酸串联卡壳或特定氨基酸位点翻译停顿。
2. **用 `RiboCode / ORFquant / RiboTaper` 打假“假非编码 `lncRNA` 微肽”**：
   * 绝不可只看见某条 `lncRNA` 或 `5' UTR` 里落了几十条 `Ribo-seq` 碎片就高呼“发现全新神秘功能微肽”——核糖体有时只是非特异性粘附蹭过未真正起始翻译！
   * 现代黄金发掘引擎（**`RiboCode / ORFquant / PRICE`**）硬性要求候选 `uORF / smORF` 序列内部**不仅覆盖深度过线，而且其 `P-site` 读段必须在整条微框的三个相框里呈现统计显著（通常 Wilcoxon / 多项检验 `p < 0.01–0.05`）的 `Frame 0 >> Frame 1 & Frame 2` 严格三联周期跃迁律**，最好搭配 **哈灵顿宁（`Harringtonine`）或乳霉素（`LTM`）起始锁峰图谱** 交叉确认，方能锁定货真价实的新兴微肽！

---

## 四、实战工作流模板：`Ribo-seq` 上游 3-nt 周期性质控与 `DESeq2` $\Delta\text{TE}$ 交互建模

### 1. 去接头 $\to$ 剥除 rRNA/tRNA $\to$ `STAR` 端到端比对 $\to$ `RiboCode` 周期性与 uORF 鉴定

```bash
# 1) cutadapt 切除 3' 接头并严格限定足迹长度 20-35 nt（--trimmed-only 剔除无接头污染）
cutadapt -a AGATCGGAAGAGCACACGTCT \
  --trimmed-only -m 20 -M 35 -q 20 -j 8 \
  -o rpf_trimmed.fq.gz rpf_raw.fq.gz

# 2) bowtie2 去除 rRNA / tRNA / snRNA / snoRNA 污染，仅保留未比对上的干净足迹 (--un-gz)
bowtie2 -p 8 -L 20 --un-gz rpf_clean.fq.gz \
  -x rRNA_tRNA_contaminants_idx \
  -U rpf_trimmed.fq.gz -S /dev/null

# 3) STAR 基因组 + 转录组同步比对
# 关键：--alignEndsType EndToEnd 禁止软裁剪，防止 5' 端随机裁剪破坏 P-site 相位偏移！
STAR --runThreadN 16 \
  --genomeDir star_index \
  --readFilesIn rpf_clean.fq.gz \
  --readFilesCommand zcat \
  --outFilterMismatchNmax 2 \
  --outFilterMultimapNmax 20 \
  --alignEndsType EndToEnd \
  --outSAMtype BAM SortedByCoordinate \
  --quantMode TranscriptomeSAM GeneCounts \
  --outFileNamePrefix rpf_

# 4) RiboCode 构建注释、校准分长度 P-site offset 并按 3-nt 周期性鉴定 CDS / uORF / smORF
prepare_transcripts -g gencode.v44.annotation.gtf -f GRCh38.fa -o ribocode_annot
metaplots -a ribocode_annot -r rpf_Aligned.toTranscriptome.out.bam -o rpf_meta
RiboCode -a ribocode_annot -c rpf_meta_pre_config.txt -l no -g -o ribocode_orfs
```

### 2. R 实战：`DESeq2` 交互模型 `~ assay + condition + assay:condition` 精准检验 $\Delta\text{TE}$

```r
library(DESeq2)

# 1) 读入严格按 CDS 区域统计的配对计数矩阵（列：RNA-seq 与 Ribo-seq 全部样本）
# 关键：RNA-seq 与 Ribo-seq 必须使用相同的 CDS 特征计数，避免 UTR/APA 长度变化混入 TE！
cds_counts <- read.delim("matched_cds_counts.tsv", row.names = 1, check.names = FALSE)

colData <- data.frame(
  row.names = colnames(cds_counts),
  assay     = factor(c("RNA", "RNA", "RNA", "RNA", "RNA", "RNA",
                       "Ribo", "Ribo", "Ribo", "Ribo", "Ribo", "Ribo"),
                     levels = c("RNA", "Ribo")),
  condition = factor(rep(c("ctrl", "ctrl", "ctrl", "trt", "trt", "trt"), 2),
                     levels = c("ctrl", "trt"))
)

# 2) 构建联合交互广义线性模型：交互项 assay:condition 直接刻画 Δlog2(TE)
dds <- DESeqDataSetFromMatrix(
  countData = cds_counts,
  colData   = colData,
  design    = ~ assay + condition + assay:condition
)
# 过滤极低计数基因（消除低分母方差爆发）
dds <- dds[rowSums(counts(dds) >= 10) >= 3, ]
dds <- DESeq(dds)

# 3) 提取交互项结果：log2FoldChange 即 (log2 RPF_trt/ctrl) - (log2 RNA_trt/ctrl) = Δlog2(TE)
res_dte <- results(dds, name = "assayRibo.conditiontrt", alpha = 0.05)

# 4) 同步提取纯转录变化 (RNA) 与纯核糖体占据变化 (RPF)，区分“真实 TE 调控”与“翻译缓冲”
res_rna <- results(dds, contrast = c("condition", "trt", "ctrl"))
res_rpf <- results(dds, contrast = list(c("condition_trt_vs_ctrl", "assayRibo.conditiontrt")))

te_table <- data.frame(
  gene        = rownames(res_dte),
  log2FC_RNA  = res_rna$log2FoldChange,
  log2FC_RPF  = res_rpf$log2FoldChange,
  delta_log2TE = res_dte$log2FoldChange,
  padj_TE     = res_dte$padj
)
head(te_table[order(te_table$padj_TE), ])
```

---

## 五、常见排障自查表

| 异常现象 | 根因定位 | 排查与修正动作 |
|---|---|---|
| 去除 rRNA 后剩余可用读段不足 `10%` | Ribo-seq 文库 rRNA 污染极高（常达 `70%–90%`），或核酸酶过度消化导致足迹过短 | 检查 `cutadapt` 长度分布直方图；确认去污索引已纳入 rRNA/tRNA/snoRNA，并在湿实验优化 rRNA 去除探针与测序深度 |
| 足迹长度主峰在 `28–30 nt` 但完全无 `3-nt` 周期性（三框均约 `33%`） | `STAR` 未设 `--alignEndsType EndToEnd` 导致 5' 端软裁剪移相，或裂解液发生非核糖体 RNA 降解 | 强制开启 `EndToEnd` 比对并分长度检查 `metaplots`；若依然平坦无周期性，提示文库质量不合格不可用于微肽发掘 |
| `DESeq2` 交互模型报出大量低表达假阳性 $\Delta\text{TE}$ | 计数时 `RNA-seq` 误计入了 `5'/3' UTR` 而 `Ribo-seq` 仅覆盖 `CDS`，或未过滤低丰度基因 | 用 `featureCounts -t CDS` 统一两套测序的计数区域，且剔除在起始/终止密码子附近易受药物停滞扭曲的边缘区与低计数基因 |
| 候选 `uORF` 与主 `CDS` 交叠、难以断定是否为独立翻译 | 核糖体扫描粘附或主框起始峰溢出被误判为 `uORF` | 要求 `RiboCode / ORFquant` 在非重叠区段呈现显著 `Frame 0` 周期性，并优先辅以 `Harringtonine / LTM` 起始锁峰验证 |

---

## 关联关键词卡

* [核糖体足迹RiboSeq三核苷酸周期性与P位点偏移](../关键词库/全长异构体与表观转录/核糖体足迹RiboSeq三核苷酸周期性与P位点偏移.md)
* [翻译效率TE交互模型anota2seq与缓冲陷阱](../关键词库/全长异构体与表观转录/翻译效率TE交互模型anota2seq与缓冲陷阱.md)
* [上游开放阅读框uORF与微肽smORF核糖体停滞](../关键词库/全长异构体与表观转录/上游开放阅读框uORF与微肽smORF核糖体停滞.md)