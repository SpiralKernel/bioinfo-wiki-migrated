---
title: "组蛋白修饰组合、染色质状态与差异结合"
topic: "14-表观基因组与三维染色质架构"
updated: "2026-12-30"
aliases: ["组蛋白密码、ChromHMM、Polycomb 二价域与差异结合定量"]
---

# 组蛋白修饰组合、染色质状态与差异结合

> 在一组样本里检出一个峰，在另一组里没有检出，就能说两组存在差异吗？也许两组的信号很接近，只是分别落在检出门槛的两侧。判断组间差异，需要直接比较两组。

前半篇看 ChromHMM 怎样把多种修饰概括成状态，后半篇看状态标签与连续信号各能支持什么结论。读图时注意区分**给定状态看到数据的概率**和**给定数据属于这个状态的概率**。

相关阅读　[组蛋白修饰的相对富集与整体变化](02-ChIPseq与CUTTag_CUTRUN低背景及SpikeIn定量.md) · [单细胞染色质可及性与稀疏数据](06-单细胞scATACseq矩阵稀疏性LSI降维与多组学桥接.md)

## 一、组蛋白修饰组合“密码”与 `ChromHMM` 多元隐马尔可夫模型

单看某一个组蛋白修饰往往无法唯一锁定顺式调控元件的功能状态（例如 `H3K4me1` 既标定激活增强子，也标定待命增强子；`H3K4me3` 既出现在活跃启动子，也出现在沉默的二价启动子）。表观调控依靠多修饰的**正交组合**：

| 核心组蛋白修饰 | 典型峰形特征 | 核心基因组定位与功能语义 | 常见组合态辨析 |
|---|---|---|---|
| **`H3K4me3`** | 窄峰（Sharp） | 启动子（TSS 附近） | `+ H3K27ac` → 活跃启动子；`+ H3K27me3` → **二价待命启动子** |
| **`H3K4me1`** | 中宽峰 | 远端增强子（Enhancer） | `+ H3K27ac` → 活跃增强子；仅 `H3K4me1` → 待命/预备增强子（Poised） |
| **`H3K27ac`** | 窄峰 | 活跃启动子与活跃增强子 | 与 `H3K27me3` 在同一赖氨酸残基上**化学互斥**（同一组蛋白尾不可同时乙酰化与三甲基化） |
| **`H3K27me3`** | 宽域（Broad） | `PRC2`（`EZH2`）介导的兼性异染色质 | 可逆沉默发育调控基因，常铺展 `5–100 kb` |
| **`H3K36me3`** | 宽域（Broad） | 活跃转录基因体（Gene Body） | 抑制隐蔽启动子并伴随 RNA Pol II 延伸 |
| **`H3K9me3`** | 超宽域 | 构成性异染色质、着丝粒与转座子沉默 | 与 `H3K27me3` 分工镇压重复元件与永久沉默区 |

### `ChromHMM`（Ernst & Kellis, *Nat Methods* 2012）数理直觉与手算算例
六种修饰若都只区分有和无，就有 $2^6=64$ 种观测组合。ChromHMM 假定存在较少的隐藏状态。先把基因组按窗口划分，如每 200 bp 一个窗口。在窗口 $t$ 中，第 $m$ 种修饰的观测记成 $x_{t,m}=1$ 或 0。

假定知道窗口属于状态 $k$，该状态下观察到第 $m$ 个标记的概率为 $e_{k,m}$。看到 1 就取 $e_{k,m}$，看到 0 就取 $1-e_{k,m}$。在给定状态后各标记条件独立的假设下，把这些因子相乘，得到下式。
$$P(\mathbf{x}_t \mid s_t = k) = \prod_{m=1}^{M} e_{k,m}^{x_{t,m}} (1 - e_{k,m})^{1 - x_{t,m}}$$
上式叫**发射概率**。另一组参数是转移概率 $A_{ij}=P(s_{t+1}=j\mid s_t=i)$，描述当前状态为 $i$ 时，下一个窗口处于状态 $j$ 的可能性。结合这两类信息，模型才能同时考虑当前位置的标记和相邻区域。参见 [ChromHMM 方法论文](https://pubmed.ncbi.nlm.nih.gov/22373907/)和[模型说明](https://pmc.ncbi.nlm.nih.gov/articles/PMC5945550/)。

> [!TIP]
> **手算算例**：假设在 4 修饰模型（`H3K4me3, H3K27ac, H3K27me3, H3K36me3`）中，某 200 bp 窗口观测到二值向量 $\mathbf{x}_t = (1, 0, 1, 0)$。比较两个隐藏状态的发射概率：
> - **状态 A（活跃启动子）**：发射参数 $(0.95, 0.90, 0.02, 0.05)$ $\implies P(\mathbf{x}_t \mid A) = 0.95 \times (1-0.90) \times 0.02 \times (1-0.05) \approx 1.81 \times 10^{-3}$；
> - **状态 B（二价启动子）**：发射参数 $(0.85, 0.02, 0.80, 0.03)$ $\implies P(\mathbf{x}_t \mid B) = 0.85 \times (1-0.02) \times 0.80 \times (1-0.03) \approx 0.646$。
> 用未取整的数相除，$0.646408/0.001805\approx358.1$。如果只看这个窗口的观测，它在状态 B 下比在状态 A 下更常见。这里算的是 $P(\text{观测}\mid\text{状态})$。要回答 $P(\text{状态}\mid\text{观测})$，还要考虑各状态原有的可能性、相邻窗口和其他候选状态。

![同一组组蛋白修饰观测在两个隐藏状态下的发射概率](assets/reading-14-state-likelihood.svg)

*沿每一行相乘。状态 A 得到 0.001805，状态 B 得到 0.646408。它们描述各状态下看到这一组观测的概率，无需加起来等于 1。*

---

## 二、Polycomb（`PRC1/PRC2`）与二价染色质域：真共占 vs 细胞异质性假象

在某些发育相关基因的启动子附近，可以同时看到常与活跃启动子相关的 H3K4me3 和常与 Polycomb 抑制相关的 H3K27me3。文献用**二价染色质域**描述这类标记组合。它给出了研究发育调控的线索，不能直接推断这个基因接下来一定会被激活或沉默。

> [!question]- 把一批细胞放在一起测，两个峰重合就能证明两种标记在同一处吗？
> 如果一半细胞只带第一种标记，另一半只带第二种，汇总图上也可能出现重合峰。要区分“同一段基因组区域”“同一个细胞”和“同一个核小体”这三个层次。证据只支持第一层时，写成“两个标记峰重叠”就足够了。

---

## 三、跨重复差异结合定量（`DiffBind / csaw` + `Spike-in`）与 `scATAC` 伪批量红线

假设对照组某区域的 $q$ 值为 0.049，处理组是 0.051。在 0.05 的检出标准下，它只进入第一组的峰列表。**这两个数没有告诉我们两组的信号相差多少。** 即使一组通过、另一组没通过，也还没有检验组间差异。这个问题需要在可比区域内直接比较各个生物学重复的定量信号。

1. **窄峰共识矩阵（`DiffBind`） vs 宽域滑窗扫描（`csaw`）**：
   * 对 **`ATAC-seq / H3K4me3 / H3K27ac / TF`** 等边界清晰的窄峰，使用 **`DiffBind`**（Stark & Brown）汇总跨样本重复出现的共识峰集（Consensus Peaks，如至少在 `minOverlap = 2` 个重复中出现），重新对所有样本的原始 BAM 计读段数，构建 `Peak × Sample` 整数计数矩阵送入 `DESeq2 / edgeR` 负二项检验；
   * 对 **`H3K27me3 / H3K36me3 / H3K9me3`** 等边界弥散、处理后常发生“峰宽蔓延或局部塌陷”的宽域修饰，直接用共识峰易丢失局部变化——推荐 **`csaw`**（Lun & Smyth, *Nucleic Acids Res* 2016）以固定小窗口扫描全基因组，经 `edgeR` 检验后用 `mergeResults`（Simes 法）合并显著邻接窗口控制区域级 FDR。
2. **全局表观丢失下的 `Spike-in` 偏移校准**：
   当使用 `EZH2` 抑制剂敲降全局 `H3K27me3`（总量暴跌 `80%`）时，常规文库总读数（`TMM / RLE / Library Size`）归一化会强行把所有峰的中位 $\log_2\text{FC}$ 拉回 `0`，凭空捏造出成千上万“假上调”的 `H3K27me3` 位点！此时必须依据外源果蝇染色质或 **`E. coli` 残留 DNA 内标**读段比例计算外标缩放因子（`scaleFactor`），作为 `edgeR` 的显式偏移量（`offset`）或传入 `DiffBind` 的 `spikein` 通道（详见[第 02 篇](02-ChIPseq与CUTTag_CUTRUN低背景及SpikeIn定量.md)）。
3. **单细胞 `scATAC-seq` 差异可及性：坚决禁止细胞级 Wilcoxon 伪重复灾难！**
   在包含 3 例患者 vs 3 例健康供体的 `scATAC-seq` 中，即使共测到 20,000 颗 T 细胞，**独立统计样本量依然是 $n=3\text{ vs }3$，而不是 $10{,}000\text{ vs }10{,}000$！** 直接对单细胞矩阵跑 Wilcoxon 或 `FindMarkers` 会把同一供体内部高度相关的细胞误当独立重复，导致假阳性率飙升数个数量级（Squair 等, *Nat Commun* 2021）。**唯一严谨做法**：按 `(CellType, Donor)` 将碎片计数求和聚合为 **伪批量（Pseudobulk）整数矩阵**，再交由 `edgeR::glmQLFTest` 或 `DESeq2` 在供体水平做差异可及性检验！

---

## 四、实战代码：`ChromHMM` 状态学习与 `DiffBind / edgeR`（含内标与伪批量）

```bash
#!/usr/bin/env bash
set -euo pipefail

# === 1. ChromHMM 二值化 BAM 并学习 12-state 染色质状态模型 ===
# cellmarkfiletable.txt 三列格式（Tab 分隔）：CellType  Mark  SignalBAM  [ControlBAM]
java -mx16000M -jar ChromHMM.jar BinarizeBam \
  -b 200 \
  hg38.chrom.sizes \
  ./bam_dir \
  cellmarkfiletable.txt \
  ./binary_200bp

# 学习 12 态隐马尔可夫模型（-p 8 并行 8 核，产出发射概率热图、转移矩阵与分段 BED）
java -mx16000M -jar ChromHMM.jar LearnModel \
  -p 8 -b 200 \
  ./binary_200bp \
  ./chromhmm_12states \
  12 hg38
```

```r
# === 2. DiffBind 跨重复差异结合定量（支持 Spike-in 内标校准）===
library(DiffBind)

# samplesheet.csv 须含 SampleID, Condition, Replicate, bamReads, Peaks；
# 若有外源 Spike-in 比对 BAM，可增加 Spikein 列（DiffBind >= 3.0 原生支持）
db <- dba(sampleSheet = "samplesheet.csv")
db <- dba.count(db, minOverlap = 2, summits = 250)

# 若存在全局表观变化：启用外标归一化（若无 Spike-in 则用 background=TRUE / DBA_NORM_TMM）
db <- dba.normalize(db, method = DBA_EDGER, spikein = TRUE)
db <- dba.contrast(db, categories = DBA_CONDITION, minMembers = 2)
db <- dba.analyze(db, method = DBA_EDGER)
res_gr <- dba.report(db, method = DBA_EDGER, th = 0.05)

# === 3. scATAC-seq 按供体聚合 Pseudobulk 后用 edgeR 做差异可及性检验 ===
library(edgeR)

# pb_counts: 行=共识峰(Peaks), 列=各供体在目标细胞类型中的汇总碎片计数 (如 Donor1..Donor6)
# donor_group: factor(c("Ctrl","Ctrl","Ctrl","Treat","Treat","Treat"))
y <- DGEList(counts = pb_counts, group = donor_group)
keep <- filterByExpr(y, group = donor_group)
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y, method = "TMM")

design <- model.matrix(~ donor_group)
y <- estimateDisp(y, design)
fit <- glmQLFit(y, design)
qlf <- glmQLFTest(fit, coef = 2)
da_peaks <- topTags(qlf, n = Inf)$table
```

---

## 五、常见排障自查表与权威参考文献

| 异常现象 | 根因诊断 | 修复动作 |
|---|---|---|
| `ChromHMM` 学出大量几乎全 `0` 或难以解释的冗余空白态 | 预设状态数 $K$ 过高，或某种修饰信噪比极差导致二值化几乎全零 | 从 $K=8\text{–}15$ 梯度试跑，检查 `BinarizeBam` 各修饰阳性 bin 比例；对稀疏 `CUT&Tag` 需评估背景泊松阈值 |
| `EZH2` 抑制剂处理后，`DiffBind` 报出数千个显著“上调”的 `H3K27me3` 峰 | 全局信号剧减下误用了默认 `TMM / RLE` 归一化把残余背景硬抬高 | 启用外源 `Spike-in` 归一化（或以不变看家背景 bin 计算偏移），并核查 MA plot 零线漂移 |
| `H3K4me3 + H3K27me3` 重叠区在下游验证发现基因其实高表达 | 实为 Bulk 异质性混合假象，或只做了未校背景的松弛峰交集 | 核查对应单细胞/纯化亚群表达分布，标注为“候选二价区”并辅以 `re-ChIP` 或单细胞多修饰验证 |
| `scATAC-seq` 差异峰多达上万个，换批独立队列却几乎零复现 | 对单细胞矩阵直接运行 Wilcoxon 检验，犯了严重的供体伪重复错误 | 按 `(CellType, Donor)` 汇总为 Pseudobulk 计数矩阵后使用 `edgeR / DESeq2` 重新检验 |

### 参考文献
1. **Ernst J, Kellis M. (2012).** *ChromHMM: automating chromatin-state discovery and characterization.* Nature Methods 9(3):215–216.
2. **Bernstein BE, Mikkelsen TS, Xie X, et al. (2006).** *A bivalent chromatin structure marks key developmental genes in embryonic stem cells.* Cell 125(2):315–326.
3. **Lun ATL, Smyth GK. (2016).** *csaw: a Bioconductor package for differential binding analysis of ChIP-seq data using sliding windows.* Nucleic Acids Research 44(5):e45.
4. **Squair JW, Gautier M, Kathe C, et al. (2021).** *Confronting false discoveries in single-cell differential expression.* Nature Communications 12:5692.

---

## 延伸阅读与关联词卡

* [表观全局丢失与大肠杆菌 SpikeIn 内标校准](../关键词库/表观与三维染色质/表观全局丢失与大肠杆菌SpikeIn内标校准.md)
* [ChIP-seq 与 CUT&Tag / CUT&RUN 低背景及 Spike-in 定量](02-ChIPseq与CUTTag_CUTRUN低背景及SpikeIn定量.md)
