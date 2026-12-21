---
title: "组蛋白密码、ChromHMM、Polycomb 二价域与差异结合定量"
topic: "14-表观基因组与三维染色质架构"
updated: "2026-12-21"
---

# `07｜组蛋白密码`、`ChromHMM`、Polycomb 二价域与差异结合定量

> **本篇定位**：学会用 `MACS2` 或 `SEACR` 给单个组蛋白修饰找峰，只是看懂了表观基因组的“单个字母”；真正在细胞命运决定与肿瘤重编程中起作用的，是多组蛋白修饰的**组合语法（Chromatin States）**以及跨条件、跨生物学重复的**严格统计差异结合定量**。本篇系统打通 **`ChromHMM` 多元隐马尔可夫分割**、**Polycomb（`PRC1/PRC2`）与二价域（Bivalent Domain）真共占鉴别**、**`DiffBind / csaw + edgeR` 内标校准差异定量**，以及 **`scATAC-seq` 按供体伪批量（Pseudobulk）防伪重复红线**。
>
> **前置衔接**：`ChIP-seq / CUT&Tag` 建峰与 `E. coli Spike-in` 实验原理见[第 02 篇](02-ChIPseq与CUTTag_CUTRUN低背景及SpikeIn定量.md)；`scATAC-seq` `LSI` 降维与去双胞见[第 06 篇](06-单细胞scATACseq矩阵稀疏性LSI降维与多组学桥接.md)。

---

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
直接人工对 6 种修饰做 $2^6 = 64$ 组韦恩图交集不仅噪声爆炸，还割裂了染色质在基因组上的空间连续性。**`ChromHMM`** 将基因组按 **`200 bp`** 固定窗口（约 1 个核小体周期）切分，以泊松背景检验（默认 $p < 10^{-4}$）把每个修饰二值化为 $x_{t,m} \in \{0,1\}$，再用**多元独立伯努利发射的隐马尔可夫模型（Multivariate HMM）**联合推断隐藏染色质状态 $s_t \in \{1,\dots,K\}$：
$$P(\mathbf{x}_t \mid s_t = k) = \prod_{m=1}^{M} e_{k,m}^{x_{t,m}} (1 - e_{k,m})^{1 - x_{t,m}}$$
其中转移矩阵 $A_{ij} = P(s_{t+1}=j \mid s_t=i)$ 天然捕获“活跃启动子往往平滑过渡到转录基因体”的空间语法，避免单 bin 测序丢读导致状态剧烈抖动。

> [!TIP]
> **手算算例**：假设在 4 修饰模型（`H3K4me3, H3K27ac, H3K27me3, H3K36me3`）中，某 200 bp 窗口观测到二值向量 $\mathbf{x}_t = (1, 0, 1, 0)$。比较两个隐藏状态的发射概率：
> - **状态 A（活跃启动子）**：发射参数 $(0.95, 0.90, 0.02, 0.05)$ $\implies P(\mathbf{x}_t \mid A) = 0.95 \times (1-0.90) \times 0.02 \times (1-0.05) \approx 1.81 \times 10^{-3}$；
> - **状态 B（二价启动子）**：发射参数 $(0.85, 0.02, 0.80, 0.03)$ $\implies P(\mathbf{x}_t \mid B) = 0.85 \times (1-0.02) \times 0.80 \times (1-0.03) \approx 0.646$。
> 发射似然相差超过 **`350` 倍**，配合相邻窗口的二价状态高自转移概率，HMM 稳健将该区段划归二价启动子。

---

## 二、Polycomb（`PRC1/PRC2`）与二价染色质域：真共占 vs 细胞异质性假象

在胚胎干细胞（ESC）与多种肿瘤干细胞中，大量关键发育转录因子（如 `HOX` 簇、`SOX / PAX` 家族）的 CpG 岛启动子同时富集激活标记 **`H3K4me3`**（由 `KMT2B/MLL2` 催化）与抑制标记 **`H3K27me3`**（由 `PRC2` 核心催化亚基 `EZH2/EZH1` 写入，并协同 `PRC1` 的 `RING1A/B` 催化 `H2AK119ub1` 压实染色质），构成著名的**二价染色质域（Bivalent Domain, Bernstein 等 *Cell* 2006）**——使基因处于“低表达但随时可向激活或永久沉默双向快速分化”的待命态。

> [!CAUTION]
> **经典认知陷阱：Bulk `H3K4me3` 与 `H3K27me3` 峰重叠 ≠ 真的二价共占！**
> 当你对一块肿瘤组织或混合分化群分别做两管 Bulk `ChIP-seq / CUT&Tag`，发现某基因启动子同时出现 `H3K4me3` 与 `H3K27me3` 峰，存在**两种完全不同的物理解释**：
> 1. **真二价共占（True Bivalency）**：在**同一颗细胞、同一个不对称修饰核小体**（一条 H3 尾带 `K4me3`，另一条 H3 尾带 `K27me3`）上两种修饰真实共存；
> 2. **细胞异质性假象（Cellular Heterogeneity Artifact）**：50% 的亚群 A 细胞完全激活（仅 `H3K4me3+`），另 50% 的亚群 B 细胞完全沉默（仅 `H3K27me3+`），混合测序后在基因组浏览器里叠成一模一样的“双峰假象”！
>
> **鉴别铁律**：批量数据只能审慎称为“表观双标记重叠区（Co-marked / Putative Bivalent Regions）”；证实真共占必须依赖**序贯双免疫沉淀（Sequential ChIP / re-ChIP）**，或在单细胞层面开展同细胞多修饰共测（如 **`Multi-CUT&Tag` / `NTT-seq`**）以排除亚群混合混淆。

---

## 三、跨重复差异结合定量（`DiffBind / csaw` + `Spike-in`）与 `scATAC` 伪批量红线

拿到处理组 vs 对照组各 3 个生物学重复的 `ChIP-seq / ATAC-seq / CUT&Tag` 数据，**最致命的错误做法是“把两组各自找出的峰文件拿去做韦恩图取差集，称独有峰为差异结合位点”**——某峰在对照组 $q=0.049$ 刚好过线、在处理组 $q=0.051$ 刚好落榜，信号强度其实只差 `5%`，韦恩图却把它宣判成“100% 组别特异”！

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
