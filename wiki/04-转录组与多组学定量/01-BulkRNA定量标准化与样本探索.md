---
title: "01. Bulk RNA-seq 定量、文库尺度标准化与样本探索"
topic: "04-转录组与多组学定量"
order: 1
depth: "原理与实战工作流（含完整手算推导）"
prerequisites: ["测序覆盖度与 FASTQ 质控", "基因组坐标与 GFF3/GTF"]
updated: "2026-12-14"
---

# 01. Bulk RNA-seq 定量、文库尺度标准化与样本探索

> **本篇定位**：拿来一张基因表达矩阵，第一件事不是直接画热图或跑 `t` 检验，而是追问：**这串数字究竟来自比对计数还是转录本期望估计？是原始 Counts 还是已经除过长度/总量的 TPM？** 本篇打通 Bulk RNA-seq 从原始读段定量到探索性降维的第一道底层关卡。
> **读完你将能**：① 分清 `STAR + featureCounts` 与 `Salmon + tximport` 两条主流定量链条及等效长度校正；② 亲手验证为什么 **“总测序量完全相同”仍会产生全库系统性假下调（组成偏差）**，并推演 `DESeq2` `median-of-ratios` 如何用 `1.414` 与 `0.707` 精准救回 `5×` 真实倍数；③ 从 Gamma–Poisson 混合推导出负二项方差 $\mu + \alpha\mu^2$ 与变异系数底线 $CV^2 = 1/\mu + \alpha$，解释为什么“多测深度”永远不能替代生物学重复；④ 掌握 `VST` / `rlog` 与 `blind` 参数及 PCA/热图读图的统计边界。

---

## 引言：都是数字表，为什么把 `TPM` 塞进 `DESeq2` 会摧毁统计模型？

很多初学者看到分析公司发来的表达矩阵里有 `counts`、`CPM`、`TPM` 和 `FPKM` 四组列，往往觉得“既然 `TPM` 既消除了基因长度又除掉了测序深度，岂不是更高级的表达量，直接拿它做差异表达岂不是更好？”

错得极其彻底！在统计建模眼里，**“可用于下游视觉对比或跨基因看丰度高低”的标准化值，和“保留了离散分子抽样误差结构”的原始计数模型输入，完全是两种不能混用的数据对象**：
* 计数模型（`DESeq2` / `edgeR`）靠原始整数（或由 `tximport` 伴随有效长度偏移矩阵传入的估计计数）感知每个基因到底被测到了 **5 条 read 还是 5000 条 read**；
* 一旦变成 `TPM`（列总和被硬性归一为 $10^6$），深度信息瞬间蒸发，且所有基因被死死锁进了一个“加和恒为 100 万的封闭组成容器”里——高表达基因暴涨一点，所有不相关基因在 `TPM` 表里统统被动下跌。

---

## 1. 从 FASTQ 到计数矩阵：两条主流路线与 `Counts / CPM / TPM`

### 1.1 比对计数（`STAR + featureCounts`）vs 准比对定量（`Salmon + tximport`）

| 定量路线 | 代表工具组合 | 核心机制与优势 | 核心盲区与注意项 |
|---|---|---|---|
| **基因组比对 + 特征计数** | `STAR`（剪接感知比对） + `featureCounts` / `HTSeq` | 直接保留 BAM 供 IGV 肉眼检查剪接接缝、SNP 与外显子覆盖 | 若某基因长异构体与短异构体比例变化，纯按基因交集计数无法自然捕获等效长度变化 |
| **转录组准比对 / 选择性比对** | `Salmon`（selective alignment）/ `kallisto`（pseudo-alignment）+ R 包 **`tximport`** | 用 $k$-mer 兼容类高速 EM 分配多匹配/转录本概率，极快且自动输出每个样本的基因级等效长度偏移（`length`） | 极依赖参考转录本注释完整性！若物种新转录本注释缺漏较多，未注释读段会大量丢弃；`tximport` 务必将原始量化导入 **`DESeqDataSetFromTximport`** |

> **工程红线（链特异性 `strandedness` 与样本表核对）**：双端 RNA-seq 上机建库常为反转录链特异（例如常见 `RF` / reverse-stranded），跑 `featureCounts -s 2` 或 `Salmon -l ISR` 若设反了链方向（`-s 0/1/2` 错配），有效计数会暴跌（视建库方案与定量工具可损失绝大多数读段）且混入反义噪声！开始分析前必须核查比对汇总与 `colData` 样本列顺序完全一一对应。

### 1.2 手算辨析 `Counts`、`CPM`、`TPM` 的物理尺度

设样本内只有 3 个基因：基因 `X`（长 $1\text{ kb}$，`1,000` reads）、基因 `Y`（长 $5\text{ kb}$，`1,000` reads）、基因 `Z`（长 $2\text{ kb}$，`2,000` reads），文库总计数 `4,000` reads（详参 [计数丰度、TPM 与 CPM 区分](../关键词库/转录组与多组学/计数丰度TPM与CPM区分.md)）：
* **`CPM`（Counts Per Million）**：只除以样本总读数再乘 $10^6$ $\implies$ `X = 250,000`，`Y = 250,000`。虽然读数一样，但 `X` 长度只有 `Y` 的 $1/5$（在读数与有效长度成比例、无额外基因特异偏倚的理想模型下，其相对转录本丰度实为 `Y` 的 5 倍）——`CPM` 既不能做同库跨基因对比，也丢掉了原始绝对测序深度；
* **`TPM`（Transcripts Per Million）**：先除以基因有效长度（kb）算每千碱基读数 `RPK`（`X = 1000/1 = 1000`，`Y = 1000/5 = 200`，`Z = 2000/2 = 1000`，总 `RPK = 2200`），再按 `RPK / sum(RPK) × 10^6` 缩放 $\implies$ `X = 454,545.5`、`Y = 90,909.1`（精确还原理想模型下的 **5:1 相对丰度比**！），且每列之和恒等于 $10^6$。
* **为什么 `TPM` 仍不能直接替代大小因子或直接进 `DESeq2`？** 因为 `sum(TPM) = 10^6` 仍是封闭总和，无法免疫少数超级高表达基因引起的**组成挤压效应**，同时还丢掉了测序总深度所代表的抽样精度。

![CPM、TPM 长度校正与组成偏差及 median-of-ratios 还原对比](assets/04-01-tpm-cpm-and-composition-bias.svg)

---

## 2. 组成偏差与 `median-of-ratios` 大小因子原理

### 2.1 相同总测序量为何依然把真实未变基因拉低一半？

设想样本 A 与样本 B 都刚好测到了 **`800` 条可分配 reads**（很多人误以为“总测序深度一模一样，根本不需要做大小因子归一化，甚至直接除总和即可”）：
* 假设真实情况下基因 `G1–G3` 在 A、B 中完全不变（各 200 分子），但处理组 B 只有基因 `G4` 被强烈激活暴涨到了原来的 **`5 倍`**（占用了绝大部分测序资源，挤压了其余基因能抢到的 reads 份额）：

| 基因 | 样本 A 原始计数 | 样本 B 原始计数 | 真实分子变化 | 跨样本几何均值 $g_i$ | A 比值 ($K_{iA}/g_i$) | B 比值 ($K_{iB}/g_i$) | **`DESeq2` 归一化后 ($K_{ij}/s_j$)** |
|---|---:|---:|---|---:|---:|---:|---|
| `G1` | `200` | `100` | 不变（`1×`） | $\sqrt{200\times 100} \approx \mathbf{141.42}$ | `1.4142` | `0.7071` | A: **`141.42`** ｜ B: **`141.42`**（`1×`） |
| `G2` | `200` | `100` | 不变（`1×`） | `141.42` | `1.4142` | `0.7071` | A: **`141.42`** ｜ B: **`141.42`**（`1×`） |
| `G3` | `200` | `100` | 不变（`1×`） | `141.42` | `1.4142` | `0.7071` | A: **`141.42`** ｜ B: **`141.42`**（`1×`） |
| `G4` | `200` | `500` | 暴涨 **`5×`** | $\sqrt{200\times 500} \approx \mathbf{316.23}$ | `0.6325` | `1.5811` | A: **`141.42`** ｜ B: **`707.11`**（**`5×`**） |
| **总计/因子** | **总和 = `800`** | **总和 = `800`** | **总 RNA 分子扩容** | — | **中位数 $s_A = \mathbf{1.4142}$** | **中位数 $s_B = \mathbf{0.7071}$** | — |

结果惊人清晰：
* 如果按总测序量（`800`）简单缩放或看 `CPM`，`G1–G3` 看起来全部离奇腰斩为 `0.5 倍`，而 `G4` 被严重低估成只有 `2.5 倍`！
* **`DESeq2` 的 `median-of-ratios`（[文库大小因子与组成偏差](../关键词库/转录组与多组学/文库大小因子与组成偏差.md)）** 先求每个基因的跨样本几何均值 $g_i = \left(\prod_{j=1}^n K_{ij}\right)^{1/n}$（默认实现先在对数域求比值中位数再指数化，并排除任一样本含零令 $g_i = 0$ 的基因；极稀疏矩阵可选 `type = "poscounts"`），再取样本相对于参考轮廓比值的**中位数** $s_j = \operatorname{median}_i(K_{ij} / g_i)$：由于多数基因稳定，中位数稳健地抓出 $s_A = \sqrt{2} \approx 1.4142$ 与 $s_B = 1/\sqrt{2} \approx 0.7071$，除完后 `G1–G3` 完美回到相等 `141.42`，`G4` 精确重现 **`707.11 / 141.42 = 5.0` 倍**！

### 2.2 归一化成立的底层假设与边界

`median-of-ratios` 和 `edgeR` 的 `TMM`（Trimmed Mean of M-values）虽然具体鲁棒估计方式不同，但共享一个无法绕开的识别前提：**大多数基因在不同条件之间保持不变，或者上调/下调大致对称**。
* 若出现 **“全局转录放大”（如某些 Myc 高表达细胞全转录组几乎所有基因一起翻倍）**，仅凭纯内部计数矩阵没有任何统计学方法能将“全转录组绝对增加 2 倍”与“文库测得深 2 倍”完全剥离——必须依赖 **按相同细胞数等比例加入的外源加标（Spike-in，如 ERCC）或“细胞数统计 + 可比总 RNA 定量”的联合外部校准**，并明确写清所用参照（按“每份总 RNA 均值”还是“每单个细胞绝对量”校准）。
* 归一化表 `counts(dds, normalized=TRUE)` 出现小数很正常（原始整数除以尺度因子），但它仅用于展示或直觉核对，**进入负二项 GLM 回归时必须使用原始整数计数 + offset $\log s_j$**，不能拿已除尺度的浮点表反复归一化。

---

## 3. 负二项离散度与均值–方差关系：为什么测再深也替代不了重复？

### 3.1 Gamma–Poisson 混合模型与 $\mu + \alpha \mu^2$

如果只有“测序抽样”这一种随机性，计数应服从 **Poisson 分布**：$\mathrm{Var}(Y) = \mathrm{E}[Y] = \mu$。均值 $\mu = 100$ 时，标准差永远死守在 $\sqrt{100} = 10$。但同组不同个体之间本身就有生物学波动（潜在表达强度 $\Lambda$ 围绕 $\mu$ 呈 Gamma 分布，满足 $\mathrm{E}[\Lambda]=\mu,\; \mathrm{Var}(\Lambda)=\alpha \mu^2$），再给定个体进行 Poisson 抽样，由全方差公式立得 **负二项（Negative Binomial, NB2）模型**（详参 [负二项离散度与 VST 变换](../关键词库/转录组与多组学/负二项离散度与VST变换.md)）：

$$
Y \sim \mathrm{NB}(\mu, \alpha), \qquad
\mathrm{Var}(Y) = \mathrm{E}[\mathrm{Var}(Y \mid \Lambda)] + \mathrm{Var}[\mathrm{E}(Y \mid \Lambda)] = \mu + \alpha \mu^2.
$$

* **数值体验**：同样是平均计数 $\mu = 100$ 的两个基因：若基因 A 生物学波动极小（离散度 $\alpha = 0.01$），方差 $= 100 + 0.01\times 10^4 = \mathbf{200}$（$\text{SD} \approx 14.1$）；而若基因 B 生物个体差异大（$\alpha = 0.10$），方差瞬间膨胀到 $100 + 0.10\times 10^4 = \mathbf{1,100}$（$\text{SD} \approx 33.2$）——用朴素 Poisson 模型检验基因 B 会严重低估标准误、疯狂制造假阳性！
* **变异系数平方公式揭示深度的极限**：将方差除以 $\mu^2$：

$$
CV^2 = \frac{\mathrm{Var}(Y)}{\mu^2} = \frac{1}{\mu} + \alpha.
$$

当 $\alpha = 0.1$ 时，把测序深度从基因均值 $\mu = 10$ 狂砸钱提高 100 倍到 $\mu = 1000$，相对标准差 $CV$ 仅仅从 $\sqrt{0.1 + 0.1} \approx \mathbf{0.447}$ 下降到 $\sqrt{0.001 + 0.1} \approx \mathbf{0.318}$，随后彻底撞死在平台天花板 $\sqrt{\alpha} \approx 0.316$ 上——**加测深度仍可压缩极低计数时的技术抽样噪声 $1/\mu$，但要压低生物学变异估计误差并提升对个体间效应的统计推断功效，关键在于增加独立生物学重复（供体/个体数 $n$）**！

![负二项均值方差关系与 CV^2 随深度趋于离散度下限曲线](assets/04-01-nb-dispersion-and-cv2.svg)

### 3.2 跨基因离散度收缩（Empirical Bayes / MAP）

当每组只有 3 个生物学重复时，单个基因自己算出来的样本方差非常飘（可能某高变基因凑巧 3 个点很接近导致 $\hat{\alpha}_{\text{gene}} \to 0$，算出极端虚高显著）。`DESeq2` 与 `edgeR` 的精髓都是利用上万个基因拟合一条平滑的“**平均表达量 vs 离散度趋势曲线**”，再把单基因极不稳健的逐基因估计向趋势线做经验贝叶斯（Empirical Bayes / MAP）适度收缩——既防止过小方差漏网制造假阳性，又在自由度足够或基因本身极其离散（如离群大 $\alpha$）时保留基因真实的高变异度（注意：**`log2FC` 收缩针对效应方向与幅度，离散度收缩针对方差估计，两者是完全不同的两步**）。

---

## 4. 方差稳定变换（`VST / rlog`）与样本探索陷阱

做样本聚类、PCA 排序或样本距离热图时，如果直接拿原始或归一化计数算欧氏距离 $d(a,b) = \sqrt{\sum_i (X_{ia} - X_{ib})^2}$，少数超高表达基因（从 `10,000` 变到 `12,000` 差值为 `2,000`）会把其余成千上万中小表达基因压得毫无声音；而简单取 $\log_2(K+1)$ 又把低计数端（`0 -> 1` 跃变 `1.0` 单位，与 `100 -> 101` 仅变 `0.014`）搞得剧烈抖动。

按近似方差公式 $\mathrm{Var}[h(Y)] \approx [h'(\mu)]^2 v(\mu)$，若取导数满足 $h'(\mu) \propto 1/\sqrt{v(\mu)}$：
* 对纯 Poisson 方差 $v(\mu)=\mu$，积分就是平方根变换 $2\sqrt{\mu}$；
* 对负二项 $v(\mu) = \mu + \alpha\mu^2$，**方差稳定变换（`VST`）** 在低均值端呈近平方根平滑过渡、在高均值端平滑接轨对数尺度，从而让各个丰度段基因的残差波动方差大致齐平（`DESeq2::vst()` 快速包装函数默认随机抽选 `nsub = 1000` 个归一化均值 $> 5$ 的基因拟合趋势，若基因数较少的小面板不足 1,000 个会报错，需改用 `varianceStabilizingTransformation(dds, blind=TRUE)`；且若预先已拟合好离散度趋势也可直接复用）；**`rlog`**（Regularized Log）则在拟合设计样本效应时把极低计数区的波动向共同均值先做正则收缩（适合小样本 $n < 30$ 精细探索，大样本时速度快百倍的 `vst()` 是首选）。

![VST 与 log2(K+1) 方差齐性对比与盲视设置及 PCA/Z-score 陷阱](assets/04-01-vst-rlog-and-pca-traps.svg)

**样本探索图中最常犯的四类误读**：
1. **误解 `vst(dds, blind = FALSE)` 的作用**：设 `blind = FALSE` 只是在拟合全域均值–离散度背景时让模型知道实验分组（以免极强的真实验差异把总离散度撑爆），**绝对不会把分组差异、批次效应或供体差异从变换矩阵里“减掉”**！如果要在画 PCA 或聚类时移除已知批次做展示，必须明确调用 `limma::removeBatchEffect()`（仅作可视化，差异检验仍在原始计数里加设计协变量！）。
2. **过度解读 PCA 坐标与方差占比**：`PC1` 解释了 `60%` 方差不代表“60% 的生物功能被处理改变”，且只挑高变基因 `ntop=500` 与全基因跑出来的百分比完全不同；尤其禁止**先拿差异表达基因（DEGs）做子集再画 PCA 炫耀“两群分得很开”**（这是赤裸裸的选择性数据循环泄漏！）。
3. **把逐行 Z-score 热图颜色当成绝对表达高低**：行标准化 `scale="row"` 将每个基因单独中心化并除以各自标准差，行 A（均值 10 vs 12）与行 B（均值 10,000 vs 20,000）在热图上呈现出完全一模一样的红蓝对比。
4. **把 `VST / rlog` 变换后的矩阵当作计数重新送回负二项检验**。

---

## 5. 实战工作流模板：`tximport` + `DESeq2` 探索性 QC

```r
# --- 模块 A：Salmon + tximport 规范导入 DESeq2（含样本顺序强校验与 VST/PCA 质控） ---
library(tximport)
library(DESeq2)
library(ggplot2)

# 1. 读入样本信息表，强制校验文件存在性与样本名完全一致
coldata <- read.csv("metadata/samples.csv", stringsAsFactors = FALSE)
rownames(coldata) <- coldata$sample_id
coldata$condition <- factor(coldata$condition, levels = c("Control", "Treated")) # 显式锚定参考水平
coldata$batch <- factor(coldata$batch)

files <- file.path("salmon_quant", coldata$sample_id, "quant.sf")
names(files) <- coldata$sample_id
stopifnot(all(file.exists(files)), identical(names(files), rownames(coldata)))

# 2. tx2gene：两列表格（TXNAME, GENEID），先核查去版本号后无重复碰撞与实际匹配率再按需设 ignoreTxVersion
tx2gene <- read.delim("ref/tx2gene.tsv", header = TRUE)
txi <- tximport(files, type = "salmon", tx2gene = tx2gene, ignoreTxVersion = TRUE)
stopifnot(nrow(txi$counts) > 0)

# 3. 构建 DESeqDataSet（默认 countsFromAbundance="no" 时，txi 自动携带 avgTxLength 基因×样本偏移矩阵；
#    注意：若改用 countsFromAbundance="lengthScaledTPM"，则只传入计数尺度矩阵，勿再叠乘长度偏移；
#    若直接使用 featureCounts 整数矩阵，则用 DESeqDataSetFromMatrix 并确保 colData 行名匹配）
dds <- DESeqDataSetFromTximport(txi, colData = coldata, design = ~ batch + condition)

# 4. 仅过滤全样本极低总计数行（示例：至少在最小组样本数内有 >=10 counts，无偏过滤而非按组间差异过滤）
min_group <- min(table(coldata$condition))
keep <- rowSums(counts(dds) >= 10) >= min_group
dds <- dds[keep, ]

# 5. 计算归一化因子与变换矩阵用于样本质控
#    关键坑点：通过 DESeqDataSetFromTximport 默认导入后，estimateSizeFactors() 生成的是基因×样本的
#    normalizationFactors(dds) 矩阵，此时 sizeFactors(dds) 返回 NULL！
dds <- estimateSizeFactors(dds)
print(round(colSums(counts(dds)) / 1e6, 2)) # 核对每样本总分配 reads（百万）
print(round(apply(normalizationFactors(dds), 2, median), 3)) # 核查各样本中位归一化因子是否异常（如 <0.2 或 >5）

# 全库质控 PCA 应基于全部保留特征的高变子集（若有效均值 > 5 基因 < 1000 个，改用 varianceStabilizingTransformation(dds, blind=TRUE)）
vsd <- if (sum(rowMeans(counts(dds, normalized = TRUE)) > 5) >= 1000) {
  vst(dds, blind = TRUE)
} else {
  varianceStabilizingTransformation(dds, blind = TRUE)
}
plotPCA(vsd, intgroup = c("condition", "batch"), ntop = 500) +
  theme_bw() +
  ggtitle("Sample QC PCA (VST, blind = TRUE, top 500 HVGs)")
```

```r
# --- 模块 B：手算核查“相同总读数仍需大小因子”教学自检（可在本地秒验） ---
mat <- matrix(c(200, 200, 200, 200,
                100, 100, 100, 500), nrow = 4,
              dimnames = list(paste0("G", 1:4), c("SampleA", "SampleB")))
sf <- DESeq2::estimateSizeFactorsForMatrix(mat)
print(round(sf, 4))                         # 期望精确输出：SampleA=1.4142, SampleB=0.7071
print(round(sweep(mat, 2, sf, "/"), 2))     # 期望 G1-G3 恢复 141.42 vs 141.42，G4 恢复 5.00x
```

当你检查完 PCA 没有离群污染、核对了批次分布、也理解了 `median-of-ratios` 和负二项离散度之后，下一步就是正式进入差异表达建模——**多个实验因素（配对、交互项、参考水平）如何写进设计矩阵，如何在有界样本里稳健收缩 $\log_2\text{FC}$ 而不滥用阈值，以及如何避开富集分析的背景雷区？** 这正是下一篇 [02. 差异表达建模：设计矩阵、效应收缩与通路富集](02-差异表达设计矩阵效应收缩与富集分析.md) 的核心。

---

## 6. 配套关键词与参考文献

### 本篇关联关键词卡片
* **Bulk 定量与标准化（本篇新增）**：[计数丰度、TPM 与 CPM 区分](../关键词库/转录组与多组学/计数丰度TPM与CPM区分.md) · [文库大小因子与组成偏差](../关键词库/转录组与多组学/文库大小因子与组成偏差.md) · [负二项离散度与 VST 变换](../关键词库/转录组与多组学/负二项离散度与VST变换.md)
* **前序与衔接**：[FastQC 与 fastp](../关键词库/格式与质控/FastQC与fastp.md) · [基因组坐标与 GFF3/GTF](../关键词库/格式与质控/基因组坐标与GFF3_GTF.md) · [分子 QTL 与组织细胞混杂](../关键词库/GWAS与Post-GWAS/分子QTL与组织细胞混杂.md)

### 参考文献
1. **Love MI, Huber W, Anders S (2014).** *Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2.* Genome Biology 15(12):550. DOI: [10.1186/s13059-014-0550-8](https://doi.org/10.1186/s13059-014-0550-8)
2. **Robinson MD, Oshlack A (2010).** *A scaling normalization method for differential expression analysis of RNA-seq data (TMM).* Genome Biology 11(3):R25. DOI: [10.1186/gb-2010-11-3-r25](https://doi.org/10.1186/gb-2010-11-3-r25)
3. **Soneson C, Love MI, Robinson MD (2015).** *Differential analyses for RNA-seq: transcript-level estimates improve gene-level inferences (tximport).* F1000Research 4:1521. DOI: [10.12688/f1000research.7563.2](https://doi.org/10.12688/f1000research.7563.2)
4. **Patro R, Duggal G, Love MI, Irizarry RA, Kingsford C (2017).** *Salmon provides fast and bias-aware quantification of transcript expression.* Nature Methods 14(4):417–419. DOI: [10.1038/nmeth.4197](https://doi.org/10.1038/nmeth.4197)
5. **官方工具与规范**：[DESeq2 Bioconductor Vignette](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html) · [tximport Vignette](https://bioconductor.org/packages/release/bioc/vignettes/tximport/inst/doc/tximport.html)
