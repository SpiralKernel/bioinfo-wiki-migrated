---
title: "可变剪接与等位基因特异性表达"
topic: "07-转录调控网络剪接与因果推断"
order: 2
depth: "有效长度 PSI、外显子检验与 WASP 偏倚校正"
prerequisites: ["Bulk RNA-seq 定量、文库尺度标准化与样本探索", "FLAG 位运算与 CIGAR 和索引压缩"]
updated: "2026-12-30"
aliases: ["可变剪接定量 rMATS 与等位特异表达 ASE"]
---

# 可变剪接与等位基因特异性表达

> 同一个基因在两组样本中的总表达量差不多，带有某个外显子的转录本占比却从 20% 变成了 60%。只看总量，就会漏掉这 40 个百分点的变化。

[剪接包含率 PSI](../关键词库/调控与因果/可变剪接PSI计算与有效长度归一化.md)关心转录本选择了哪种剪接形式。[等位基因特异性表达 ASE](../关键词库/调控与因果/等位特异表达ASE与WASP比对偏倚.md)关心同一个体中两份不同的等位基因各贡献了多少表达。两个比例的分母不同。

## 1. 可变剪接五大经典类型与 $\Psi$（Percent Spliced In）有效长度归一化

真核前体 mRNA（pre-mRNA）剪接由三大核心类别拓展为五大经典事件：`SE`（外显子跳跃，真核动物中最常见）、`MXE`（互斥外显子）、`A5SS / A3SS`（可变 5'/3' 剪接供体/受体位点）以及 `RI`（内含子滞留，在植物与肿瘤剪接异常中尤为常见）（详参 [可变剪接 PSI 计算与有效长度归一化](../关键词库/调控与因果/可变剪接PSI计算与有效长度归一化.md)）。

### 1.1 为什么不能直接用 `I / (I + S)`？手算 `rMATS` 有效长度归一化

以外显子跳跃（SE）为例，一种转录本保留中间的外显子，另一种把它跳过。一次测序只有在读段覆盖能区别这两种形式的位置时，才为某一方提供支持。两种形式能被这样识别的机会可能不同，用**有效长度** $l_I$ 和 $l_S$ 来表示。$I$ 和 $S$ 则是分别支持包含和跳过的读段数。

因此 **`rMATS` 定义基于有效长度归一化的 $\Psi$**：

$$
\Psi = \frac{I / l_I}{I / l_I + S / l_S}.
$$

* **数值手算对比**：以假设有效长度为例（实际解析请始终使用 `rMATS` 输出表每行自带的 `IncFormLen` 与 `SkipFormLen`，按具体 `--readLength` 及选用 `JC` 或 `JCEC` 口径自动计算！）：设测得包含支持读段 $I = 40$、跳过支持读段 $S = 20$，对应有效长度 $l_I = 200\text{ bp},\; l_S = 100\text{ bp}$：
  * 两边校正后的值分别是 $40/200=0.20$ 和 $20/100=0.20$，因此 $\Psi=0.20/(0.20+0.20)=0.50$。这是包含率的**估计值**，不意味着实际分子比例恰好各占一半。
  * 若直接用读段数求比例，得到 $40/(40+20)=0.667$，比校正后的估计高 16.7 个百分点。这个差距来自示例中两种形式的有效长度不同。

> **统计建模注意事项**：`rMATS-turbo` 在样本层面用似然比检验结合跨生物学重复的 **logit-normal** 层级变异性建模（注意默认 `--cstat 0.0001` 设定的是组间剪接差检验零假设阈值，与事后筛选 `FDR < 0.05` 且 **`|\Delta\Psi| ≥ 0.10`** 属于两步筛选，且一般要求每组平均支撑总读段数 `I + S ≥ 20`；此外 `-t paired` 指双端测序读段，若为配对个体设计需显式追加 `--paired-stats`）。

![可变剪接五类事件拓扑与 rMATS 有效长度校正 PSI=0.50 算例图](assets/07-02-splicing-types-and-psi-normalization.svg)

---

## 2. 剪接定量三大技术流派：事件中心、局部剪接变异与外显子用量

选错定量框架常导致上游明明有复杂剪接变化却完全跑空（详参 [剪接定量工具 rMATS 与 MAJIQ 及 DEXSeq](../关键词库/调控与因果/剪接定量工具rMATS与MAJIQ及DEXSeq.md)）：

| 分析引擎与代表工具 | 定量基本单位 | 核心建模与优势 | 适用场景与天然局限 |
|---|---|---|---|
| **经典二元事件模型（`rMATS-turbo`）** | `SE / MXE / A5SS / A3SS / RI` 二选一事件 | 明确输出 `JC`（仅跨接点）或 `JCEC`（含外显子内部读段），生物学解释最直观 | **短板**：高度依赖已有注释或固定 5 类模板，遇到同一基因座 **3+ 条并发多路径复杂剪接** 容易拆分失真 |
| **局部剪接变异图（`MAJIQ` / `LeafCutter`）** | `LSV`（单供体/受体分叉图）或内含子聚簇（Intron Cluster） | **`MAJIQ` 基于参考注释扩展未注释接点**，捕获隐匿外显子与多路径分叉；`LeafCutter` 无需完整转录本即可聚类 | `LeafCutter` 仅定量已切出内含子接点，对纯内含子滞留 `RI` 不敏感（需 `IRFinder-S` 补全） |
| **外显子差异用量（`DEXSeq`） / 亚型切换（`SUPPA2` + `IsoformSwitchAnalyzeR`）** | 外显子计数箱（Exon bin）或 `Salmon TPM` 推算亚型比例 | `DEXSeq` 在基因体水平直接用广义线性负二项检验外显子交互；`IsoformSwitchAnalyzeR` 串联评估 **NMD 降解与蛋白结构域丢失** | `SUPPA2` 严重受限于前端参考转录组质量，不完整注释下存在假亚型分配风险 |

![rMATS 经典二元事件 vs MAJIQ 多分支 LSV 与 DEXSeq 外显子交互对比图](assets/07-02-rmats-majiq-and-dexseq-comparison.svg)

---

## 3. 等位特异表达（`ASE`）：`WASP` 消除参考偏倚与 Beta-二项过离散控制

考虑一个二倍体个体，某个位点的两个等位基因不同。假设拷贝数相等、转录贡献相同，且两种读段被观测到的机会相同，覆盖该位点的读段就预期有一半来自参考等位基因。这个比例是很多次抽样的平均预期。哪怕没有真实差异，单次观察也很少恰好各占一半。参见[等位基因特异性表达](../关键词库/调控与因果/等位特异表达ASE与WASP比对偏倚.md)。

### 3.1 参考序列偏好如何影响比例

来自另一等位基因的读段可能因为多一个错配而更难定位。假如原本两边各有 50 条读段，最后保留 50 条与 40 条，参考一方的占比就变成了 $50/90\approx55.6\%$。这个数字是为说明原理构造的例子，实际偏差没有固定幅度。
* **标准解药：`WASP`（van de Geijn et al., 2015）**（现已被原生集成进 **`STAR --waspOutputMode SAMtag`**！）：
  1. 针对每条跨过已知杂合 SNV（同参考版本的双等位 VCF）的已比对读段，枚举其在所跨位点上的等位翻转（Flip）组合并将虚拟序列重新比对回同一参考基因组；
  2. `vW:i:1` 表示通过这项重新比对检查。其他状态可能涉及定位改变、无法唯一定位或未能完成比较等情形。这项检查针对的是由等位差异引起的定位偏好，不能排除所有测量偏差。

### 3.2 读段之间并非完全独立时，比例会波动得更大

即便去除了比对偏倚，真实 RNA-seq 数据在 PCR 扩增偏好、映射微扰动和跨个体剪接波动下依然存在显著**过离散（Overdispersion $\rho$）**，其方差远远大于纯理论二项分布 $N p(1-p)$：
* **手算对比算例**（以常见教学设定 $\rho = 0.05$ 为例）：设某杂合位点去重且经 `WASP` 过滤后总深度 $N = 100$，测得 $C_{\text{ref}} = 60,\; C_{\text{alt}} = 40$（表观比例 $\hat{p} = 0.60$，零假设 $p_0 = 0.50$）：
  1. **普通二项基准**（$\rho = 0$，零假设方差 `25`）：标准误 $\mathrm{SE}_{\text{Bin}} = \sqrt{\frac{0.5 \times 0.5}{100}} = \mathbf{0.0500} \implies$ 未作连续性校正的正态近似 **$Z = \mathbf{2.00}$**（对应正态近似双侧 $P = \mathbf{0.0455}$，而**精确双侧二项检验 $P = \mathbf{0.0569}$**——可见边界本身对口径极为敏感！）；
  2. **严谨 Beta-二项模型**（引入教学过离散 $\rho = 0.05$，等价对称先验 $\alpha=\beta=9.5$）：方差膨胀因子为 $1 + (N - 1)\rho = 1 + 99 \times 0.05 = 5.95$（计数方差增至 **`148.75`**），真实比例标准误大幅增宽为：
     $$
     \mathrm{SE}_{\text{BB}} = \sqrt{\frac{0.5 \times 0.5}{100}\times\bigl[1 + (100 - 1)\times 0.05\bigr]} = \sqrt{0.014875} = \mathbf{0.1220},
     $$
     此时正态近似 **$Z = \frac{0.10}{0.1220} = \mathbf{0.8199}$**（正态近似 $P = \mathbf{0.4123}$；精确 Beta-二项双侧尾概率 $P = \mathbf{0.4502}$）——**过离散大幅增宽了零假设方差与不确定度**！因此在单样本位点高深度或跨重复聚合检测时，需用过离散模型（如 **`MBASED` / `RASQUAL` / 跨个体 Beta-二项检验**）并控制 **`BH-FDR < 0.05`**，同时确保样本基因型先严格排除分型错误与双基因纯合混入。

![WASP 等位翻转消除参考基因组比对偏好及二项 Z=2.0 vs Beta-二项 Z=0.82 过离散图](assets/07-02-ase-ref-bias-wasp-and-betabinomial.svg)

---

## 4. 实战工作流模板：`rMATS-turbo` 剪接差异与 `STAR --waspOutputMode` + `ASEReadCounter`

```bash
# --- 模块 A：rMATS-turbo 基于 BAM 直接完成有效长度归一化 PSI 估计与重复间统计建模 ---
# 准备组1与组2各自含绝对路径的逗号分隔列表文件 b1.txt / b2.txt（确保同测序读长与建库链特异性参数匹配！）
rmats.py \
  --b1 b1.txt --b2 b2.txt \
  --gtf annotation.gtf \
  -t paired --readLength 150 --libType fr-firststrand \
  --nthread 16 --od rmats_out --tmp rmats_tmp

# 结果筛选示例（按列名检查 SE.MATS.JCEC.txt：FDR < 0.05、|IncLevelDifference| >= 0.10，且组 1 和组 2 平均支持总读段 (I+S) 均 >= 20！）
# 注：rMATS IncLevelDifference 定义为 组1均值 - 组2均值；不同事件（如 MXE）坐标列数不同，切忌死写硬编码列号而不看表头！
python3 - <<'PY'
import csv
with open('rmats_out/SE.MATS.JCEC.txt') as fin, open('SE.sig.txt', 'w') as fout:
    r = csv.DictReader(fin, delimiter='\t')
    w = csv.DictWriter(fout, fieldnames=r.fieldnames, delimiter='\t', lineterminator='\n')
    w.writeheader()
    for row in r:
        fdr, dpsi = float(row['FDR']), float(row['IncLevelDifference'])
        cov1 = [int(i) + int(s) for i, s in zip(row['IJC_SAMPLE_1'].split(','), row['SJC_SAMPLE_1'].split(','))]
        cov2 = [int(i) + int(s) for i, s in zip(row['IJC_SAMPLE_2'].split(','), row['SJC_SAMPLE_2'].split(','))]
        if fdr < 0.05 and abs(dpsi) >= 0.10 and sum(cov1)/len(cov1) >= 20 and sum(cov2)/len(cov2) >= 20:
            w.writerow(row)
PY

# --- 模块 B：STAR 原生 WASP 比对消除参考偏倚 + 去重 + GATK ASEReadCounter 精确计数 ---
# 1. 对同参考版本的单样本双等位杂合 SNP VCF（需建立索引）开启 STAR WASP 重比对过滤
STAR --runThreadN 16 \
  --genomeDir star_index \
  --readFilesIn sample_R1.fq.gz sample_R2.fq.gz --readFilesCommand zcat \
  --varVCFfile sample_het.vcf \
  --waspOutputMode SAMtag \
  --outSAMattributes NH HI AS nM vW \
  --outSAMtype BAM SortedByCoordinate \
  --outFileNamePrefix sample_wasp_

# 2. 先标记 PCR 重复（如 samtools markdup / picard MarkDuplicates，因为 -e '[vW] == 1' 本身仍会保留 duplicate 标记读段！）
#    再筛选 STAR 默认唯一比对 MAPQ=255（注意若上游设过其他 --outSAMmapqUnique 请同步）且通过 WASP 的读段 ([vW] == 1)
samtools view -@ 8 -b -q 255 -e '[vW] == 1' sample_wasp_markdup.bam > sample_wasp_clean.bam
samtools index sample_wasp_clean.bam

# 3. 统计每位点 Ref/Alt 读段计数（GATK 默认跳过已标记重复；显式用 COUNT_FRAGMENTS_REQUIRE_SAME_BASE 处理双端重叠碱基）
gatk ASEReadCounter \
  -R reference.fa \
  -I sample_wasp_clean.bam \
  -V sample_het.vcf \
  -O sample_ase_counts.tsv \
  --count-overlap-reads-handling COUNT_FRAGMENTS_REQUIRE_SAME_BASE \
  --min-mapping-quality 20 --min-base-quality 20
# 随后送入 R (VGAM / betabinomial / MBASED) 做个体或群体水平过离散检验与 BH-FDR 校正！
```

---

## 5. 配套关键词与参考文献

### 本篇关联关键词卡片
* **剪接定量与等位表达（本篇新增）**：[可变剪接 PSI 计算与有效长度归一化](../关键词库/调控与因果/可变剪接PSI计算与有效长度归一化.md) · [剪接定量工具 rMATS 与 MAJIQ 及 DEXSeq](../关键词库/调控与因果/剪接定量工具rMATS与MAJIQ及DEXSeq.md) · [等位特异表达 ASE 与 WASP 比对偏倚](../关键词库/调控与因果/等位特异表达ASE与WASP比对偏倚.md)
* **前序衔接**：[分子 QTL 与组织细胞混杂](../关键词库/GWAS与Post-GWAS/分子QTL与组织细胞混杂.md) · [FLAG 位运算与 CIGAR 和索引压缩](../关键词库/生信工程与数据库/FLAG位运算与CIGAR和索引压缩.md)

### 参考文献
1. **Shen S, Park JW, Lu ZX, et al. (2014).** *rMATS: robust and flexible detection of differential alternative splicing from replicate RNA-Seq data.* PNAS 111(51):E5593–E5601.
2. **van de Geijn B, McVicker G, Gilad Y, Pritchard JK (2015).** *WASP: allele-specific software for robust molecular quantitative trait locus discovery.* Nature Methods 12:1061–1063.
3. **Vaquero-Garcia J, Barrera A, Gazzara MR, et al. (2016).** *A new view of transcriptome complexity and regulation through the lens of local splicing variations (MAJIQ).* eLife 5:e11752.
4. **Anders S, Reyes A, Huber W (2012).** *Detecting differential usage of exons from RNA-seq data (DEXSeq).* Genome Research 22(10):2008–2017.
