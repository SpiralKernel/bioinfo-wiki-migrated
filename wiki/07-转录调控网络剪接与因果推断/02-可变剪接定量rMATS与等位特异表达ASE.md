---
title: "02. 可变剪接定量 rMATS 与等位特异表达 ASE"
topic: "07-转录调控网络剪接与因果推断"
order: 2
depth: "有效长度 PSI、外显子检验与 WASP 偏倚校正"
prerequisites: ["Bulk RNA-seq 定量、文库尺度标准化与样本探索", "FLAG 位运算与 CIGAR 和索引压缩"]
updated: "2026-12-17"
---

# 02. 可变剪接定量 `rMATS` 与等位特异表达 `ASE`

> **本篇定位**：很多基因在两组间总表达量（`DESeq2` `LFC ≈ 0`）纹丝不动，其实在暗中通过**外显子跳跃（`SE`）、互斥外显子或内含子滞留（`RI`）**彻底改写了蛋白结构域功能，或者顺式调控突变仅仅推高了父本/母本某一条染色体拷贝的转录（**等位特异表达 `ASE`**）。然而直接拿“包含读段除以总读段”算 $\Psi$ 会因有效连接长度不同系统高估包含率；做 `ASE` 若不去除短读段向参考基因组的**比对偏好（Reference Bias）**、不处理 Beta-二项过离散（Overdispersion），极易造出上千个假印记基因！本篇建立转录后剪接与等位定量的严谨工程标准。
> **读完你将能**：① 分清五大剪接事件（`SE / MXE / A5SS / A3SS / RI`）并手算 **`rMATS` 有效长度校正 $\Psi = 0.500$ vs 朴素计数高估 `0.667`** 的 `16.7` 个百分点真实落差；② 掌握事件级（`rMATS` / `MAJIQ` `LSV`）、外显子级（`DEXSeq`）与全长转录本比例（`SUPPA2` / `IsoformSwitchAnalyzeR`）的工具边界；③ 通过手算 $N=100, \text{ref}=60$（正态近似 $Z=2.00, P=0.0455$；精确二项 $P=0.0569$ vs **Beta-二项 $\rho=0.05 \implies \mathrm{SE}=0.1220, Z=0.82, P \approx 0.41\text{–}0.45$**）看懂过离散如何大幅放大零假设方差，并掌握 **`STAR --waspOutputMode`** 等位校验消除参考偏倚的标准流程。

---

## 1. 可变剪接五大经典类型与 $\Psi$（Percent Spliced In）有效长度归一化

真核前体 mRNA（pre-mRNA）剪接由三大核心类别拓展为五大经典事件：`SE`（外显子跳跃，真核动物中最常见）、`MXE`（互斥外显子）、`A5SS / A3SS`（可变 5'/3' 剪接供体/受体位点）以及 `RI`（内含子滞留，在植物与肿瘤剪接异常中尤为常见）（详参 [可变剪接 PSI 计算与有效长度归一化](../关键词库/调控与因果/可变剪接PSI计算与有效长度归一化.md)）。

### 1.1 为什么不能直接用 `I / (I + S)`？手算 `rMATS` 有效长度归一化

设想某外显子跳跃事件（`SE`）：包含亚型独有的有效支持比对长度（包括跨越上游-目标外显子接点、目标外显子体部及目标-下游外显子接点的有效窗口总和）为 $l_I$，而跳过目标外显子直接连接上下游的跳接（Skipping junction）有效长度为 $l_S$。由于**包含路径拥有更长的可比对目标空间**，同一分子拷贝数下包含读段天然会被抽样得更多！

因此 **`rMATS` 定义基于有效长度归一化的 $\Psi$**：

$$
\Psi = \frac{I / l_I}{I / l_I + S / l_S}.
$$

* **数值手算对比**：以假设有效长度为例（实际解析请始终使用 `rMATS` 输出表每行自带的 `IncFormLen` 与 `SkipFormLen`，按具体 `--readLength` 及选用 `JC` 或 `JCEC` 口径自动计算！）：设测得包含支持读段 $I = 40$、跳过支持读段 $S = 20$，对应有效长度 $l_I = 200\text{ bp},\; l_S = 100\text{ bp}$：
  * **正确有效长度校正**：密度分别为 $40/200 = 0.20$ 与 $20/100 = 0.20 \implies \Psi = \frac{0.20}{0.20 + 0.20} = \mathbf{0.500}$（两个亚型实际严格各占 `50%`！）；
  * **朴素计数错误算法**：$40 / (40 + 20) = \mathbf{0.667}$——**平白高估了 `16.7` 个百分点**！如果样本建库读长不同或跨事件比较，误差更会直接扭曲 $\Delta\Psi$ 排序！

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

在杂合个体（`Ref/Alt` 携带一个杂合编码 SNP）上，如果父母两条单倍型转录活性完全相同，理论上覆盖该 SNP 位点的参考等位基因读段 $C_{\text{ref}}$ 与变异等位基因读段 $C_{\text{alt}}$ 期望各占 **`50%`**。但实测中直接拿普通 `STAR` 输出统计 `ASE` 往往 90% 翻车在两座暗礁上（详参 [等位特异表达 ASE 与 WASP 比对偏倚](../关键词库/调控与因果/等位特异表达ASE与WASP比对偏倚.md)）：

### 3.1 暗礁一：参考基因组比对偏好（Reference Mapping Bias）
短读段比对器给**与参考序列一模一样（`Ref`）**的读段打满分，而携带 **`Alt` 等位基因**的读段天然带着至少 1 个错配扣分（甚至携带多 SNP/Indel 时扣分更多、多比对或丢弃！）——这会导致即便不存在任何生物学顺式调控，实测参考比例也会自动偏到 **`0.53–0.56`**，尤其重灾区是高变 `HLA` 区域和假基因旁系同源区间！
* **标准解药：`WASP`（van de Geijn et al., 2015）**（现已被原生集成进 **`STAR --waspOutputMode SAMtag`**！）：
  1. 针对每条跨过已知杂合 SNV（同参考版本的双等位 VCF）的已比对读段，枚举其在所跨位点上的等位翻转（Flip）组合并将虚拟序列重新比对回同一参考基因组；
  2. **只有在 `STAR` 等位重比对规则下，翻转副本仍唯一且落回完全匹配的外显子比对块（即 `SAM tag vW:i:1`）时，才保留该原始读段**；凡翻转后多映射、丢失或落点漂移（`vW:i:2..7`）一律剔除——从比对阶段彻底抹平参考偏倚！

### 3.2 暗礁二：普通二项检验在过离散下低估方差——为什么必须用 Beta-二项？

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
