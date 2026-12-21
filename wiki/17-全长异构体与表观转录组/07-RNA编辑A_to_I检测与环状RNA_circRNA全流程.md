---
title: "RNA 编辑 A-to-I 检测与环状 RNA circRNA 全流程"
topic: "17-全长异构体与表观转录组"
updated: "2026-12-21"
---

# `07｜RNA 编辑 A-to-I` 检测与环状 RNA `circRNA` 全流程

> **本篇定位**：在经典线性 mRNA 与 `m6A` 修饰之外，真核转录组还潜藏着两类体量巨大、却极易在常规 `RNA-seq` 管线中被当成“噪声”或“丢弃物”的非经典事件——由 **`ADAR1/2`** 催化、直接改写密码子或调控先天免疫的 **`A-to-I` RNA 编辑**，以及由**反向剪接（Back-splicing）**闭合、抗核酸外切酶降解的**环状 RNA（`circRNA`）**。前者最致命的陷阱是把种系 `SNP` 与 `Alu` 多比对伪影当成真编辑；后者最致命的陷阱则是把反转录模板切换与线性串联重复误当真环，且短读长永远看不清环内部的全长外显子剪接结构。本篇一次性打通两套可审计全流程。
>
> **前置衔接**：反转录模板切换（`RT-Switching`）机理见[第 02 篇](02-长读长转录本定性与剪接伪影SQANTI3_IsoQuant_FLAIR.md)；`m6A` 表观转录组与直接 RNA 测序见[第 05 篇](05-表观转录组MeRIPseq峰调用与Nanopore直接RNA_m6A单分子.md)。

---

## 一、`ADAR1/2` 介导的 `A-to-I` RNA 编辑机理与真假变异分离

腺苷脱氨酶 **`ADAR1`**（胞质 `p150` 与核内 `p110` 亚型）与 **`ADAR2`** 专一识别双链 RNA（`dsRNA`，在灵长类中绝大部分位于反向重复的 **`Alu` 元件**内，少数位于神经受体如 `GRIA2 Q/R` 位点的精细发夹结构中），将腺苷（`A`）脱氨转化为肌苷（**`I`**）。由于肌苷在氢键配对上模拟鸟苷（`G`），不仅核糖体将其按 `G` 翻译，**cDNA 建库时的反转录酶也会对着 `I` 补上 `C`**——因此 `RNA-seq` 比对回参考基因组时，**正链转录本上的真 `A-to-I` 编辑全部表现为 `A>G` 错配**（链特异性文库的负链转录本表现为 `T>C`）！

### 如何将真 `A-to-I` 编辑与四类“高仿伪影”彻底剥离？

| 伪影来源 | 混杂机理 | 必过工程审计红线 |
|---|---|---|
| **1. 种系/体细胞 DNA `SNP`** | 样本自身 DNA 原本就是 `G`，比对到参考基因组 `A` 同样显出 `A>G` | **金标准**：匹配同源 `WGS / WES`（DNA 处必须纯合 `A`，零 `G` 支持）；无配对 DNA 时须严滤 `dbSNP / gnomAD` 常见多态位点并核查 `A>G` 富集比 |
| **2. 读段末端与剪接边错配** | 短读长头尾 `5–10 bp` 易跨外显子悬空强行错配 | 在 **`REDItools2 / JACUSA2`** 中硬性裁除读段两端 `6–10 bp` 及距经典剪接位点 `≤ 4 bp` 的错配 |
| **3. `Alu` 重复区多比对陷阱** | 基因组含上百万个高相似 `Alu` 拷贝，来自拷贝 B 的读段贴错到拷贝 A 上制造假 `A>G` | 单点编辑检测必须要求唯一比对（`MAPQ ≥ 20` / `STAR --outFilterMultimapNmax 1`），严禁把多比对副记录混入计数 |
| **4. 链方向误判与非特异噪声** | 非链特异性文库无法区分正链 `A>G` 与反义链 `T>C` | 强烈推荐**链特异性 Total RNA-seq**；高质量人类样本 `Alu` 区内真编辑 `A>G` 应占全部 12 种错配类型的 **`> 70%–90%`**，若各种错配均匀分布则必为建库/比对故障！ |

---

## 二、全局编辑活性的无偏标尺：`Alu Editing Index (AEI)` 与手算算例

许多初学者用“某样本检出了多少个编辑位点（Number of Editing Sites）”去比较肿瘤与正常组织的 `ADAR1` 活性——这是极其危险的统计偏倚：**测序深度越高，跨过 `≥10×` 覆盖阈值的位点数就越多**，深度多 1 倍的对照组极易被误判为“RNA 编辑活性升高”！

**`Alu Editing Index`（`AEI`, Roth 等 *Nat Methods* 2019）** 定义为所有表达 `Alu` 区域内，全基因组所有腺苷位点上累计 `G` 碱基读段数占累计 `(A + G)` 总读段数的百分比（即深度加权平均编辑率）：
$$\text{AEI} = 100 \times \frac{\sum_{i \in \text{Alu}_A} N_{G,i}}{\sum_{i \in \text{Alu}_A} (N_{A,i} + N_{G,i})}$$

> [!TIP]
> **手算算例**：比较 `Sample_1`（`30M` 读段）与 `Sample_2`（`90M` 读段，但真实 `ADAR1` 活性完全相同）。
> - 按“深度 `≥20×` 且编辑率 `≥5%` 的位点数”统计：`Sample_2` 因深度翻 3 倍，检出 `18,400` 个位点，远高于 `Sample_1` 的 `6,200` 个（假阳性飙升 `3×`！）；
> - 改算 **`AEI`**：`Sample_1` 累计 `Alu` 腺苷读段 `4.0 × 10^6`，其中 `G` 读段 `6.4 × 10^4`，$\text{AEI}_1 = 1.60\%$；`Sample_2` 累计读段 `1.2 × 10^7`，`G` 读段 `1.92 × 10^5`，$\text{AEI}_2 = 1.60\%$——彻底消除测序深度混杂！同时应以 `C>T` 或 `A>C` 错配指数作为同源阴性对照（健康数据 `AEI_A>G` 应比 `AEI_C>T` 高出 `5–10×` 以上）。

---

## 三、环状 RNA（`circRNA`）：`BSJ` 反向剪接、假环排雷与长读长全长突破

常规剪接将上游外显子 `5'` 供体连到下游外显子 `3'` 受体（顺向剪接 `FSJ`）；**环状 RNA（`circRNA`）** 则通过**反向剪接（Back-splicing Junction, `BSJ`）**把下游外显子尾部折回连接到上游外显子头部，形成共价闭合环。由于没有 `3' poly(A)` 尾，**常规 `oligo-dT` 富集的 mRNA-seq 几乎完全漏测 `circRNA`**——必须使用**去核糖体 Total RNA-seq（`rRNA-depleted`）**，高置信发现实验更需搭配 **`RNase R`** 核糖核酸外切酶消化去除线性 RNA。

1. **三类高频“假环”与双引擎交叉验证**：
   * **反转录模板切换（`RT-Switching`）**：反转录酶遇到同向短重复序列（Direct Repeats）时跨段跳跃，凭空造出无经典 `GT-AG` 剪接信号的假 `BSJ`；
   * **基因组外显子串联重复（Tandem Duplication）**：DNA 层面原本就串联复制了 `Exon2–Exon3–Exon2–Exon3`，正常线性转录也会产生 `Exon3 → Exon2` 的“伪反向接头”，必须用 `RNase R` 消化抗性实验验证（真环抗消化，线性重复被降解）；
   * **双算法交叉 + 精确环/线比定量**：单用一款软件假阳性率可达 `20%–40%`，行业标准是联用原理正交的 **`CIRI2`**（Gao 等 *Briefings in Bioinformatics* 2018，基于 `BWA-MEM` 配对反向剪切信号 `PCC` + `GT-AG` + 双端片段构象 `PEM`）与 **`CIRCexplorer2`**（基于 `STAR` 嵌合比对 + 基因注释校准）取交集；定量时绝不能直接把 `BSJ` 读段数与线性 `FSJ` 裸比，因为一个环只有 **`1` 条 `BSJ`** 却对应线性转录本左右 **`2` 条侧翼 `FSJ`**，必须采用 **`CIRIquant`**（Zhang 等 *Nat Commun* 2020）标准化的环/线比公式：
     $$\text{Junction Ratio (JSR)} = \frac{2 \times \text{BSJ}}{2 \times \text{BSJ} + \text{FSJ}_{\text{left}} + \text{FSJ}_{\text{right}}}$$

2. **长读长突破短读“盲人摸象”天花板（`isoCirc / CIRI-long`）**：
   二代短读长（`150 bp`）只能卡在 `BSJ` 接头附近，**根本不知道环内部究竟保留了哪些外显子或内含子**（同一对 `BSJ` 坐标常衍生出多种内部可变剪接环异构体）。新一代长读长技术 **`isoCirc`**（Xin 等, *Nat Commun* 2021）与 **`CIRI-long`**（Zhang 等, *Nat Biotechnol* 2021）先用 `RNase R` 除线性 RNA，再利用环状模板执行**滚环反转录（Rolling-Circle Reverse Transcription）**合成串联多拷贝全长 cDNA，经 ONT/PacBio 测序后通过串联共识自纠错，**一举看清整条 `circRNA` 的精确全长内部外显子结构**！

---

## 四、实战代码：`REDItools2 / JACUSA2` RNA 编辑与 `CIRI2 / CIRIquant` 环状 RNA 流程

```bash
#!/usr/bin/env bash
set -euo pipefail

# === 1. A-to-I RNA 编辑检测：唯一比对 + REDItools2 严控末端与配对 DNA 过滤 ===
# ① STAR 链特异性比对（单点编辑分析严格限制唯一比对 --outFilterMultimapNmax 1）
STAR --runThreadN 16 --genomeDir ./star_hg38 \
  --readFilesIn rna_R1.fq.gz rna_R2.fq.gz --readFilesCommand zcat \
  --outFilterMultimapNmax 1 --alignSJoverhangMin 8 \
  --outSAMtype BAM SortedByCoordinate --outFileNamePrefix ./rna_uniq_
samtools index rna_uniq_Aligned.sortedByCoord.out.bam

# ② REDItools2 统计单碱基错配（-s 2 对应反向链特异性建库，-q/-bq 控比对与碱基质量，-S 仅保留有错配位点）
python reditools.py \
  -f rna_uniq_Aligned.sortedByCoord.out.bam \
  -r hg38.fa -s 2 -q 20 -bq 30 -S \
  -o reditools_rna.tsv

# ③ 若存在配对 DNA BAM，用 JACUSA2 call-2 直接做 RNA vs DNA 贝叶斯差异错配检测（一步剥离 SNP！）
java -Xmx16g -jar JACUSA2.jar call-2 -p 16 -m 20 -q 30 -c 10 \
  -f B -r jacusa_rna_vs_dna.out \
  wgs_dna.sorted.bam rna_uniq_Aligned.sortedByCoord.out.bam

# === 2. circRNA 检测与定量：BWA-MEM + CIRI2 与 CIRIquant ===
# ① BWA-MEM 对去核糖体 Total RNA-seq 执行局部比对（-T 19 为 CIRI2 官方推荐阈值）
bwa mem -t 16 -T 19 hg38.fa totalRNA_R1.fq.gz totalRNA_R2.fq.gz > totalRNA.sam

# ② CIRI2 鉴定反向剪接 BSJ（结合 GTF 注释与经典 GT-AG 信号）
perl CIRI2.pl -I totalRNA.sam -O ciri2_out.txt -F hg38.fa -A gencode.v44.gtf -T 16

# ③ CIRIquant 执行精确环/线比定量（config.yml 指定参考基因组、bwa/hisat2/stringtie 索引路径）
CIRIquant -t 16 -1 totalRNA_R1.fq.gz -2 totalRNA_R2.fq.gz \
  --config ciriquant_hg38.yml \
  -o ./ciriquant_sample1 -p sample1 --circ ciri2_out.txt --tool CIRI2
```

---

## 五、常见排障自查表与权威参考文献

| 异常现象 | 根因诊断 | 修复动作 |
|---|---|---|
| `REDItools2` 报出的“RNA 编辑”中 `A>G` 占比不到 `25%`，`C>T / G>A` 同样泛滥 | 未剔除种系 DNA `SNP`，或链特异性参数 `-s` 设反导致把反义链全看颠倒 | 核查建库链方向（`RSeQC infer_experiment.py`），接入配对 DNA（`JACUSA2 call-2`）并剔除 `dbSNP` |
| 处理组 `ADAR1` 敲降后，单点编辑位点数反而看似没变 | 敲降组测序深度偶然偏高，掩盖了整体编辑率的真实下降 | 弃用简单“位点总数”对比，统一计算无深偏倚的 **`Alu Editing Index (AEI)`** 及同源位点配对编辑率差 |
| `Total RNA-seq` 样本中 `CIRI2` 几乎检不出任何 `circRNA` | 实际送测的是 `oligo-dT` 富集的 `poly(A)` 文库，环状 RNA 在建库前已被洗脱殆尽 | 核对湿实验建库试剂盒；`circRNA` 挖掘必须采用 **`rRNA-depleted Total RNA-seq`**（或 `RNase R` 富集） |
| 候选 `circRNA` 跨外显子跨度极大且 `RNase R` 消化后信号完全消失 | 实为 `RT-Switching` 伪影、跨基因反式剪接或基因组外显子串联重复假环 | 必须以 **`CIRI2 ∩ CIRCexplorer2`** 双引擎取交集，对核心候选环执行 `RNase R` 抗性 qPCR 与 Sanger 跨接头测序验证 |

### 参考文献
1. **Roth SH, Levanon EY, Eisenberg E. (2019).** *Genome-wide quantification of ADAR adenosine-to-inosine RNA editing activity.* Nature Methods 16:1131–1138.
2. **Piechotta M, Naarmann-de Vries IS, Wang Q, Altmüller J, Dieterich C. (2022).** *RNA modification mapping with JACUSA2.* Genome Biology 23:115.
3. **Gao Y, Zhang J, Zhao F. (2018).** *Circular RNA identification based on multiple seed matching.* Briefings in Bioinformatics 19(5):803–810 (CIRI2).
4. **Zhang J, Chen S, Yang J, Zhao F. (2020).** *Accurate quantification of circular RNAs identifies extensive circular isoform switching events.* Nature Communications 11:90 (CIRIquant).
5. **Zhang J, Hou L, Zuo Z, et al. (2021).** *Comprehensive profiling of circular RNAs with nanopore sequencing and CIRI-long.* Nature Biotechnology 39:836–845.

---

## 延伸阅读与关联词卡

* [反转录模板切换假剪接 RT_Switching](../关键词库/全长异构体与表观转录/反转录模板切换假剪接RT_Switching.md)
* [长读长转录本定性与伪影筛查：SQANTI3、IsoQuant 与 FLAIR](02-长读长转录本定性与剪接伪影SQANTI3_IsoQuant_FLAIR.md)
