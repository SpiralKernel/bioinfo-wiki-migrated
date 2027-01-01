---
title: "RNA 融合信号和用药证据之间还差什么？"
aliases: ["临床 RNA 融合基因检测 Arriba / STAR-Fusion 与药物基因组学 PGx"]
topic: "21-肿瘤体细胞基因组与精准肿瘤"
updated: "2027-01-01"
---

# RNA 融合信号和用药证据之间还差什么？

> 读报告时，把“检测记录是什么”“作者怎样解释它”“是否有适用于这类患者的临床证据”分开。融合信号和药物基因组学信息可以同时出现在报告里，但它们回答的问题不同。

---

## 一、临床 RNA 融合基因检测原理：`STAR-Fusion` 与 `Arriba`

临床上利用双端 `RNA-seq` 从嵌合比对（Chimeric Alignments）捕获融合转录本，两大公认标杆引擎——**`STAR-Fusion`**（Haas et al., 2019）与 **`Arriba`**（Uhrig et al., 2021）——均以两类物理读段证据为基石：
1. **跨断点分裂读段（`Split Reads` / Junction Reads）**：单条读段自身被精准劈成两半，前半比对到 5' 伴侣基因外显子、后半跨越融合断点比对到 3' 伴侣基因外显子，可给出**单碱基精度断点坐标**；
2. **跨对读段（`Spanning Pairs` / Discordant Mate Pairs）**：同一双端片段的 `R1` 与 `R2` 分别完整落在断点两侧的两个不同基因上，虽不直接触碰断点，却提供独立的物理片段连接佐证（`Arriba` 还将两者进一步拆分为 `split_reads1 / split_reads2 / discordant_mates` 并给出 `high / medium / low` 置信分级）。

### 1.1 踢出三大假阳性融合（False-Positive Artifacts）
原始嵌合比对中超过 **95%** 都是假阳性，临床放行前必须经受三重清洗：
* **通读转录本（Read-throughs）**：同一染色体、同一转录链上相邻极近（通常 `< 100–400 kb`）的两个基因在正常组织中亦常因转录终止不完全发生顺式通读（如某些良性邻接嵌合），除极少数已知驱动事件外须默认过滤；
* **同源基因/假基因错比对（Homology / Pseudogene Artifacts）**：高度相似的旁系同源家族（如 `HLA`、`KRT`、`HBB/HBD`）或核糖体假基因极易制造跨基因假分裂读段，须依赖黑名单（`Arriba blacklist`）与断点两侧局部序列同源性过滤剔除；
* **反转录模板切换假象（RT Template Switching）**：建库反转录酶在高度表达基因或短微同源序列（`4–8 bp` Microhomology）处发生跳链，往往落在**非经典外显子剪接边界（Non-canonical splice sites）**且缺乏足够独立 `Spanning Pairs` 支撑。

---

## 二、临床可靶向性终审：阅读框（`In-frame`）与激酶结构域保留

![从 RNA 检出证据到功能和临床解释需要分别判断](assets/reading-21-result-interpretation.svg)

*先读第一行的观察事实，再检查报告对另外两个问题提供了什么依据。候选融合、蛋白功能与临床意义应分别说明。*

> [!CAUTION]
> **检出“融合名称” $\neq$ 可以开靶向药。**
> 哪怕 `Arriba` 报出 `confidence = high` 的 `EML4-ALK` 或 `ETV6-NTRK3`，临床报告签发前必须人工复核两项生物物理原则：
> 1. **是否保持正确阅读框（`In-frame`）**：如果 3' 伴侣基因（如 `ALK / NTRK / RET / ABL1`）发生移码（`Out-of-frame`）并在激酶区上游遭遇提前终止密码子，根本翻译不出完整激酶蛋白；
> 2. **功能激酶结构域（Tyrosine Kinase Domain）是否完整保留**：以经典 `EML4-ALK` 为例，断点必须位于 `ALK` 基因 **第 20 号外显子激酶结构域上游**（常见融合为 `EML4 exon 13 / 6` 接 `ALK exon 20`），使 5' `EML4` 的卷曲螺旋二聚化结构域驱动 3' `ALK` 激酶持续自磷酸化激活。若出现反方向 `ALK-EML4` 互惠融合且切丢了激酶催化区，属于**不可用药的非功能性副产物**。

---

## 三、药物基因组学（`PGx`）：星号等位基因（Star Alleles）与 `CYP2D6/2D7` 误区

肿瘤临床常用细胞毒药物与辅助用药的安全窗极窄：携带 **`DPYD`** 功能缺失变异的患者接受常规剂量 `5-FU / 卡培他滨` 可引发致命中性粒细胞减少与黏膜炎；**`UGT1A1*28/*6`** 显著增加伊立替康严重腹泻/骨髓抑制风险；**`TPMT / NUDT15`** 决定巯嘌呤类剂量；**`CYP2D6`** 则负责把前药他莫昔芬活化为活性代谢物 Endoxifen。

* **星号等位基因（Star Alleles）与定相（Phasing）**：`PGx` 不用单个 SNP 下结论，而是把同一条染色体上顺式连锁的多个变异打包定义为单倍型（如 `*1` 正常功能、`*4` 无功能、`*10` 降功能），再组成二倍体型（Diplotype，如 `*1/*4`）。**未定相的常规 VCF 严重误区**：若某患者同时检出两个杂合功能缺失变异，它们在顺式（同一条染色体 `*X/*1` $\implies$ 正常/中代谢）与反式（分居两条染色体 `*A/*B` $\implies$ **彻底慢代谢 PM**）的临床用药决策截然相反。

| 核心 PGx 基因 | 关键肿瘤相关药物 | 高风险星号等位 / 变异示例 | 主要临床风险与 CPIC 干预方向 |
|---|---|---|---|
| **`DPYD`** | 氟尿嘧啶（5-FU）、卡培他滨 | `*2A (c.1905+1G>A)`、`c.2846A>T`、`HapB3` | 致命骨髓抑制、重度腹泻与黏膜炎；活性分 `1.0–1.5` 减量 `50%`，`0–0.5` 禁用 |
| **`UGT1A1`** | 伊立替康（Irinotecan） | `*28`（TA7 重复）、`*6`（东亚高频） | 活性代谢物 SN-38 清除受阻致重度粒缺与腹泻；纯合 `*28/*28` 或 `*6/*6` 须降起始剂量 |
| **`TPMT / NUDT15`** | 6-巯基嘌呤（6-MP）、硫唑嘌呤 | `TPMT*3A/*3C`、`NUDT15*3`（东亚高频） | 严重且延迟性骨髓抑制；纯合无功能需降至标准剂量的 `10%` 或换药 |
| **`CYP2D6`** | 他莫昔芬（Tamoxifen）、镇痛药 | `*4`、`*5`（全删）、`*10`、`*36+*10`、`*2xN` | 慢代谢（PM）无法充分活化他莫昔芬（考虑芳香化酶抑制剂）；超快代谢（UM）慎用可待因/曲马多 |
* **生信最臭名昭著的硬骨头——`CYP2D6` 与高同源假基因 `CYP2D7`**：
  `CYP2D6` 紧邻序列一致性高达 **`> 94%`** 的无功能假基因 `CYP2D7`。常规短读 `BWA + GATK` 在该区域大量读段 `MAPQ = 0` 被丢弃或错配，更无法识别全基因缺失（`*5`）、多拷贝串联扩增（`*1x2 / *2x3`）以及 **`CYP2D6/CYP2D7` 杂交重组体**（如东亚人群高频的 **`*36+*10`** 串联杂交与欧洲高频 **`*68+*4`**）。因此 **`PharmCAT` 绝不直接拿普通 VCF 推断 `CYP2D6`**，而是强制要求先用专用结构分型工具 **`Aldy`（Numanagić et al., 2018）/ `PyPGx`（Lee et al., 2022）/ `Cyrius`** 从原始 `BAM` 深度与特异差异位点解出 `CYP2D6` 二倍体型，再导入 **`PharmCAT`** 对接 **`CPIC` 指南**（Caudle et al., 2020）翻译成标准代谢表型。

### 3.1 手算算例：`CYP2D6` 活性分（Activity Score, `AS`）到 CPIC 代谢表型映射
按 CPIC/DPWG 2020 统一共识：`*1/*2` 正常等位分值 = `1.0`；`*10`（东亚常见降功能） = `0.25`；`*9/*17/*41` = `0.5`；`*4/*5/*36` 无功能 = `0.0`。
* 若 `Aldy` 从 WGS BAM 检出某东亚患者为 **`CYP2D6 *10/*36+*10`**：
  * 左单倍型 `*10` 分值 = `0.25`；右单倍型为串联杂交 `*36`（`0.0`）+ `*10`（`0.25`）= `0.25`；
  * 总活性分 $\text{AS} = 0.25 + 0.25 = \mathbf{0.50}$ $\implies$ 落入 `0 < AS ≤ 1.0` 区间，判定为 **中间代谢型（IM, Intermediate Metabolizer）**。（表型划档：`AS = 0` 为 **PM 慢代谢**；`0 < AS ≤ 1.0` 为 **IM 中代谢**；`1.25 ≤ AS ≤ 2.25` 为 **NM 正常代谢**；`AS > 2.25` 如 `*1/*2x3` 为 **UM 超快代谢**）。

---

## 四、实战 CLI 代码：`STAR + Arriba` 融合检测与 `Aldy + PharmCAT` 临床 `PGx` 流水线

```bash
# 1. STAR 启用 Arriba 官方推荐嵌合比对参数（关键：chimOutType WithinBAM HardClip）
STAR --runThreadN 16 --genomeDir star_idx/ \
  --readFilesIn tumor_R1.fq.gz tumor_R2.fq.gz --readFilesCommand zcat \
  --outSAMtype BAM Unsorted --outSAMunmapped Within --outBAMcompression 0 \
  --outFilterMultimapNmax 50 --peOverlapNbasesMin 10 --alignSplicedMateMapLminOverLmate 0.5 \
  --alignSJstitchMismatchNmax 5 -1 5 5 --chimSegmentMin 10 \
  --chimOutType WithinBAM HardClip --chimJunctionOverhangMin 10 \
  --chimScoreDropMax 30 --chimScoreJunctionNonGTAG 0 --chimScoreSeparation 1 \
  --chimSegmentReadGapMax 3 --chimMultimapNmax 50 --outFileNamePrefix sample_

# 2. Arriba 检测融合并同步注释阅读框 (reading_frame) 与保留的激酶蛋白结构域 (-p)
arriba -x sample_Aligned.out.bam \
  -o sample_fusions.tsv -O sample_fusions.discarded.tsv \
  -a GRCh38.fa -g gencode.v44.gtf \
  -b blacklist_hg38_GRCh38_v2.4.0.tsv.gz \
  -k known_fusions_hg38_GRCh38_v2.4.0.tsv.gz \
  -t known_fusions_hg38_GRCh38_v2.4.0.tsv.gz \
  -p protein_domains_hg38_GRCh38_v2.4.0.gff3
```

```bash
# 3. 药物基因组学 PGx：先用 Aldy 从 WGS BAM 解出含拷贝数/杂交的 CYP2D6，再交由 PharmCAT 统一出 CPIC 报告
aldy genotype -p wgs -g CYP2D6 -o patient01_cyp2d6.aldy patient01_germline.bam

# 将 Aldy 结果转写为 PharmCAT 外部调用表 outside_calls.tsv（制表符分隔: CYP2D6\t*10/*36+*10）后运行：
pharmcat_vcf_preprocessor -vcf patient01_germline.vcf.gz -refFna GRCh38.fa \
  -refVcf pharmcat_positions.vcf.bgz -o prep_out/

pharmcat -vcf prep_out/patient01_germline.preprocessed.vcf.bgz \
  -po outside_calls.tsv -o pharmcat_out/ --reporter-title "Patient01_PGx_CPIC"
```

---

## 五、临床融合检测与 `PGx` 高频问题汇总 & 参考文献

| 临床 / 生信警报场景 | 根因排查 | 工程修正方案 |
|---|---|---|
| `STAR` 跑完后 `Arriba` 输出空表且无任何嵌合读段 | `STAR` 漏加 `--chimSegmentMin 10` 与 `--chimOutType WithinBAM HardClip`，嵌合记录未写入 BAM | 严格按 `Arriba` 官方参数模板重跑 `STAR`，避免使用默认的仅输出 `Chimeric.out.junction` 模式 |
| 临床样本检出 `ALK / RET` 融合，但患者口服 TKI 毫无应答 | 报告只写了基因对名称，未核查 `reading_frame = in-frame` 及 `retained_protein_domains` 是否包含激酶区 | 强制审查 `Arriba` 的 `reading_frame`、`retained_protein_domains` 列及 `draw_fusions.R` 断点结构域图 |
| `PharmCAT` 报 `CYP2D6` 未调用或东亚患者大量错判为普通 `*10/*10` | 直接用普通短读 VCF 忽略了 `CYP2D7` 假基因串扰与 `*36+*10` 杂交/拷贝数变异 | 必须由 `Aldy / PyPGx / Cyrius` 直接从 `BAM` 完成 `CYP2D6` 结构分型后经 `-po` 传入 `PharmCAT` |
| 用纯肿瘤样本 VCF 跑 `PharmCAT` 导致 `DPYD / TPMT` 误报纯合慢代谢 | 肿瘤体细胞染色体 `LOH` 删掉了正常等位基因，掩盖了患者真实的种系肝脏代谢基因型。 | **`PGx` 必须使用正常对照（外周血/口腔拭子种系 DNA）**，严禁拿存在大尺度 LOH 的肿瘤组织替代。 |

### 参考文献
1. **Uhrig S, Ellermann J, Walther T, et al. (2021).** *Accurate and efficient detection of gene fusions from RNA sequencing data (Arriba).* Genome Research 31(3):448–460.
2. **Haas BJ, Dobin A, Li B, et al. (2019).** *Accuracy assessment of fusion transcript detection via read-mapping and de novo fusion transcript assembly-based methods (STAR-Fusion).* Genome Biology 20:213.
3. **Sangkuhl K, Whirl-Carrillo M, Whaley RM, et al. (2020).** *Pharmacogenomics Clinical Annotation Tool (PharmCAT).* Clinical Pharmacology & Therapeutics 107(1):203–210.
4. **Numanagić I, Malikić S, Ford M, et al. (2018).** *Allelic decomposition and exact genotyping of highly polymorphic and structurally variant genes (Aldy).* Nature Communications 9:828.
5. **Lee SB, Shin JY, Kwon NJ, Kim C, Seo JS (2022).** *ClinPharmSeq: A targeted sequencing panel for clinical pharmacogenetics implementation (PyPGx).* PLOS One 17(11):e0277112.
6. **Caudle KE, Sangkuhl K, Whirl-Carrillo M, et al. (2020).** *Standardizing CYP2D6 genotype to phenotype translation: consensus recommendations from CPIC and DPWG.* Clinical and Translational Science 13(1):116–124.

> [!question]- 同一个基因名出现在两份报告里，就意味着可以套用相同结论吗？
> 基因名只提供部分信息。具体变化、证据来源和适用人群都可能不同，个人用药需要由诊疗团队评估。

延伸阅读　[美国国家癌症研究所关于生物标志物检测的说明](https://www.cancer.gov/about-cancer/treatment/types/biomarker-testing-cancer-treatment)

相关基础　[从六个样本读懂一张结果表](../00-公共基座/实验设计与统计基础/从六个样本读懂一张结果表.md)

相关文章　[TMB、MSI 和 HRD 分别在描述什么？](05-临床肿瘤免疫标志物TMB_MSI与HRD临床基因疤痕.md)
