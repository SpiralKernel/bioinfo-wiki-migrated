---
title: "HLA 高多态分型：OptiType / arcasHLA 与等位缺失 LOHHLA"
topic: "19-免疫信息学与适应性免疫组库"
updated: "2026-12-20"
---

# `01｜HLA 高多态分型`：`OptiType / arcasHLA` 与等位缺失 `LOHHLA`

> **本篇定位**：人类 6 号染色体短臂（`6p21.3`）上的 **`HLA` 复合体**是人类基因组中多态性最极端的区域（已登记超过三万种等位基因！）。如果把全外显子组（`WES`）或 `RNA-seq` 读段直接比对到单条线性 `GRCh38` 参考，大批真正携带病人自身特异 `HLA` 分子的读段会因为错配超过阈值被残忍扔成 `Unmapped`！然而只要 `HLA` 分型错了一位（例如将 `HLA-A*02:01` 错猜成 `HLA-A*02:07`），下游全部新抗原疫苗设计全盘失效；更致命的是，就算你外周血算对了 6 个 `HLA`，肿瘤细胞自身早就通过拷贝数缺失撕掉了那根递呈条带！

---

## 一、为什么免疫学强制要求 **`4-digit`（双字段）蛋白级精准分型**？

`HLA` 命名如 **`HLA-A*02:01:01:01`** 共有四个字段：前两位（`02`, 2-digit）仅代表血清学粗分大类；第二字段 **`02:01`（`4-digit` / 2-field）精确决定组成抗原结合沟槽的氨基酸蛋白全序列**！仅仅相差 1–2 颗氨基酸（例如 `A*02:01` vs `A*02:07`），多肽结合凹槽锚定口袋（Pocket B/F）的理化亲和谱就截然不同——因此一切新抗原预测、器官移植配型与自身免疫关联研究均严卡 **`4-digit` 高分辨率**（图 19-01-1）：

![HLA高多态位点致GRCh38单参考错失比对与OptiType整数线性规划4-digit分型框架](assets/19-01-hlapolymorphism-and-optitype-ilp.svg)

1. **`OptiType`（Szolek 等, *Bioinformatics* 2014）——`MHC I` 类 `4-digit` 基准金标**：
   * 彻底绕过单线性参考比对，先将读段全面映射到全部已知主要与次要 `HLA` 等位基因多参考全集构建命中矩阵（覆盖 `WES / WGS / RNA-seq`）。
   * 随后建立 **整数线性规划（`ILP`, Integer Linear Programming）** 模型：在每个基因座（`HLA-A`, `HLA-B`, `HLA-C`）强制只允许选出 `1–2` 个合理解释等位基因（纯合选 1、杂合选 2）的组合约束下，最大化能够唯一或协同解释掉全部实测读段的总命中数，准确度长期稳居同类前列。
2. **拓展至 `MHC Class II`（`HLA-DRB1 / DQB1 / DPB1`）与极速转录组工具**：
   * **`arcasHLA`（Orenbuch 等 2019）**：专为海量标准 **`RNA-seq`** 设计——从已比对 `.bam` 直接抽取 6 号染色体区域及未比对读取，联合 EM 最大期望算法极速推断 `Class I + II` `4-digit` 型别；
   * **`HLA-HD` / `HLA*LA`（图比对）**：在同时覆盖 `WES/WGS` 的 `Class I & II` 及解决长旁系同源假基因（如 `HLA-H / DRB` 假基因串扰）方面高度稳健。

---

## 二、肿瘤最狡猾的隐身术：`LOHHLA`（McGranahan 等, *Cell* 2017）等位特异缺失

临床外周血（`Blood Normal`）测出来的 `HLA-A*02:01` 与 `HLA-A*24:02` 整整齐齐摆在档案里——于是医生按 `A*02:01` 设计了一套针对强抗原突变的新抗原治疗或免疫检测。结果病人完全毫无反应！为什么？因为 **肿瘤细胞在面对强效 T 细胞追杀时，发生体细胞染色体片段拷贝数丢失，单方面撕掉了负责递呈那个强新抗原的 `HLA-A*02:01` 亲本等位基因，只保留下完全不递呈该抗原的 `A*24:02`！（`HLA Loss of Heterozygosity, HLA LOH`）**（图 19-01-2）：

![LOHHLA（McGranahan Cell 2017）捕获约40%非小细胞肺癌肿瘤通过单等位基因拷贝缺失逃避CD8 T细胞追杀](assets/19-01-lohhla-allele-specific-loss.svg)

* **为什么常规全基因组 `CNV` 工具（`FACETS / CNVkit`）看不出 `HLA` 失衡？**
  * 因为标准 `CNV` 工具是先把肿瘤短读硬贴回单条标准 `GRCh38` 参考，在超高多态的 `HLA` 杂合区间两个亲本等位差异极大，比对不均匀或总覆盖看似还有 `1+1` 甚至 `0+2` 拷贝中性杂合缺失（`cnLOH`：看似总深度还是 `2` 拷贝，其实已经变成了 `2` 份 `A*24:02` + **`0` 份 `A*02:01`！**）。
* **`LOHHLA`（McGranahan 等, *Cell* 2017）破解法与实证警示**：
  * `LOHHLA` 直接借病人正常血配对先定好的个体化 `4-digit` 双亲本等位序列各自当作独立参考序列（Pairwise Patient-Specific Alignment），统计落到亲本 A vs 亲本 B 多态错配位点上的特异读段覆盖比（`LogR` 与 `BAF`），经肿瘤纯度与倍性校正后精确判定哪一条具体 `HLA` 等位基因拷贝数已塌缩归零！
  * **震撼发现**：McGranahan 等发现高达 **约 `40%` 的非小细胞肺癌（`NSCLC`）** 存在 `HLA Class I LOH`，且常呈现为后期免疫选择压力驱动下的 **亚克隆扩增**——未通过 `LOHHLA` 校验就强行用已丢弃等位呈递的新抗原靶点纯属射向空气的空靶！

---

## 三、常见免疫基因分型工程避坑清单（图 19-01-3）

![免疫分型工程核查表：WES外显子覆盖深浅、RNAseq表达下调假象与长读长定相金标](assets/19-01-hla-typing-qc-pitfalls.svg)

1. **小心拿肿瘤样本的 `RNA-seq` 直接做 `HLA` 定型**：许多肿瘤细胞为了广谱逃逸会整体甲基化关掉 `MHC Class I` 表达或单侧沉默某条 `HLA` 转录本——只看 `RNA-seq` 极易把原本“基因层还在、只是暂被表观沉默”或`LOH` 失衡的杂合双等位误判成纯合；**DNA 种系基因型务必以配对正常外周血（Normal WES/WGS）为准**，而 `RNA-seq` 用以确认 **肿瘤究竟还在表达哪些等位**！
2. **三代长读长定相分型（`PacBio HiFi / ONT`）**：当短读覆盖不足以解开外显子 2/3 之间顺式相位时，全长长读长一次跨过全 `HLA` 基因彻底达成 `6–8 digit` 完美无歧义定相分型。

---

## 四、数学直观：为什么 `LOHHLA` 不能仅看总深度而必须对双亲等位做纯度校准？

设肿瘤样本纯度为 $\rho$，该 `HLA-A` 基因位点总绝对拷贝数为 $CN_T = n_A + n_B$（对应等位 `A*02:01` 与 `A*24:02`）。当肿瘤通过拷贝中性杂合缺失 **`cnLOH`** 彻底丢失 `A*02:01`（即 $n_A = 0, n_B = 2$）而仅残存正常对照细胞携带 $(1, 1)$ 时：
* **肿瘤相对总覆盖比（`LogR`）**：总平均绝对拷贝 $\rho(0+2) + (1-\rho)(1+1) = 2$ 与正常参考丝毫相等（$\text{LogR} = \log_2(2/2) = \mathbf{0}$），标准 `CNV` 分段算法彻底瞎眼！
* **`LOHHLA` 双亲独立特异覆盖比（`BAF / Copy Ratio`）**：在患者双亲仅有的差异错配单核苷酸位置上，来自 `A*02:01` 亲本的读段理论期望比例缩至 $\frac{\rho \cdot 0 + (1-\rho) \cdot 1}{2} = \frac{1-\rho}{2}$（纯度 $\rho = 80\%$ 时仅剩 **`10%`**），而 `A*24:02` 则飙升至 $\frac{\rho \cdot 2 + (1-\rho) \cdot 1}{2} = \mathbf{90\%}$！再代入估算后的纯度与倍性，即可精确检验 $n_A \to 0$ 的单侧物理归零。

---

## 五、实战代码流程：`OptiType / arcasHLA` 精准分型与 `LOHHLA` 逃逸检测

```bash
# 1. OptiType：使用正常对照 WES 双端 FASTQ 先经 Razers3 过滤捕获 HLA 读段，转回 FASTQ 后跑 ILP 分型
razers3 -i 95 -m 1 -dr 0 -o normal_hla_R1.bam hla_reference_dna.fasta normal_R1.fq.gz
razers3 -i 95 -m 1 -dr 0 -o normal_hla_R2.bam hla_reference_dna.fasta normal_R2.fq.gz
samtools bam2fq normal_hla_R1.bam > normal_hla_R1.fq
samtools bam2fq normal_hla_R2.bam > normal_hla_R2.fq
OptiTypePipeline.py -i normal_hla_R1.fq normal_hla_R2.fq --dna -v -o optitype_out/

# 2. arcasHLA：从肿瘤配对 RNA-seq BAM 极速抽提并核查 Class I + II 等位是否仍正常转录表达
arcasHLA extract --threads 8 --paired tumor.rna.bam -o arcas_tmp/
arcasHLA genotype arcas_tmp/tumor.extracted.1.fq.gz arcas_tmp/tumor.extracted.2.fq.gz \
  -g A,B,C,DRB1,DQB1,DPB1 -t 8 -o arcas_out/

# 3. LOHHLA：代入 OptiType 产出的病人专属 4-digit 基因型及 PURPLE/ASCAT 纯度倍性文件检测单臂缺失
Rscript LOHHLAscript.R \
  --patientId PATIENT01 --outputDir lohhla_out/ \
  --normalBAMfile normal.wes.bam --tumorBAMfile tumor.wes.bam \
  --hlaPath optitype_patient01_4digit.txt \
  --HLAfastaLoc hla_all_classI.fasta \
  --CopyNumLoc purple_purity_ploidy_solutions.txt \
  --mappingStep TRUE --minCoverageFilter 10
```

---

## 六、免疫分型与等位缺失排障诊断对照表

| 报错或结果可疑情形 | 排查根因 | 处理建议 |
|---|---|---|
| **正常血报告 `HLA-A*02:01` 纯合，但患者所属族群该纯合频率极大偏低** | 捕获探针或该外显子测序深度不足（`< 15–20×`）引发的等位 dropout 假纯合 | 检查 `HLA-A` 外显子 2/3 实际平均深度；调宽 `razers3` 错配容限或换 `HLA-HD` 复核 |
| **正常血是双等位杂合，而肿瘤 `RNA-seq (arcasHLA)` 只报出一个等位** | 未必是真发生了基因组 `LOH`——很可能是另一侧等位发生 **表观甲基化转录沉默** | 用配对肿瘤 `DNA` 跑 `LOHHLA` 验真物理拷贝；即便只是表观沉默，该通路同样已无法呈递抗原 |
| **`LOHHLA` 报出两侧等位均有 `p < 0.01` 显著失衡但拷贝数都大于 `1.5`** | 全基因组高度四倍体（`WGD` 导致如 `1+3` 拷贝失衡而非 `0+2` 完全归零） | 检查 `HLA_type1copyNum_withBAFBin` 是否真接近 `0`（`< 0.5` 方宣判物理完全丢光呈递槽） |

---

## 关联关键词卡

* [HLA高多态与OptiType四位点ILP分型](../关键词库/免疫信息学与免疫组库/HLA高多态与OptiType四位点ILP分型.md)
* [RNAseq_HLA分型arcasHLA与HLA_HD](../关键词库/免疫信息学与免疫组库/RNAseq_HLA分型arcasHLA与HLA_HD.md)
* [肿瘤免疫逃逸LOHHLA等位拷贝缺失](../关键词库/免疫信息学与免疫组库/肿瘤免疫逃逸LOHHLA等位拷贝缺失.md)