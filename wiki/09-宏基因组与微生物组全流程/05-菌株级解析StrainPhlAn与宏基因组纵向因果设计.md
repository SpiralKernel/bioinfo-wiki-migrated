---
title: "05. 菌株级解析 StrainPhlAn 与宏基因组纵向因果设计"
topic: "09-宏基因组与微生物组全流程"
order: 5
depth: "StrainPhlAn4 vs inStrain popANI、pN/pS、SpiecEasi 共现与 MaAsLin2 纵向模型"
prerequisites: ["02. 宏基因组质控、去宿主与物种分类 Kraken2 和 MetaPhlAn4", "03. 宏基因组组装、分箱 MAGs 与 CheckM2 质量评估", "表观（ATAC/ChIP/甲基化）、蛋白、代谢与微生物组定量边界"]
updated: "2026-12-17"
---

# 05. 菌株级解析 `StrainPhlAn` 与宏基因组纵向因果设计

> **本篇定位**：两个病人肠道里都有 *Bacteroides vulgatus*，或者妈妈与新生儿、粪菌移植（FMT）供体与受体都检出了同一个细菌物种——**这到底是不是真正发生了母婴/供体同一菌株跨宿主传播定植，还是两个人都各自原本就带着不同遗传背景的“同名异株”？** 此外在时间纵向队列里，“把同一个人不同天采集的 `6` 次样本直接混在一块算普通 Wilcoxon 检验”、“直接对物种相对百分比表算 Pearson 相关画出满屏红蓝‘互作网络’”，更是评审阶段最易被一眼打回的两大统计灾难！本篇攻克菌株级追踪、稀疏网络推断与纵向混合效应设计。
> **读完你将能**：① 区分标记基因共识流 **`StrainPhlAn4`** 与全基因组群体等位法 **`inStrain`**，手算阐明 **`popANI`（容忍主次等位频率翻转，`>99.999%` 定株！） vs `conANI`** 区别及种内 **`pN/pS`** vs 种间 `dN/dS`；② 识破组成封闭导致的 **Pearson 假负相关共现网**，掌握 **`SpiecEasi / SparCC`** 对数比稀疏协方差原理；③ 掌握纵向重复队列 **`MaAsLin2 / LinDA` 混合效应 `(1 | Subject)` 防伪重复（Pseudoreplication）** 与 FMT 供体菌株定植率定量追踪。

---

## 1. 菌株传播追踪：`StrainPhlAn4` 共识树 vs `inStrain popANI`

物种水平（`95% ANI`）里同一个种往往包含基因含量与表型大相径庭的不同菌株（`>99%–99.99%` 微差异）。要判定跨个体或时间前后是否为同一克隆株（Strain transmission），业界有两套互补金标准引擎（详参 [菌株追踪 StrainPhlAn4 与 inStrain 的 popANI 区别](../关键词库/宏基因组/菌株追踪StrainPhlAn4与inStrain的popANI区别.md)）：

1. **核心标记基因共识法——`StrainPhlAn4`（Blanco-Míguez et al., 2023）**：
   直接利用第 02 篇 `MetaPhlAn4` 产出，抽取每个样本中某靶标菌所有单拷贝核心标记基因的读段主等位碱基拼出“共识多序列比对（MSA）”，构建最大似然系统发育树。通常以样本间标准化系统发育遗传距离 **`nGD`（normalized Genetic Distance，比如同类参考基准常设 $< 0.03–0.05$ 或同种内第 5 百分位极限阈）** 作为是否共享同一菌株的判定门槛（需样本对该菌有足够标记覆盖深度，一般至少需 `~2–5×` 以上才能保真提取大多数标记）。
2. **全基因组群体等位法——`inStrain`（Olm et al., 2021）**：
   将各样本读段回帖到第 03 篇生成的去冗余代表基因组（`dRep MAGs`）库上，对每个共有覆盖达标位点（常卡 `≥ 5×` 深度与最低比较基因组广度如 `≥ 50%`）严格区分两种平均核苷酸一致度：
   * **`conANI`（Consensus ANI）**：只看每个位点各自频率最高的主等位（Major allele）一模一样才算一致；
   * **`popANI`（Population ANI）**：**只要两个样本在这个位点上存在至少一个相同的共有有效等位基因（即两群体存在重叠等位），就算一致！**
   * **经典 100 kb 算例（假定两样本共有位点均已通过最低深度、频率及测序错误过滤）**：设 `inStrain` 在供体与受体间比较 `100,000 bp` 达标碱基：其中 `99,995` 位点纯合一致，另外 **`5` 个未定相位双态位点**仅发生主次等位频率翻转（供体 `60% A / 40% C` vs 受体 `45% A / 55% C`）。
     * 按严苛 **`conANI`**：`5` 个位点主等位不同 $\implies$ `99,995 / 100,000 = 99.995%`；
     * 按群体 **`popANI`**：这 `5` 个位点存在重叠共享等位 (`A` 与 `C`) $\implies$ `0` 处等位集合互斥差异 $\implies$ **`100.000%`（$> 99.999\%$ 示例研究判据——注：在 100 kb 尺度上严格 `> 99.999%` 意味着零互斥差异位点；高 `popANI` 强有力地支持两样本共享同一菌株，但要真正确立“供体到受体定植传播”，仍须联合移植前受体基线无该株、背景对照排除环境共有以及足够比较基因组广度！）**。
   * **种内微多样性与选择压力**：`inStrain profile -g` 给出**单样本内部**每基因的非同义/同义多态位点比例（按机会位点校正的 **`pNpS_variants`**）以及相对于参考序列固定替代的 **`dNdS_substitutions`**；注意与专题六第 06 篇跨物种系统发育树上的 **`dN/dS`** 区分！

![StrainPhlAn4共识树nGD与inStrain popANI容忍主次等位翻转(>99.999%示例)vs conANI(99.995%)对比图](assets/09-05-strainphlan-vs-instrain-popani-vs-conani.svg)

---

## 2. 菌群共现网络：`Pearson` 组成伪相关陷阱 vs `SpiecEasi / SparCC`

拿到一张微生物丰度表后，很多人直接拿 `cor(df)` 算两两细菌之间的相关性并画出“生态互作网络图”，认为负相关就是竞争抑菌、正相关就是共生互利——这在微生物组里犯了双重大忌（详参 [菌群共现网络 SparCC_SpiecEasi 与组成伪相关](../关键词库/宏基因组/菌群共现网络SparCC_SpiecEasi与组成伪相关.md)）：
* **纯数学制造的组成虚假相关**：受限于比例总和恒为 `1`（专题四第 05 篇单纯形封闭效应），哪怕自然界 `5` 种细菌绝对数量彼此完全独立（真实相关性 $= 0$），在归一化比例后算 Pearson 相关不但会出现大量虚假负边，其余非优势菌之间还会互相制造显著虚假**正边**！（下方概念图左盘展示了 32 个独立组合样本在 `r < -0.5` 筛选出的 4 条负假边，右盘标出构造的零连边真值对照，提醒读者勿被相对相关图形迷惑！）
* **对数比稀疏网络引擎（`SpiecEasi` vs `SparCC`）与生物学边界**：
  * **`SparCC`**（Friedman & Alm, 2012）基于对数比方差矩阵迭代估计成分间**边际相关性（Marginal correlation）**，需另配合重抽样（Bootstrap）伪 $P$ 值检验与低流行度预过滤；
  * **`SpiecEasi`**（Kurtz et al., 2015）先做 **`CLR` 对数比变换（保留 $D$ 个坐标且各样本行和为 0，有效自由度为 $D-1$）**，再依据参数 `method = "glasso"`（估计稀疏精度矩阵 / 逆协方差矩阵）或 `method = "mb"`（Meinshausen–Bühlmann 邻域选择）推断条件独立图；实际工程中还须报告零值替换方法、网络边稳定性选择（`StARS`）以及重复受试者的重抽样单位；
  * **铁律**：哪怕是 `SpiecEasi` 输出的条件独立边，**在本质上仍只是横断面统计学共现（往往共同响应宿主膳食、肠道 pH 或病程），绝不能无依据等同于实验室共培养证实的“代谢互喂或直接拮抗杀伤关系”！**

![单纯形封闭随机相对丰度下Pearson产生虚假负相关边(r<-0.5) vs 无假边的构造稀疏网络真值对照图](assets/09-05-cooccurrence-pearson-trap-vs-spieceasi.svg)

---

## 3. 纵向重复采样队列统计防线：`MaAsLin2 / LinDA` 混合效应与 FMT 定植动力学

在药物干预前后、母婴第 `0/7/30/180` 天随访、或者 FMT 治疗随访队列中，每个受试者被连续采了多次样本（详参 [纵向队列混合效应 MaAsLin2 防伪重复设计](../关键词库/宏基因组/纵向队列混合效应MaAsLin2防伪重复设计.md)）：
* **最大统计红线——伪重复（Pseudoreplication）**：假设队列仅有 **`10` 位患者（5 例应答 vs 5 例不应答）**，每人每周采 `8` 次共凑成 **`80` 份样本**。如果直接忽略个人归属、把 `80` 份样本混入普通独立检验（错误当成 `n=40 vs 40`），仅个体内部基线自相关就会人造出极低假 $P$ 值把偶然的个体专有菌放大成“群体通用显著标志物”！
* **唯一正解——线性混合效应模型（`MaAsLin2` vs `LinDA`）**：
  * 使用 **`MaAsLin2`**（Mallick et al., 2021）声明 `random_effects = c("SubjectID")`（注意 `MaAsLin2` 不直接支持 R 公式交互符 `Group:Timepoint`，若要检验不同组×时间相对基线变化，**应仅将单一组合因子 `Group_Time` 配合参考基线放入 `fixed_effects`**，切勿与 `Group`、`Timepoint` 同时塞入导致设计矩阵秩亏；若需显式检验 **`Group * Timepoint`** 交互斜率，则改用支持标准 R 混合模型公式的 **`lme4::lmer`** 或 **`MicrobiomeStat::linda(..., formula = '~ Group * Timepoint + Age + BMI + (1 | SubjectID)')`**！）；
  * **尺度和归一化匹配警告**：若上游已将矩阵自行做过 `CLR` 转换，传入 `MaAsLin2` 时必须把 **`normalization = "NONE", transform = "NONE"`**（并严查低流行度预过滤是否应在原相对丰度层面进行！）；若喂入绝对定量菌量 `QMP` 表也切忌开启 `TSS` 把总负荷重新除以掉！此外除随机截距外，小样本推断（自由度近似）、时间自相关或非线性趋势需依据具体随访设计另行建模。
  * **动态生态指标**：在 FMT 研究中计算相对于自身基线 `t=0` 或供体的 `Bray–Curtis / Aitchison` 轨迹，并结合 `inStrain` 测算供体菌株持续定植率（**统计时需预先剔除移植前基线已经存在的同源共享菌株及各时间点覆盖不足不可比较的菌株！**）。

![纵向多时间点患者混池伪重复假阳性 vs 混合效应 (1|Subject) 与FMT时间定植轨迹示意](assets/09-05-longitudinal-mixed-effects-and-fmt-tracking.svg)

---

## 4. 实战工作流模板：`StrainPhlAn4` + `inStrain` (`popANI`) + `MaAsLin2` 纵向混合模型

```bash
# --- 模块 A：StrainPhlAn4 (与第 02 篇 v4.1.1 共用同一 marker DB；注意需要第 02 篇的 sample.sam.bz2!) ---
mkdir -p strain_markers strainphlan_out
sample2markers.py -i *.sam.bz2 -f bz2 -o strain_markers/ -n 16
extract_markers.py -c t__SGB1814 -o strainphlan_out/
# 注：MetaPhlAn 4.1.1 生成 *.json，若用 4.2.2 则输出 *.json.bz2
strainphlan -s strain_markers/*.json -m strainphlan_out/t__SGB1814.fna \
  -o strainphlan_out/ -c t__SGB1814 -n 16 --mutation_rates

# --- 模块 B：inStrain 基于第 03 篇 dRep 代表 MAGs (确保 contig ID 全局唯一) 生成回贴 BAM + STB 并算 popANI ---
cat drep_out/dereplicated_genomes/*.fa > all_reps.fa
bowtie2-build all_reps.fa all_reps_idx
parse_stb.py --reverse -f drep_out/dereplicated_genomes/*.fa -o all_reps.stb  # 生成 contig -> MAG 两列映射表
prodigal -i all_reps.fa -d all_reps.genes.fna -p meta -q  # 混合 MAGs 合并序列采用 meta 模式预测基因（或各 MAG 分别 single）

for s in sample_A sample_B; do
  bowtie2 -p 16 -x all_reps_idx -1 "${s}_R1.fastq.gz" -2 "${s}_R2.fastq.gz" \
    | samtools view -bS -@ 8 - | samtools sort -@ 8 -o "${s}.sorted.bam"
  inStrain profile "${s}.sorted.bam" all_reps.fa -o "${s}.IS" -g all_reps.genes.fna -s all_reps.stb -p 16
done
inStrain compare -i sample_A.IS sample_B.IS -o cohort_strain_compare.IS -s all_reps.stb -p 16
# 审计比较结果时务必从 comparisonsTable.tsv 按 percent_compared >= 0.50 (足够比较广度!) 过滤后再判断 popANI！
```

```r
# --- 模块 C：R 语言 MaAsLin2 与 LinDA / lme4 纵向混合效应（满秩写法与尺度匹配） ---
library(Maaslin2)
library(MicrobiomeStat)

# 方式 ①（MaAsLin2 满秩组合因子写法）：
# MaAsLin2 不直接支持 R 公式交互符 Group:Timepoint，切勿将 Group、Timepoint 与 Group_Time 同时写入 fixed_effects（否则设计矩阵完全共线秩亏！）
# 正确做法：仅传入单一组合因子 Group_Time 并显式指定参考基线（如 Control_T0），检验各组×时间相对基线的变化；
# 传入原相对丰度表时设 TSS+LOG；若输入预先算好的 CLR 矩阵必须设 NONE+NONE！
metadata_df$Group_Time <- interaction(metadata_df$Group, metadata_df$Timepoint, sep = "_")
fit_long <- Maaslin2(
  input_data     = features_df,
  input_metadata = metadata_df,
  output         = "maaslin2_longitudinal_out",
  fixed_effects  = c("Group_Time", "Age", "BMI"),
  reference      = c("Group_Time,Control_T0"),
  random_effects = c("SubjectID"),
  normalization  = "TSS", transform = "LOG",
  min_prevalence = 0.10, cores = 4
)

# 方式 ②（显式检验 Group * Timepoint 交互斜率）：
# 对需要直接拆出主效应与 Group:Timepoint 交互项 P 值的场景，改用支持标准 R 公式的 LinDA（或对单个特征用 lme4::lmer）：
#   (feature.dat: 行=物种、列=样本的原始相对或计数表)
linda_res <- linda(
  feature.dat = t(features_df), meta.dat = metadata_df,
  formula = "~ Group * Timepoint + Age + BMI + (1 | SubjectID)",
  feature.dat.type = "proportion", prev.filter = 0.10
)
# 若针对 CLR 变换后的单个目标菌属/通路做精细混合效应推断，亦可使用：
# lme4::lmer(clr_abundance ~ Group * Timepoint + Age + BMI + (1 | SubjectID), data = metadata_df)
```

---

## 5. 配套关键词与参考文献

### 本篇关联关键词卡片
* **菌株追踪与纵向统计（本篇新增）**：[菌株追踪 StrainPhlAn4 与 inStrain 的 popANI 区别](../关键词库/宏基因组/菌株追踪StrainPhlAn4与inStrain的popANI区别.md) · [菌群共现网络 SparCC_SpiecEasi 与组成伪相关](../关键词库/宏基因组/菌群共现网络SparCC_SpiecEasi与组成伪相关.md) · [纵向队列混合效应 MaAsLin2 防伪重复设计](../关键词库/宏基因组/纵向队列混合效应MaAsLin2防伪重复设计.md)
* **前序衔接**：[基因组完整度 CheckM2_MIMAG 标准与 dRep 去冗余](../关键词库/宏基因组/基因组完整度CheckM2_MIMAG标准与dRep去冗余.md) · [微生物组组成封闭与 CLR 距离](../关键词库/转录组与多组学/微生物组组成封闭与CLR距离.md) · [分子演化选择压力 dN/dS 与基因家族扩张](../06-序列比对组装与分子演化/06-分子演化选择压力dNdS与基因家族扩张.md)

### 参考文献
1. **Olm MR, Crits-Christoph A, Bouma-Gregson K, et al. (2021).** *inStrain profiles population microdiversity from metagenomic data and sensitively detects shared microbial strains.* Nature Biotechnology 39:727–736.
2. **Blanco-Míguez A, Beghini F, Cumbo F, et al. (2023).** *Extending and improving metagenomic taxonomic profiling with uncharacterized species using MetaPhlAn 4 (StrainPhlAn 4).* Nature Biotechnology 41:1633–1644.
3. **Kurtz ZD, Müller CL, Miraldi ER, et al. (2015).** *Sparse and compositionally robust inference of microbial ecological networks (SpiecEasi).* PLoS Computational Biology 11(5):e1004226.
4. **Mallick H, Rahnavard A, McIver LJ, et al. (2021).** *Multivariable association discovery in population-scale meta-omics studies (MaAsLin 2).* PLoS Computational Biology 17(11):e1009442.
5. **Zhou H, He K, Chen J, Zhang X (2022).** *LinDA: linear models for differential abundance analysis of microbiome compositional data.* Genome Biology 23:95.
