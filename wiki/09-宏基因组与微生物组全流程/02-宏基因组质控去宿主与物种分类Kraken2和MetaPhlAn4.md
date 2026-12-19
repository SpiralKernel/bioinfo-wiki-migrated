---
title: "02. 宏基因组质控、去宿主与物种分类 Kraken2 和 MetaPhlAn4"
topic: "09-宏基因组与微生物组全流程"
order: 2
depth: "宿主屏蔽与有效深度、Kraken2 LCA/Bracken 与 MetaPhlAn4 SGB 细胞丰度"
prerequisites: ["01. 扩增子 16S 与 ITS 降噪 ASV 原理和 DADA2 全流程"]
updated: "2026-12-17"
---

# 02. 宏基因组质控、去宿主与物种分类 `Kraken2` 和 `MetaPhlAn4`

> **本篇定位**：跳过靶向 PCR、直接把样本全部 DNA 打碎上机测序，这就是**鸟枪法宏基因组（Shotgun Metagenomics）**。然而实战中最常见两大“一上手就全盘算错”的灾难：① **活检组织、血液或口腔拭子里含高达 `50%–98%` 的人类宿主 DNA**，不懂先去宿主并盘点有效深度，拿着剩不到 `500 Mb` 的垃圾残渣硬拼组装；② 把 **`Kraken2/Bracken`** 直接算出来的**序列/读数占比**当成 **`MetaPhlAn4`** 的**细胞相对丰度**——因为两个细菌基因组大小相差 `3` 倍，即使 `1:1` 等细胞混合，序列占比也天然斜成 **`75.0%` vs `25.0%`**！本篇彻底打通去宿主与双路线物种定量边界。
> **读完你将能**：① 掌握 `fastp + Bowtie2` 严格双端同步去宿主与宿主屏蔽参考（防误删真微生物同源读段）；② 透视 **`Kraken2` $k$-mer LCA 悬停机制**及为何必须配对 **`Bracken` Bayes 重分配**消除种级丰度被属级吃空；③ 算清 **`6.0 Mb` vs `2.0 Mb` 基因组“序列丰度（`75% vs 25%`） vs `MetaPhlAn4` 单拷贝 `SGB` 细胞丰度（`50% vs 50%`）”** 根本分野。

---

## 1. 质控、双端同步去宿主与“有效微生物深度”陷阱

拿到 `PE150` 鸟枪法 `FASTQ` 后的标准前两步是 **`fastp` 去接头/低质剪切（含 `--detect_adapter_for_pe` 与 polyG 清理）** 与 **去宿主比对（`Bowtie2` / `KneadData` / `HoCoRT`）**（详参 [宏基因组去宿主 Bowtie2 与有效微生物深度](../关键词库/宏基因组/宏基因组去宿主Bowtie2与有效微生物深度.md)）：
* **为什么去宿主顺序和参考屏蔽非常致命？**
  1. **严禁单端单独丢弃导致双端错行**：必须在配对模式下提取“**R1 与 R2 均未比对上宿主基因组**”的完整双端对（`samtools fastq -f 12 -F 256`，注 `flag 12 = 4 + 8` 即两端均 Unmapped 且过滤掉次级比对 `256`！）；
  2. **屏蔽参考中的假微生物污染区**：未经处理的 `GRCh38` 或某些动物宿主组装里其实暗藏着少量组装时误混入的细菌散落碎片、载体或极高保守核糖体重复序列；若拿裸参考去宿主会误删真细菌读段！工程上首选 **经过重复/微生物同源区屏蔽处理的标准宿主参考库（如结合 `CHM13 + GRCh38` 屏蔽索引）**；
* **同样测 `10 Gb`，不同样本的理论非宿主剩余深度天差地别（以下数值扣除其他质控折损前估算，且保留下来的非宿主读段也未必全能明确注释为微生物！）**：
  * **人类健康粪便**：宿主比例通常仅 `1%–5%`，`10 Gb` 测序理论留存 **`~9.5–9.9 Gb`**（按 `2%` 计 `9.8 Gb`）非宿主数据；
  * **唾液 / 口腔拭子 / 皮肤**：宿主常常占 `40%–70%`，`10 Gb` 理论只剩 `3–6 Gb`（按 `50%` 计 `5.0 Gb`）；
  * **肿瘤组织活检 / BALF 肺泡灌洗液 / 血液**：宿主 DNA 高达 **`90%–99%`**——当宿主占比高达 **`≥ 95%`** 时，`10 Gb` 测序过滤完理论非宿主数据最多仅剩 **`≤ 0.50 Gb`（`≤ 500 Mb`；`95%` 时对应 `0.50 Gb`）**！实验预算前务必按有效目标非宿主深度反推总测序量！

![不同生物样本宿主DNA占比与10Gb原始测序下理论非宿主剩余深度塌缩对比图](assets/09-02-host-depletion-and-effective-depth.svg)

---

## 2. 路线一：全基因组 $k$-mer 快速指认 `Kraken2` + `Bracken` 条件分布重分配

如果想知道样本里所有类别成员（不仅含细菌古菌，还包括病毒、真菌、原生动物乃至残留真核背景），最常用的高速引擎是 **`Kraken2`** 配合 **`Bracken`**（Wood et al., 2019; Lu et al., 2017；详参 [物种分类 Kraken2 的 LCA 与 Bracken 贝叶斯重分配](../关键词库/宏基因组/物种分类Kraken2的LCA与Bracken贝叶斯重分配.md)）：
* **`Kraken2` 的精确机制（`35-mer` 窗口抽取 `31-mer` Minimizer 与 `LCA`）**：
  * 标准核酸库下的 `Kraken2` 对读段内每个 **`35-mer` 滑动窗口抽取 `31-mer` minimizer** 查询预建哈希表里的分类学**最低共同祖先（Lowest Common Ancestor, LCA）**，再沿整条读段/双端读对沿谱系树汇总投票得分最高的节点！
  * **两个致命新人坑**：
    1. **默认 `--confidence 0.0` 太宽松**：置信分公式严格定义为 **$C / Q$**（其中 **$Q$ 是整条读段所有被查询的有效窗口总数——包含未命中任何数据库的窗口！**，$C$ 是落入候选节点及其后代的命中窗口数；若 $C/Q$ 低于设定阈值，分类节点将不断沿谱系树向上回退直到达标，退至树根仍不达标则报未分类；而默认的 `0.0` 仍受软件内部最小 hit-group 门槛限制）。实操常用 **`--confidence 0.05` 至 `0.15`** 拦截低覆盖噪音错标！
    2. **把 `Kraken2` 报告直接当成种级丰度！** 许多属内近缘种共享保守序列，导致大量读段在 `Kraken2` 中停留在属级节点；因此需接着运行 **`Bracken`**：读取**同一 Kraken 数据库与实际读长对应分布文件（如 `-r 150`，须匹配 `fastp` 后真实读长）**中“各物种读段分类至各节点的条件概率”，结合观测读数将上层悬停读数重分配到指定层级（如种级 `S`——注意这利用的是库内条件分类概率，而非生物群落先验丰度！）。

![Kraken2 35-mer窗口提取31-mer minimizer与LCA及Bracken重分配到物种层流程图](assets/09-02-kraken2-kmer-lca-and-bracken.svg)

---

## 3. 路线二：单拷贝标记基因定量 `MetaPhlAn4` 与“序列丰度 vs 细胞丰度”

与 `Kraken2` 把全部基因组区域一视同仁纳入计算不同，**`MetaPhlAn4`（Blanco-Míguez et al., 2023）** 只拿着一套严格筛选过的**物种特异性单拷贝核心标记基因库**去做严格比对（该数据库最初从 **约 `101 万` 株参考基因组与 MAG 中蒸馏建出 `26,970` 个物种级基因组簇 `SGB`，其中包含 `4,992` 个纯未培养暗物质 `uSGB`！** 详参 [标记基因 MetaPhlAn4 与序列丰度 vs 细胞丰度](../关键词库/宏基因组/标记基因MetaPhlAn4与序列丰度vs细胞丰度.md)）：

### 3.1 核心数理区分：3 倍基因组大小引发的 `75%` vs `50%` 错觉
假设人工菌群精确按照 **细胞数目 `1 : 1` 等比混合**，且假设每个细胞恰好对应 1 个基因组当量、裂解建库无偏、全部可被参考库识别：
* **菌株 A**：基因组长度 **$L_A = 6.0\text{ Mb}$**；**菌株 B**：基因组长度 **$L_B = 2.0\text{ Mb}$**。

鸟枪法随机切分全部 DNA 片段：
* **读数 / 序列相对丰度（Sequence Abundance，`Kraken2 + Bracken` 直接输出口径！）**：A 的物理 DNA 总量是 B 的 `3` 倍，未经基因组长度校正的序列读数占比为 **`75.0%` vs `25.0%`**（外观差 `3` 倍！）；
* **细胞 / 分类学相对丰度（Taxonomic / Cellular Abundance，`MetaPhlAn4` 设计口径！）**：各物种特异性单拷贝标记基因在每套参考基因组里均按 `1` 份设计；`MetaPhlAn4` 先按有效标记长度估计各标记覆盖深度并跨簇归一化——在理想等标记覆盖条件下期望得出 **`50.0%` vs `50.0%`**（实际输出仍受参考标记覆盖均匀度、菌株标记缺失与 `UNCLASSIFIED` 口径影响）。

| 评估维度 | `Kraken2 + Bracken` | `MetaPhlAn4` (`SGB` 体系) | **实战双轨并用策略** |
|---|---|---|---|
| **参考数据库范围** | 全基因组序列（覆盖病毒、真核、细菌、噬菌体） | 单拷贝核心标记（涵盖 `26,970` 个 `SGB`，含 `4,992` 个 `uSGB`） | 人类/标准微生物组常首选 `MetaPhlAn4` 并配套 `HUMAnN3` |
| **输出丰度物理意义** | **序列（读数）占比**（受基因组大小 `3–10×` 偏斜影响！） | **细胞相对丰度估计**（按有效单拷贝标记长度归一化） | **绝对禁止将两者出的百分比数字直接合并对比或混绘同表！** |
| **伪阳性风险控制** | 较高，须配合 `--confidence` 并核查参考覆盖广度 | 极低（多标记截断均值筛选） | 临床或跨界筛查需用 `Kraken2` 辅以覆盖广度核查 |

![等细胞 1:1 混合 6.0Mb vs 2.0Mb 基因组导致序列丰度 75%:25% 而 MetaPhlAn4 单拷贝标记理想期望 50%:50% 对比图](assets/09-02-metaphlan4-sgb-vs-sequence-abundance.svg)

---

## 4. 实战工作流模板：`fastp + Bowtie2` 严格去宿主 $\to$ `Kraken2/Bracken` + `MetaPhlAn4`

```bash
# --- 模块 A：fastp 质控 (-q 20 设合格碱基门槛供读段过滤) + Bowtie2 双端去宿主 ---
fastp \
  -i raw_R1.fastq.gz -I raw_R2.fastq.gz \
  -o qc_R1.fastq.gz -O qc_R2.fastq.gz \
  --detect_adapter_for_pe --trim_poly_g -q 20 -l 50 -w 8

# 比对至已屏蔽微生物同源区的宿主参考库；samtools -f 12 -F 256 提取双端均未比对的配对，fastq 会自动跳过 supplementary 记录
bowtie2 -p 16 -x human_masked_bt2_idx -1 qc_R1.fastq.gz -2 qc_R2.fastq.gz --very-sensitive \
  | samtools view -bS -f 12 -F 256 -@ 8 - \
  | samtools sort -n -@ 8 - \
  | samtools fastq -@ 8 -1 clean_R1.fastq.gz -2 clean_R2.fastq.gz -0 /dev/null -s /dev/null -n
# 实操须汇总质控前后与去宿主后的配对碱基数及宿主参考版本！

# --- 模块 B：路线一 Kraken2 (--confidence = C/Q) + Bracken 条件重分配 ---
kraken2 --db k2_pluspf_db --threads 16 --paired --confidence 0.1 \
  --report sample.k2.report --output sample.k2.out \
  clean_R1.fastq.gz clean_R2.fastq.gz
# 运行 Bracken 前请确认存在与 clean reads 实际长度匹配的 kmer_distrib 文件 (例 -r 150)
bracken -d k2_pluspf_db -i sample.k2.report -o sample.bracken.tsv \
  -r 150 -l S -t 10

# --- 模块 C：路线二 MetaPhlAn (务必锁定版本与数据库！例示 v4.1.1 接第 04/05 篇！) ---
# 注：MetaPhlAn 4.1.1 用 --bowtie2out 与 --unclassified_estimation (并支持输出 -s SAM 供 StrainPhlAn4 使用)；
# 若升级到 MetaPhlAn 4.2.2，映射导出参数已改为 --mapout 且默认估计未分类占比 (可用 --skip_unclassified_estimation 关闭)。
metaphlan clean_R1.fastq.gz,clean_R2.fastq.gz \
  --bowtie2out sample.bt2.bz2 \
  -s sample.sam.bz2 \
  --index mpa_vJun23_CHOCOPhlAnSGB_202403 \
  --nproc 16 --input_type fastq \
  --unclassified_estimation \
  -o sample_metaphlan4_profile.tsv
```

---

## 5. 配套关键词与参考文献

### 本篇关联关键词卡片
* **去宿主与双路线物种剖析（本篇新增）**：[宏基因组去宿主 Bowtie2 与有效微生物深度](../关键词库/宏基因组/宏基因组去宿主Bowtie2与有效微生物深度.md) · [物种分类 Kraken2 的 LCA 与 Bracken 贝叶斯重分配](../关键词库/宏基因组/物种分类Kraken2的LCA与Bracken贝叶斯重分配.md) · [标记基因 MetaPhlAn4 与序列丰度 vs 细胞丰度](../关键词库/宏基因组/标记基因MetaPhlAn4与序列丰度vs细胞丰度.md)
* **前序衔接**：[扩增子 ASV 降噪 DADA2 与 OTU 对比](../关键词库/宏基因组/扩增子ASV降噪DADA2与OTU对比.md) · [索引结构 BWT 与从头基因组组装评估](../06-序列比对组装与分子演化/02-索引结构BWT与从头基因组组装评估.md)

### 参考文献
1. **Wood DE, Lu J, Langmead B (2019).** *Improved metagenomic analysis with Kraken 2.* Genome Biology 20:257.
2. **Lu J, Breitwieser FP, Thielen P, Salzberg SL (2017).** *Bracken: estimating species abundance in metagenomics data.* PeerJ Computer Science 3:e104.
3. **Blanco-Míguez A, Beghini F, Cumbo F, et al. (2023).** *Extending and improving metagenomic taxonomic profiling with uncharacterized species using MetaPhlAn 4.* Nature Biotechnology 41:1633–1644.
4. **Chen S, Zhou Y, Chen Y, Gu J (2018).** *fastp: an ultra-fast all-in-one FASTQ preprocessor.* Bioinformatics 34(17):i884–i890.
