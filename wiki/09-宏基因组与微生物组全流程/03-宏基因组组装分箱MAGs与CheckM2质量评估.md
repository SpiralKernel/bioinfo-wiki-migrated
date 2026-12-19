---
title: "03. 宏基因组组装、分箱 MAGs 与 CheckM2 质量评估"
topic: "09-宏基因组与微生物组全流程"
order: 3
depth: "单样本 vs 共组装、TNF+差异覆盖度分箱、DAS Tool、CheckM2/MIMAG 与 dRep"
prerequisites: ["02. 宏基因组质控、去宿主与物种分类 Kraken2 和 MetaPhlAn4", "索引结构 BWT 与从头基因组组装评估"]
updated: "2026-12-17"
---

# 03. 宏基因组组装、分箱 `MAGs` 与 `CheckM2` 质量评估

> **本篇定位**：参考数据库里缺失的环境海洋热泉、深土、瘤胃乃至人类肠道大量未培养菌种（`uSGB`），只有通过 **宏基因组从头组装（Assembly）与分箱（Binning）重建宏基因组组装基因组（`MAGs`, Metagenome-Assembled Genomes）** 才能窥见其完整代谢潜能与基因簇。但新人最常在两条暗沟翻船：**盲目把上百个样本混到一起做“共组装”，结果多菌株变体把 De Bruijn 图炸成碎渣；或者拿只有 `60%` 完整度但污染高达 `12%` 的“嵌合混箱（Chimeric bin）”做代谢注释，硬生生把甲菌的合成通路嫁接到了乙菌身上！** 本篇打通基因组级无参重建全工业流程。
> **读完你将能**：① 权衡 **单样本组装 vs 共组装（`MEGAHIT / metaSPAdes`）的 De Bruijn 图菌株冒泡坍缩**，了解长读长 **`metaMDBG / metaFlye`** 破局优势；② 懂透现代分箱两大战斧（**四核苷酸频率 `TNF` + 跨样本差异覆盖度共丰度**）及 `MetaBAT2 + SemiBin2 → DAS Tool` 聚合精修；③ 严守 **`MIMAG` 黄金质量阶梯（高质量 `>90% / <5%` + rRNA/tRNA）、`CheckM2` 机器学习评估** 与 **`dRep` 两级去冗余（`90% Mash → 95% ANI`）+ `GTDB-Tk`** 分类落地。

---

## 1. 组装路线抉择：单样本组装 vs 共组装的 De Bruijn 图冒泡陷阱

对比单一纯培养细菌，宏基因组是一锅由成百上千种浓度跨越 `10⁴–10⁵` 倍、且常含多株近缘菌株混居的混合 DNA 汤（详参 [宏基因组共组装 MEGAHIT 与 DeBruijn 图菌株冒泡](../关键词库/宏基因组/宏基因组共组装MEGAHIT与DeBruijn图菌株冒泡.md)）：
* **单样本独立组装（Single-sample Assembly，高丰度群落推荐主路径）**：每个样本各装各的，然后合并全部 Contigs 去做后续去冗余。最大优势是**单样本内菌株异质性相对更少，大幅避免近缘多菌株碰撞**，计算内存极友好；缺点是某个稀缺低丰度菌若在每个单样本里只有 `3×` 零碎覆盖，便拼不出长片段。
* **多样本共组装（Co-assembly）**：把同一宿主/分组下少量同源样本的读段拼在一起同时跑 **`MEGAHIT`**（稀疏内存，适合大样本极速）或 **`metaSPAdes`（`spades.py --meta` 或 `metaspades.py`，注意其要求单套短读长双端文库限制）**。
  * **双刃剑——菌株冒泡（Strain Bubble Collapse）**：如果样本 A 与样本 B 携带了同一个物种下 `98%` 相似但关键位点有变异的两条近缘菌株，强行混在一起跑 De Bruijn 图时，组装器在分岔气泡处往往难以抉择路径并常导致路径切断——本来单样本里能拉通的 `100 kb Contig` 可能碎裂或局部误拼成几十条 `2 kb` 短片段！
  * **三代长读长破局**：有条件测 **`PacBio HiFi`** 或受支持的 **`ONT`（`Dorado`）** 时，用 **`metaMDBG asm`**（视版本号核查 HiFi/ONT 支持情况）或 **`flye --meta`**（配对应 `--pacbio-hifi / --nano-hq` 参数）更有机会跨越重复杂合体与 `rRNA` 操纵子，产出闭合环状染色体候选（仍须核验闭合重叠证据、完整度与误拼风险！）！

![单样本组装保留近缘菌株清晰主干 vs 共组装合并弱覆盖却引发De Bruijn图冒泡断裂对比图](assets/09-03-metagenome-assembly-and-coassembly-tradeoff.svg)

---

## 2. 分箱原理：`TNF` 碱基指纹 + 跨样本共丰度及 `DAS Tool` 精修

拼出几十万条长短不一的 `Contigs`（通常先卡死长度阈值 **`≥ 1,500 bp` 或 `≥ 2,000 bp`** 排除无信息微碎片）后，分箱器的任务是“把属于同一种群的片段放回同一个箱子（Bin）”。全靠两大物理–统计不变特征（详参 [分箱原理 TNF 与跨样本共丰度 SemiBin2](../关键词库/宏基因组/分箱原理TNF与跨样本共丰度SemiBin2.md)）：

1. **序列内在指纹——四核苷酸频率（Tetranucleotide Frequency, `TNF`）**：
   演化长期雕琢出每种细菌独特的基因组 `GC%` 与密码子使用偏倚，把一条 contig 上所有 `4-mer`（反向互补合并后共 **`136` 维**独特模式，或 `256` 维全空间）频率统计成向量——**源自同一条染色体的不同片段，其 `TNF` 向量在空间中紧聚一团！**（*核心例外：刚通过水平转移插入的外源质粒或噬菌体前体，其 `TNF` 往往与宿主核心染色体偏离！*）
2. **外在跨样本共变动特征——差异覆盖度矩阵（Differential Coverage）**：
   哪怕物种甲与物种乙恰巧 `GC%` 和 `TNF` 几乎撞车，只要我们把**所有样本各自的短读段都回帖（Cross-mapping）到拼接出的 Contigs 上**，就能得出一个 $M \text{ contigs} \times N \text{ samples}$ 的深度矩阵！同一菌体的 `100` 条片段在 `20` 个个体样本里通常呈现出同步起伏（Co-abundance），而另一物种片段则呈完全不同的起伏轨迹！
3. **协同分箱精修策略（Ensemble Binning）**：
   **切忌只跑一个分箱器直接收工！** 推荐将经典无监督图聚类 **`MetaBAT2`** 与 **自监督对比学习分箱器 `SemiBin2`（`single_easy_bin` 路径无需外库标签！Pan et al., 2023）**并行输出，再交给 **`DAS Tool`** 根据单拷贝基因评估打分非冗余整合出**一套互补最完整的共识分箱结果**！

![TNF四核苷酸指纹维度与跨样本差异覆盖度二维聚箱原理及SemiBin2/DAS Tool流程](assets/09-03-binning-tnf-and-differential-coverage.svg)

---

## 3. `CheckM2` 评估、`MIMAG` 标准分级与 `dRep` 种级去冗余

把 `Contigs` 装进箱子后，绝不是每个 Bin 都能拿去发表！必须过严苛的三道质量质检（详参 [基因组完整度 CheckM2_MIMAG 标准与 dRep 去冗余](../关键词库/宏基因组/基因组完整度CheckM2_MIMAG标准与dRep去冗余.md)）：

1. **`CheckM2`（Chklovski et al., 2023）替代老旧 `CheckM`**：
   老版 `CheckM`（v1）依赖先判定待测箱属于哪个已知谱系再检索狭义谱系专属单拷贝基因；若碰上彻底全新的冷门奇异门类或精简基因组 `CPR` 细菌，错挂谱系直接导致完整度严重失真！**`CheckM2` 直接融合全部通用基因组注释特征并用梯度提升/神经网络预测**，不依赖先验物种定位且精度速度全面胜出。
2. **必须熟记并遵守的 `MIMAG` 行业发表门槛（Bowers et al., 2017）**：
   * **高质量（High-quality MAG）**：**完整度 `> 90%`**、**污染度 `< 5%`**，**且必须检出 `23S, 16S, 5S rRNA` 与覆盖至少 `18` 种氨基酸的 tRNA**！（注意：短读长二代组装的 `16S rRNA` 因多拷贝折叠丢失时，缺少全套 rRNA 的 `>90% / <5%` 箱在严格 MIMAG 口径下属中质量，科研习惯标明 *Near-complete*）；
   * **中质量（Medium-quality MAG）**：**`≥ 50%` 完整度** & **`< 10%` 污染度**；
   * **低质量/超标污染箱拦截**：若 `Contamination ≥ 10%` 则已跌出中质量数值底线（如基于质量估计的演示评分 $92 - 5 \times 12 = \mathbf{32.0}$ 远劣于干净箱 $94 - 5 \times 3.2 = \mathbf{78.0}$；单凭污染超 10% 不能武断推为两株混拼，需经 `Anvi'o / GUNC` 排查嵌合再决定剔除或人工提纯！）。
3. **`dRep` 两步跨样本去冗余 + `GTDB-Tk` 定名**：
   多个样本都会组装出同种代表箱，定量前须用 **`dRep`** 去冗余：指定**粗聚用 `Mash` (`-pa 0.90`)，精聚用 `FastANI` (`--S_algorithm fastANI -sa 0.95` 按种级边界)**，每簇按内部默认代表择优分（包含 `Completeness − 5×Contamination`、`N50` 等综合得分）并明确喂入 `CheckM2` 输出表（`--genomeInfo`）挑选最优代表株 `Representative Genome`，随后交由 **`GTDB-Tk`（注意与配套 GTDB 数据版本对齐，如 v2.9 CLI）** 做系统发育物种注释！

![CheckM2 完整度vs污染度质量象限、MIMAG标准及 dRep 90%-Mash 到 95%-ANI 代表株筛选流程图](assets/09-03-mimag-checkm2-and-drep-workflow.svg)

---

## 4. 实战工作流模板：`MEGAHIT → Bowtie2 → MetaBAT2/SemiBin2 → DAS Tool → CheckM2 → dRep`

```bash
# --- 模块 A：MEGAHIT 共组装 (示例演示同组 s1, s2, s3 样本) + 回帖计算跨样本差异深度矩阵 ---
megahit -1 s1_R1.fastq.gz,s2_R1.fastq.gz,s3_R1.fastq.gz -2 s1_R2.fastq.gz,s2_R2.fastq.gz,s3_R2.fastq.gz \
  --min-contig-len 1500 -t 16 -o megahit_out/

bowtie2-build megahit_out/final.contigs.fa contigs_idx
for s in s1 s2 s3; do
  bowtie2 -p 16 -x contigs_idx -1 "${s}_R1.fastq.gz" -2 "${s}_R2.fastq.gz" \
    | samtools view -bS -@ 8 - \
    | samtools sort -@ 8 -o "${s}.sorted.bam"
done
jgi_summarize_bam_contig_depths --outputDepth depth_matrix.txt *.sorted.bam

# --- 模块 B：双路线分箱 (MetaBAT2 + SemiBin2 加 --compression none 输出 .fa) 并通过 DAS Tool 非冗余精修 ---
mkdir -p bins_metabat bins_semibin das_out
metabat2 -i megahit_out/final.contigs.fa -a depth_matrix.txt -m 1500 -t 16 -o bins_metabat/bin
# 注意：SemiBin2 默认输出 .fa.gz！必须加 --compression none 方可直接搭配 Fasta_to_Contig2Bin.sh -e fa！
SemiBin2 single_easy_bin -i megahit_out/final.contigs.fa -b *.sorted.bam -t 16 --compression none -o bins_semibin/

Fasta_to_Contig2Bin.sh -i bins_metabat -e fa > metabat.c2b
Fasta_to_Contig2Bin.sh -i bins_semibin/output_bins -e fa > semibin.c2b
# 运行 DAS_Tool 前建议先确认 *.c2b 非空且 contig ID 与组装一致
DAS_Tool -i metabat.c2b,semibin.c2b -l MetaBAT2,SemiBin2 \
  -c megahit_out/final.contigs.fa -t 16 --write_bins -o das_out/refined

# --- 模块 C：CheckM2 质量体检 -> 按 Completeness>=50 & Contamination<10 过滤并生成 --genomeInfo -> dRep -> GTDB-Tk ---
checkm2 predict --threads 16 --input das_out/refined_DASTool_bins/ -x fa --output-directory checkm2_out/

mkdir -p mags_filtered
python3 - <<'PY'
import csv, shutil
from pathlib import Path
rows = []
for r in csv.DictReader(open('checkm2_out/quality_report.tsv'), delimiter='\t'):
    comp, cont = float(r['Completeness']), float(r['Contamination'])
    if comp >= 50.0 and cont < 10.0:
        src = Path('das_out/refined_DASTool_bins') / f"{r['Name']}.fa"
        if src.is_file():
            shutil.copy2(src, Path('mags_filtered') / src.name)
            rows.append([src.name, comp, cont])
with open('drep_genome_info.csv', 'w', newline='') as fh:
    w = csv.writer(fh); w.writerow(['genome', 'completeness', 'contamination']); w.writerows(rows)
PY

# 将 CheckM2 质控表显式传入 --genomeInfo 并指定 FastANI (0.90 Mash -> 0.95 ANI)
dRep dereplicate drep_out/ -g mags_filtered/*.fa --genomeInfo drep_genome_info.csv -p 16 -pa 0.90 -sa 0.95 --S_algorithm fastANI
gtdbtk classify_wf --genome_dir drep_out/dereplicated_genomes/ -x fa --out_dir gtdbtk_out/ --cpus 16
```

---

## 5. 配套关键词与参考文献

### 本篇关联关键词卡片
* **组装、分箱与基因组质控（本篇新增）**：[宏基因组共组装 MEGAHIT 与 DeBruijn 图菌株冒泡](../关键词库/宏基因组/宏基因组共组装MEGAHIT与DeBruijn图菌株冒泡.md) · [分箱原理 TNF 与跨样本共丰度 SemiBin2](../关键词库/宏基因组/分箱原理TNF与跨样本共丰度SemiBin2.md) · [基因组完整度 CheckM2_MIMAG 标准与 dRep 去冗余](../关键词库/宏基因组/基因组完整度CheckM2_MIMAG标准与dRep去冗余.md)
* **前序衔接**：[宏基因组去宿主 Bowtie2 与有效微生物深度](../关键词库/宏基因组/宏基因组去宿主Bowtie2与有效微生物深度.md) · [索引结构 BWT 与从头基因组组装评估](../06-序列比对组装与分子演化/02-索引结构BWT与从头基因组组装评估.md)

### 参考文献
1. **Li D, Liu CM, Luo R, Sadakane K, Lam TW (2015).** *MEGAHIT: an ultra-fast single-node solution for large and complex metagenomics assembly via succinct de Bruijn graph.* Bioinformatics 31(10):1674–1676.
2. **Pan S, Zhao XM, Coelho LP (2023).** *SemiBin2: self-supervised contrastive learning leads to better MAGs for short- and long-read sequencing.* Bioinformatics 39(Suppl 1):i21–i29.
3. **Sieber CMK, Probst AJ, Sharrar A, et al. (2018).** *Recovery of genomes from metagenomes via a dereplication, aggregation and scoring strategy (DAS Tool).* Nature Microbiology 3:836–843.
4. **Chklovski A, Parks DH, Woodcroft BJ, Tyson GW (2023).** *CheckM2: a rapid, scalable and accurate tool for assessing microbial genome quality using machine learning.* Nature Methods 20:1203–1212.
5. **Bowers RM, Kyrpides NC, Stepanauskas R, et al. (2017).** *Minimum information about a single amplified genome (MISAG) and a metagenome-assembled genome (MIMAG) of bacteria and archaea.* Nature Biotechnology 35:725–731.
6. **Olm MR, Brown CT, Brooks B, Banfield JF (2017).** *dRep: a tool for fast and accurate genomic comparisons that enables improved genome recovery from metagenomes through de-replication.* ISME Journal 11:2864–2868.
