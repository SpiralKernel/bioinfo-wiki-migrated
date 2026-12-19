---
title: "04. 功能谱定量 HUMAnN3、基因目录与耐药毒力挖掘"
topic: "09-宏基因组与微生物组全流程"
order: 4
depth: "HUMAnN3 三级检索、MinPath 分层贡献、非冗余基因目录 TPM/RNA-DNA 比与 CARD RGI"
prerequisites: ["02. 宏基因组质控、去宿主与物种分类 Kraken2 和 MetaPhlAn4", "03. 宏基因组组装、分箱 MAGs 与 CheckM2 质量评估"]
updated: "2026-12-17"
---

# 04. 功能谱定量 `HUMAnN3`、基因目录与耐药毒力挖掘

> **本篇定位**：知道样本里有哪些菌只是起点，科研核心常在于回答“**菌群整体编码并驱动了什么代谢通路、谁贡献了这条通路、又是否携带可水平传播的耐药基因（`ARGs`）？**”初学者最常掉进两大坑：① 把整条宏基因组里零碎检出的几个无关酶（来自 5 种不同菌各占 1 步）盲目拼成一条虚假的“完整合成通路”；② 单凭耐药基因库 **`Loose`** 级弱比对打中一个细菌自身编码非移动通用外排泵，就宣布样本存在高危耐药播散风险！本篇建立从无参代谢通路到组装非冗余基因目录与耐药迁移审计的全规范。
> **读完你将能**：① 吃透 **`HUMAnN3`** 三级渐进检索（`ChocoPhlAn → DIAMOND UniRef90/50 → MinPath`）及 **按物种分层通路贡献（Stratified output）** 与 `RPK / CPM` 标准化；② 掌握 **`Prodigal -p meta + 95% id / 90% cov` 非冗余基因目录** 构建，及用 **宏转录组 / 宏基因组比值（`RNA/DNA` 活性比）** 揭穿“DNA 含量相同但转录活性差 `20×`”的伪装；③ 严谨使用 **`CARD RGI` (`Strict` 模型)** 并结合宿主 Contig 归属与 **可移动遗传元件（质粒 / 整合子 / 转座子）共定位**评估真正传播威胁。

---

## 1. 无参分层通路定量：`HUMAnN3` 三级漏斗与 `MinPath` 防假阳性

如何在不等待耗时重型组装的前提下，精准知道样本里有哪些功能通路、并且直接拆出每条通路由哪些具体菌种贡献？**`HUMAnN3`（Beghini et al., 2021）** 采取了经典的三级渐进策略（详参 [功能通路定量 HUMAnN3 分层贡献与 MinPath](../关键词库/宏基因组/功能通路定量HUMAnN3分层贡献与MinPath.md)）：
1. **第一级（精准快速核酸层 `ChocoPhlAn`）**：**须确保与第 02 篇 `MetaPhlAn` 锁定配套版本及数据库（例如 `MetaPhlAn v4.1.1` 配 `mpa_vJun23` 标记库搭配 `HUMAnN v3.9` 与对应版本 `ChocoPhlAn / UniRef90` 功能库！）**。`HUMAnN3` 直接读取 `MetaPhlAn` 物种列表，将对应物种泛基因组核酸库拼成定制索引做 `Bowtie2` 极速比对，以核苷酸精度直接定性并归属已知物种功能贡献；
2. **第二级（翻译兜底蛋白层 `DIAMOND + UniRef90/50`）**：对第一级未比对上的读段，用 `DIAMOND` 执行六框翻译蛋白比对到全局库 `UniRef90/50`：有蛋白功能命中但缺乏已知菌种归属的读段列为 **`unclassified` 分层**，而**两层均无任何可用比对命中的读段则统一记入 `UNMAPPED`**！
3. **第三级（`MinPath` 最小通路反推 + `RPK / CPM` 标准化）**：
   * 基因比对计数先除以对应参考长度得 `RPK`，再用 `humann_renorm_table --units cpm` 按输入通路表的群落总量（注意 `UNMAPPED / UNINTEGRATED` 等特殊行默认会计入分母，除非显式排除！）缩放至每百万相对单位（`CPM`）；
   * 随后调用 **`MinPath`** 按简约原则估算足以解释已有反应证据的最小通路集合，输出 **通路丰度（`pathabundance`）** 与 **通路覆盖度（`pathcoverage`, 0–1）**——需要注意，`MinPath` 汇聚的是群落整体反应证据，**仍不能独自保证整条代谢通路完整位于单一细菌细胞内部！** 同时输出天然分为 **群落总通路行** 与 **分菌种分层行（例如 `PWY-5100|g__Bacteroides.s__Bacteroides_vulgatus` vs `PWY-5100|unclassified`，且因为群落总体与各物种层各自计算通路重建，各分层丰度之和未必严格等于总通路丰度！）**！

![HUMAnN3(v3.9+MPA4.1.1 vJun23) ChocoPhlAn核酸层到DIAMOND翻译层与UNMAPPED区分及MinPath分层贡献图](assets/09-04-humann3-tiered-search-and-stratified.svg)

---

## 2. 组装非冗余基因目录、`TPM/RPKM` 与 `RNA/DNA` 活性比

当研究聚焦全新未培养环境微生物（参考库覆盖极低、`HUMAnN3` 大半落在 `unclassified`）或需要建立特定队列（如人体肠道 `IGC`、猪肠道/土壤基因集）专属基因库时，必须走 **从头组装预测蛋白 + 聚类去冗余基因目录（Gene Catalog）** 路线（详参 [非冗余基因目录 TPM 定量与 RNA_DNA 活性比](../关键词库/宏基因组/非冗余基因目录TPM定量与RNA_DNA活性比.md)）：
* **流程要点**：对第 03 篇组装出的全部 Contigs 运行 **`Prodigal -p meta`**（专为宏基因组混杂片段设计），先按核酸序列长度过滤（如剔除 `< 100 bp` 短 ORF）后，再用 **`MMseqs2 easy-linclust`（`-c 0.90 --cov-mode 1` 明确约束比对必须覆盖目标/非中心成员长度 `≥ 90%`）或 `CD-HIT`** 按经典 `95%` 核酸一致性构建**非冗余代表基因目录（`nr_genes_rep_seq.fasta`）**；随后必须依据该代表 ORF ID 列表从 `Prodigal` 生成的 `proteins.faa` 中精确抽提对应的代表蛋白序列 `nr_proteins_rep.faa`，再送 `eggNOG-mapper`（`KO / COG / GO`）与 `dbCAN`（`CAZy`）批量注释！
* **基因拷贝数（`DNA`）不等于转录活力相对比值（`RNA/DNA`）！**
  * **算例直觉**：一条长 **`1.5 kb`** 基因测得 `3,000` 条读段 $\implies$ **`RPK = 3,000 / 1.5 = 2,000`**（按基因目录 `RPK` 求和缩放至 `10⁶` 得通常意义下的长度-深度归一化 `TPM` 或 `HUMAnN` 长度校正后 `CPM`）；
  * 在配对 **宏转录组（`RNA`）与宏基因组（`DNA`）** 示例中：同一归一化口径下通路 X 与通路 Y 在 `DNA` 上同为 `100 CPM`；但在 `RNA` 转录本上通路 X 达 `500 CPM`（`RNA/DNA = 5.0`），通路 Y 仅 `25 CPM`（`RNA/DNA = 0.25`），两者 **相对 `RNA/DNA` 指标之比为 `5.0 / 0.25 = 20` 倍**——这是静态 `DNA` 拷贝指标无法揭示的转录活力相对差异；反之仅测 `RNA` 也会把细菌群体扩增（如 `2×`）误判为单个基因上调！

![非冗余基因目录 Prodigal/MMseqs2(95%/90%→提取对应蛋白) 及 DNA vs RNA/DNA 20倍比值差图](assets/09-04-gene-catalog-rpk-cpm-and-rna-dna.svg)

---

## 3. 耐药基因（`ARGs`）与毒力因子挖掘：`Strict` 门控与可移动元件共定位

在畜牧、临床与环境耐药监测中，直接把短读段拿去对齐 `CARD` 或 `VFDB` 数据库极易产出大量假阳性与风险误判（详参 [耐药基因 CARD_RGI 质控与可移动元件共定位](../关键词库/宏基因组/耐药基因CARD_RGI质控与可移动元件共定位.md)）：
* **`CARD RGI`（Resistance Gene Identifier, Alcock et al., 2023）的三档判定模型**：
  1. **`Perfect`**：`100%` 精确序列匹配已知耐药参考蛋白/突变；
  2. **`Strict`（推荐基准门槛！）**：跨过该模型专家验证的特异 **Bitscore 阈值（对于相应蛋白变异模型如 `protein variant model`，同时要求匹配关键耐药 SNP 位点！）**；
  3. **`Loose`（默认省略 `--include_loose` 时仅输出 `Perfect` 与 `Strict`！）**：低于模型可信阈值的远缘命中，容易将普通 ABC 转运蛋白或野生型拓扑异构酶错报为耐药基因（使用前须按版本加载匹配的 `CARD` 本地数据库！）。
* **基因组上下文（`MGE` 共定位）提供的是“潜在移动性线索”**：
  同等的 `ARG` 丰度不代表同等的播散威胁——① 若组装长 Contig 上 `ARG` 紧邻核糖体或持家基因，提示偏稳定的**染色体固有定位（低水平转移风险）**；② 若在同一 Contig 旁侧（例如 **`±10 kb`** 窗口，示例常视 `5–10 kb`）由 **`geNomad`**（质粒/病毒/前病毒识别）及相应的专业整合子/插入序列注释（如 `intI1` / 转座酶 / `IS` 元件）检出可移动遗传元件相邻，则提供了**支持该 `ARG` 具备潜在水平转移（HGT）移动性的基因组上下文证据**（实际临床表型耐药、宿主归属与传播概率仍需结合宿主组装分箱与接合实验核实！）。

![CARD RGI Perfect/Strict/Loose 阈值阶梯与 Contig 上下游 MGE/质粒共定位传播风险判定图](assets/09-04-card-rgi-strict-vs-loose-and-mge.svg)

---

## 4. 实战工作流模板：`HUMAnN3` 分层定量 + `Prodigal/MMseqs2` 基因目录 + `CARD RGI`

```bash
# --- 模块 A：串联第 02 篇 clean reads 跑 HUMAnN3 (锁定 MetaPhlAn v4.1.1 mpa_vJun23 + HUMAnN v3.9!) ---
cat clean_R1.fastq.gz clean_R2.fastq.gz > sample_merged.fastq.gz

humann \
  --input sample_merged.fastq.gz \
  --output humann3_out/ \
  --taxonomic-profile sample_metaphlan4_profile.tsv \
  --threads 16 \
  --o-log humann3_sample.log

# 标准化 RPK 至 CPM (注意特殊行 UNMAPPED/UNINTEGRATED 默认参与总量分母；可按需设 -s 排除特殊行)
humann_renorm_table \
  --input humann3_out/sample_merged_pathabundance.tsv \
  --output humann3_out/sample_pathabundance_cpm.tsv \
  --units cpm --update-snames

humann_split_stratified_table \
  --input humann3_out/sample_pathabundance_cpm.tsv \
  --output humann3_out/split_tables/

# --- 模块 B：建非冗余基因目录 (过滤 <100 bp 短 ORF -> MMseqs2 核酸聚类 -> 按代表 ID 提取蛋白给 eggNOG) + CARD RGI ---
prodigal -i all_samples_contigs.fa -a proteins.faa -d genes.fna -p meta -q
seqkit seq -m 100 genes.fna > genes_filt.fna
mmseqs easy-linclust genes_filt.fna nr_genes tmp_mmseqs --min-seq-id 0.95 -c 0.90 --cov-mode 1 --threads 16

# 关键衔接：从 nr_genes_rep_seq.fasta 抽取代表 ORF ID，再从 Prodigal proteins.faa 提取匹配蛋白给 emapper.py！
grep '^>' nr_genes_rep_seq.fasta | sed 's/^>//; s/ .*//' > nr_rep_ids.txt
seqkit grep -f nr_rep_ids.txt proteins.faa > nr_proteins_rep.faa

emapper.py -i nr_proteins_rep.faa --itype proteins -o nr_eggnog --cpu 16 -m diamond
# 运行 RGI 前需已加载与 RGI 版本匹配的 CARD JSON 数据库 (rgi load --card_json card.json)
rgi main --input_sequence all_samples_contigs.fa --output_file rgi_contigs_out \
  --input_type contig --num_threads 16 --clean
# 用 geNomad 识别含 ARG 的质粒/前病毒 Contig，并在旁侧 ±10 kb 核查整合子/IS 注释以评估潜在可移动性！
genomad end-to-end --cleanup all_samples_contigs.fa genomad_out/ genomad_db/
```

---

## 5. 配套关键词与参考文献

### 本篇关联关键词卡片
* **功能通路与耐药组挖掘（本篇新增）**：[功能通路定量 HUMAnN3 分层贡献与 MinPath](../关键词库/宏基因组/功能通路定量HUMAnN3分层贡献与MinPath.md) · [非冗余基因目录 TPM 定量与 RNA_DNA 活性比](../关键词库/宏基因组/非冗余基因目录TPM定量与RNA_DNA活性比.md) · [耐药基因 CARD_RGI 质控与可移动元件共定位](../关键词库/宏基因组/耐药基因CARD_RGI质控与可移动元件共定位.md)
* **前序衔接**：[标记基因 MetaPhlAn4 与序列丰度 vs 细胞丰度](../关键词库/宏基因组/标记基因MetaPhlAn4与序列丰度vs细胞丰度.md) · [宏基因组共组装 MEGAHIT 与 DeBruijn 图菌株冒泡](../关键词库/宏基因组/宏基因组共组装MEGAHIT与DeBruijn图菌株冒泡.md)

### 参考文献
1. **Beghini F, McIver LJ, Blanco-Míguez A, et al. (2021).** *Integrating taxonomic, functional, and strain-level profiling of diverse microbial communities with bioBakery 3 (HUMAnN 3).* eLife 10:e65088.
2. **Ye Y, Doak TG (2009).** *A parsimony approach to biological pathway reconstruction/inference for genomes and metagenomes (MinPath).* PLoS Computational Biology 5(8):e1000465.
3. **Hyatt D, Chen GL, LoCascio PF, et al. (2010).** *Prodigal: prokaryotic gene recognition and translation initiation site identification.* BMC Bioinformatics 11:119.
4. **Alcock BP, Huynh W, Chalil R, et al. (2023).** *CARD 2023: expanded curation, support for machine learning, and resistome prediction at the Comprehensive Antibiotic Resistance Database.* Nucleic Acids Research 51(D1):D690–D699.
5. **Camargo AP, Roux S, Schulz F, et al. (2024).** *Identification of mobile genetic elements with geNomad.* Nature Biotechnology 42:1303–1312.
