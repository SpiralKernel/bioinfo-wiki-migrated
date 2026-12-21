---
title: "病毒宏基因组 de novo 组装与参考偏差 rnaviralSPAdes"
topic: "16-病毒基因组与流行病学实时追踪"
updated: "2026-12-19"
---

# `01｜病毒宏基因组 de novo 组装`与参考偏差 `rnaviralSPAdes`

> **本篇定位**：病毒基因组虽仅几千至几万 `bp`，生信拼装却比几 `Gb` 哺乳动物基因组装还挑剔。面对咽拭子、野生蝙蝠或污水宏转录组，99% 读段是宿主核糖体 RNA 与细菌杂音；更致命的是，如果偷懒拿已知旧病毒当单参考基因组做“比对一致序列（Reference-guided Consensus）”，一旦遇上跨物种全新病毒、高变糖蛋白区（如 `Spike`）或 **`ORF8 Δ382` 等大型结构缺失**，参考骨架会生生“强行抹平真相”！

---

## 一、宿主背景剥离与宏病毒组信噪比拯救

一份未经筛选的临床鼻咽拭子 `RNA-seq` 里，真正属于病毒的读段常常只占 **`0.01%–5%`**。直接把整库塞进普通组装器或参考比对不仅耗时暴涨百倍，大量高度保守的人源/宿主内源逆转录病毒片段还会制造满屏虚假污染（图 16-01-1）：

![宏病毒组宿主核糖体RNA剥离Kraken2筛选与读段均一化前处理](assets/16-01-host-depletion-and-metavirome.svg)

1. **三层必行前置清洗线**：
   * **去接头与低质量截断（`fastp`）**：先切接头部与聚腺苷 `polyA/polyT` 尾噪声。
   * **严密宿主基因组 + rRNA 减除（`Bowtie2 / minimap2 + SortMeRNA`）**：将读段同时贴合到宿主参考（含人/动物线粒体与 rRNA 集），严格只导出 **双端均未贴中宿主（`-f 12` / unmapped pairs）** 的纯净残余池——切记务必保留端粒与非人细菌分选后极少量疑似病毒交叉区谨防误删内源性类病毒。
   * **快速物种警报与富集监控（`Kraken2`）**：用标准病毒+细菌+人全库做一轮极速 `k-mer` 预检，一眼确认样本体内到底是单株高载量主导，还是混杂多种细菌噬菌体污染。
2. **极度不均匀覆盖度（`Uneven Coverage`）应对**：
   * 宏病毒组中不同病毒片段与宿主的扩增深浅相差百万倍（`10×` 到 `100,000×`），传统为“均匀深度单倍体细菌”写的常规组装器（如早年基础 `SPAdes` 默认参数）极易被超高拷贝区当作重复序列误剪、或把高深区微弱错误率积攒成假枝条（Bubbles）。

---

## 二、为什么参考引导比对会“抹杀结构变异与新病毒”？（Reference Bias）

当面对“追踪已知疫情毒株”之外的新发未知疫情或高演化速率变异株时，仅靠单线性参考序列比对还原共识序列存在三大死穴（图 16-01-2）：

![参考引导比对偏差抹杀大型缺失ORF8与高分歧新病毒vs从头组装对照](assets/16-01-viral-denovo-vs-reference-bias.svg)

1. **高分歧序列直接丢包（Mapping Dropout）**：当新病毒与库内最近参考亲戚在高度可变区（例如冠状病毒刺突 `RBD` 或诺如病毒衣壳区）核苷酸一致性跌破 **`75%–80%`** 时，`bwa-mem` 或 `bowtie2` 会直接拒绝比对这批读段，结果该区域全部空窗脱漏或被参考底色替代！
2. **参考偏倚强吞插入与大缺失（Large Indel Erasure）**：新冠流行早期曾监测到著名的 **`ORF8 Δ382`（382 nt 整段连续缺失）** 及各种刺突蛋白末端截短突变。常规短读长比对器在缺口边缘软裁剪（Soft-clip）后极易判成低覆盖缺口，下游粗心设阈值时就会把缺失误填为 `N` 甚至被旧参考序列填充成假装完全没有缺失！
3. **掩盖病毒“准种微群落（Quasispecies）”结构**：单线性参考被迫将共存在样本内的重组体或双毒株硬挤成一条杂合均值一致线，丢失真实亚株拓扑连接。

---

## 三、`coronaSPAdes / rnaviralSPAdes`（Meleshko）：用蛋白 `HMM` 图拓扑破译参考盲区

为了兼顾 `de novo` 无参考偏倚的优势与碎片化 RNA 拼接的断裂危机，俄罗斯圣彼得堡 `SPAdes` 团队（Meleshko 等 / Bushmanova 等）在 `SPAdes` 架构之上打造了专用引擎 **`rnaviralSPAdes`** 与 **`coronaSPAdes`**（图 16-01-3）：

![rnaviralSPAdes与coronaSPAdes组装De Bruijn图结合蛋白HMM路径提取机制](assets/16-01-rnaviralspades-hmm-graph.svg)

1. **`rnaviralSPAdes` 对症处理极度不均与 RNA 准种气泡**：
   * 针对 RNA 病毒准种微突变密集、深度跨几个数量级跃变的 De Bruijn 图特征，重构了自动动态调整的多 `k-mer` 气泡坍塌（Bubble collapsing）与末端毛刺剪除逻辑——在不弄丢真病毒亚型大分支的前提下，把高深测序积累的随机错误尖刺干净压平回主单倍型骨架，大幅延展重叠群（`Contig`）完整度。
2. **`coronaSPAdes` 的革命性绝技——蛋白质谱型 `HMM` 引导路径提取（`HMM-guided Path Extraction`）**：
   * 哪怕在严重混合的野外蝙蝠泄殖腔拭子中，核酸层面的序列早已分歧巨大、无法用常规 `BLASTn` 挂回已知参考株，从而使病毒组装图在低深度节点或宿主重复处卡壳断裂；
   * `coronaSPAdes`（扩展自 `biosyntheticSPAdes`）**不在核苷酸层面贴标签**，而是在组装图上扫描高度保守的**病毒复制酶（如 `RdRp`、`3CLpro`、解旋酶等）蛋白结构域隐马尔可夫模型（`pHMM`）**：
   * 一旦发现相邻断裂重叠群恰巧各自落入同一套冠状病毒关键蛋白结构域的上下游拓扑通路，算法便直接穿过低信噪杂图桥梁把它们精确缝合出一条接近全长的新发 RNA 病毒基因组！这一招既完全免疫了碱基级“参考序列偏倚”，又能突破高度分歧跨种界线发现新病原体。

---

## 四、实战工作流模板

### 4.1 宏转录组未知病毒发现全流程：`fastp` + `Bowtie2` 去宿主 + `rnaviralSPAdes / MEGAHIT` + `DIAMOND` + `CheckV`

```bash
# 1. 去接头、polyG/polyA 尾与低质量碱基
fastp \
  -i raw_R1.fastq.gz -I raw_R2.fastq.gz \
  -o clean_R1.fastq.gz -O clean_R2.fastq.gz \
  --detect_adapter_for_pe --trim_poly_g --trim_poly_x \
  --qualified_quality_phred 20 --length_required 50 --thread 8

# 2. 宿主基因组 + rRNA 剥离（仅导出双端均未比对到宿主的读段：-f 12 -F 256）
bowtie2 -x ref/host_genome_and_rRNA -1 clean_R1.fastq.gz -2 clean_R2.fastq.gz -p 16 | \
  samtools view -b -f 12 -F 256 - | \
  samtools sort -n -@ 8 - | \
  samtools fastq -1 unmapped_R1.fastq.gz -2 unmapped_R2.fastq.gz -0 /dev/null -s /dev/null -n -

# 3. Kraken2 快速物种组成摸底（排查细菌/噬菌体压倒性污染）
kraken2 --db /db/kraken2_pluspf --paired --threads 16 \
  --report qc/sample.k2report --output /dev/null \
  unmapped_R1.fastq.gz unmapped_R2.fastq.gz

# 4. 病毒专用从头组装（RNA 病毒首选 rnaviralSPAdes；冠状病毒可用 coronaspades.py 启用 HMM 缝合；
#    超大深度复杂宏样本内存受限时可回退至 MEGAHIT 或 metaSPAdes）
rnaviralspades.py -1 unmapped_R1.fastq.gz -2 unmapped_R2.fastq.gz -t 16 -m 64 -o asm_rnaviral
# megahit -1 unmapped_R1.fastq.gz -2 unmapped_R2.fastq.gz -t 16 --min-contig-len 500 -o asm_megahit

# 5. DIAMOND blastx 蛋白级同源注释（检索 RVDB 或 NCBI NR 蛋白库，突破核酸高分歧盲区）
diamond blastx \
  --query asm_rnaviral/scaffolds.fasta \
  --db /db/rvdb_prot_v29.dmnd \
  --outfmt 6 qseqid sseqid pident length evalue bitscore stitle \
  --evalue 1e-5 --max-target-seqs 5 --sensitive --threads 16 \
  --out annot/viral_diamond_blastx.tsv

# 6. CheckV 评估病毒重叠群完整度、宿主侧翼嵌合（Provirus）与污染风险
checkv end_to_end asm_rnaviral/scaffolds.fasta checkv_out -d /db/checkv-db-v1.5 -t 16
```

### 4.2 Python 实战：整合 `CheckV` 与 `DIAMOND` 结果筛选高置信新病毒重叠群并标记宿主嵌合

```python
import pandas as pd

def triage_viral_contigs(checkv_tsv: str, diamond_tsv: str,
                         min_len: int = 1000, max_host_genes: int = 2):
    """联合 CheckV 质量评估与 DIAMOND 蛋白注释，剔除纯宿主假阳性并预警前病毒嵌合。"""
    cv = pd.read_csv(checkv_tsv, sep="\t")
    dm_cols = ["qseqid", "sseqid", "pident", "aln_len", "evalue", "bitscore", "stitle"]
    dm = pd.read_csv(diamond_tsv, sep="\t", names=dm_cols)

    # 每个 contig 仅保留 bitscore 最高的代表病毒蛋白命中
    best_hit = dm.sort_values("bitscore", ascending=False).drop_duplicates("qseqid")
    merged = cv.merge(best_hit, left_on="contig_id", right_on="qseqid", how="inner")

    # 筛选条件：长度达标、含至少 1 个病毒基因、宿主基因数受控、CheckV 非极低质量
    high_conf = merged.loc[
        (merged["contig_length"] >= min_len)
        & (merged["viral_genes"] >= 1)
        & (merged["host_genes"] <= max_host_genes)
        & (merged["checkv_quality"].isin(["Complete", "High-quality", "Medium-quality"]))
    ].copy()

    # 若 CheckV 标记 provirus == "Yes"，提示下游务必使用 checkv_out/proviruses.fna 裁剪后的纯净病毒区
    high_conf["trim_host_flanks_required"] = high_conf["provirus"].eq("Yes")
    keep_cols = [
        "contig_id", "contig_length", "checkv_quality", "completeness",
        "viral_genes", "host_genes", "trim_host_flanks_required", "pident", "stitle",
    ]
    return high_conf[keep_cols].sort_values(["completeness", "contig_length"], ascending=False)

# 示例调用：
# viral_candidates = triage_viral_contigs("checkv_out/quality_summary.tsv", "annot/viral_diamond_blastx.tsv")
# print(viral_candidates.head(10))
```

---

## 五、常见排障自查表

| 典型故障现象 | 高概率底层根因 | 立即核查与工程修复动作 |
|---|---|---|
| `rnaviralSPAdes` 内存爆表（OOM）或单样本卡死十余小时 | 宿主 rRNA/基因组剥离不彻底，或样本某高拷贝病毒区覆盖度超 `100,000×` 造成 De Bruijn 图毛刺爆炸 | 先核对 `bowtie2` 后残余读段数与 `Kraken2` 宿主占比；若病毒深度极端超高，用 `bbnorm.sh target=100` 做数字均一化后再组装，或改用低内存的 `MEGAHIT` |
| 从头组装得到的病毒全长比参考株短了 `300–400 bp`，怀疑组装断裂 | 既可能是真实的大型结构缺失（如 `ORF8 Δ382`），也可能是末端低深度截断 | 将原始清洗读段回贴至 `de novo` contig 检查断点两侧是否存在连续跨越缺口的配对读段（Spanning Pairs），并用 `minimap2` 比对旧参考核实缺失坐标 |
| `DIAMOND blastx` 命中大量“未知逆转录病毒 / 噬菌体”，但 `CheckV` 显示 `host_genes` 极高 | 宿主基因组中的内源逆转录病毒元件（ERV）或未剥离干净的伴生细菌前噬菌体混入 | 严格按 `CheckV` 的 `host_genes` 与 `provirus` 标志过滤；新病原发现必须在 `CheckV` 裁剪宿主侧翼并排查试剂盒常见污染病毒（Kitome）后再下结论 |
| 高度分歧新病毒在 `BLASTn` 完全搜不到命中，误以为样本阴性 | 远缘 RNA 病毒核酸一致性可低至 `< 60%`，核苷酸比对完全失效，仅保守复制酶 `RdRp` 蛋白域保留可辨识同源性 | 务必执行蛋白级 `DIAMOND blastx --sensitive` 或 `HMMER (hmmscan)` 扫描 `RdRp` 结构域，并优先采用 `coronaspades.py / rnaviralspades.py` 跨过低相似区 |

---

## 关联关键词卡

* [病毒组装rnaviralSPAdes与参考引导偏差](../关键词库/病毒基因组与流行病/病毒组装rnaviralSPAdes与参考引导偏差.md)
* [病毒基因组大型缺失ORF8与宿主核酸剥离](../关键词库/病毒基因组与流行病/病毒基因组大型缺失ORF8与宿主核酸剥离.md)
* [宏病毒组准种覆盖度与Kraken2去污](../关键词库/病毒基因组与流行病/宏病毒组准种覆盖度与Kraken2去污.md)