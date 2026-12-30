---
title: "可变多聚腺苷酸化与转录本末端"
topic: "17-全长异构体与表观转录组"
updated: "2026-12-30"
aliases: ["可变多聚腺苷酸化（APA）与 3' UTR 长度动力学"]
---

# 可变多聚腺苷酸化与转录本末端

> 两条转录本的蛋白编码部分完全相同，为什么一条还会长出几百个碱基？编码区之后的非翻译区也属于转录本。即使蛋白序列不变，末端仍可能有不同长度。

[可变多聚腺苷酸化](../关键词库/全长异构体与表观转录/可变多聚腺苷酸化APA近端短UTR逃逸机制.md)常简写为 APA。这里先看同一末端外显子上用了哪个结束位置，再讨论用短读段估计[远端使用比例](../关键词库/全长异构体与表观转录/短读长APA推算DaPars_QAPA与APAlyzer比较.md)时有哪些不确定性。

## 一、近端 vs 远端 `poly(A)` 位点开关：`3' UTR` 缩短为何让蛋白产量翻倍？

以共享同一个终止密码子的两个转录本为例。若一种在该密码子下游 200 个碱基处结束，另一种在 800 个碱基处结束，二者 3′ 非翻译区相差 600 个碱基，编码的氨基酸序列却可以完全相同。若末端选择同时改变了编码外显子，就不能照搬这个结论。

1. **核心分子决定序列（`PAS`, Polyadenylation Signal）与切割复合体**：
   * 绝大多数真核 mRNA 在最终切割加尾点（`Cleavage Site, CS`）上游精确 **`10–30 nt`** 处含有高度保守的典型六联体 **`AAUAAA`**（或其常见变体 **`AUUAAA`**, 两者合计占人类功能性 `PAS` 的 **`~70%–80%`**），同时常在切割点下游附带 `U/GU-rich` 元件供 `CPSF` 与 `CstF` 复合体精准下刀并由 `PAP` 合成 `poly(A)` 尾（图 17-04-1）。
2. **`3' UTR` 变短如何逃逸抑制（肿瘤经典机制）？**
   * 正常分化静息组织往往偏爱使用更远的 **远端位点（`Distal PAS`）**——生成长 `3' UTR`，表面密集布满抑癌 `miRNA`（如 `let-7`）靶点与 destabilizing `AU-rich` 降解元件（`ARE`），把原癌基因蛋白严密按住；
   * 一旦细胞癌变或 T 细胞受抗原剧烈激活进入快速分裂，核心切割因子全局上调或特定元件失衡促使机制切向 **近端位点（`Proximal PAS`）**：同一基因生成的编码区（`CDS`）序列虽分毫不差，**却彻底甩掉了所有上游抑制陷阱而大幅提升稳定性与蛋白翻译输出**（又称 **串联 `3' UTR APA`**, 另有发生于上游内含子的 **内含子 `APA, IPA`** 直接切出截短不同蛋白末端）。

![可变多聚腺苷酸化APA机制：近端PAS产生短3端UTR甩脱miRNA和RBP抑制使蛋白暴涨](assets/17-04-apa-proximal-distal-mirna-escape.svg)

---

## 二、只有普通短读长 `RNA-seq` 时怎么推算 `APA`？`DaPars`、`QAPA` 与 `APAlyzer` 对比

短读段如果位于长、短两种形式共同拥有的区域，单条记录不能告诉我们它来自哪一种。远端独有区域的覆盖可以提供额外信息，但覆盖还会受到降解、测序偏好和其他剪接形式的影响。下面几类方法对这些信息的使用方式不同。

![短读长推算APA工具流对标：DaPars覆盖台阶无库发现 vs QAPA基于PolyASite伪比对 vs APAlyzer区段比率](assets/17-04-dapars-vs-qapa-apalyzer-short-read.svg)

| 短读长 `APA` 推算算法 | 数学核心思路与特征 | 核心指标输出与使用陷阱预警 |
|---|---|---|
| **`DaPars / DaPars2`（Xia 等, *Nat Commun* 2014）** | **`de novo` 覆盖阶梯两段线性回归**：无需事先依赖已知 `PAS` 注释表，在参考注释末外显子内直接搜索“组间 RNA-seq 覆盖深度突然明显下掉一大截（从高平台跌到低平台）的最佳拟合拐点”，从而推算远端位点使用比例 **`PDUI`**（Percentage of Distal poly(A) site Usage Index；数值越低代表越偏向近端位点截短，近端占比即 `1 - PDUI`） | 能抢先抓到数据库未标出的潜在近端转折！**陷阱**：极其脆弱于末端短基因外显子低覆盖噪声、3' 扩增测序建库衰减斜面，**容易把普通测序 3' 下降斜坡误判成伪 APA**！ |
| **`QAPA`（Ha 等, *Genome Biology* 2018）** | **知识库驱动 + 极速伪比对定量**：直接把权威高精度实验 `3'-end` 测序图谱库（如 `PolyASite / GENCODE`）的各个近端与远端 `3' UTR` 末端裁剪做成独立特征索引，交给 **`Salmon`** 极速执行 EM 算法拆算每个位点相对使用占比 **`PAU`**（Poly(A) Usage） | **抗测序噪音性能极优、速度飞快！** 且明确屏蔽了单一固定远端不代表完整真值的误差；缺陷是仅局限于库内已收录位点，且若邻近区两个 `PAS` 距离太近（`< 100–200 bp`）短读很难区分归属 |
| **`APAlyzer`（Wang & Tian, *Bioinformatics* 2020）** | `R/Bioconductor` 整合 `PolyA_DB` 精准库：分别划分近端公共核心区（`cUTR`）与延伸专属远端区（`aUTR`），联合统计 `3' UTR APA` 与 **内含子 `IPA`** 相对表达比（`RE`, Relative Expression）对比 | 原生兼顾极易被 `DaPars` 和 `QAPA` 忽略的 **内含子截断型 `IPA`（会产生截短蛋白变体）**；同样需防范总基因极低读段时的方差失真 |

---

## 三、长读长与直接 `3'-end` 测序（`PAS-seq / QuantSeq REV`）的绝对降维打击

与短读全靠“猜哪一段覆盖忽然掉台阶”截然不同，现代长读长 **`PacBio Iso-Seq` / `ONT Direct RNA`** 连同专门富集末端的 `QuantSeq 3' mRNA-seq / PAS-seq` 从分子物理末端自带真 **`poly(A)` 尾起点**直接读出来（`LAPA`、`TAPAS`）（图 17-04-3）：

![长读长与3端测序直接锁定单碱基polyA切割位点并扫描AAUAAA六聚体排雷Intrapriming](assets/17-04-longread-direct-pas-hexamer.svg)

1. **单核苷酸级高精度聚类（`Peak Clustering`）**：由于细胞内同一基因的 `CPSF` 切刀在物理位置上常允许轻微抖动 **`±10–20 nt`**（微型异质性 Microheterogeneity），生信流在去除 `Intrapriming` 假位点后，常规在 **`20–30 nt`** 窗口内聚合并算出所有真实端点的众数（Mode）作为一个规范 `PAS Cluster`，不仅精度达到单碱基，还能顺手直接测量同一分子跨整段 `CDS` 的剪接链是只配给了近端尾还是远端尾（揭示 **剪接–加尾协同偶联 Splicing-APA Coupling**）！
2. **双保险真 `PAS` 审计金标**：所有长读长声明的新发现 `APA` 簇，必须在切割上游 `-10` 到 `-30 nt` 区域检验是否富集出现 **`AAUAAA / AUUAAA` 经典六聚体基序**，且下游 `20 nt` 不存在 `≥ 60% A` 假引发片段，方可在投稿表格中大笔直书确认新 `PAS`！

---

## 四、实战工作流模板：`QAPA` 短读 `PAU` 定量与 `LAPA` 长读 `PAS` 精准定标

### 1. 短读长 `QAPA`：构建 3' UTR 索引 $\to$ `Salmon` 伪比对 $\to$ 计算 `PAU`

```bash
# 1) 整合参考注释 (genePred) 与实验 PAS 图谱 (PolyASite + GENCODE polyA) 构建 3' UTR 特征库
qapa build --db ensembl \
  -g ensembl_identifiers.txt \
  -p atlas.clusters.2.0.GRCh38.96.bed \
  -c gencode.v44.polyAs.bed \
  gencode.v44.genePred > qapa_3utrs.bed

# 2) 提取 3' UTR 序列并建立 Salmon 伪比对索引
qapa fasta -f GRCh38.primary_assembly.genome.fa qapa_3utrs.bed qapa_3utrs.fa
salmon index -t qapa_3utrs.fa -i qapa_salmon_idx -k 31 -p 16

# 3) 对每个短读 RNA-seq 样本极速定量（双端测序示例）
for s in ctrl_1 ctrl_2 trt_1 trt_2; do
  salmon quant -i qapa_salmon_idx -l A \
    -1 ${s}_R1.fastq.gz -2 ${s}_R2.fastq.gz \
    -p 16 --validateMappings -o salmon_qapa/${s}
done

# 4) 汇总计算每个近端/远端 PAS 的相对使用占比 PAU (Poly(A) Usage, 0-100%)
qapa quant --db ensembl salmon_qapa/*/quant.sf > qapa_pau_results.tsv
```

### 2. 长读长 `LAPA`：单碱基 `PAS Cluster` 识别与上游 `-30..-10 nt` 六聚体审计

```bash
# 准备 samples.csv（表头：sample,dataset,path，指向排序建索引后的长读长 BAM）
# 若 BAM 已由 isoseq refine 切除 poly(A) 尾，务必使用 --method end；
# 若保留原始软裁剪 poly(A) 尾（如未切尾 ONT BAM），可用 --method tail --min_tail_len 10
lapa \
  --alignment samples.csv \
  --fasta GRCh38.primary_assembly.genome.fa \
  --annotation gencode.v44.annotation.gtf \
  --chrom_sizes GRCh38.chrom.sizes \
  --method end \
  --output_dir lapa_out
```

```python
#!/usr/bin/env python3
"""扫描 LAPA polyA_clusters 峰值上游 [-30, -10] nt 的典型 PAS 六聚体，并复核下游 20 nt %A。"""
import pandas as pd
import pysam

HEXAMERS = ("AATAAA", "ATTAAA")  # 经典 AAUAAA / AUUAAA（DNA 字母表）
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")

def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]

fasta = pysam.FastaFile("GRCh38.primary_assembly.genome.fa")
chrom_lens = dict(zip(fasta.references, fasta.lengths))

# LAPA 输出 polyA_clusters.bed 中第 8 列 (0-based 索引 7) 通常为单碱基众数峰坐标 (polyA_site)
clusters = pd.read_csv(
    "lapa_out/polyA_clusters.bed", sep="\t", header=None,
    usecols=[0, 1, 2, 5, 7], names=["chrom", "start", "end", "strand", "peak"]
)

has_hexamer, low_down_a = [], []
for row in clusters.itertuples(index=False):
    clen = chrom_lens.get(row.chrom, 0)
    pos = int(row.peak)
    if row.strand == "+":
        up_seq = fasta.fetch(row.chrom, max(0, pos - 30), max(0, pos - 10)).upper()
        dn_seq = fasta.fetch(row.chrom, pos, min(clen, pos + 20)).upper()
    else:
        up_seq = revcomp(fasta.fetch(row.chrom, min(clen, pos + 10), min(clen, pos + 30)).upper())
        dn_seq = revcomp(fasta.fetch(row.chrom, max(0, pos - 20), pos).upper())

    has_hexamer.append(any(h in up_seq for h in HEXAMERS))
    low_down_a.append((dn_seq.count("A") / max(len(dn_seq), 1)) < 0.60)

clusters["canonical_PAS"] = has_hexamer
clusters["pass_no_intrapriming"] = low_down_a
print(f"Total clusters: {len(clusters)}")
print(f"Canonical AAUAAA/AUUAAA rate: {clusters['canonical_PAS'].mean():.2%}")
print(f"Pass Intrapriming (<60% A) rate: {clusters['pass_no_intrapriming'].mean():.2%}")
```

---

## 五、常见排障自查表

| 异常现象 | 根因定位 | 排查与修正动作 |
|---|---|---|
| `qapa quant` 输出为空或大量基因 `PAU` 丢失 | `qapa build` 的 `--db` / `ensembl_identifiers.txt` 与 `Salmon` 索引所用注释版本不一致 | 保证 `genePred`、标识符映射表与参考基因组来自同一 `Ensembl/GENCODE` 版本并统一去掉或保留版本号后缀 |
| `DaPars` 检出成千上万条全局 3' UTR 缩短，但 `QAPA` 无显著差异 | 实验组与对照组 RNA 降解度（3' 覆盖衰减斜率）不均衡，被 `DaPars` 误判为覆盖台阶 | 用 `RSeQC geneBody_coverage.py` 核查 5'→3' 覆盖均匀性，优先以 `QAPA` 或长读 `LAPA` 交叉验证 |
| `LAPA` 仅检出极少量 `PAS Cluster` | 输入的 `PacBio FLNC` 已被 `isoseq refine` 剥离了 `poly(A)` 尾巴，却误用了默认 `--method tail` | 已切尾的 `FLNC` BAM 须切换为 `--method end` 直接依据比对末端聚类；保留软裁剪尾的读段再用 `--method tail` |
| 新 `PAS` 簇上游 `-30..-10 nt` 经典六聚体占比异常偏低（`< 50%`） | 簇中混入大量 `Intrapriming` 假切断，或负链扫描时未对基因组序列取反向互补 | 检查下游 20 nt `%A` 分布并剔除 `≥ 60% A` 簇，同时核查负链坐标偏移与反向互补逻辑 |

---

## 关联关键词卡

* [可变多聚腺苷酸化APA近端短UTR逃逸机制](../关键词库/全长异构体与表观转录/可变多聚腺苷酸化APA近端短UTR逃逸机制.md)
* [短读长APA推算DaPars_QAPA与APAlyzer比较](../关键词库/全长异构体与表观转录/短读长APA推算DaPars_QAPA与APAlyzer比较.md)
* [长读长直测PolyA加尾信号AAUAAA精准定标](../关键词库/全长异构体与表观转录/长读长直测PolyA加尾信号AAUAAA精准定标.md)
