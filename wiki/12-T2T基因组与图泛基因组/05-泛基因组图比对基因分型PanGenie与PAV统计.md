# 05｜泛基因组图比对、复杂变异 `PanGenie` 分型与 `PAV` 统计

> **本篇定位**：建出再宏伟的泛基因组图，若不能以低成本赋能手头的数百上千份二代 `Illumina` 重测序样本或三代临床队列，图谱就只能停留在展示欣赏层面。本篇打通图泛基因组落地的三大关键实用模块：**短/长读长图比对（`vg giraffe` / `GraphAligner`）**、**绕过逐碱基比对瓶颈直接用单倍型 $k$-mer 高精分型复杂结构变异的 `PanGenie`**，以及群体存在/缺失基因集（**`PAV`**）分析中极易因“基因注释漏标”捏造出海量伪缺失的 **`Liftoff`** 避坑指南。
>
> **前置衔接**：泛基因组图拓扑建造见[第 04 篇](04-图泛基因组构建MinigraphCactus与PGGB拓扑.md)；常规线性 SV 与左对齐见[专题一第 05/07 篇](../01-测序技术与基因组变异/05-结构变异CNV与PAV.md)。

---

## 一、图比对引擎：`vg giraffe`（短读长）与 `GraphAligner`（长读长）

把一条来自受检患者的测序读段帖向拥有几百条交织路径的变异图，难点在于防止组合路径数随着单倍型个数呈指数级爆发（图 12-05-1）：

![vg giraffe借助GBWT单倍型索引映射短读长 vs GraphAligner跨越长气泡锚定](assets/12-05-vg-giraffe-and-graphaligner-mapping.svg)

1. **`vg giraffe`（Sirén 等, *Science*, 2021）**：
   - **关键革新**：并非对着原始图所有理论可能组合蛮力搜索（否则图里每遇到 10 个二等位变异就有 2¹⁰ = 1,024 条真假嵌合路径），`vg giraffe` 依托 **单倍型压缩索引（`GBWT`）与最小化种子（Minimizer）索引**，**只沿着群体中真实存在过的生物学单倍型路径延伸种子**！
   - 效果震撼：在容纳上千条单倍型的人类泛基因组图上，双端 `150 bp` 短读长比对速度几乎追平单参考常规 `BWA-MEM`，同时在结构变异气泡和高度多态 `HLA / 免疫区` 消除参考偏倚、大幅降低虚假错配比对率；比对产出 `GAM / GAF` 后可通过 `vg pack + vg call` 联合分型，或 `vg surject` 投射回传统参考坐标供常规流程使用。
2. **`GraphAligner`（Rautiainen & Marschall, *Genome Biol*, 2020）**：
   - 面向 **`HiFi` / `ONT` 长读长**而生的图形图比对器（输出标准通用图比对文本 **`GAF`** 格式），采用最小化器锚定 + 带宽受限动态规划位并行（Bit-parallel DP）穿过图上有环及大幅结构气泡区域，也是 `Verkko` 自身组装穿图的核心组件之一。

---

## 二、绕过传统比对瓶颈：`PanGenie` 基于单倍型 $k$-mer 统计直接分型复杂 `SV`

传统基于比对的变异检出器（如 `Manta / Delly`）在串联重复、大型移动转座子（TE）与微同源片段复制区往往大面积漏检或分不清杂合/纯合拷贝数——因为短读长根本无法在这些高度重复边界给出唯一 MAPQ > 0 的位置比对！

**`PanGenie`**（Ebler 等, *Nat Genet*, 2022）独辟蹊径（图 12-05-2）：

![PanGenie无需比对直接统计图单倍型气泡特异k-mer频数经HMM精准推理SV基因型](assets/12-05-pangenie-kmer-sv-genotyping.svg)

1. **核心原理（Alignment-free Haplotype Inference）**：
   * 前置输入是一套早已分好相的**泛基因组气泡变异 VCF（记录着面板上几十份高质量三代组装的每个气泡等位基因到底落在哪一条单倍型背景里）**；
   * 面对临床仅测了普通 **`30× Illumina` 短读长** 的样本时，`PanGenie` **根本不做全基因组读段比对**！它只利用极速 `k-mer` 计数器统计该样本中分别匹配左侧/右侧多态等位基因的独特 `k-mer` 实测拷贝深度；
   * 随后在沿染色体展开的 **Li–Stephens 单倍型隐马尔可夫模型（HMM）** 上同时借用已知单倍型的连锁不平衡（LD）背景概率推断出最可能的单倍型配对路径。
2. **实战定位边界**：
   `PanGenie` 能让廉价短读长重测序队列精准找回海量原本看不到的复杂插入、多等位 `VNTR` 与基因拷贝数变异——**前提红线是：该变异必须原本已经被上游三代高质量分相图谱捕获收录进来**（它分型已知多态面板极强，无法从零“无中生有”发现面板里完全不存在的新孤儿突变）。

```bash
# PanGenie 一步以高分相 VCF 图谱面板为基准，直接从廉价短读长 FASTQ 联合推算 SV + SNP 基因型
PanGenie -i sample_illumina_reads.fastq \
  -r reference.fa \
  -v phased_pangenome_bubbles.vcf \
  -t 16 -o sample_genotyped
```

---

## 三、`PAV` 泛基因统计、Heaps 定律曲线与“注释差异伪装成的假缺失”

农作物与微生物泛基因组研究必画两张标志图：展示随加入样本数 $N$ 增加时基因集如何递增与衰减的 **Heaps 定律曲线**（区分 Core 核心基因 vs Dispensable / Shell / Cloud 非必需可变基因），以及跨品种蛋白存在/缺失（**Presence–Absence Variation, `PAV`**）热图（图 12-05-3）。

![Heaps定律开放与闭合泛基因增长曲线及Liftoff与深度交集排除注释漏标假PAV](assets/12-05-heaps-law-and-false-pav-trap.svg)

### 1. Heaps 定律生长模型（Tettelin 等, 2008）与开放/闭合判定

新增基因组带来的新基因发现率按幂律函数规律衰减：$\Delta n \propto N^{-\alpha}$（当 $\alpha < 1$ 时，积分后总泛基因规模随基因组数近似满足幂律增长 $P(N) \approx \kappa N^{\gamma}$，其中 $\gamma = 1 - \alpha$）：
- **开放泛基因组（Open Pangenome, 常见于水稻、玉米、大豆、人类及多栖息地细菌）**：$\alpha < 1$（对应幂律增速 $\gamma = 1 - \alpha > 0$），总泛基因规模呈幂律持续递增不饱和，哪怕纳入上百个材料仍不断涌现新基因与独特结构变异；
- **对数增长临界边界（$\alpha = 1, \gamma = 0$）**：恰处于开放与闭合的分界点，新增速率按调和级数（$\Delta n \propto N^{-1}$）衰减，总泛基因规模呈**对数增长**（$P(N) \propto \ln N$，数学上仍发散开放，但不属于 $\gamma > 0$ 的幂律增长）；
- **闭合泛基因组（Closed Pangenome）**：$\alpha > 1$，级数收敛，测定少数代表材料后整个种群基因库迅速趋于平稳饱和（常见于生态位高度特化或高度单克隆物种）。
*(注：画拟合曲线时务必展示全部随机抽样排列组合的上下分布包络带，防止特定选株顺序制造伪突变拐点。)*

### 2. 泛基因组领域最高发的低级灾变：**拿“从头注释工具漏标差异”当成生物学真 `PAV` 缺失！**

假设拿 20 个品种各自独立组装的序列直接各自跑一遍 `BRAKER / Augustus`，然后拿直系同源聚簇工具 `OrthoFinder` 比对各自切出的蛋白列表——结果惊人地发现“品种 B 缺失了 1,200 个重要抗病基因！”

> [!CAUTION]
> **这 1,200 个“缺失基因”里面，往往有 `30%–70%` 根本不是DNA序列真丢了，而是基因注释预测软件（`BRAKER` / `Maker`）在品种 B 里把该基因给漏预测了、或者由于微小组装框架/RNA-seq 覆盖恰巧偏低没切出外显子！**
>
> **合格 PAV 验证两步铁律（缺一不可）**：
> 1. **必须用同源投射工具如 `Liftoff`（Shumate & Salzberg, *Bioinformatics*, 2021）或 `miniprot` 把所有非冗余泛基因序列重新反向映射到每一个个体组装基因组上**：只要在品种 B 的基因组 DNA 上能以 `>90%` 覆盖度和完整开放阅读框比对找回，它就只是“上游注释漏标”，绝对不是真缺失！
> 2. **结合原始 Illumina / HiFi 测序深度交叉校验**：即使组装版因为装配缝隙丢失某段序列，如果在品种 B 原始未经组装的高精度测序读段中依然能满深度比中该基因编码外显子，则属于**组装不完整假缺失**而非真实遗传 `PAV`！

---

## 四、图比对（`vg giraffe / GraphAligner`）、组装变异与 `PAV` 去伪实战工作流模板

```bash
# 1. 短读长图比对（vg giraffe）+ 基于图覆盖度的变异分型（vg pack + vg call）及线性回投（vg surject）
vg giraffe -Z pangenome.gbz \
  -f sample_R1.fq.gz -f sample_R2.fq.gz \
  -t 16 > sample.gam

vg pack -x pangenome.gbz -g sample.gam -Q 5 -t 16 -o sample.pack
vg call pangenome.gbz -k sample.pack -s SAMPLE_ID -t 16 > sample.graph.vcf

# 若需兼容传统线性 BAM 下游流程，可按主参考路径无损投影回线性坐标
vg surject -x pangenome.gbz -b -t 16 sample.gam \
  | samtools sort -@ 8 -o sample.surjected.bam
samtools index sample.surjected.bam

# 2. 长读长穿图比对（GraphAligner）与分相组装级结构变异检出（SVIM-asm）
GraphAligner -g pangenome.gfa -f sample_hifi.fastq.gz -a sample_hifi.gaf -x vg -t 16

minimap2 -a -x asm5 --cs -r2k -t 16 ref.fa sample.hap1.fa | samtools sort -@ 8 -o hap1.bam
minimap2 -a -x asm5 --cs -r2k -t 16 ref.fa sample.hap2.fa | samtools sort -@ 8 -o hap2.bam
samtools index hap1.bam && samtools index hap2.bam
svim-asm diploid svim_out/ hap1.bam hap2.bam ref.fa

# 3. 合格 PAV 去伪双校验：Liftoff 反向同源投射 + mosdepth 原始读段外显子覆盖度核验
liftoff -g pan_genes.gff3 -o target_lifted.gff3 -u target_unmapped.txt -p 16 target_asm.fa ref.fa
mosdepth -t 8 -b pan_genes_cds.bed target_cov target_reads_to_ref.bam
```

```python
import pandas as pd

# 4. 合并 Liftoff 投射覆盖度与原始读段深度，构建防“注释漏标”伪缺失的 0/1 PAV 判定表
# 假设 liftoff_cov.tsv 含 [gene_id, sample, lift_cov]，read_depth.tsv 含 [gene_id, sample, mean_depth, sample_median]
lift = pd.read_csv("liftoff_cov.tsv", sep="\t")
depth = pd.read_csv("read_depth.tsv", sep="\t")
df = lift.merge(depth, on=["gene_id", "sample"], how="outer").fillna({"lift_cov": 0.0, "mean_depth": 0.0})

# 双重去伪门控：只要基因组同源投射覆盖 >= 90%，或原始测序读段深度 >= 样本中位深度的 25%，即判为“存在 (1)”
df["present"] = ((df["lift_cov"] >= 0.90) | (df["mean_depth"] >= 0.25 * df["sample_median"])).astype(int)
pav_matrix = df.pivot(index="gene_id", columns="sample", values="present").fillna(0).astype(int)
pav_matrix.to_csv("curated_pav_matrix.tsv", sep="\t")
print(f"PAV 矩阵维度: {pav_matrix.shape}（Core 基因数={(pav_matrix.sum(axis=1) == pav_matrix.shape[1]).sum()}）")
```

---

## 五、图比对、`PanGenie` 分型与 `PAV` 统计常见排障自查表

| 异常表现 | 底层原因剖析 | 排查与纠正举措 |
|---|---|---|
| **`PanGenie` 漏检某临床样本独有的新发大片段缺失/插入** | `PanGenie` 本质是对“已知分相图谱面板气泡”做 $k$-mer 分型，无法发现面板外的新发孤儿变异 | `PanGenie` 用于群体已知多态 SV 高精分型；新发罕见结构变异需结合长读长 `SVIM-asm / Sniffles2` 或局部从头组装补查 |
| **直接合并各品种从头注释后报出数千个差异 `PAV` 缺失基因** | 不同材料基因预测软件（`BRAKER / Maker`）漏标或外显子边界切分不一致伪装成假缺失 | 强制执行 `Liftoff` 反向同源投射 + 原始测序读段 `mosdepth` 覆盖度双重复核，剔除注释漏标与组装缺口假阳性 |
| **`vg giraffe` 运行极慢或生成的 `.gam` 文件占用数百 GB 磁盘** | 未配套预建 `.min / .dist` 索引导致现场重算，或全队列无压缩落盘原始 `GAM` | 优先使用 `Minigraph-Cactus --giraffe` 同步输出的完整 `.gbz / .dist / .min` 索引三件套，并通过管道直连 `vg pack` 减少大文件落盘 |
| **Heaps 定律曲线出现剧烈锯齿或伪饱和拐点** | 仅按单一固定样本添加顺序（例如先加近缘系再加远缘野生种）拟合，引入强烈顺序偏倚 | 对样本排列顺序执行 `≥ 100` 次随机置换抽样，展示均值曲线与分位数包络带后再拟合幂律指数 $\alpha$ |

---

## 延伸阅读与参考文献

* **本篇新增关键词卡片**：
  * [图比对器 vg_giraffe 与 GraphAligner 长读长映射](../关键词库/T2T与泛基因组/图比对器vg_giraffe与GraphAligner长读长映射.md)
  * [非比对分型 PanGenie 与多态复杂 SV 解码](../关键词库/T2T与泛基因组/非比对分型PanGenie与多态复杂SV解码.md)
  * [泛基因 PAV 统计 Heaps 定律与 Liftoff 防假缺失](../关键词库/T2T与泛基因组/泛基因PAV统计Heaps定律与Liftoff防假缺失.md)
* **核心文献**：
  1. **Sirén J, Monlong J, Chang X, et al. (2021).** *Pangenomics enables genotyping of known structural variants in 5,202 diverse genomes (vg giraffe).* Science 374:abg8871.
  2. **Ebler J, Ebert P, Clarke WE, et al. (2022).** *Pangenome-based genome inference allows efficient and accurate genotyping across a wide spectrum of variant classes (PanGenie).* Nature Genetics 54:518–525.
  3. **Shumate A, Salzberg SL (2021).** *Liftoff: accurate mapping of gene annotations.* Bioinformatics 37:1639–1643.
