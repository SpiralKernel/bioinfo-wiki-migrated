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

新增基因组带来的新基因发现率按幂律函数规律衰减：$\Delta n \propto N^{-\alpha}$（等效总泛基因规模随基因组数近似满足 $P(N) \approx \kappa N^{\gamma}$）：
- **开放泛基因组（Open Pangenome, 常见于水稻、玉米、大豆、人类及多栖息地细菌）**：递增指数 $\gamma > 0$（$\alpha \le 1$），哪怕纳入上百个材料新基因与独特结构变异仍保持持续增长不饱和；
- **闭合泛基因组（Closed Pangenome）**：$\gamma \to 0$（$\alpha > 1$），测定少数代表材料后整个种群基因库迅速趋于平稳饱和（实际采样不足或高度单克隆物种）。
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

## 延伸阅读与参考文献

* **本篇新增关键词卡片**：
  * [图比对器 vg_giraffe 与 GraphAligner 长读长映射](../关键词库/T2T与泛基因组/图比对器vg_giraffe与GraphAligner长读长映射.md)
  * [非比对分型 PanGenie 与多态复杂 SV 解码](../关键词库/T2T与泛基因组/非比对分型PanGenie与多态复杂SV解码.md)
  * [泛基因 PAV 统计 Heaps 定律与 Liftoff 防假缺失](../关键词库/T2T与泛基因组/泛基因PAV统计Heaps定律与Liftoff防假缺失.md)
* **核心文献**：
  1. **Sirén J, Monlong J, Chang X, et al. (2021).** *Pangenomics enables genotyping of known structural variants in 5,202 diverse genomes (vg giraffe).* Science 374:abg8871.
  2. **Ebler J, Ebert P, Clarke WE, et al. (2022).** *Pangenome-based genome inference allows efficient and accurate genotyping across a wide spectrum of variant classes (PanGenie).* Nature Genetics 54:518–525.
  3. **Shumate A, Salzberg SL (2021).** *Liftoff: accurate mapping of gene annotations.* Bioinformatics 37:1639–1643.
