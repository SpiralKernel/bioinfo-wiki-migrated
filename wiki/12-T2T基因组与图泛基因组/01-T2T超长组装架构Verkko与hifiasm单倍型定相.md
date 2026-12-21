# 01｜T2T 超长组装架构：`Verkko / hifiasm` 与单倍型定相

> **本篇定位**：过去二十年所谓“参考基因组完成图”，实际上往往藏着数百个测不通的白色缺口（N-gaps）和混为一谈的母源/父源嵌合体。直到 `PacBio HiFi` 高精度长读长与 `ONT Ultra-Long (≥100 kb)` 超长读长耦合，才诞生了真正实现“**端粒到端粒无间隙 + 二倍体两套单倍型完整分相（T2T Diploid Assembly）**”的现代化架构。本篇拆解 **`Verkko`** 与 **`hifiasm --ul`** 的混合图构建机理、Trio 与 Hi-C 分相原理，以及极其容易看混的 **Switch Error vs Hamming Error** 定量辨析。
>
> **前置衔接**：`HiFi` 与 `ONT` 物理信号对比详见[专题一第 02 篇](../01-测序技术与基因组变异/02-三代单分子长读长测序原理.md)；`de Bruijn / OLC` 基础与传统 `N50 / BUSCO` 评估见[专题六第 02 篇](../06-序列比对组装与分子演化/02-索引结构BWT与从头基因组组装评估.md)。

---

## 一、`HiFi + ONT Ultra-Long` 黄金搭档：为什么单靠其中一种很难实现 T2T？

高真核生物基因组里的最硬骨头——着丝粒高阶串联重复（`HOR`）、近端着丝粒短臂核糖体串联阵列（`rDNA`）以及数十万 bp 的高度同源片段重复（Segmental Duplications）——同时对长度与准确度提出苛刻需求（图 12-01-1）：

![HiFi与ONT超长读长协同驱动Verkko与hifiasm组装架构图](assets/12-01-t2t-assembly-verkko-and-hifiasm-ul.svg)

1. **单靠 `PacBio HiFi`（`15–20 kb`, `Q30`）的边界**：准确度极高（`99.9%`），足以分辨相似度 `99.9%` 的旁系重复单体微弱 SNP 差异；但遇到**长度跨越 `50–200 kb` 的完全一致串联拷贝**时，不到两万 bp 的读段全部陷进重复体内部无法看到两端锚定锚点，图结构被迫闭合打结；
2. **单靠 `ONT Ultra-Long`（`N50 ≥ 100 kb`, 可达数百 kb）的边界**：长度足以直接一口跨过整个巨大重复带看到两端唯一序列；但早年及部分噪声残余让它分不清相似度 `>99.5%` 的两份近同源旁系复制，容易把两条不同染色体或双倍体单倍型揉碎拼错。

### 两大旗舰混合组装器：`Verkko` vs `hifiasm --ul`

| 核心机制与工程特征 | **`Verkko`**（Rautiainen 等, *Nat Biotechnol*, 2023） | **`hifiasm --ul`**（Cheng 等, *Nat Methods*, 2024） |
|---|---|---|---|
| **核心构图策略** | 先拿高精 `HiFi` 建出极高保真的多重 de Bruijn 分辨单倍型主图（MBG/Unitig graph），再把 **`ONT Ultra-Long`** 读段直接比对/穿透该图谱以线性化解析复杂重复气泡与大环路 | 延续极速全内存 String Graph（重叠群图），先建高精度 `HiFi` 弦图并同步融合 `ONT UL` 长跨越信息直接穿引断连结节 |
| **原生支持分相信号** | 父母本 Trio $k$-mer、配套 `Hi-C` 或仅凭单倍型图本身局部气泡自动拓扑解缠 | 同一命令原生整合 **`--h1 / --h2` (Hi-C)**、**`-1 / -2` (`yak` Trio)** 与 **`--ul` (`ONT`)** 实现单倍型共分相 |
| **算力资源与生态定位** | 基于 `Snakemake` 工作流（自带组件极多），非常适合追求人类/标准样本全自动化无间隙极致连续度的团队 | 单体 C++ 极高效可执行程序，计算速度极快、内存紧凑，兼顾大小动植物多倍体及大型队列（HPRC 首选核心之一） |

---

## 二、单倍型分相（Phasing）：`Trio` vs `Hi-C`，以及 Switch 与 Hamming 误差天壤之别

二倍体组装产出的两套序列（`hap1 / hap2`）绝不是两条毫无关联的短片段碎片堆，评估两套单倍型到底“分得干不干净”，行业金标准工具 `yak`（伴随 `hifiasm`）与 `Merqury` 会汇报两个极易混用的指标（图 12-01-2）：

![Switch Error低切换 vs 全局单次倒换引爆50% Hamming Error精确对比](assets/12-01-haplotype-phasing-switch-vs-hamming.svg)

1. **`Switch Error`（相邻杂合位点切换错误率）**：衡量沿着染色体顺序走，每逢经过一对相邻杂合变异时，两条单倍型发生“左右交叉换错对”的局部频率。
2. **`Hamming Error`（全局亲本错配总比例）**：把一整条拼接出来的染色体 contig 直接拿去跟真正已知的父源/母源参考对比，统计其中所有等位基因或特异 $k$-mer 归属错误的总比例。

> [!WARNING]
> **经典悖论算例：为何 `Switch Error` 极低，`Hamming Error` 却飙升到 `50%`？！**
> 设想某条完整的染色体长 100 Mb，全程共有 `10,000` 个均匀分布的杂合 SNP。如果分相过程中在最中间第 `5,000` 号位点**仅仅发生过 `1` 次跨纯合沙漠区的单点错误切换**（前面 `5,000` 步全归母本，后面 `5,000` 步全翻去父本）：
> - 局部 **`Switch Error` = `1 / 9,999 ≈ 0.01%`**（看似神级近乎零错误！）；
> - 全局 **`Hamming Error` = `5,000 / 10,000 = 50%`**（整整半条染色体错挂到了另一位亲本名下，变成一锅“50/50 嵌合拼盘”！）。
>
> **工程选型启示**：
> - **`Trio Binning`（父母本双亲短读长 `yak count`）**：直接利用亲本特异 $k$-mer 做全局锚定，可彻底保证整条染色体不跨大段颠倒（Hamming Error `< 0.5%`），但需要采集双亲家系样本且父母共有的大段近交纯合区依然无法区分亲源；
> - **`Hi-C` 物理构象辅助分相（`--h1 / --h2`）**：无需父母本！同一条染色体（同一物理单倍型在细胞核内高度倾向自身折叠成同一染色体域，`cis` 交互远多于 `trans`），所以 `Hi-C` 能在不靠家系的单体野生动植物样本上把整条染色体的长程嵌合率（Hamming Error）压低到 `1%` 以下——**但前提是确保没有同源重组强干扰且 Hi-C 文库有效长距离 `cis` 比例充足**。

---

## 三、`CHM13v2.0` 的 `~200 Mb` 新疆域与端粒完整性 `tidk` 检验

2022 年发布的 **T2T-`CHM13v2.0`**（结合纯合葡萄胎细胞系无等位干扰优势，加上 HG002 的 Y 染色体补全）首次交出人类无间隙参考基因组，相较 `GRCh38` 足足**新增了约 `200 Mb`（占人类基因组近 `8%`）以往完全丢失或被填充成 `N` 的“基因组暗物质”**（主要包含全套近端着丝粒染色体 `13/14/15/21/22` 短臂 `rDNA` 阵列、全部着丝粒 α-卫星序列及庞大片段重复）。

宣称自己的组装达到了“T2T（Telomere-to-Telomere）”级别，最低门槛必须用量化脚本核查两项硬指标：
1. **无 N-gap 连续性**：每条染色体从头到尾 `Ns = 0`（单条 Scaffold 即是一整条完整 Contig）；
2. **双端端粒基序完整（`tidk` 检出）**：使用轻量工具 **`tidk`**（Telomere Identification Toolkit）扫描各条序列首尾 10–50 kb 窗口内的高度串联端粒六聚体/七聚体基序，确认**两条端粒均存在数百至数千拷贝的规范定向端粒重复**（脊椎动物 `TTAGGG` / 植物典型 `TTTAGGG`；见图 12-01-3）：

![CHM13v2.0新增约200Mb暗区分布与tidk染色体双端端粒基序检查标准](assets/12-01-chm13-200mb-and-telomere-check.svg)

```bash
# 1. hifiasm 联合 HiFi + ONT Ultra-Long + Hi-C 一步端到端分相组装
hifiasm -o sample.asm -t 32 \
  --ul ont_ultralong.fastq.gz \
  --h1 hic_R1.fastq.gz --h2 hic_R2.fastq.gz \
  hifi_reads.fastq.gz

# 2. 用 tidk 探测全基因组每条染色体的双端端粒基序 (例如人类 TTAGGG / 拟南芥 TTTAGGG)
tidk search --string TTAGGG --output sample_telo --dir telo_out/ sample.hap1.fa
tidk plot --tsv telo_out/sample_telo_telomeric_repeat_windows.tsv -o telo_peaks
```

---

## 四、T2T 混合组装与单倍型分相常见排障自查表

| 异常表现 | 底层原因剖析 | 排查与纠正举措 |
|---|---|---|
| **`Switch Error < 0.1%` 但 `Hamming Error` 飙升至 `30%–50%`** | 单倍型组装在跨越大片纯合沙漠或着丝粒区时发生单次亲本身份大翻车，整条臂嵌合错挂 | 优先引入父母本 `yak` Trio 分相或检查 `Hi-C` 长距 `cis` 接触占比是否充足；结合 `Merqury` 亲本特异 $k$-mer 块图（blob plot）定位断点 |
| **着丝粒 `HOR` 或近端着丝粒 `rDNA` 仍残留大量断裂与气泡** | `ONT Ultra-Long`（`≥ 100 kb`）有效覆盖深度不足（通常需 `≥ 20–30×`），无法一口跨越巨型串联重复 | 统计 `ONT ≥ 100 kb` 读段实际覆盖度；不足时补测超长读长，并在 `Verkko` / `hifiasm --ul` 中复查原始组装图 `.gfa` 局部打结位置 |
| **`tidk` 仅在染色体一端检出端粒基序，另一端空白** | 末端亚端粒高度重复导致组装提前截断，或物种真实端粒基序与默认 `TTAGGG` 不一致 | 先用 `tidk explore` 无假设探测物种真实端粒基序；若确实缺失端粒，可用 `ONT UL` 局部补洞工具（如 `TGS-GapCloser` / `quarTeT`）定向延伸核验 |
| **`hifiasm --h1/--h2` 运行后两条单倍型长度失衡或杂合区塌陷** | `Hi-C` 文库近距自连污染过高、或基因组高度近交导致局部杂合度过低触发强制去冗余误判 | 审视 `Hi-C` 有效长距 `cis` 比例；近交/纯合材料需调低或关闭过度去重参数（如谨慎核查 `-l` 等级）并用 `Merqury` 核验双单倍型完整性 |

---

## 延伸阅读与参考文献

* **本篇新增关键词卡片**：
  * [T2T 混合组装 Verkko 与 hifiasm_UL 策略](../关键词库/T2T与泛基因组/T2T混合组装Verkko与hifiasm_UL策略.md)
  * [单倍型分相 Trio_HiC 与开关错汉明错](../关键词库/T2T与泛基因组/单倍型分相Trio_HiC与开关错汉明错.md)
  * [端粒基序检测 tidk 与无间隙 CHM13 指标](../关键词库/T2T与泛基因组/端粒基序检测tidk与无间隙CHM13指标.md)
* **核心文献**：
  1. **Rautiainen M, Nurk S, Walenz BP, et al. (2023).** *Telomere-to-telomere assembly of diploid chromosomes with Verkko.* Nature Biotechnology 41:1474–1482.
  2. **Cheng H, Asri M, Lucas J, Koren S, Li H (2024).** *Scalable telomere-to-telomere assembly for diploid and polyploid genomes with double graph.* Nature Methods 21:967–970.
  3. **Nurk S, Koren S, Rhie A, et al. (2022).** *The complete sequence of a human genome (T2T-CHM13).* Science 376:44–53.
