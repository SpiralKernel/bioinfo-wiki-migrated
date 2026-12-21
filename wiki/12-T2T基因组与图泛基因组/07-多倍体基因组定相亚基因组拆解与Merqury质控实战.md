---
title: "多倍体基因组定相、亚基因组拆解与 Merqury 质控实战"
topic: "12-T2T基因组与图泛基因组"
updated: "2026-12-21"
---

# `07｜多倍体基因组定相`、亚基因组拆解与 `Merqury` 质控实战

> **本篇定位**：人类是规范的二倍体（$2n=2x$），但决定全球粮食安全与生态演化的主角——马铃薯（同源四倍体 $4x$）、甘蔗（高倍体 $8x\text{–}12x$）、普通小麦（异源六倍体 $6x$, `AABBDD`）、陆地棉（异源四倍体 $4x$, `AADD`）以及部分两栖/鱼类——都是**多倍体（Polyploid）**。将二倍体组装思路直接套到多倍体，轻则把多套单倍型压扁成一条“嵌合怪”，重则把异源亚基因组胡乱混拼。本篇打通**同源 vs 异源多倍体塌陷机理、`hifiasm --n-hap` + Hi-C 多倍体定相、`SubPhaser` 无先验亚基因组拆解与 `Merqury` 多重峰定量质控**全流程。
>
> **前置衔接**：二倍体 `Verkko / hifiasm --ul` 与 `Switch / Hamming` 分相指标见[第 01 篇](01-T2T超长组装架构Verkko与hifiasm单倍型定相.md)；常规 `Merqury QV` 与 `Flagger` 基础见[第 02 篇](02-T2T抛光质控与着丝粒HOR_rDNA暗区解析.md)。

---

## 一、同源多倍体 vs 异源多倍体：组装塌陷（Haplotype Collapse）的本质差异

多倍体组装的核心难题不是“序列太长”，而是**多套高度相似的染色体拷贝在组装图上相互纠缠**。两类多倍体的演化起源不同，导致序列分化度与组装图的崩溃模式截然不同：

| 核心特征 | **同源多倍体（Autopolyploid）**（如马铃薯 $4x$、紫花苜蓿 $4x$） | **异源多倍体（Allopolyploid）**（如普通小麦 `AABBDD`、油菜 `AACC`） |
|---|---|---|
| **演化起源** | 单一物种自身全基因组加倍（WGD），四条同源染色体（Homologs）自由联会重组 | 两个或多个近缘物种杂交后再加倍，包含分化明确的亚基因组（部分同源染色体 Homoeologs） |
| **拷贝间序列分化度** | 极低且连续（常为 `0.5%–2%` 等位差异），四套拷贝彼此对称，**不存在固定“亚基因组标签”** | 亚基因组间分化较高（通常 `3%–15%` + 各自独立爆发的转座子 TE 家族），亚基因组内部二倍体杂合度低 |
| **组装塌陷（Collapse）模式** | 多条高度一致的纯合片段被折叠成单一 `unitig`（覆盖度暴涨为 $2C / 3C / 4C$），Hi-C 跨同源交叉信号干扰强 | 编码区高度保守段易跨亚基因组塌陷，但大片转座子区天然分离；风险在于**部分同源交换（HE）造成局部亚基因组错位** |
| **核心破局策略** | 高精度 `HiFi` + 高深度 `Hi-C` + **`hifiasm --n-hap`** 联合定相，必要时辅以单倍体配子/花粉测序 | 先以 `hifiasm` 产出高连续单倍型，再用 **`SubPhaser`** 借亚基因组特异重复 `k-mer` 无先验拆解并校验交换区 |

> [!CAUTION]
> **切忌用“组装总长度 ≈ 预期基因组大小”掩盖塌陷与假冗余抵消！**
> 一个同源四倍体若一半区域发生 `4→2` 塌陷（丢失 `25%` 长度），另一半区域发生等位冗余重复（多出 `25%` 长度），总大小看起来与流式细胞术估算值分毫不差，实则结构支离破碎——必须用 `Merqury` 的 $k$-mer 拷贝数谱图拆穿“总长假象”。

---

## 二、`hifiasm --n-hap` + `Hi-C` 多倍体定相与 `SubPhaser` 亚基因组无先验拆解

### 1. `hifiasm` 多倍体单倍型分相关键机制
常规二倍体模式下，`hifiasm` 默认搜索两条单倍型路径；面对同源四倍体或六倍体时，必须通过 **`--n-hap <ploidy>`** 告知组装器目标倍性，并耦合长程 `Hi-C`（`--h1 / --h2`）或 `ONT UL`（`--ul`）跨越超过 `HiFi` 读长（`~20 kb`）的纯合沙漠区。
* **纯合覆盖度锚定（`--hom-cov`）**：在杂合度极高或倍性 $\ge 4$ 的物种中，单拷贝 $k$-mer 峰与多拷贝峰可能重叠，导致 `hifiasm` 自动推断纯合覆盖度失败进而误删真实单倍型（`purge_dups` 过度清理）。工程上务必先用 `GenomeScope 2.0` 或 `meryl` 测出单倍体深度 $C$，再手动传入 `--hom-cov`（多倍体中对应总纯合峰深度，如 $4x$ 样本每套单倍型 `25×` 则纯合峰约 `100×`）并结合 `-s` 调节相似阈值。
* **输出映射**：运行 `--n-hap 4` 后，`hifiasm` 会输出四套单倍型图（`*.hic.hap1.p_ctg.gfa` 至 `*.hic.hap4.p_ctg.gfa`），后续挂载染色体时必须把四套单倍型联合比对 `Hi-C` 并使用支持多倍体等位感知的挂载工具（如 `ALLHiC` 或 `HapHiC`），切忌把四套混在一起用默认二倍体 `YaHS` 硬拼导致同源染色体首尾串联。

### 2. `SubPhaser`（Jia 等, *New Phytologist* 2022）：无需祖先亲本拆解异源亚基因组
传统拆解异源多倍体（如小麦 `A/B/D`）需要找齐现存二倍体祖先近缘种做比对，但大量古异源多倍体的二倍体亲本早已灭绝。**`SubPhaser`** 抓住一个精妙的演化规律：**两个亲本物种在独立演化期间，各自基因组中爆发了截然不同的转座子（LTR-RT 等重复序列）家族；杂交加倍形成异源多倍体后，这些亲本特异的重复序列如同“荧光条形码”均匀洒满各自所属的整套亚基因组！**
* **核心算法三步**：① 用户仅需提供一张记录部分同源染色体组（Homoeologous Chromosome Sets，如 `Chr1A Chr1B Chr1D` 为一组）的配置文件；② `SubPhaser` 统计全基因组 $k$-mer（默认 $k=15$）频率，筛选在同组部分同源染色体间呈现显著丰度差异（默认倍数 `-f 2`、最小频次 `-q 200`）的**亚基因组特异差异 $k$-mer**；③ 对这些差异 $k$-mer 在各染色体上的丰度矩阵执行 `K-means` 聚类与 `Bootstrap` 检验，同步输出热图、PCA 投影及滑动窗口富集轨迹——连**亚基因组间发生的部分同源交换（Homoeologous Exchange, HE）片段**都能在窗口轨迹上清晰暴露出“色带突变”！

---

## 三、`Merqury`（Rhie 等, *Genome Biology* 2020）多倍体定量质控与手算算例

无参考基因组 $k$-mer 质控工具 **`Merqury`** 不仅评估碱基精准度（`QV`）与完整性（`Completeness`），其 **`spectra-cn`（Copy-number Spectrum）** 更是诊断多倍体组装塌陷的 X 光机：

1. **共识准确度 `QV` 与手算算例**：
   设 $k=21$，将所有分相单倍型合并后共含 $K_{\text{total}}$ 个 $k$-mer，其中有 $K_{\text{asm}}$ 个 $k$-mer 在高精度测序读段数据库（`reads.meryl`）中完全未出现（即组装错误引入的独有 $k$-mer）。单个碱基正确的概率 $P$ 满足 $P^k = 1 - K_{\text{asm}} / K_{\text{total}}$，因此单碱基错误率 $E = 1 - P$，质量值：
   $$\text{QV} = -10 \log_{10}\!\left(1 - \left(1 - \frac{K_{\text{asm}}}{K_{\text{total}}}\right)^{1/k}\right)$$
   > [!TIP]
   > **手算算例**：某同源四倍体全套分相组装总大小 $3.2\text{ Gb}$（$K_{\text{total}} = 3.2 \times 10^9$），在 `HiFi` 读段 $k$-mer 库（$k=21$）中查出组装独有错误 $k$-mer 数为 $K_{\text{asm}} = 320{,}000$（占比 $10^{-4}$）。则：
   > $$E = 1 - (1 - 10^{-4})^{1/21} \approx \frac{10^{-4}}{21} \approx 4.762 \times 10^{-6},\quad \text{QV} = -10 \log_{10}(4.762 \times 10^{-6}) \approx 53.22$$
   > 超过 `QV 50`（单碱基准确率 `99.999%`），证明碱基共识已达 T2T 级精良标准。

2. **多倍体 `spectra-cn` 多重峰（`1x / 2x / 3x / 4x`）判读法则**：
   以单套单倍型测序深度 $C = 25\times$ 的**同源四倍体**为例，原始读段 $k$-mer 频率直方图天然呈现 4 个等距主峰：`1C (25×)`（仅 1 条单倍型独有）、`2C (50×)`（2 条共享）、`3C (75×)`（3 条共享）、`4C (100×)`（4 条全共享纯合）。将 `4` 套分相单倍型**合并后**映射到该谱图着色（颜色代表该 $k$-mer 在合并组装中出现的拷贝数 `0, 1, 2, 3, 4`）：
   * **完美分相健康态**：`1C` 峰几乎全为 `1x` 色、`2C` 峰全为 `2x` 色、`3C` 峰全为 `3x` 色、`4C` 峰全为 `4x` 色，且高深度区几乎无黑色 `read-only (0x)` 峰；
   * **严重塌陷警报（Collapse）**：若 `2C` 峰下大量出现 `1x` 颜色，或 `4C` 峰下大面积出现 `1x / 2x` 颜色，说明本应各自独立的 2 份或 4 份单倍型被组装器压扁成了 1–2 份；
   * **组装丢失警报（Missing Haplotype）**：若 `1C` 峰下耸立显著的黑色 `read-only` 峰，说明整段杂合单倍型被过度去冗余误删；
   * **假冗余膨胀警报（False Duplication）**：若 `1C` 峰下出现明显 `2x` 颜色峰，说明同一条单倍型被错误保留了两份冗余 contig。

---

## 四、实战代码：`hifiasm` 多倍体定相、`SubPhaser` 拆解与 `Merqury` 审计

```bash
#!/usr/bin/env bash
set -euo pipefail

# === 1. hifiasm 同源四倍体 (4x) HiFi + Hi-C 联合定相 ===
# 假设单倍型深度 C ≈ 25x，四倍体纯合峰约 100x；明确传入 --n-hap 4 与 --hom-cov 100
hifiasm -o potato_4x -t 48 \
  --n-hap 4 --hom-cov 100 \
  --h1 hic_R1.fastq.gz --h2 hic_R2.fastq.gz \
  hifi_reads.fastq.gz

# 将四套分相单倍型 GFA 转换为 FASTA 并合并供全倍性 Merqury 评估
for i in 1 2 3 4; do
  awk '/^S/{print ">"$2"\n"$3}' "potato_4x.hic.hap${i}.p_ctg.gfa" > "hap${i}.fa"
done
cat hap1.fa hap2.fa hap3.fa hap4.fa > potato_4x_all_haps.fa

# === 2. meryl + Merqury 四倍体多重峰与 QV / Completeness 质控 ===
# 注意：merqury.sh 最多并列接收 2 个 FASTA，高倍体应合并全部单倍型评估 1x/2x/3x/4x 拷贝谱
meryl k=21 memory=64 threads=32 count output hifi.meryl hifi_reads.fastq.gz
merqury.sh hifi.meryl potato_4x_all_haps.fa merqury_4x_out

# 快速检查核心统计表（QV、错误率与 k-mer 完整度）
cat merqury_4x_out.qv
cat merqury_4x_out.completeness.stats

# === 3. SubPhaser 无先验拆解异源多倍体亚基因组（示例：异源四倍体 AABB）===
# 准备部分同源染色体组配置 sg.config（每行一组部分同源染色体，空格或制表符分隔）
cat <<'EOF' > sg.config
Chr01_1 Chr01_2
Chr02_1 Chr02_2
Chr03_1 Chr03_2
EOF

# 使用默认核心参数：k=15，最小 k-mer 频次 q=200，最小亚基因组间倍数 f=2
subphaser -i allopoly_chroms.fa -c sg.config -k 15 -q 200 -f 2 -o subphaser_out
```

---

## 五、常见排障自查表与权威参考文献

| 异常现象 | 根因诊断 | 修复动作 |
|---|---|---|
| `hifiasm` 四倍体产出 `hap3 / hap4` 极短、总长远小于 `4×` | 未指定 `--hom-cov` 导致自动去冗余把高相似拷贝误当测序错误删掉 | 先用 `meryl histogram` 确认 $1C\text{–}4C$ 深度，显式设定 `--n-hap 4 --hom-cov <4C>`，必要时降低 `-s` |
| `Merqury` 报告 `QV` 极高（`>55`），但 `Completeness` 仅 `~70%` | 大量杂合位点发生单倍型塌陷，或 `1C` 峰存在大量黑色 `read-only` 缺失 | 核查 `spectra-cn` 中 `2C/4C` 峰下的 `1x` 占比，切勿只看 `QV` 报喜不报忧 |
| `Merqury` 计算异源/高倍体 `QV` 偏低，但 `HiFi` 测序本身极准 | `meryl` 建库时使用了含同聚物误差的 ONT 或低深度有偏 PCR 短读长 | 务必用**无 PCR 扩增的 `HiFi` 或高深度 PCR-free Illumina** 构建 `reads.meryl` |
| `SubPhaser` 无法将部分同源染色体聚成清晰亚基因组 | 实为**同源多倍体**（缺乏亚基因组特异 TE 爆发），或杂交后时间太短/发生大规模交换 | 检查 `SubPhaser` 输出的差异 $k$-mer 数量与 Bootstrap 支持度；若为同源多倍体应停止强行拆亚基因组 |

### 参考文献
1. **Rhie A, Walenz BP, Koren S, Phillippy AM. (2020).** *Merqury: reference-free quality, completeness, and phasing assessment for genome assemblies.* Genome Biology 21:245.
2. **Jia KH, Wang ZX, Wang L, et al. (2022).** *SubPhaser: a robust allopolyploid subgenome phasing method based on subgenome-specific k-mers.* New Phytologist 235(2):801–809.
3. **Cheng H, Jarvis ED, Fedrigo O, Koepfli KP, Urban L, Gemmell NJ, Li H. (2022).** *Haplotype-resolved assembly of diploid genomes without parental data.* Nature Biotechnology 40:1332–1335.
4. **Sun H, Jiao WB, Krause K, et al. (2022).** *Chromosome-scale and haplotype-resolved genome assembly of a tetraploid potato cultivar.* Nature Genetics 54:342–348.

---

## 延伸阅读与关联词卡

* [组装质控 Merqury QV 公式与 Flagger 折叠识别](../关键词库/T2T与泛基因组/组装质控Merqury_QV公式与Flagger折叠识别.md)
* [单倍型分相 Trio_HiC 与开关错汉明错](../关键词库/T2T与泛基因组/单倍型分相Trio_HiC与开关错汉明错.md)
