---
title: "监测图中的样本构成与趋势解释"
topic: "16-病毒基因组与流行病学实时追踪"
updated: "2026-12-30"
aliases: ["病毒耐药突变监测、人兽溢出溯源与 ONT 实时分型"]
---

# 监测图中的样本构成与趋势解释

> 甲地和乙地各自的比例都没变，合在一起的曲线却上升了。若第二期收进来的记录更多来自原本比例较高的地区，即使两地内部毫无变化，总体曲线也会移动。

这篇可以先看第二节的两地算例。样本中观察到的变化、整个人群中的变化以及导致变化的原因，分别需要不同证据。

相关阅读　[低比例观测与抽样波动](03-宿主内准种iSNV检测iVar_LoFreq与双重复校验.md) · [怎样读带时间轴的演化树](05-实时演化Nextstrain_Augur_TreeTime与分子钟及BEAST2.md)

## 一、抗病毒耐药突变监测：从主共识到 `1%–5%` 低频亚共识耐药株

常规共识序列（Consensus，通常仅保留频率 `> 50%` 的主等位基因）在临床耐药预警上天然滞后——当耐药株比例升破 `50%` 时，患者往往早已发生病毒学反弹与治疗失败。高深度测序（`≥ 500×–1000×`）能够提前捕获 **`1%–5%` 的低频亚共识耐药变异（Minor Resistant Variants）**：

| 临床高危病毒 | 核心靶基因与代表性耐药突变 | 对应临床药物 | 权威耐药注释库 |
|---|---|---|---|
| **HIV-1** | 逆转录酶 `RT`（`K103N`, `M184V`）、整合酶 `IN`（`Q148H`, `R263K`） | NNRTI / NRTI / INSTI（多替拉韦等） | **`Stanford HIVdb`**（支持 API `Sierra` 评分） |
| **甲型流感（IAV）** | 神经氨酸酶 `NA`（N1 **`H275Y`** / N2 `E119V`）；聚合酶 **`PA I38T/M/F`** | 奥司他韦（Oseltamivir）；玛巴洛沙韦（Baloxavir） | WHO GISRS 耐药位点表 / FluSurver |
| **SARS-CoV-2** | 主蛋白酶 `Mpro / nsp5`（**`E166V`**, `L50F + E166V`, `S144A`） | 奈玛特韦（Nirmatrelvir / Paxlovid） | Stanford CoV-RDB / Nextclade |

### 低频耐药 vs RT-PCR/测序假阳性：双端一致与链偏倚红线
> [!CAUTION]
> **手算算例：为什么 `500×` 深度下检出 `3%`（`15` 条读段）仍可能是彻头彻尾的假阳性？**
> 仅按 `Q30` 单碱基测序错误率 $p=0.001$ 算二项检验，$500\times$ 深度期望错误数仅 `0.5`，观测到 `15` 条变异读段（$3\%$）的朴素 $p$-value 小于 $10^{-14}$，看起来铁证如山。但如果展开正负链分布为 **`15 条正链 / 0 条负链`**（总正链 `250`、总负链 `250`），做 Fisher 精确链偏倚检验得 $p \approx 4.8 \times 10^{-5}$——这是典型的**单链上下文系统测序错误**或扩增子单端引物错配！此外，若样本病毒载量很低（Ct > 32，有效 cDNA 模板仅 50 拷贝），PCR 前 2 轮发生的一处随机聚合酶错配会被等比放大成 `2%–4%` 的“假耐药峰”。

**临床低频耐药报出四条硬红线**：① 目标位点有效去重/引物裁剪后深度 **`≥ 500×`**（检测 `1%` 频率需 `≥ 1000×`）；② **链偏倚检验通过**（`LoFreq` 链偏倚 `SB` 过滤或正负链均至少支持 `≥ 3–5` 条变异读段，Fisher $p > 0.01$）；③ **双端重叠一致（Read-pair Overlap Concordance）**：对双端重叠区域要求 R1 与 R2 读出一致碱基，若冲突直接降权剔除；④ **关键临床决策（`1%–3%` 极低频）须做独立双份 RT-PCR 技术重复验证**。

---

## 二、人兽共患溢出溯源与离散性状系统地理学的采样偏倚警告

假设第一期甲地有 80 条记录、乙地有 20 条，两地各自目标类别的占比分别是 10% 和 40%。合计为 $8+8=16$ 条。第二期两地的记录数交换，比例仍各为 10% 和 40%，合计变为 $2+32=34$ 条。两期总数都是 100，变化来自权重。

![两地内部比例都没变，采样构成改变使汇总占比从 16% 变为 34%](assets/reading-16-observed-share.svg)

*两地内部的比例分别固定为 10% 和 40%。第二次纳入更多乙地记录，汇总比例就会变高。这个例子说明要分清样本构成和总体变化。*

面对禽流感（H5N1）向奶牛/人类溢出、猴痘或冠状病毒跨物种传播，常用**离散性状分析（Discrete Trait Analysis, `DTA`）**——在时间尺度系统发育树上将宿主标签（如 `WildBird / Poultry / Cattle / Human`）视作连续时间马尔可夫链（CTMC）离散状态（Lemey 等, *PLoS Comput Biol* 2009），由 **`TreeTime mugration`**（极大似然快速近似）或 **`BEAST` 非对称 DTA** 推断树内节点的祖先宿主及跨物种跳变方向与次数。

> [!WARNING]
> **致命采样偏倚陷阱（Sampling Bias Trap, De Maio 等 *PLoS Genet* 2015）**
> 标准 `DTA / mugration` 模型把每个宿主类别的基因组样本量隐式当作其进化速率矩阵的先验权重。设想病毒真实源头是**野生候鸟（但只艰难采到 `12` 条基因组）**，溢出进入人群后被医院密集测序 **`600` 条人类基因组**——如果不做纠偏直接跑 `DTA`，模型有极高概率把整棵树的根节点倒置推断为 **`Human → WildBird`（人类传染给野鸟）**！
>
> **三大反偏倚工程规范**：
> 1. **按宿主与时间分层降采样（Stratified Subsampling）**：将过度采样的宿主随机下采样至与其他宿主可比的数量级，并重复 **`5–10` 次独立降采样**检验“动物→人”跳变方向是否稳健；
> 2. **升级为结构化溯祖模型（Structured Coalescent）**：在 `BEAST 2` 中使用 **`MASCOT`**（Müller 等, *MBE* 2018）替代朴素 DTA，显式分离各宿主的有效种群规模 $N_e$ 与迁移率，使其对宿主采样量失衡高度免疫；
> 3. **检验流行病学先验与时钟一致性**：结合首例发病时间、动物市场/养殖场流行病学接触链与分节段拓扑冲突交叉印证，绝不把单一 `mugration` 着色树当成司法级溯源铁证。

---

## 三、纳米孔（`ONT`）应急现场实时分型、双端严控拆条码与污染红线

便携式 MinION/GridION 使疾控队可在基层现场几小时内完成“样本→毒株分型→耐药扫描”，但高通量多重扩增子建库（如 `ARTIC` 96 孔板）在 ONT 平台潜藏两大头号工程事故：

1. **为什么拆条码必须死守 `--barcode-both-ends`？（防单端串码 Cross-talk）**：
   快速连接建库中，未洗净的游离条码接头或 PCR 异源双链嵌合体会导致约 `0.5%–2%` 的读段一端挂着高载量样本 A 的条码、另一端缺失或挂着样本 B 的条码。如果允许单端匹配拆码，一个 Ct=15 的极高载量阳性样本瞬间就能向同板所有低载量样本甚至空白水对照“泼洒”数千条读段，**凭空制造假阳性和假混合感染（伪重组）**！使用 **`dorado demux --barcode-both-ends`** 强制两端条码完全一致，可将条码串扰压低一个数量级以上（代价仅损失少量断链读段，对高覆盖扩增子微不足道）。
2. **`RAMPART / MinKNOW` 实时监控与阴性对照（NTC）红线**：
   * 在 **`MinKNOW`** 中开启 **`Dorado` 实时 GPU 碱基识别**（优先 `hac` 或 `sup` 模型，避免 `fast` 模型引入过多同聚物移码破坏耐药密码子注释），同步将实时产出的 `FASTQ` 流接入 **`RAMPART`**（ARTIC Network），动态监视每个条码样本的基因组 `≥20×` 覆盖度与各扩增子均衡性——一旦全部目标样本覆盖度达标即可提前停止测序、清洗复用芯片；
   * **每块 96 孔板必须配置 `≥1–2` 个无模板阴性对照（NTC）**：若任意 NTC 的基因组有效覆盖度超过 **`5%`**，或比对读段数超过同板阳性样本中位数的 **`1%`**，必须立即拉响扩增子气溶胶污染警报，禁止签发低载量样本的阳性或低频变异报告！

---

## 四、实战代码：`Dorado` 严控拆条码、低频耐药链偏倚审计与 `TreeTime` 溢出推断

```bash
#!/usr/bin/env bash
set -euo pipefail

# === 1. ONT Dorado 高精度碱基识别 + 严格双端拆条码防串码 ===
dorado basecaller sup ./pod5_pass \
  --kit-name SQK-NBD114-96 \
  --barcode-both-ends \
  > all_called.bam

dorado demux --output-dir ./demux_bams --kit-name SQK-NBD114-96 \
  --barcode-both-ends --emit-fastq all_called.bam

# === 2. 低频耐药变异检测：引物软裁剪 + LoFreq 质量加权与链偏倚过滤 ===
# 假设已完成 minimap2/bwa 比对与 ivar trim 引物裁剪，输出 sorted.trimmed.bam
lofreq indelqual --dindel -f ref_virus.fa -o indelq.bam sorted.trimmed.bam
samtools index indelq.bam

# 默认启用碱基质量泊松-二项检验与链偏倚过滤 (--sig 0.01)，随后筛选深度>=500且频率>=1%
lofreq call-parallel --pp-threads 8 --call-indels -f ref_virus.fa \
  -o raw_minor.vcf indelq.bam
lofreq filter -i raw_minor.vcf -o filtered_minor.vcf \
  --cov-min 500 --af-min 0.01 --sb-alpha 0.01 --sb-mtc bonf

# === 3. TreeTime mugration 宿主离散性状溢出溯源（输入须先做分层降采样！）===
# host_meta.tsv 含两列：name (与进化树叶节点一致), host (WildBird/Poultry/Human)
treetime mugration \
  --tree subsampled_timetree.nwk \
  --states host_meta.tsv \
  --attribute host \
  --confidence \
  --outdir ./mugration_host_rep1
```

```python
# === 4. Python 审计 LoFreq VCF 低频耐药变异（检查 DP4 正负链支持与临床耐药位点）===
import re

# 示例：甲型流感 N1 耐药位点 (NA H275Y 对应成熟蛋白或 CDS 坐标，实战请对齐对应毒株参考坐标)
WATCHLIST = {("NC_007368.1", 823): "NA_H275Y_Oseltamivir", ("MN908947.3", 10551): "Mpro_E166V_Nirmatrelvir"}

with open("filtered_minor.vcf") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        chrom, pos, _, ref, alt, qual, flt, info = line.strip().split("\t")[:8]
        pos = int(pos)
        af = float(re.search(r"AF=([0-9.eE-]+)", info).group(1))
        dp4 = [int(x) for x in re.search(r"DP4=(\d+),(\d+),(\d+),(\d+)", info).group(1, 2, 3, 4)]
        alt_fwd, alt_rev = dp4[2], dp4[3]
        # 强制双链均有至少 5 条变异读段支撑，彻底拦截单链伪影
        if flt == "PASS" and alt_fwd >= 5 and alt_rev >= 5:
            tag = WATCHLIST.get((chrom, pos), "Other_iSNV")
            print(f"{chrom}:{pos} {ref}>{alt} | AF={af:.3f} | Alt(+/-)={alt_fwd}/{alt_rev} | {tag}")
```

---

## 五、常见排障自查表与权威参考文献

| 异常现象 | 根因诊断 | 修复动作 |
|---|---|---|
| 低频耐药列表里冒出大量 `1%–3%` 变异，但正负链读段比悬殊（如 `22 / 0`） | 扩增子末端错配或特定序列上下文导致的单链测序错误 | 严格执行 `ivar trim` 切净引物，并在 `LoFreq / bcftools` 中强制要求正负链均 `≥ 5` 条变异支持且通过 `SB` 检验 |
| `ONT` 阴性水对照（NTC）拼出 `30%` 基因组覆盖度 | 未开启 `--barcode-both-ends` 导致单端串码，或前一批扩增子气溶胶污染移液枪 | 开启 `--barcode-both-ends` 重拆条码；若 NTC 仍高覆盖则判定湿实验污染，废弃本板低载量样本 |
| `TreeTime mugration` 推断“人类向野生动物反向传播”，与流调事实完全相反 | 人类临床测序样本量比野生动物高出数十倍，触发 DTA 严重采样偏倚 | 按宿主与时间窗口做多轮随机分层降采样重复验证，或改用 `BEAST 2 MASCOT` 结构化溯祖模型 |
| ONT 实时测序读出大量 `Mpro` 或 `NA` 假移码耐药 | 使用了 `fast` 低精模型导致同聚物区域大量 1 bp Indel 误差 | 切换为 `Dorado sup`（或 `hac`）模型，并用 `Medaka / Clair3` 专用纳米孔变异检测器校正同聚物 |

### 参考文献
1. **Wilm A, Aw PPK, Bertrand D, et al. (2012).** *LoFreq: a sequence-quality aware, ultra-sensitive variant caller for uncovering cell-population heterogeneity from high-throughput sequencing datasets.* Nucleic Acids Research 40(22):11189–11201.
2. **De Maio N, Wu CH, O'Reilly KM, Wilson D. (2015).** *New routes to phylogeography: a Bayesian structured coalescent approximation.* PLoS Genetics 11(8):e1005421.
3. **Sagulenko P, Puller V, Neher RA. (2018).** *TreeTime: maximum-likelihood phylodynamic analysis.* Virus Evolution 4(1):vex042.
4. **Quick J, Grubaugh ND, Pullan ST, et al. (2017).** *Multiplex PCR method for MinION and Illumina sequencing of Zika and other virus genomes directly from clinical samples.* Nature Protocols 12:1261–1276.

---

## 延伸阅读与关联词卡

* [高敏变异检测 LoFreq 泊松二项与链偏倚](../关键词库/病毒基因组与流行病/高敏变异检测LoFreq泊松二项与链偏倚.md)
* [宿主内准种 iSNV 检测：iVar、LoFreq 与双重复校验](03-宿主内准种iSNV检测iVar_LoFreq与双重复校验.md)
