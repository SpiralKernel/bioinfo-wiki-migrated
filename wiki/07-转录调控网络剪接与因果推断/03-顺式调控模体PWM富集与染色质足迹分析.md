---
title: "03. 顺式调控模体 PWM 富集与染色质足迹分析"
topic: "07-转录调控网络剪接与因果推断"
order: 3
depth: "信息含量位点打分、GC 匹配背景与 Tn5 足迹校正"
prerequisites: ["表观（ATAC/ChIP/甲基化）、蛋白、代谢与微生物组定量边界", "多重检验校正：FWER、BH-FDR 与独立过滤边界"]
updated: "2026-12-17"
---

# 03. 顺式调控模体 `PWM` 富集与染色质足迹分析

> **本篇定位**：拿到一组差异可及染色质峰（`ATAC-seq` DARs）、`ChIP-seq` 结合峰或者差异基因启动子后，下一步几乎必定要回答：**究竟是哪个转录因子（TF）在背后抓着开关？** 然而在实践里，“拿全部差异开放峰往 `HOMER` 一丢，跑出来满屏 `GC` 含量很高的 `SP1/KLF/EGR` 基序”往往只是启动子 `CpG` 岛天然高 `GC` 造成的统计幻觉！而在分析 `ATAC-seq` 数字足迹时，若不校正转座酶 **`Tn5` 自身偏好的序列切割指纹**，直接在信号谷底认亲，抓出来的“保护足迹”甚至可能是转座酶打死也不爱切的冷序列特征！本篇打通顺式模体表示、匹配背景检验与 `Tn5` 偏倚纠偏核心。
> **读完你将能**：① 从位置频率矩阵（`PFM`）推到位置概率（`PPM`）与对数优势 **`PWM`**，手算信息含量 **`2.0 / 1.0 / 0.0` bits** 并理解不同背景分布 $q_b$ 如何扭转得分阈值；② 分清为什么 **`GC` 含量与二核苷酸匹配背景** 是 `HOMER / MEME SEA / cisTarget` 的生死红线，避开 CpG 岛偏倚假富集；③ 掌握 **`TOBIAS`** 消除 `Tn5` 切割偏好构建真实 TF 数字足迹与 **`chromVAR`** 样本/单细胞基序偏差 Z 分数计算边界。

---

## 1. 从序列频数到对数优势：`PFM`、`PPM`、`PWM` 与信息含量

转录因子识别的 DNA 顺式基序（Motif）很少是死板的单一字母序列，而是各位置允许一定容错度（Degeneracy）的几率模型（详参 [位置权重矩阵 PWM 与信息含量 Bits](../关键词库/调控与因果/位置权重矩阵PWM与信息含量Bits.md)）：

1. **三层矩阵演进（设共收集到 $N$ 条结合序列，加伪计数 $\epsilon$ 防止出现 $\log 0$）**：
   * **位置频率矩阵 `PFM`**：记录第 $i$ 列（位置 $1 \dots L$）出现 `A, C, G, T` 的原始频数 $c_{i,b}$；
   * **位置概率矩阵 `PPM`**：归一化为概率 $p_{i,b} = \frac{c_{i,b} + \epsilon/4}{N + \epsilon}$（满足 $\sum_b p_{i,b} = 1$）；
   * **位置权重矩阵 `PWM`（对数优势得分矩阵）**：相对背景碱基频率 $q_b$ 取对数比，一条候选子序列 $S = b_1 b_2 \dots b_L$ 的总匹配打分即各位置元素直接相加：
     $$W_{i, b} = \log_2 \frac{p_{i,b}}{q_b}, \qquad \mathrm{Score}(S) = \sum_{i=1}^{L} W_{i, b_i}.$$
2. **香农信息含量（Information Content, `IC`）手算与 Sequence Logo 高度**（下面三列理想示例取伪计数 $\epsilon = 0$ 并约定 $0\log_2 0 = 0$，相对均匀四碱基背景 $2 - H$ 衡量）：
   在 DNA 4 字母表下，均匀分布最大熵为 $\log_2 4 = \mathbf{2.0\text{ bits}}$，因此第 $i$ 位的信息含量定义为（若相对非均匀背景 $q_b$ 则可用 KL 散度 $D_{\mathrm{KL}}(p_i \parallel q)$ 度量）：
   $$
   \mathrm{IC}_i = 2 - H_i = 2 + \sum_{b \in \{A,C,G,T\}} p_{i,b} \log_2 p_{i,b}.
   $$
   * **绝对保守位（如 `[1, 0, 0, 0]` 必为 `A`）**：$H = 0 \implies \mathrm{IC} = \mathbf{2.00\text{ bits}}$（最高柱子！）；
   * **二态等概率简并（如 `R = A/G` 各占 `0.50`）**：$H = -2\times 0.5\log_2(0.5) = 1.0 \implies \mathrm{IC} = \mathbf{1.00\text{ bits}}$；
   * **彻底随机等频位（`0.25 × 4`）**：$H = 2.0 \implies \mathrm{IC} = \mathbf{0.00\text{ bits}}$（完全没有识别信息量！）。
3. **关键直觉（背景频率 $q_b$ 改写打分！）**：假设某位点 $p_{i,G} = 0.80$，在**富含 AT 的基因组（$q_G = 0.20$）**里，$W_{i,G} = \log_2(0.80/0.20) = \mathbf{+2.00}$；可换到**高 GC 启动子背景（$q_G = 0.35$）**里，$W_{i,G} = \log_2(0.80/0.35) = \mathbf{+1.19}$——同样一条序列在 GC 沙漠里很罕见，放到 CpG 岛里却平平无奇！

![PFM 到 PPM 与 PWM 转化、Sequence Logo 2.0/1.0/0.0 bits 手算与背景对数得分差异图](assets/07-03-pwm-information-content-and-logodds.svg)

---

## 2. 模体富集的核心陷阱：为什么必须卡死“GC 与序列特征匹配背景”？

模体富集分析实质是一场列联表/超几何或排名富集检验：**目标峰集合（Target peaks）内命中某基序的序列比例（或最高分）是否显著超出背景集合（Background regions）**？然而 80% 的假富集源自选错了“对照背景”（详参 [顺式模体富集 HOMER 与 GC 背景匹配](../关键词库/调控与因果/顺式模体富集HOMER与GC背景匹配.md)）：

* **灾难场景**：如果目标集大量落在富含 CpG 岛的高 GC 近端启动子区域（例如靶峰均值 `GC ≈ 64%`），而你拿全基因组平均 `GC ≈ 41%` 的区间甚至均匀假设背景作对照，就很容易把与条件特异性无关的 **`SP1 / KLF / E2F / NRF1` 等富含 `GC / CG` 基序** 推到极端高显著位置——很多情况下只是目标集底色 GC 含量远高于背景的结果！此外若目标差异峰明显比背景区间更宽（`800 bp vs 300 bp`），长序列包含任何基序的命中机会也会系统性增大。
* **严谨防线四部曲**：
  1. **以真实峰顶（Summit）居中固定等宽窗口**：对于 `MACS2/3` `.narrowPeak`，真实峰顶应由 **0-based 起点 `$2 + 第 10 列峰顶偏移 $10`** 精确定位（剔除无有效偏移 `-1` 的峰，并经 `bedtools slop` 结合 `chrom.sizes` 核对边界确保全员严格等长如 `±200 bp = 400 bp`）；
  2. **优选“非差异但同样开放的共有峰”加 GC 含量匹配作背景**：在 `HOMER` `findMotifsGenome.pl` 中传入定制 `-bg non_diff_peaks.bed`（并配合 `-size given` 保持给定等宽，同时检验自定义 `-bg` 与靶集 GC 分布是否一致）；
  3. **`MEME Suite` 保二核苷酸顺序洗牌对照**：`MEME SEA` 本身无 `--shuffle` 选项——当指定外部 `-n bg.fa` 时按显式背景对照检验；若要直接由靶序列生成保存 `k=2` 二核苷酸（如 `CpG`）组成的一阶 Markov 洗牌负对照，则应省略 `--n` 并指定 **`--order 1`**（`--order 2` 保存三核苷酸组成！）；
  4. **基序高度冗余聚簇归并与表达核验**：像 `AP-1` 家族（`FOS/JUN/BATF/ATF3`）共享几乎一样的 `TGA[CG]TCA` 核心——拿到富集清单后须按家族归并，并结合**同批转录组确认该 TF 自身是否真实表达**，切勿直接将未表达家族成员当真调控子！

![Naive 均匀背景与 GC 匹配背景在 CpG 岛差异峰中产生假富集 vs 真实富集图](assets/07-03-motif-gc-matched-background-trap.svg)

---

## 3. 从“模体预测”走向“物理占据推测”：`TOBIAS` Tn5 足迹校正与 `chromVAR`

哪怕一段开放染色质峰里面真画出了完美匹配 `CTCF` 或 `NFKB` 的 PWM，它此刻到底**有没有真的结合着 TF 蛋白**？由于结合在 DNA 上的转录因子蛋白就像一把雨伞一样在物理空间上遮挡住转座酶 `Tn5` 或 `DNase I` 的切割，于是在单碱基精度的切割位点覆盖度中，基序核心中心本应呈现一个**中间凹陷、两侧高耸的“数字足迹（Digital Footprint）”**。

### 3.1 `Tn5` 内源切割序列偏好陷阱与 `TOBIAS` 纠偏工作流
然而，`Tn5` 转座酶自身并不是一把毫无偏见的钝刀——它切割裸露纯化基因组 DNA 时自带极强的局部序列切割偏好（例如常用局部 k-mer 偏置窗口 `~17–19 bp` 示意，Bentsen et al., 2020）！如果在未扣除背景偏好的原始 ATAC 切割图上直接求均值，那个漂亮的中心“深谷”往往只是转座酶本身少切某个局部序列基序造成的假足迹！
* **`TOBIAS` 三步标准化足迹流程**（注意 `ScoreBigwig` 在早期 `< 0.4.0` 版本叫 `FootprintScores`；详参 [ATAC 足迹分析 TOBIAS 与 Tn5 偏倚校正](../关键词库/调控与因果/ATAC足迹分析TOBIAS与Tn5偏倚校正.md)）：
  1. **`ATACorrect`**：统计开放峰背景区域的 `Tn5` 序列切割偏置并预测期望切割信号（产出 `*_expected.bw`、`*_bias.bw` 及扣除偏置后的 `*_corrected.bw`），尽量消除酶切偏好对净保护信号的影响；
  2. **`ScoreBigwig`**：沿单碱基提取两侧切割翼与中心凹陷差值构成连续足迹得分轨（Footprint score）；
  3. **`BINDetect`**：将已知 JASPAR/HOCOMOCO 基序扫描所有开放峰与条件间足迹得分差异（`ΔFootprint Score` vs `log10(P)` 火山图），给出“条件 A 相比 B **结合足迹/占有可能升高**的候选 TF 排行”（注意数字足迹依然属于占据推断而非 `ChIP-seq / CUT&Tag` 直接物理交联证据！）。
* **单细胞或低深度样本替代方案 `chromVAR`**：`TOBIAS` 足迹对去重后有效片段测序深度要求很高（经验上常见建议每组达到数千万如 `~30M–50M+` 有效片段；`scATAC` 须先按细胞群聚合足迹深度充足的伪批量 `pseudobulk`）；对稀疏的单细胞或浅度 Bulk，切忌硬看单碱基深谷，应改用 **`chromVAR`** 计算全峰基序可及性偏差 **Z-score**（仅在峰集合水平评估整体基序偏好，不回答单碱基占据）！

![Tn5 裸 DNA 切割偏好假谷底与 TOBIAS ATACorrect 足迹纠偏及 chromVAR 偏差对比图](assets/07-03-atac-tn5-bias-and-tobias-footprint.svg)

---

## 4. 实战工作流模板：`HOMER (-bg)`、`MEME SEA` 与 `TOBIAS`

```bash
# --- 模块 A：使用 narrowPeak 第 10 列真实 summit 居中扩展 ±200 bp 并核查边界 ---
# 1. 从 MACS2/3 .narrowPeak 精确提取峰顶 ($2 + $10)，过滤 summit=-1，并用 bedtools slop 按 hg38.chrom.sizes 确保全员严格等宽 400 bp
awk 'BEGIN{OFS="\t"} $10>=0 {p=$2+$10; print $1,p,p+1,$4,$5,$6}' dar_up.narrowPeak \
  | bedtools slop -i - -g hg38.chrom.sizes -b 200 \
  | awk '($3-$2)==401{print $1,$2,$3-1,$4,$5,$6}' OFS="\t" > dar_up_400bp.bed
awk 'BEGIN{OFS="\t"} $10>=0 {p=$2+$10; print $1,p,p+1,$4,$5,$6}' nondiff.narrowPeak \
  | bedtools slop -i - -g hg38.chrom.sizes -b 200 \
  | awk '($3-$2)==401{print $1,$2,$3-1,$4,$5,$6}' OFS="\t" > bg_400bp.bed

# 2. HOMER 指定非差异开放峰作定制背景（保持 -size given；同时核查自选背景的 GC 分布与靶集是否一致）
findMotifsGenome.pl dar_up_400bp.bed hg38 homer_out/ -bg bg_400bp.bed -size given -p 8

# 3. 提取 FASTA 后用 MEME SEA：① 显式背景对照组；② 另可省略 --n 改设 --order 1 生成保二核苷酸 (CpG) 洗牌对照独立复核！
bedtools getfasta -fi hg38.fa -bed dar_up_400bp.bed -fo dar_up.fa
bedtools getfasta -fi hg38.fa -bed bg_400bp.bed -fo bg.fa
sea --p dar_up.fa --n bg.fa --m JASPAR2024_CORE_vertebrates.meme --oc sea_out/
sea --p dar_up.fa --order 1 --m JASPAR2024_CORE_vertebrates.meme --oc sea_dinuc_shuf/

# --- 模块 B：TOBIAS Tn5 偏倚校正与条件间差异 TF 足迹检验 ---
# 前提：BAM 已排序索引（samtools index）、坐标参考系与 consensus_peaks.bed 完全一致、已去除线粒体/PCR重复/黑名单且聚合深度充足
TOBIAS ATACorrect \
  --bam conditionA_merged.bam \
  --genome hg38.fa \
  --peaks consensus_peaks.bed \
  --blacklist hg38-blacklist.v2.bed \
  --outdir tobias_A/ --cores 16

TOBIAS ScoreBigwig \
  --signal tobias_A/conditionA_merged_corrected.bw \
  --regions consensus_peaks.bed \
  --output tobias_A/conditionA_footprints.bw --cores 16

# 对 Condition B 执行同套校正后，用 BINDetect 比对全库基序给出条件间足迹差异（后续仍须结合表达与 ChIP/CUT&Tag 确认占据！）
TOBIAS BINDetect \
  --motifs JASPAR2024_CORE_vertebrates.meme \
  --signals tobias_A/conditionA_footprints.bw tobias_B/conditionB_footprints.bw \
  --genome hg38.fa --peaks consensus_peaks.bed \
  --outdir tobias_bindetect/ --cond-names CondA CondB --cores 16
```

---

## 5. 配套关键词与参考文献

### 本篇关联关键词卡片
* **顺式模体与足迹（本篇新增）**：[位置权重矩阵 PWM 与信息含量 Bits](../关键词库/调控与因果/位置权重矩阵PWM与信息含量Bits.md) · [顺式模体富集 HOMER 与 GC 背景匹配](../关键词库/调控与因果/顺式模体富集HOMER与GC背景匹配.md) · [ATAC 足迹分析 TOBIAS 与 Tn5 偏倚校正](../关键词库/调控与因果/ATAC足迹分析TOBIAS与Tn5偏倚校正.md)
* **前序衔接**：[表观差异峰与甲基化 Beta 二项](../关键词库/转录组与多组学/表观差异峰与甲基化Beta二项.md) · [靶基因映射与坐标区间重叠](../关键词库/GWAS与Post-GWAS/靶基因映射与坐标区间重叠.md)

### 参考文献
1. **Stormo GD (2000).** *DNA binding sites: representation and discovery.* Bioinformatics 16(1):16–23.
2. **Heinz S, Benner C, Spann N, et al. (2010).** *Simple combinations of lineage-determining transcription factors prime cis-regulatory elements (HOMER).* Molecular Cell 38(4):576–589.
3. **Bentsen M, Goymann P, Schultheis H, et al. (2020).** *ATAC-seq footprinting unravels kinetics of transcription factor binding during zygotic genome activation (TOBIAS).* Nature Communications 11:4267.
4. **Schep AN, Wu B, Buenrostro JD, Greenleaf WJ (2017).** *chromVAR: inferring transcription-factor-associated accessibility from single-cell epigenomic data.* Nature Methods 14:975–978.
5. **Bailey TL, Johnson J, Grant CE, Noble WS (2015).** *The MEME Suite.* Nucleic Acids Research 43(W1):W39–W49.
