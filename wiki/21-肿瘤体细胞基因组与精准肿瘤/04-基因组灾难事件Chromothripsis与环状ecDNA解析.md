---
title: "染色体重排图能还原事件的先后吗？"
aliases: ["基因组灾难事件：Chromothripsis 与环状 ecDNA 解析"]
topic: "21-肿瘤体细胞基因组与精准肿瘤"
updated: "2027-01-01"
---

# 染色体重排图能还原事件的先后吗？

> 一张结构图能画出哪些片段相连，却往往没有直接记录每一次变化的时间。读染色体碎裂与环状染色体外 DNA（ecDNA）相关研究时，可以把结构证据和历史推断分别写下来。

---

## 一、`Chromothripsis` 染色体碎裂与 `ShatterSeek` 四大统计金标（图 21-04-1）

![染色体碎裂Chromothripsis四项全能判据（ShatterSeek，Cortes-Ciriano 2020）：拷贝数严格在仅2个离散状态间反复剧烈振荡、SV断点极其局域聚簇且四类连接方向分布均等随机](assets/21-04-chromothripsis-shatterseek-cn-oscillation.svg)

1. **为什么普通逐渐积累的一堆断裂不算 `Chromothripsis`？**
   * 如果癌症慢慢积累二十次随机局部扩增缺失，染色体拷贝数会在 `1、2、3、4、5、6` 各个台阶杂乱爬高爬低，且断裂方向各怀偏置。
   * 反之，**一次性瞬时碎裂再拼接（Single Catastrophic Event）**：整条染色体片段被丢进微核破碎后，一部分片段在细胞分裂时连带永远丢弃（拷数留停在较低状态如 **`CN = 1`**），粘回拼进新拼接链上的留驻原有较高基准（如 **`CN = 2`**），造出绝无仅有的 **“局部拷贝数严格在仅仅 `2` 个相邻整数态之间如心电图般剧烈上下往返跳跃振荡（CN Oscillation）”**。
2. **`ShatterSeek`（Cortés-Ciriano et al., *Nat Genetics* 2020）统计学识别支柱**
   * 在 **`PCAWG` 2,658 例全癌全景计划** 校验树立高置信金标：
     1. 局域性断裂密度显著聚簇聚集；
     2. 连续片段的拷贝数在两个主要态之间高频反复交替 **`≥ 7–10` 个相邻区段**；
     3. 碎裂粘合连接点呈现出完全均等的四种方向混合（`Head-to-Head`, `Tail-to-Tail`, `Head-to-Tail`, `Tail-to-Head` 各约占 **`25%`**，经卡方拟合显著偏向随机无方向碎末盲目粘连。）；
     4. 整段留存高频区域依然完好保留等位杂合性（Interspersed LOH + Heterozygous 交替）。

---

## 二、染色体外环状 `ecDNA` 与 `AmpliconArchitect` 断点图拆解（图 21-04-2）

![ecDNA环形癌基因超级扩增（AmpliconArchitect, Deshpande 2019）：脱离染色体着丝粒进行非孟德尔不均等随机继承及通过copy-number-aware breakpoint graph解构环形闭合](assets/21-04-ecdna-ampliconarchitect-oncogene-hubs.svg)

1. **为什么携带 `ecDNA` 的患者生存期断崖恶化且耐药极快？**
   * **结构本质**：环状体长达几十 `kb` 至数 `Mb`，包裹着诸如 `MYC`、`EGFR`、`ERBB2` 或 `MDM2` 核心原癌基因及自身高活远程增强子，却 **完全没有着丝粒（Centromere）**。
   * **非孟德尔随机不均等分裂（Non-Mendelian Segregation）**：正常染色体有丝分裂严格一分为二均分给两个子细胞；无着丝粒的 **`ecDNA` 随细胞质漂移偏斜继承**，短短几个细胞周期内就能顺着药物选择压力在存活细胞里从 `10` 份增加至 **`> 100–500` 份超高拷贝数**，且一旦撤药又能瞬间吐掉环体转进静默隐藏。同时高度裸露缺乏高阶压紧结构，使得其染色质开放度与增强子劫持（Enhancer Hijacking）转录功率比线性染色体大幅增加十倍。
2. **`AmpliconArchitect`（Deshpande et al., *Nat Commun* 2019）解析逻辑**
   * 仅看常规测序深度 `CN = 80` 只能证明“那块序列很多”，分不清它是“像串联火车头一样原地串在正常染色体里的 **`HSR`（Homogeneously Stained Region）**”还是“游离在外的 **`ecDNA` 环形闭环**”；
   * `AmpliconArchitect` 以配对短读 ` discordant paired-end / split reads` 联立绝对拷贝数构建 **`Copy-Number-Aware Breakpoint Graph`（拷贝数感知断点拓扑流图）**：搜索能把重度高拷贝边缘头尾闭合成高流环路的路径（Circular Amplicon），并进一步依赖 **三代长读长（`ONT / HiFi` paired with `AmpliconClassifier / CoRAL`）** 单分子跨越整段复合嵌合断点坐实完整环闭构象。

---

## 三、复杂重排孪生机制识别：`BFB` 断裂–融合–桥与 `HSR` 区分（图 21-04-3）

![断裂融合桥BFB（Fold-back inversions梯阶递减特征）vs 游离环状ecDNA在断点图与染色体显微/生信特征上的清晰拆解](assets/21-04-sv-breakpoint-complex-rearrangement-bfb.svg)

* **断裂–融合–桥循环（Breakage-Fusion-Bridge Cycles, `BFB`）指纹识别**：
  * 失端粒染色体经复制后两姐妹单体断尾粘融成双着丝粒桥，在后期被拉断并再次粘融……反复循环留下一特征很鲜明的 **阶梯递减式高拷贝台阶（如 `16 → 8 → 4 → 2` 倍梯田分布）**，且断端处充斥超高比例的 **`Fold-back Inversions`（原位自我掉头倒位连边：同端自连间隔仅 `< 20 kb` 伴拷数跃升）**。
* **生信实战警告**：无论是用 `ShatterSeek` 判碎裂，还是用 `AmpliconArchitect` 查 `ecDNA`，**全外显子 `WES` 几乎全盲**。因为 90% 的 `SV` 重排断点全摔在内含子与基因间大片非编码区中；研究体细胞复杂结构灾害必须立项开展 **`WGS (≥ 30–60× 肿瘤 + 正常配对)`** 或联合 **长读长 `HiFi / ONT` 及 `Hi-C` 物理互作检验（`ecDNA` 跨染色体高频广泛与全核互作特征）**。

---

## 四、数学判据剖析：`ShatterSeek` 为什么检验“4 类 `SV` 方向均分 `25%`”？

在单次染色体粉碎（`Chromothripsis`）之后，NHEJ 应急修理系统就像盲人抓碎纸片一样按随机顺序把残片端对端拼回去。若某区段内部发生 $N$ 个首尾黏合重排断点，每个融合接头分别可能属于**删除型（`Tail-to-Head`, +−）、串联重复型（`Head-to-Tail`, −+）、头对头倒位（`Head-to-Head`, ++）及尾对尾倒位（`Tail-to-Tail`, −−）**四类。若完全不携带方向偏好（零假设 $H_0: p_1 = p_2 = p_3 = p_4 = 0.25$），其统计检验卡方值：
$$\chi^2 = \sum_{k=1}^{4} \frac{(O_k - N/4)^2}{N/4} \sim \chi^2(df=3)$$
在 **`ShatterSeek`** 中，不仅要求 `CN` 严格在两态间上下振荡跨度达到 **`≥ 7–10`** 个相邻节点，同时**该拟合统计量必须无法拒绝等均 `25%` 零假设（即方向完全随机无偏，`p_orient > 0.05`）**；相反，如果 `90%` 的连接全部一致指向“串联重复（−+）”或全挤在 `< 20 kb` 的 `Fold-back Inversions`，则会直接否决碎裂、改判为 **`BFB` 循环或渐进级联扩增**。

---

## 五、实战代码：`ShatterSeek` 碎裂检测与 `AmpliconArchitect` 环路重构

```r
# 1. R 语言运行 ShatterSeek（联合 SV 断点表 + ASCAT/PURPLE 绝对拷贝分段表）
library(ShatterSeek)

SV_data <- SVs(
  chrom1 = sv_df$chrom1, pos1 = sv_df$pos1,
  chrom2 = sv_df$chrom2, pos2 = sv_df$pos2,
  SVtype = sv_df$svtype, strand1 = sv_df$strand1, strand2 = sv_df$strand2
)
CN_data <- CNVsegs(
  chrom = cn_df$chrom, start = cn_df$start, end = cn_df$end,
  total_cn = cn_df$total_cn
)

chromothripsis <- shatterseek(SV.sample = SV_data, seg.sample = CN_data, genome = "hg38")
# 重点筛查：max_number_oscillating_CN_segments_2_states >= 7 与 pval_fragment_joins > 0.05
high_conf <- subset(chromothripsis@chromSummary,
                    max_number_oscillating_CN_segments_2_states >= 7 & clusterSize_including_TRA >= 6)
```

```bash
# 2. AmpliconArchitect + AmpliconClassifier 识别环状 ecDNA 与 BFB 扩增子（基于 ≥30× WGS BAM）
PrepareAA.py \
  --sample TUMOR_SM --sorted_bam tumor.wgs.bam --ref GRCh38 \
  --cnv_bed purple_cnv_seeds.bed --run_AA --run_AC \
  -t 16 -o aa_output/
# 输出结果直接标注：ecDNA (Circular), BFB, Complex non-cyclic 或 Linear amplicon
```

---

## 六、常见异常与结构重构常见问题

| 异常现象 | 底层错误原因 | 修正与核查思路 |
|---|---|---|
| **明明是原发扩增子却被 `AmpliconArchitect` 报成 `Linear` 断路** | 断点图刚好跨过着丝粒旁、端粒或低比对重复序列 `Gap` 导致无法闭环 | 改用 **`HiFi / ONT` 长读长 + `CoRAL` / `Decoil`** 跨越重复间区闭环，或查 `Hi-C` 反式接触热图 |
| **高拷贝区 `CN > 50` 混入大量假 `Fold-back` 断端错判 `BFB`** | 短读 `SV calling` 忽略局部很拥挤微碎片的多重映射纠缠 | 先滤掉支持 `split reads < 3` 或落入已知高重复卫星区的低质断点再构图 |
| **用全外显子 `WES` 跑出满屏假碎裂区间** | `WES` 捕捉断裂间空白区间跨度巨大，人为造成假的振荡分段台阶 | 严格禁止对纯粹 `WES` 调用 `ShatterSeek`；必须依托全基因组配对 `WGS` 数据集 |

---

> [!question]- 图上从左到右排列的片段，就是发生变化的时间顺序吗？
> 横轴常表示位置。只有作者明确标出时间及其依据，才可以按时间解读。

相关基础　[怎样选择检验，为什么要校正多个 P 值？](../00-公共基座/实验设计与统计基础/假设检验与多重比较及重采样.md)

## 关联关键词卡

* [染色体碎裂Chromothripsis与ShatterSeek拷贝振荡判别](../关键词库/肿瘤体细胞与精准肿瘤/染色体碎裂Chromothripsis与ShatterSeek拷贝振荡判别.md)
* [染色体外环状ecDNA与AmpliconArchitect断点重构](../关键词库/肿瘤体细胞与精准肿瘤/染色体外环状ecDNA与AmpliconArchitect断点重构.md)
* [断裂融合桥循环BFB与复杂结构变异拓扑拆解](../关键词库/肿瘤体细胞与精准肿瘤/断裂融合桥循环BFB与复杂结构变异拓扑拆解.md)
