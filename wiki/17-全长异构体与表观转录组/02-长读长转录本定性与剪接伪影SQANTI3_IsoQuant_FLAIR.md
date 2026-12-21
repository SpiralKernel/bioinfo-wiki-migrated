---
title: "长读长转录本定性与伪影筛查：SQANTI3、IsoQuant 与 FLAIR"
topic: "17-全长异构体与表观转录组"
updated: "2026-12-19"
---

# `02｜长读长转录本定性与伪影筛查`：`SQANTI3`、`IsoQuant` 与 `FLAIR`

> **本篇定位**：随便拿一组长读长跑完聚类与重构，软件会兴冲冲地给你吐出 `80,000` 条“貌似全新的剪接异构体”。**但其中可能高达 `40%–70%` 是假货！** 本篇拆解世界通用长读转录本审定金标准 **`SQANTI3`** 的四大分类体系与 **`RT-Switching` 假环捕手**，并对照现代三大发现定量主力 **`IsoQuant`、`Bambu` 与 `FLAIR`**。

---

## 一、`SQANTI3` 四大结构分类核心词典：`FSM / ISM / NIC / NNC`

由 **Ana Conesa 团队**（Tardáguila 等, *Genome Research* 2018; Pardo-Palacios 等 `SQANTI3`, *Nature Methods* 2024）建立的 **`SQANTI3`** 是长读长转录组定性质量控制与发表级汇报的国际普通话——每条组装出来的转录本在与 `GENCODE / Ensembl` 参考注释比对剪接链后，首先落入四大主流结构类别（图 17-02-1）：

![SQANTI3四大结构分类示意图：FSM完全匹配、ISM不完全匹配、NIC已知位点新组合、NNC含未知新剪接位点](assets/17-02-sqanti3-fsm-ism-nic-nnc.svg)

| `SQANTI3` 结构类别 | 与参考注释剪接位点集合的严格定义 | 真假可靠性与常见生信解读策略 |
|---|---|---|
| **1. `FSM`（Full-Splice Match）** | 外显子数量及全部内部剪接位点（`Splice Junctions`）与参考库某条已知异构体**分毫不差完全一致**（仅允许 `5'`/`3'` 末端有合理微幅延伸或缩短） | **最高置信黄金类别**：直接继承已知基因功能注释与蛋白编码框，是定量主力 |
| **2. `ISM`（Incomplete-Splice Match）** | 剪接位点匹配参考库某已知异构体的**一段连续真子集**，但缺少 `5'` 端首外显子或 `3'` 端尾外显子 | **高度警惕！绝大多数 `ISM` 并非真实短新异构体**，而是建库过程中 RNA 物理断裂、反转录半途罢工或 `Intrapriming` 造成的 `5'/3'` 碎片！除非有明确的 **`CAGE-seq` 5' 峰与 `PolyA` 信号支撑**，不可随便申报为独立新转录本 |
| **3. `NIC`（Novel In Catalog）** | 内部出现的**每一个单独剪接供体与受体位点全都已存在于参考数据库**里，但把这些已知接头以**参考库里从未登记过的“全新排列组合”拼到了一起**（含经典内含子滞留组合） | **高价值新发现富矿**：单碱基接头全部是真实的，属于真正的“新组合新异构体”；仍需检验是否含 **`RT-Switching`** 或低于 2–3 条独立支持读段 |
| **4. `NNC`（Novel Not In Catalog）** | 至少含有一个在参考注释中**完全从未出现过的全新供体或受体剪接位点** | **双面高危矿脉**：既蕴含真正的罕见肿瘤异常剪接与隐蔽外显子（Cryptic Exons），也是 **测序对齐偏移、同聚物滑移与 `RT` 模板跳转伪影的重灾区**！严审 **`GT-AG / GC-AG / AT-AC` 规范剪接信号**及短期 `Illumina` 回贴验证！ |

---

## 二、捕获反转录“空间大挪移”怪胎：`RT-Switching` 与非规范剪接红线

为什么 `NNC` 和部分诡异 `NIC` 经常出现“把某段长外显子正中间毫无理由地硬抠掉一块，两端既没有 `GT` 也没有 `AG`”？（图 17-02-2）：

![反转录酶模板切换RT-Switching在直接重复序列DR处跳跃形成虚假内含子及非规范剪接过滤](assets/17-02-rt-switching-noncanonical-splice.svg)

1. **`RT-Switching`（反转录模板切换）的作案机制**：
   * 反转录酶（`RT`）沿单链 RNA 合成 cDNA 时，遇到强烈的 RNA 二级茎环结构或邻近相隔几百 `bp` 的**一对短同向串联重复微序列（`Direct Repeats`, 通常仅 `4–10 bp` 完全一样）** 时，RT 酶会直接在空间上“跨环抄近路跳过整块 RNA”，无缝接续到下游重复区继续合成！
   * **致命后果**：这段被跳过去的真实外显子片段在比对到基因组时，会被比对器当成一段凭空冒出来的“全新内含子”切开，造出一条完美却 **`100%` 根本不存在于活细胞内的新假剪接连线**！
2. **`SQANTI3` 自动化清洗四把大锁**：
   * **检查直接重复（`RTS_stage` 扫描）**：精准计算每条“新剪接内含子”的 `5'` 端侧翼序列与 `3'` 端末端是否恰好存在相同的 `≥ 4–8 bp` 直接重复指纹——一旦命中，直接高危标红 **`RT_switching = TRUE` 并予踢除**！
   * **核验规范剪接二核苷酸（Canonical Dinucleotides）**：真核剪接体 `99%+` 严格遵守 **`GT-AG`（及少数 `GC-AG / AT-AC`）** 边界；非规范新接头（`Non-canonical`）如果没有极高深度或配套短读段精确横跨覆盖（`Short-read SJ support > 0`），直接一票否决！
   * **联合正交过滤（`SQANTI3 Rules / ML Filter`）**：自动综合下游基因组 **`%A` 比例（踢除 `Intrapriming`）**、短读段覆盖验证、TSS `CAGE` 峰支持与机器分类打分，把几万条嘈杂原表洗出最稳健的高纯真异构体目录！

---

## 三、发现与定量三巨头横评：`IsoQuant`、`Bambu` vs `FLAIR`（图 17-02-3）

![IsoQuant基于内含子图与Bambu上下文发现及FLAIR短读修正全流程对比](assets/17-02-isoquant-bambu-flair-benchmark.svg)

| 核心工具框架 | 核心底层算法与特色 | 在 `LRGASP` 等权威基准中的表现定位 |
|---|---|---|
| **`IsoQuant`（Prjibelski 等, *Nat Biotechnol* 2023）** | 抛弃容易把截断碎片误建为新节点的外显子图，首创基于 **内含子链拓扑与剪接结构图（`Intron Graphs`）** 进行长读长聚类分配；同时支持参考引导与完全 `de novo` 无参考重构及单细胞/空间模态 | **假阳性新异构体控制极其严密！** 对 `ONT` 轻微读段偏移与 `5'` 轻微截断具有极高鲁棒性，在全长精确度与发现平衡上公认领跑前沿 |
| **`Bambu`（Chen 等, *Nat Methods* 2023）** | `R/Bioconductor` 生态主力：先汇总跨所有样本的全部新剪接读段构建统一增强候选注释，利用 **上下文感知机器学习（`NDR` 新奇度阈值校准）** 按需放行或收紧新转录本发现，并集成精准 EM 定量 | **量化极其精准稳定**；支持借核心超参 `NDR`（Novel Discovery Rate）显式调节“只要已知高纯定量 (`NDR=0`)”或“适度放行高信噪新异构体 (`NDR=0.1–0.3`)” |
| **`FLAIR`（Tang 等, *Nat Commun* 2020）** | 模块化经典全流程（`align → correct → collapse → quantify`）：允许直接拿 **同源高准度短读长 `Illumina` 剪接接头** 作为标尺来强行修正 `ONT` 长读上的模糊 Indel 错位边缘 | **双端混合纠错典范**：在早年老款高精度不足的 `ONT` 旧文库上极为救命；注意新版中须配合严谨过滤策略谨防产生过多冗余变体 |

---

## 四、实战工作流模板：非冗余异构体重构与 `SQANTI3` 质控过滤

### 1. 构建非冗余异构体目录（`isoseq collapse` 与 `IsoQuant` 双路线）

```bash
# 路线 A：PacBio Iso-Seq 官方折叠去冗余（产出 collapsed.gff 与 collapsed.flnc_count.txt）
# 默认会合并仅 5' 端截断不同的碎片；若需保留严格 5' 差异可加 --do-not-collapse-extra-5exons
isoseq collapse flnc.sorted.bam collapsed.gff

# 路线 B：IsoQuant 内含子图重构与定量（兼顾 PacBio HiFi 与 ONT，对假新异构体控制更严）
# ONT 数据将 --data_type 替换为 nanopore
isoquant.py \
  --reference GRCh38.primary_assembly.genome.fa \
  --genedb gencode.v44.annotation.gtf \
  --complete_genedb \
  --bam flnc.sorted.bam \
  --data_type pacbio_ccs \
  --threads 16 \
  -o isoquant_out
```

### 2. `SQANTI3` 结构分类（`FSM/ISM/NIC/NNC`）与规则过滤（踢除 `RT-Switching` / `Intrapriming`）

```bash
# 1) sqanti3_qc.py 全维度质控分类
# -c 传入同源短读长 STAR 产出的 SJ.out.tab 验证新剪接接头；
# --CAGE_peak 与 --polyA_motif_list 分别提供 5' TSS 与 3' PAS 正交证据
sqanti3_qc.py \
  collapsed.gff \
  gencode.v44.annotation.gtf \
  GRCh38.primary_assembly.genome.fa \
  --fl_count collapsed.flnc_count.txt \
  -c short_read.SJ.out.tab \
  --CAGE_peak human.refTSS_v4.1.hg38.bed \
  --polyA_motif_list mouse_and_human.polyA_motif.txt \
  -o sample_sqanti \
  -d sqanti_qc_out \
  -t 16 \
  --report html

# 2) sqanti3_filter.py 按可审计规则（rules）自动清洗 RT-Switching、Intrapriming 与无支撑非规范剪接
# （也可选用 ml 子命令启用随机森林机器学习过滤器）
sqanti3_filter.py rules \
  sqanti_qc_out/sample_sqanti_classification.txt \
  --isoforms sqanti_qc_out/sample_sqanti_corrected.fasta \
  --gtf sqanti_qc_out/sample_sqanti_corrected.gtf \
  --faa sqanti_qc_out/sample_sqanti_corrected.faa \
  -o sample_filtered \
  -d sqanti_filter_out
```

### 3. 质控结果审计脚本（Python 核查四大分类占比与伪影命中率）

```python
import pandas as pd

clf = pd.read_csv("sqanti_qc_out/sample_sqanti_classification.txt", sep="\t")

# 汇总 FSM / ISM / NIC / NNC 结构分类及伪影比例
summary = clf.groupby("structural_category").agg(
    n_isoforms=("isoform", "count"),
    rts_rate=("RTS_stage", lambda s: (s == True).mean()),
    intrapriming_rate=("perc_A_downstream_TTS", lambda s: (s >= 60).mean()),
    non_canonical_rate=("all_canonical", lambda s: (s != "canonical").mean()),
)
print(summary)

# 严格高置信新异构体（NIC/NNC）人工复核筛查门槛示例
high_conf_novel = clf[
    clf["structural_category"].isin(["novel_in_catalog", "novel_not_in_catalog"])
    & (~clf["RTS_stage"].fillna(False))
    & (clf["perc_A_downstream_TTS"].fillna(0) < 60)
    & (clf["all_canonical"] == "canonical")
    & (clf["FL"].fillna(0) >= 3)
    & (clf["min_cov"].fillna(0) >= 3)  # 同源短读长在所有新剪接位点至少 3 条横跨支持
]
print(f"High-confidence novel (NIC+NNC) isoforms: {len(high_conf_novel)}")
```

---

## 五、常见排障自查表

| 异常现象 | 根因定位 | 排查与修正动作 |
|---|---|---|
| `sqanti3_qc.py` 报大量 `intergenic` 或几乎无 `FSM` 命中 | 参考 `FASTA`、注释 `GTF` 与输入 `GFF` 之间存在染色体命名不一致（如 `chr1` vs `1`） | 统一三者染色体命名风格与基因组版本（GRCh38/hg38），并确认 GTF 含完整 `exon`/`transcript` 特征 |
| `ISM` 占比异常飙升（`> 40%`） | 文库 RNA 降解导致大量 5'/3' 截断碎片，或折叠时禁用了 5' 端截断合并 | 在 `sqanti3_filter.py` 规则中要求 `ISM` 必须具备 `CAGE` 峰或 `polyA` 基序支持方可保留，否则归入降解碎片剔除 |
| `NNC` 数量虚高且伴随高 `RTS_stage = TRUE` / `non_canonical` | `ONT` 剪接边界 Indel 滑移或反转录模板切换假内含子未被清理 | 强制传入同源短读 `STAR SJ.out.tab`（`-c`），并在过滤规则中剔除 `RTS_stage == TRUE` 及无短读支撑的非规范剪接 |
| `Bambu` 在注释完善的物种中吐出过多低可信新转录本 | 自动估算的新奇度阈值 `NDR` 偏宽松，或输入样本间建库深度差异大 | 在人/鼠等高完备参考基因组上显式收紧 `NDR = 0.1`；若仅做已知异构体定量可直接设 `NDR = 0` |

---

## 关联关键词卡

* [SQANTI3四类剪接分类FSM_ISM_NIC_NNC](../关键词库/全长异构体与表观转录/SQANTI3四类剪接分类FSM_ISM_NIC_NNC.md)
* [反转录模板切换假剪接RT_Switching](../关键词库/全长异构体与表观转录/反转录模板切换假剪接RT_Switching.md)
* [长读长转录本定量IsoQuant内含子图与Bambu](../关键词库/全长异构体与表观转录/长读长转录本定量IsoQuant内含子图与Bambu.md)