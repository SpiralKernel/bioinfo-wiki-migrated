---
title: "共识记录、缺失与不确定性"
topic: "16-病毒基因组与流行病学实时追踪"
updated: "2026-12-30"
aliases: ["平铺扩增子 ARTIC 引物脱落、软裁剪与共识序列阈值"]
---

# 共识记录、缺失与不确定性

> 一张汇总表只在每列保留最常见的结果。某一列有 51% 的记录一致，另一列有 99% 一致，汇总后两列却可能写成同一个符号。

“共识”用一个代表值概括多条记录。原始观测有多少、意见有多分散、哪些地方缺测，通常还需要其他信息来表达。

## 一、多重平铺扩增子设计与“引物洗白突变”伪影（`ivar trim`）

> [!question]- 每列都选多数人的答案，能代表某一个真实的人吗？
> 不一定。三个人的三道选择题答案分别为 AAB、ABA、BAA。每道题的多数答案都是 A，最后得到 AAA，但没有一人实际提交了这份答案。汇总结果可以有用，解释时仍要保留它的统计含义。

为了将几万 `bp` 的完整病毒基因组放大百万倍并避开相邻扩增子之间互相抢占延伸成一条无效短融合产物，**`ARTIC` 方案（Quick 等 / PrimalSeq）** 采用交错两管设计（图 16-02-1）：

![ARTIC两管交错平铺扩增子设计与引物区突变引发邻近重叠扩增子失衡或脱落](assets/16-02-artic-tiled-amplicon-dropout.svg)

1. **奇数池（`Pool 1`）与偶数池（`Pool 2`）交错覆盖**：
   * 基因组每隔 ~`300–400 bp` 切为首尾略微重叠的 ~`98–100` 段短扩增子；单号（1, 3, 5...）放入第 1 管 PCR，双号（2, 4, 6...）放入第 2 管 PCR；上机时再等比例合并。
2. **为什么比对后第一步必须用 `ivar trim` 严格软裁剪人工引物？**
   * PCR 扩展时掺入测序文库双端的 **`20–30 nt` 引物序列，本质上是工厂人工化学合成、与旧参考株一模一样的死序列，根本不是病人体内真实病毒的遗传物质！**
   * **致命假阴性案例**：若某株新变种恰巧在一个上游扩增子（如 Amplicon 76）引物结合正中央发生了关键免疫逃逸突变，一旦 76 号在旁边搭桥的上一段 75 号扩增子的末梢带着大量“官方合成旧引物碱基”强行压住了该坐标——**不删引物的话，旧参考合成引物读段会把真实突变生生稀释压低甚至“洗白（Reversion to Reference）”回旧碱基！**
   * **正确指令与机制（Grubaugh 等, *Genome Biology* 2019）**：传入官方引物坐标 `.bed` 文件运行 `ivar trim`，仅**软裁剪（Soft-clipping）**读段两端落入引物坐标区间的碱基（默认接续滑窗质量截断 `window = 4`, `Phred q ≥ 20`, `min_len = 30 bp`），完整保留后续物理扩增的中间真病毒序列进入变异定标！

---

## 二、扩增子脱落（Amplicon Dropout）成因与 `ivar consensus -m 10 -n N` 铁律

在 Omicron 等高突变变种快速崛起期，世界多地实验室接连撞上 **`ARTIC V3/V4` 方案在刺突区特定扩增子（如 Amplicon 72/76）扩增效率暴跌成 `0×–3×`** 的现象（图 16-02-2）：

![扩增子引物结合位点突变导致覆盖度骤降Dropout及ivar consensus安全掩蔽流程](assets/16-02-primer-mismatch-and-amplicon-balance.svg)

1. **脱落（Dropout）物理元凶**：
   * 当进化出来的新变种正好把突变长在了某对扩增子 `3'` 端核心退火结合碱基上（尤其是 `3'` 最后 `1–5 nt`），DNA 聚合酶扩增结合力断崖式下降，致使整段 **`~400 bp`** 在该病人样本呈现深沟（`0×` 或仅有 `1–3` 条气溶胶微量污染杂读段）！
   * 湿实验须定期迭代更新引物（如 `ARTIC V4.1 / V5.3.2` 加入退火简并补强引物）并在配液时依据循环扩增效力动态调平混池浓度比例。
2. **生信端绝对零容忍掩蔽规则（`ivar consensus`）**：
   * 遇到仅剩 `0×–5×` 的脱落深沟，万万不可拿宽松工具“没信号默认填参考序列 `Reference`”，或者凭 `1–2` 条交叉污染碎片硬报一个真碱基！
   * **标准临床共识别码流**：
     ```bash
     samtools mpileup -aa -A -d 0 -Q 0 sorted.trimmed.bam | \
       ivar consensus -p sample_consensus -m 10 -q 20 -t 0.75 -n N
     ```
   * **参数硬指标解析**：
     * **`-m 10`**（部分严格研究推至 **`-m 20`**）：强制要求某碱基位点总有效覆盖深度必须 **`≥ 10×`**（或 `20×`）；任何低于该深度的脱落沟壑，不管剩下那 2 条残段里长得像旧株还是像新株，**一律触发 `-n N` 机制原位填入占位符 `N`（彻底承认未知！）**。
     * **`-t 0.75`**：单一主导碱基频率占 **`≥ 75%`** 时才写入确定碱基，否则按国际遗传学规范输出混杂兼并碱基（如 `R / Y / K / M`），绝不强行四舍五入蒙混过关！
     * 注意提交 GISAID / GenBank 通常要求整条共识基因组有效覆全率（`Non-N` 占比）**`≥ 90%–95%`**（即缺失 `N` 不可超全长 5%–10%）。

---

## 三、常见扩增子异常诊断速查图谱（图 16-02-3）

![扩增子质控ivar consensus深度10x掩蔽与气溶胶污染核查表](assets/16-02-ivar-trim-and-consensus-masking.svg)

* **阴性水对照（`NTC`, Non-Template Control）报警**：哪怕实验室再干净，在 PCR 40 个循环极高放大倍率下也难免混入气溶胶飞沫；每批次必测至少 1 管空白水对照——一旦 `NTC` 在多个扩增子出现 **`> 5%–10%`** 覆盖率且与邻管高载量临床样共享同一少见突变，本批临床低载量（`Ct > 30`）样本的弱信号即面临高度污染废弃风险！
* **引物错配自检闭环**：利用 `ivar getmasked` 直接比对变异 `VCF` 与引物 `.bed` 区间，自动侦测是否存在“恰好撞上引物位置的新发突变”，一键揪出所有连带受到引物偏倚殃及的邻接扩增子并予谨慎复核或丢弃。

---

## 四、实战工作流模板

### 4.1 `ARTIC` 扩增子端到端流：`minimap2 / bwa mem` + `ivar trim` + `ivar consensus` + 引物错配掩蔽

```bash
# 1. 短读长比对到参考基因组并排序建索引（扩增子数据严禁 MarkDuplicates 去重！）
minimap2 -ax sr -t 8 ref/MN908947.3.fa clean_R1.fastq.gz clean_R2.fastq.gz | \
  samtools view -b -F 4 - | \
  samtools sort -@ 4 -o sample.sorted.bam
# 等价 BWA-MEM 用法：bwa mem -t 8 ref/MN908947.3.fa clean_R1.fastq.gz clean_R2.fastq.gz | samtools view -b -F 4 - | samtools sort -o sample.sorted.bam
samtools index sample.sorted.bam

# 2. ivar trim 软裁剪 ARTIC 引物区间（防止合成旧引物把真实病毒突变洗白回参考碱基）
# -e : 保留未命中引物坐标的读段（部分扩增子建库需视文库模式慎选，纯 PCR 末端建库常去掉 -e）
ivar trim \
  -i sample.sorted.bam \
  -b primers/ARTIC_V5.3.2_primers.bed \
  -p sample.trimmed \
  -q 20 -m 30 -s 4 -e

samtools sort -@ 4 -o sample.trimmed.sorted.bam sample.trimmed.bam
samtools index sample.trimmed.sorted.bam

# 3. 检出变异并用 ivar getmasked 排查“落在引物结合区的新发突变”（必要时剔除受污染扩增子读段）
samtools mpileup -aa -A -d 0 -B -Q 0 --reference ref/MN908947.3.fa sample.trimmed.sorted.bam | \
  ivar variants -p sample.variants -q 20 -t 0.03 -m 10 -r ref/MN908947.3.fa

ivar getmasked \
  -i sample.variants.tsv \
  -b primers/ARTIC_V5.3.2_primers.bed \
  -f primers/ARTIC_V5.3.2_pair_info.tsv \
  -p sample.masked_primers

# 4. 生成共识基因组（-m 10 最低 10x 掩蔽为 N；常规临床监测常用 -t 0.75，部分宽松流水线用 -t 0.6）
samtools mpileup -aa -A -d 0 -Q 0 sample.trimmed.sorted.bam | \
  ivar consensus -p sample.consensus -q 20 -t 0.75 -m 10 -n N

# 5. 导出逐碱基覆盖深度表，供下游定位脱落（Dropout）扩增子
samtools depth -aa sample.trimmed.sorted.bam > sample.depth.tsv
```

### 4.2 Python 实战：逐扩增子脱落（Dropout）监控、共识覆盖率检查与阴性对照（`NTC`）污染判定

```python
import numpy as np
import pandas as pd

def audit_amplicon_qc(depth_tsv: str, primer_bed: str, consensus_fa: str,
                      ntc_depth_tsv: str | None = None, min_depth: int = 10):
    """核查共识序列 Non-N 覆盖度、逐扩增子中位深度（抓 Dropout）及 NTC 气溶胶污染水平。"""
    depth = pd.read_csv(depth_tsv, sep="\t", names=["chrom", "pos", "dp"])
    bed = pd.read_csv(primer_bed, sep="\t", header=None, usecols=[0, 1, 2, 3],
                      names=["chrom", "start", "end", "name"])
    # 按扩增子编号聚合左右引物，估算每个扩增子的内部插入区间
    bed["amp_id"] = bed["name"].str.replace(r"_(LEFT|RIGHT).*$", "", regex=True)
    amps = bed.groupby("amp_id").agg(amp_start=("end", "min"), amp_end=("start", "max")).reset_index()

    dp_arr = depth["dp"].to_numpy()
    amp_stats = []
    for row in amps.itertuples(index=False):
        seg = dp_arr[max(row.amp_start, 0): max(row.amp_end, 1)]
        med_dp = float(np.median(seg)) if len(seg) > 0 else 0.0
        amp_stats.append((row.amp_id, row.amp_start, row.amp_end, med_dp, med_dp < min_depth))
    amp_df = pd.DataFrame(amp_stats, columns=["amp_id", "start", "end", "median_dp", "is_dropout"])

    # 统计共识序列有效非 N 比例（GISAID 通常要求 >= 90%–95%）
    seq = "".join(line.strip().upper() for line in open(consensus_fa) if not line.startswith(">"))
    non_n_pct = round((len(seq) - seq.count("N")) / max(len(seq), 1) * 100.0, 2)

    ntc_cov10_pct = None
    if ntc_depth_tsv is not None:
        ntc = pd.read_csv(ntc_depth_tsv, sep="\t", names=["chrom", "pos", "dp"])
        ntc_cov10_pct = round(float((ntc["dp"] >= min_depth).mean() * 100.0), 2)

    summary = {
        "genome_non_N_pct": non_n_pct,
        "median_genome_depth": float(np.median(dp_arr)),
        "dropout_amplicon_count": int(amp_df["is_dropout"].sum()),
        "dropout_amplicons": amp_df.loc[amp_df["is_dropout"], "amp_id"].tolist()[:10],
        "ntc_ge10x_pct": ntc_cov10_pct,
        "ntc_alert": (ntc_cov10_pct is not None and ntc_cov10_pct > 5.0),
    }
    return summary, amp_df
```

---

## 五、常见排障自查表

| 典型故障现象 | 高概率底层根因 | 立即核查与工程修复动作 |
|---|---|---|
| 已知主流谱系的经典特征突变在共识序列里离奇“返祖”变回参考碱基 | 忘记运行 `ivar trim`，或传入的引物 `.bed` 版本与实际建库试剂盒（如 `V3` vs `V4.1/V5.3.2`）不匹配导致引物区未切干净 | 核对湿实验引物批次并重新运行 `ivar trim`，在 `IGV` 中检查该坐标是否恰好落在邻近扩增子的 `20–30 bp` 引物末端内 |
| 刺突蛋白等特定区间连续出现 `300–400 bp` 成片 `N`（单扩增子脱落） | 新变种突变落在该扩增子引物 `3'` 端引发 PCR 结合失效，或 `Pool 1 / Pool 2` 混池浓度失衡 | 运行 `audit_amplicon_qc` 定位具体脱落 `amp_id`；升级至最新 `ARTIC V5.3.2` 补强引物并在实验端单独增补该对引物浓度；生信端死守 `-m 10 -n N` 绝不强填参考碱基 |
| 扩增子数据跑完去重后覆盖深度断崖暴跌 `95%+`，共识满屏 `N` | 误套了 WGS 的 `gatk MarkDuplicates` / `samtools markdup`——扩增子读段起止坐标天然完全一致，被错误当成 PCR 重复全删光 | 立即从扩增子流水线彻底移除一切基于坐标的去重步骤（`MarkDuplicates`），只保留 `ivar trim` 与碱基质量过滤 |
| 同批次低载量样本（`Ct > 30`）突然出现与旁边高载量样本完全一致的罕见突变 | 40 轮多重 PCR 引发气溶胶交叉污染或建库条码跳跃（Index Hopping） | 第一时间核查同批阴性水对照 `NTC`（若 `ntc_ge10x_pct > 5%` 立即标红预警），将低载量异常样本隔离复测并加强 PCR 前后物理分区与 UDG 防污染处理 |

---

## 关联关键词卡

* [平铺扩增子ARTIC引物脱落与结合位点突变](../关键词库/病毒基因组与流行病/平铺扩增子ARTIC引物脱落与结合位点突变.md)
* [病毒共识序列ivar最小深度10x与N掩蔽](../关键词库/病毒基因组与流行病/病毒共识序列ivar最小深度10x与N掩蔽.md)
* [扩增子引物软裁剪ivar_trim与混池平衡](../关键词库/病毒基因组与流行病/扩增子引物软裁剪ivar_trim与混池平衡.md)
