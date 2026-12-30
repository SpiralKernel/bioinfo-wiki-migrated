---
title: "长读长转录组中的“全长”指什么？"
topic: "17-全长异构体与表观转录组"
updated: "2026-12-30"
aliases: ["全长 cDNA 建库：PacBio Iso-Seq、ONT 与内引发偏倚"]
---

# 长读长转录组中的“全长”指什么？

> 一条长读段从头到尾读完了，能不能认定原始 RNA 也从头到尾都被保留下来？若中间形成的拷贝已经少了一段，读完这份拷贝仍然看不到缺失的部分。

[全长转录本](../关键词库/全长异构体与表观转录/全长转录组IsoSeq流程lima与refine去嵌合.md)涉及三个对象，原来的 RNA、从它复制出来的 cDNA 和仪器记录的读段。分清三者有助于理解为什么同一个基因会出现许多不同的末端。

## 一、`PacBio Iso-Seq` 核心前处理：`lima` 去引物与 `isoseq refine` 去嵌合

拿到 `PacBio HiFi` 环形一致性读段（`Q20+ / > 99.9%` 高准度单分子全长读长）后，千万别直接拿去比对组装，必须先经过严格的两道信号提纯（图 17-01-1）：

![PacBio IsoSeq上游流水线：HiFi CCS经过lima切双端引物与isoseq refine剥polyA去嵌合产出FLNC](assets/17-01-isoseq-lima-refine-pipeline.svg)

1. **`lima` 切除 `5'` / `3'` 扩增引物与验证首尾双端完整性**：
   * 在模板切换法（Template-Switching, `TSO` + `Oligo-dT`）建库过程中，真正的完整 cDNA 分子左端应严密携带 **`5'` TSO 接头**、右端严密携带 **`3'` 反转录接头**，称为 **全长读段（`FL`, Full-Length Reads）**。
   * 运行 `lima --isoseq` 剥除两端人工引物与样本条码；凡缺少任一侧引物者说明建库断片或聚合酶半途脱落，不可进入精编异构体库。
2. **`isoseq refine` 抓 `poly(A)` 尾 + 灭绝双分子人工嵌合（Concatemers）**：
   * 参数 `--require-polya` 强制检验 `3'` 端确实带着连续的腺苷酸 `poly(A)` 尾方判为方向锁定且结构可信的 **全长非嵌合读段（`FLNC`, Full-Length Non-Concatemer）**，并顺带切干净拖尾防止比对软件软裁剪混乱。
   * 如果连接阶段意外把两条不相关的 cDNA 首尾粘连在同一个环形哑铃接头里（内部中间多出一套对称接头序列），`refine` 会当场拆分或剔除这类假融合读段，避免后期错判成“新型肿瘤融合基因”！
   * 对应在 **`ONT PCR-cDNA / 直接 cDNA`** 流程上，这一角色由 **`Pychopper`** 完成方向翻转（将所有读段整齐转正为正义链方向）与全长识别。

---

## 二、头号假异构体制造机：内部寡聚 dT 错误引发（`Intrapriming`）

假设在同一个基因的位置上看到了几条较短的记录，末端还很接近。一个解释是它们确实来自较短的转录本，另一个解释是复制过程从 RNA 内部一段富含 A 的区域开始了。第二种情形叫[内引发](../关键词库/全长异构体与表观转录/寡聚dT内引发假截断Intrapriming陷阱.md)，会使内部位置看起来像转录本的末端。仅凭记录短或出现次数多，无法在这两种解释之间作出判断。

![寡聚dT引物错误退火到内含子或外显子富A区域制造假3端截断转录本机制](assets/17-01-internal-oligodt-intrapriming.svg)

1. **物理偷跑成因**：
   * 建库使用的 **`Oligo(dT)` 引物**本意是去结合成熟 mRNA 最末端的真正 `poly(A)` 尾巴；
   * 然而在真核基因组内含子、Alu 重复元件或某些富含腺嘌呤的编码外显子中间，天然分布着大量连续 `8–15 nt` 以上的 **`A-rich` 基因组序列**！在反转录温度波动下，引物顺手就“中途搭车”退火到前体 pre-mRNA 或成熟转录本内部的 `A-rich` 区起跑反转录。
2. **生信端绝对拦截特征**：
   * 由于测序读出来的右端自带了人工 `Oligo-dT` 接头加几颗真基因组自带的 `A`，单看 `FLNC` 外貌极其逼真地长成一条“全长 `5'→3'` 新短异构体”，实际上却是从一个长内含子中途生砍断头的残片！
   * **审计铁律**：把疑似新发现异构体的 `3'` 终止位点投影回参考基因组，向其 **`3'` 下游检查紧邻的 `20 bp` 基因组原始序列**——只要这段基因组底序列的腺苷酸比例 **`%A ≥ 60%–75%`**（或紧邻即有连续 ≥6 个纯基因组 `A` 滑串）且无任何已知 `Poly(A)` 信号，八九成就是 **内部引发假象**，务必优先清洗剔除！

---

## 三、`PacBio Iso-Seq` vs `ONT PCR-cDNA` vs `ONT Direct RNA (DRS)` 选型边界

| 技术平台路线 | 原始读长精度与错误谱 | 核心不可替代优势 | 最致命盲区与避坑要求 |
|---|---|---|---|
| **1. `PacBio Iso-Seq` / `Kinnex` (`HiFi`)** | 单分子一致 **`Q20–Q30+`**（`> 99.9%`），极低 Indel | **精确捕获单碱基微剪接边界、体细胞点突变连锁（Phased Isoform）**与融合结构零错位 | 必须经历反转录 cDNA 与 PCR（偏短片段、存在 RT 模板切换与 PCR 重复失真、丢掉原生 `RNA` 修饰） |
| **2. `ONT PCR-cDNA` / `Direct cDNA`** | 约 **`Q14–Q20`**（存在轻微 Indel 误差，对准参考需配高质量剪接对齐 `minimap2 -ax splice`） | 成本极低、单张 `PromethION` 芯片可跑出数千万级海量全长计数 | 依然经过反转录（有 `Intrapriming` 与 `RT-switching` 伪影）；`Direct cDNA` 无需 PCR 但需极高微克级纯 mRNA 起始量 |
| **3. `ONT Direct RNA (DRS, RNA004)`** | 如今 `RNA004` 化学体系已跃升至 `Q17–Q20` 水平 | **直接穿孔读取原生单分子 RNA、全程零 PCR 扩增**：标准 `SQK-RNA004` 建库通常仍会执行一步**可选/推荐的反转录合成互补 cDNA 链以解开 RNA 二级结构**，但**真正穿过纳米孔被测序读取的是原生 RNA 单链而非 cDNA**，因此极大免于 cDNA 扩增与 RT 模板切换假象，直接称出真实物理 `poly(A)` 长度，且原汁原味保留 **`m6A / ψ` 碱基表观修饰电流**！ | 对输入总 RNA/mRNA 纯度与完整性要求高（微克级，新试剂盒逐步下探纳克级）；由于测序马达蛋白从 `3'` 端拽入并受微弱读断限制，极少部分极长转录本仍会出现 `5'` 端缓慢衰减截断 |

![PacBio IsoSeq HiFi高精度定剪接 vs ONT PCR cDNA高定量 vs ONT Direct RNA直接读取修饰与polyA长度对比](assets/17-01-pacbio-hifi-vs-ont-drs-cdna.svg)

---

## 四、实战工作流模板：PacBio Iso-Seq 上游清洗与 Intrapriming 审计

### 1. `lima` 去引物 $\to$ `isoseq refine` 提纯 `FLNC` $\to$ `minimap2` 剪接比对

```bash
# 1) lima --isoseq 切除 5'/3' 扩增引物，仅保留双端完整的全长读段 (FL)
# 注意：primers.fasta 中 3' 引物方向需与官方 Iso-Seq 建库模板一致；
# 输出按引物对自动命名为 fl.<5p_name>--<3p_name>.bam
lima hifi_reads.bam primers.fasta fl.bam \
  --isoseq --peek-guess --num-threads 16

# 2) isoseq refine 强制校验 poly(A) 尾并剔除双分子人工嵌合体，产出 FLNC
# （旧版 Iso-Seq v3 命令为 isoseq3 refine；v4 起统一为 isoseq refine）
isoseq refine fl.NEB_5p--NEB_3p.bam primers.fasta flnc.bam \
  --require-polya --num-threads 16

# 3) 转 FASTQ 并以高质量剪接模式比对参考基因组
# -ax splice:hq 面向 PacBio HiFi；-uf 利用 FLNC 已知的 5'->3' 链向锁定规范剪接链
samtools fastq -@ 8 flnc.bam > flnc.fastq
minimap2 -ax splice:hq -uf --secondary=no -C5 -O6,24 -B4 -t 16 \
  GRCh38.primary_assembly.genome.fa flnc.fastq \
  | samtools sort -@ 8 -o flnc.sorted.bam
samtools index flnc.sorted.bam
```

> **ONT 对应提示**：若处理 `ONT PCR-cDNA`，需先经 `pychopper` 识别引物并将读段全部翻转至 `5'→3'` 正义链后再加 `-uf`；若是 `ONT Direct RNA (DRS)`，分子天然为 `3'→5'` 穿孔并由碱基识别器转为 `5'→3'` 正义链，推荐使用 `minimap2 -ax splice -uf -k14`。

### 2. 筛除 `Intrapriming` 假位点：检查 3' 下游 20 bp 基因组 `%A`（Python / `pysam`）

```python
#!/usr/bin/env python3
"""扫描长读长比对 3' 终止位点 (TES) 下游 20 bp 基因组序列，标记潜在 Intrapriming 读段。"""
import pysam

BAM_PATH = "flnc.sorted.bam"
FASTA_PATH = "GRCh38.primary_assembly.genome.fa"
WINDOW = 20
PCT_A_CUTOFF = 0.60   # 下游 20 bp 基因组 %A >= 60% 判为高危内引发
RUN_A_CUTOFF = 6      # 或下游窗口内出现 >= 6 nt 连续纯基因组 A 滑串

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")

def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]

fasta = pysam.FastaFile(FASTA_PATH)
chrom_lens = dict(zip(fasta.references, fasta.lengths))

total, flagged = 0, 0
with pysam.AlignmentFile(BAM_PATH, "rb") as bam:
    for read in bam.fetch(until_eof=True):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        chrom = read.reference_name
        clen = chrom_lens.get(chrom, 0)
        if clen == 0:
            continue

        # 严格按链向提取转录本 3' 下游 20 bp 基因组序列：
        # 正链 TES 在 reference_end，取 [end, end + 20)
        # 负链 TES 在 reference_start，取 [start - 20, start) 并取反向互补！
        if not read.is_reverse:
            start = read.reference_end
            end = min(clen, start + WINDOW)
            downstream = fasta.fetch(chrom, start, end).upper()
        else:
            end = read.reference_start
            start = max(0, end - WINDOW)
            downstream = revcomp(fasta.fetch(chrom, start, end)).upper()

        if len(downstream) < WINDOW:
            continue

        total += 1
        pct_a = downstream.count("A") / len(downstream)
        is_intrapriming = (pct_a >= PCT_A_CUTOFF) or ("A" * RUN_A_CUTOFF in downstream)
        if is_intrapriming:
            flagged += 1

print(f"Checked primary alignments: {total}, Intrapriming-flagged: {flagged} ({flagged / max(total, 1):.2%})")
```

> 若偏好命令行流，也可先将每条读段的 3' 端写入带链向的 `BED6`，再用 `bedtools flank -s -l 0 -r 20 -i tes.bed -g chrom.sizes | bedtools getfasta -s -fi GRCh38.fa -bed - -tab` 批量提取下游 20 bp（`-s` 参数自动处理负链反向互补）。

---

## 五、常见排障自查表

| 异常现象 | 根因定位 | 排查与修正动作 |
|---|---|---|
| `lima` 过滤后有效全长读段比例极低（`< 30%`） | `primers.fasta` 序列方向写反、遗漏 `--isoseq` 参数，或实际建库未采用 TSO+Oligo-dT 完整双端引物 | 核对 5'/3' 引物序列方向与试剂盒模板；查看 `*.lima.counts` 与 `*.lima.summary` 确认哪一侧引物大量缺失 |
| `minimap2` 比对后非规范剪接接头暴增、正负链混乱 | 对未做方向翻转的 `ONT PCR-cDNA` 误加了 `-uf`，或对已完成 `refine` 的 `FLNC` 漏加 `-uf` | `FLNC` 与 `ONT DRS` 务必加 `-uf`；`ONT PCR-cDNA` 必须先经 `pychopper` 转正链向再启用 `-uf` |
| 负链基因的 `Intrapriming` 筛查几乎全部漏报 | 提取负链 3' 下游 `[start-20, start)` 后直接统计了参考正链的 `A`，忘记取反向互补（对应正链实为富 `T`） | Python 显式调用 `revcomp()`，或 `bedtools flank / getfasta` 务必同时带 `-s` 链特异性参数 |
| `ONT DRS` 读段严重偏短、长转录本 5' 端覆盖骤降 | 起始总 RNA 降解（RIN 偏低），或建库跳过互补 cDNA 链合成导致强二级结构阻塞纳米孔 | 严格控质 RNA 完整性（建议 `RIN ≥ 8`），并保留官方推荐的逆转录解链步骤（仅辅助解构，穿孔读取仍为原生 RNA 单链） |

---

## 关联关键词卡

* [全长转录组IsoSeq流程lima与refine去嵌合](../关键词库/全长异构体与表观转录/全长转录组IsoSeq流程lima与refine去嵌合.md)
* [寡聚dT内引发假截断Intrapriming陷阱](../关键词库/全长异构体与表观转录/寡聚dT内引发假截断Intrapriming陷阱.md)
* [PacBio_IsoSeq与ONT直接RNA_DRS对比](../关键词库/全长异构体与表观转录/PacBio_IsoSeq与ONT直接RNA_DRS对比.md)
