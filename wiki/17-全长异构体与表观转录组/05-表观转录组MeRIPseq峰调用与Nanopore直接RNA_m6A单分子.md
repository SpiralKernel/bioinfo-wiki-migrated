---
title: "表观转录组：MeRIP-seq 偏倚与 Nanopore m6Anet 单分子"
topic: "17-全长异构体与表观转录组"
updated: "2026-12-19"
---

# `05｜表观转录组`：`MeRIP-seq` 偏倚与 `Nanopore m6Anet` 单分子

> **本篇定位**：`N6-甲基腺苷（m6A）` 是真核生物 mRNA 上含量最丰厚的可逆化学开关，精准控制着 mRNA 稳定性、出核与翻译效率。然而传统 **`MeRIP-seq`（抗体富集测序）** 在整整十年里因为抗体非特异粘连和“粗暴 100 bp 宽峰分不清到底哪颗 `A` 被甲基化”饱受诟病！随着 **`ONT Direct RNA Sequencing (DRS)`** 配合深度学习模型 **`m6Anet`（Hendra 等 2022）** 与 **`Dorado`** 原生修饰解码落地，表观转录组已正式进入 **无需抗体、单核苷酸、单分子定量化学计量比（Stoichiometry）** 的全新纪元。

---

## 一、传统短读抗体法 `MeRIP-seq`（`m6A-seq`）的四大顽疾（图 17-05-1）

![短读抗体免疫沉淀MeRIPseq存在100-200nt模糊宽峰交叉反应及与Input表达量耦合偏倚vs纳米孔直接RNA单碱基解析](assets/17-05-meripseq-antibody-bias-vs-drs.svg)

1. **分辨率粗糙（`100–200 nt` 宽峰黑箱）**：先将 RNA 化学超声打碎至 ~`100–150 nt` 再拿 `anti-m6A` 抗体抓取富集（IP），配套测一份未抓的 `Input` 做本底比较。结果算出来的差异峰（`exomePeak2 / MACS2 / TRES`）宽度动辄 `100–200 bp`，一段峰里往往塞着 3 个相邻的潜在基序——**根本说不清具体哪一颗单碱基腺苷发生甲基化！**
2. **抗体交叉反应（`m6Am` 混淆与结构粘连）**：早期多克隆抗体常常把紧挨 `5'` 帽子边的另一种修饰 **`m6Am`** 乃至毫无修饰的高二级结构 GC 富集区一并捞上来制造假峰。
3. **绝对表达混淆与“丢失化学计量百分比（Stoichiometry）”**：`MeRIP-seq` 顶多估算组间 `IP / Input` 的相对富集倍数上升，却完全无法回答最关键的绝对定量问题——**“细胞里 100 条相同 `MYC` mRNA 分子里，究竟是 `10%` 带有 `m6A` 还是 `90%` 都已经被甲基化了？”**（即使借助酶法单碱基技术如 `GLORI` 或 `eTAM-seq` 也可测定量，仍脱离不了化学/酶促转换断片局限于短读）。

---

## 二、`ONT DRS + m6Anet`（Hendra 等, *Nat Methods* 2022）：多实例学习突破单分子定量

既然 **`ONT Direct RNA Sequencing`** 让原生态未经过反转录也未经扩增的天然带修饰 mRNA 分子亲自挤过纳米孔蛋白，当一颗带着额外甲基团的 **`m6A`** 碱基穿孔时，它排开水分子体积造成的瞬时 **离子电流阻滞（Ionic Current Dwell & Intensity Shift）与滞留时间** 就天然不同于普通未修饰腺苷 `A`！（图 17-05-2）：

![m6Anet多实例学习MIL架构原理：将基因组单个DRACH坐标作为Bag与单条穿透读段作为Instance反推化学计量比](assets/17-05-m6anet-mil-drach-stoichiometry.svg)

1. **为什么以前模型训练卡壳？“单条读段没有真值标签（Read-level Ground Truth）”**：
   * 实验室只能用免疫/酶切法知道“人类基因某坐标 `chr1:123456` 整体看是个 m6A 修饰位点（Site-level Label）”，但谁也不知道穿孔跑过去的这 `100` 条读段里究竟第 3 条有修饰、还是第 17 条没有修饰！
2. **`m6Anet`（Hendra 等, *Nature Methods* 2022）的绝妙破局——多实例学习（`MIL`, Multiple Instance Learning）**：
   * **数学建模设计**：`m6Anet` 默认在**转录本坐标（`transcript_id`, `transcript_position`）**输出预测（下游需结合 `GTF` 注释映射回基因组坐标），将转录本上的候选 **`DRACH` 保守基序坐标**（`D = A/G/U`, `R = A/G`, `A = 靶位点`, `C`, `H = A/C/U`）视为一个 **“包（Bag）”**；穿过该位点的每一条独立 `Nanopore` 单分子测序读段，视作包内的一个 **“实例（Instance）”**。
   * 如果整组细胞在该位置发生甲基化，MIL 神经网络仅需利用高置信的“Site 级正负标签”进行端到端优化，就能学会把电流分布异常的那些读段识别出来，赋予每一条单分子读段一个独立的修饰后验概率 $p_r \in [0, 1]$！
3. **输出位点级模型估计化学计量比（`mod_ratio` / `Stoichiometry`）**：
   * 当位点汇总了至少 `20+` 条独立穿透读段时，统计读段修饰概率经阈值分类为修饰态的读段占总穿透读段之比，即得到 **`mod_ratio` 模型估计化学计量比例**（无抗体富集偏倚，如某靶位点在组间由 `22%` 升至 `78%`），在定量比较中极有价值——但仍受模型判别阈值与位点覆盖度影响，**不宜直接等同于无偏差的物理绝对真值**。与此同时，长读长天然直接关联同一条分子上的下游剪接形式与 `poly(A)` 尾长度——解锁 **“带修饰的分子是否优先选近端 `APA` 或更快降解（`Isoform-specific m6A`）”** 的终极联动分析！

---

## 三、`Dorado RNA004` 原生 `MM/ML` 模型、`pseU` 与假阳性排雷防线

伴随官方新一代直 RNA 测序化学盒 **`RNA004` 与全新碱基识别器 `Dorado`（`--modified-bases m6A pseU`）** 的到来，纳米孔甚至不再局限在 `DRACH` 子集或依赖繁琐外挂电流事件对齐（`Nanopolish eventalign`）（图 17-05-3）：

![Dorado RNA004直接输出m6A与假尿嘧啶pseU标准BAM MM/ML标签及SNV附近电流扰动假阳排雷](assets/17-05-dorado-rna004-m6a-pseudouridine.svg)

1. **标准 `BAM MM/ML` 统一格式与多种原生修饰同步破译**：
   * `Dorado` 直接在底层信号级以 Transformer 模型同步写出基础序列与 **`MM/ML`（修饰概率字节标签）** 到标准 `.bam` 中，一站式兼容 **`m6A`（含全上下文非 DRACH `m6A_DRACH` / `all-context`）与假尿嘧啶（`pseU / Ψ`）**，通过 `modkit pileup` 直接生成跨基因组修饰化学计量比 `bedMethyl` 表！
2. **两大常见纳米孔伪修饰防坑陷阱（`SNV / 电流串扰`）**：
   * **单核苷酸变异/编辑误判（`SNP / A-to-I Editing` 假阳）**：由于纳米孔电流一次受连续 `5–9 nt` 窗口内所有碱基联合影响，如果某位点邻近 `-2` 或 `+1` 位置恰好存在一个杂合真实 **`SNP`** 或 `ADAR` 引起的 **`A-to-I` RNA 编辑（肌苷读成 G）**，那股陌生的杂波电流极易把修饰模型吓得误报成一个高分 `m6A` 假阳性！
   * **防坑底线**：报出差异修饰前，**必须先按同批次对照 `DNA` 全基因组测序或未修饰 `IVT` 体外转录阴性对照（全长零修饰纯 `A/C/G/U` 跑一次 DRS 测序当基线对照，或双样本差值模型如 `xPore / ELIGOS`）扣除遗传变异与序列固有电流背景漂移！**

---

## 四、实战工作流模板：`Dorado RNA004` + `modkit` 与 `m6Anet` 坐标映射

### 1. `Dorado` 原生修饰解码（`m6A_DRACH` + `pseU`）与 `modkit pileup` 输出 `bedMethyl`

```bash
# 1) Dorado RNA004 同步碱基识别、m6A_DRACH / pseU 修饰检测、poly(A) 估长与剪接比对
# 直接在 dorado 内指定 --reference 比对可完整保留 MM/ML 修饰标签与 pt (polyA) 标签
# （Dorado >= 0.7 亦可使用模型简写：dorado basecaller sup,m6A_DRACH,pseU ...）
dorado basecaller rna004_130bps_sup@v5.0.0 pod5_dir/ \
  --modified-bases m6A_DRACH pseU \
  --estimate-poly-a \
  --reference GRCh38.primary_assembly.genome.fa \
  --mm2-opts "-x splice -uf -k14" \
  | samtools sort -@ 8 -o drs_mod.sorted.bam
samtools index drs_mod.sorted.bam

# 2) modkit pileup 生成全修饰（m6A 代码 'a' + pseU 代码 '17802'）单碱基 bedMethyl 表
modkit pileup drs_mod.sorted.bam drs_all_mods.bedmethyl \
  --ref GRCh38.primary_assembly.genome.fa \
  --threads 16

# 3) 若专门导出高置信 DRACH 位点 m6A 化学计量比表（DRACH 中 A 位于 0-based 偏移 2）
# 注意：--motif DRACH 2 会屏蔽非 DRACH 的 pseU 位点，因此与全修饰 pileup 分开输出
modkit pileup drs_mod.sorted.bam drs_m6a_drach.bedmethyl \
  --ref GRCh38.primary_assembly.genome.fa \
  --motif DRACH 2 \
  --ignore 17802 \
  --mod-thresholds a:0.8 \
  --threads 16

# 筛选有效覆盖度 >= 20 且化学计量比 >= 10% 的候选 m6A 位点（col10=Nvalid_cov, col11=%modified）
awk -F'\t' '$10 >= 20 && $11 >= 10' drs_m6a_drach.bedmethyl > high_conf_m6a.bedmethyl
```

### 2. `m6Anet` 推理与“转录本坐标 $\to$ 基因组坐标”精确映射要点

```bash
# m6Anet 标准两步流（需先由 f5c / nanopolish eventalign 产出转录本级电流对齐 eventalign.txt）
m6anet dataprep \
  --eventalign eventalign.txt \
  --out_dir m6anet_dataprep \
  --n_processes 16

# RNA004 数据务必显式指定 RNA004 预训练模型（默认 HCT116_RNA002 仅适用旧版 RNA002）
m6anet inference \
  --input_dir m6anet_dataprep \
  --out_dir m6anet_out \
  --pretrained_model HCT116_RNA004 \
  --n_processes 16 \
  --num_iterations 1000
```

```python
#!/usr/bin/env python3
"""将 m6Anet 输出的 0-based 转录本坐标 (transcript_id, transcript_position) 按 GTF 映射回基因组坐标。"""
import re
from collections import defaultdict
import pandas as pd

def load_tx_exons(gtf_path: str):
    """按转录本收集外显子 (chrom, start_1based, end_1based, strand)，并按转录方向排序。"""
    exons = defaultdict(list)
    tx_re = re.compile(r'transcript_id "([^"]+)"')
    with open(gtf_path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if parts[2] != "exon":
                continue
            m = tx_re.search(parts[8])
            if m:
                exons[m.group(1)].append((parts[0], int(parts[3]), int(parts[4]), parts[6]))
    # 关键要点：正链外显子按基因组坐标升序；负链必须按基因组坐标降序累加！
    for tx_id, ex_list in exons.items():
        strand = ex_list[0][3]
        ex_list.sort(key=lambda x: x[1], reverse=(strand == "-"))
    return exons

def tx_to_genome(tx_id: str, tx_pos_0based: int, exons_dict: dict):
    """将 0-based 转录本偏移量转为 1-based 基因组单碱基坐标 (chrom, gpos_1based, strand)。"""
    offset = tx_pos_0based
    for chrom, start, end, strand in exons_dict.get(tx_id, []):
        ex_len = end - start + 1
        if offset < ex_len:
            gpos = (start + offset) if strand == "+" else (end - offset)
            return chrom, gpos, strand
        offset -= ex_len
    return None, None, None

exons_dict = load_tx_exons("gencode.v44.annotation.gtf")
m6a_df = pd.read_csv("m6anet_out/data.site_proba.csv")
mapped = [
    tx_to_genome(r.transcript_id, int(r.transcript_position), exons_dict)
    for r in m6a_df.itertuples(index=False)
]
m6a_df[["chrom", "genomic_pos_1based", "strand"]] = pd.DataFrame(mapped, index=m6a_df.index)
m6a_df.dropna(subset=["genomic_pos_1based"]).to_csv("m6anet_genomic_sites.tsv", sep="\t", index=False)
```

---

## 五、常见排障自查表

| 异常现象 | 根因定位 | 排查与修正动作 |
|---|---|---|
| `modkit pileup` 输出空文件或提示缺少 `MM/ML` 标签 | 用 `samtools fastq` 导出重比对时丢失了 BAM 辅助标签 | 优先在 `dorado basecaller` 内直接用 `--reference` 比对；若需二次比对须用 `samtools fastq -T "*"` 并配合 `minimap2 -y` 透传标签 |
| 某些位点 `mod_ratio` 极高但邻近 1–2 nt 存在杂合 `SNP` 或 `A-to-I` 编辑 | 纳米孔 5–9 nt 窗口电流串扰误导修饰模型产生假阳性 | 与同样本 DNA/RNA 变异列表及未修饰 `IVT` 阴性对照求差，剔除变异邻域 `±5 nt` 内的可疑假峰 |
| `m6Anet` 坐标映射回基因组后偏移 `1 bp` 或负链位点落入内含子 | 混淆 `m6Anet`（0-based）与 `GTF`（1-based）坐标，或负链未将外显子按基因组坐标**降序**累加 | 严格对负链按外显子坐标降序遍历并执行 `end - offset`，抽检映射位点参考碱基是否确为正链 `A` / 负链 `T` |
| `RNA004` 数据跑 `m6Anet` 检出位点数极少 | 未显式切换预训练权重，误用了面向旧孔道的默认 `RNA002` 模型 | 传入 `--pretrained_model HCT116_RNA004`，或直接采用官方原生 `Dorado RNA004` 修饰模型 |

---

## 关联关键词卡

* [表观转录组MeRIPseq抗体富集与输入偏倚](../关键词库/全长异构体与表观转录/表观转录组MeRIPseq抗体富集与输入偏倚.md)
* [纳米孔直接RNA_m6Anet多实例化学计量比](../关键词库/全长异构体与表观转录/纳米孔直接RNA_m6Anet多实例化学计量比.md)
* [Dorado原生RNA修饰基序DRACH与假尿嘧啶](../关键词库/全长异构体与表观转录/Dorado原生RNA修饰基序DRACH与假尿嘧啶.md)