---
title: "ATAC-seq 染色质开放、Tn5 偏移与 ENCODE 质控"
topic: "14-表观基因组与三维染色质架构"
updated: "2026-12-19"
---

# `01｜ATAC-seq` 染色质开放、`Tn5` 偏移与 `ENCODE` 质控

> **本篇定位**：`ATAC-seq` 凭借只需几万个细胞和几小时单步转座的极高性价比，已成为测绘全基因组开放染色质（增强子、启动子、绝缘子）的第一入口。但初学者跑 `ATAC-seq` 最常踩的三颗雷：**未校正 `Tn5` 切割导致的 `9 bp` 错位偏移**、**丢掉 `50%–80%` 线粒体 `chrM` 前就乱报覆盖度与强峰**，以及**拿核小体碎片分布畸形（死细胞过消化）的烂文库强行发论文**。

---

## 一、`Tn5` 二聚体 `9 bp` 错位切割与 `+4 bp / -5 bp` 偏移校准

超活工程改造的 `Tn5` 转座酶以**对称二聚体**形态切入双链裸露 DNA 并同步贴上测序接头——但两个单体的切口不是平末端对准，而是**上下双链横向错开整整 `9 bp`！** 经末端补齐后形成一段 `9 bp` 的靶位点串联重复（TSD）（图 14-01-1）：

![Tn5转座酶9bp错位双链切割与正链加4bp负链减5bp中心聚焦校准](assets/14-01-atac-tn5-9bp-shift.svg)

1. **为什么做转录因子足迹（Footprinting）或精准调用开放边沿时必须偏移？**
   * 未偏移前：比对到正链（`+`）的 `5'` 末端实际停在 `Tn5` 结合中心左侧第 4 位之外，而负链（`-`）的 `5'` 末端停在右侧第 5 位之外，人为将同一个单个插入事件撕裂成相差 `9 bp` 的双峰幻影！
   * **生信校准金律**：将比对至**正链（`+`）的读段起始坐标统一 `+4 bp`**，将比对至**负链（`-`）的读段起始坐标统一 `-5 bp`**——两者立刻严丝合缝汇聚到 `Tn5` 物理作用的正中心单碱基位置！
2. **`MACS2` 建峰核心参数怎么配才对？**
   * 注意如果是跑常规“宽开放峰区”调用，**不要用面向 ChIP-seq 单末端延长 `200 bp` 向右延的默认模式**！
   * 对准双端或单端切割端点使用：`macs2 callpeak -f BED --nomodel --shift -100 --extsize 200 --keep-dup all`（即以实际切割位点为中心左右各扩 `100 bp` 成 `200 bp` 窗口捕捉核小体游离切口密集区；若要调用超精细 `Tn5` 插入点做 `TOBIAS` 等足迹模型，需另保留完整 `+4 / -5` 校正偏置）。

---

## 二、插入片段大小周期分布：一眼看穿样本“活与死”

双端测序（如 `PE50 / PE150`）能真实量出每对读段的物理插入片段长度（`TLEN`）。一根健康的 `ATAC-seq` 插入片段分布曲线必然呈现极其标志性的**核小体周期锯齿梯级**（图 14-01-2）：

![健康ATACseq的NFR与单双核小体周期峰对比过消化或死细胞降解谱](assets/14-01-atac-nucleosome-periodicity.svg)

1. **第一强峰（`< 100 bp`，尤以 `40–80 bp` 为最）——核小体游离区（`NFR`, Nucleosome-Free Region）**：代表毫无核小体阻挡的极高活跃启动子、强增强子与转录因子结合裸隙；**该峰越锐利高耸，说明开放信号捕获越纯正！**
2. **第二波峰（`~180–200 bp`）——单核小体跨切片段（Mononucleosome）**：`Tn5` 恰好分别切在同一个 `147 bp` 核小体左右两侧连接 DNA 上形成的特征长度；
3. **第三波峰（`~380–400 bp`）与第四波峰（`~580–600 bp`）**：跨过两个或三个相邻紧排核小体的周期梯度条带。
4. **两条报废文库的典型畸形谱**：
   * 若完全没有 `~180–200 bp` 与 `~380 bp` 周期起伏，全盘坍缩成一条光滑递减杂乱斜坡——说明**细胞大量死亡或甲醛交联/Tn5 严重过消化**，DNA 已被内源核酸酶切得支离破碎；
   * 若 `< 100 bp` `NFR` 峰极度矮小而只有单调厚重的 `200 bp` 单峰——则提示 `Tn5` 投料不足或细胞核透化不彻底。

---

## 三、`ENCODE ATAC-seq` 质控金标：先剔 `chrM`，再看 `TSS Enrichment` 与 `FRiP`

在投入资金做大样本建库前，小规模试测务必严格按照 **ENCODE ATAC-seq 标准**跑通以下四大硬关口（图 14-01-3）：

![ENCODE ATACseq质控标尺TSS Enrichment大于7/10与FRiP及去chrM流程](assets/14-01-encode-atac-qc-frip-tss.svg)

| 质控环节与指标 | 合格 / 优秀标准（人类/小鼠等基准） | 常见事故与处理逻辑 |
|---|---|---|
| **1. 线粒体 `chrM` 比例清洗** | 现代改进流程（`Omni-ATAC` 配多种去污剂）可压到 **`< 5%–15%`**；传统早期流程可能飙至 **`50%–80%`**！ | 线粒体 DNA 毫无核小体包裹，成了 `Tn5` 最馋的“裸露肥肉”！**比对后第一步必须用 `samtools idxstats / view` 彻底剔除 `chrM` 再统计有效核基因组唯一读段数与建峰！** |
| **2. 黑名单区域（Blacklist）过滤 & 重复移除** | ENCODE Blacklist + `MAPQ ≥ 30` + 移除 PCR 重复（`Picard MarkDuplicates`） | 高拷贝端粒着丝粒人工高堆叠区会制造虚假峰并严重拉偏下游归一化尺度。 |
| **3. `TSS Enrichment Score`** | **`< 5` 不可用（报废）**；**`> 7` 合格**；**`> 10` 优秀** | 计算基因组全部注释转录起始位点（`TSS`）正中心相对左右各 `±1–2 kb` 外侧背景噪音的平均覆盖信噪比峰值。最稳健——几乎不受 Peak 调用算法敏感度左右！ |
| **4. `FRiP`（峰内读段占比）** | 通常要求 **`> 0.2`（20%）**，高质量文库可达 `0.4+` | 衡量“打出的真正高信噪开放峰内收拢了总有效核读段的多少比例”。注意 `FRiP` 强烈受测序深浅及所用峰列表严格度左右，须配对同参 `TSS Enrichment` 互验。 |

---

## 四、`ATAC-seq` 全流程与 `ENCODE` 质控实战工作流模板

```bash
# 1. Bowtie2 双端比对（-X 2000 允许跨越多核小体长插入片段）
bowtie2 --very-sensitive -X 2000 -p 16 -x hg38_bt2_idx \
  -1 sample_R1.fq.gz -2 sample_R2.fq.gz \
  | samtools sort -@ 8 -o sample.raw.bam
samtools index sample.raw.bam

# 2. 先剔除线粒体 chrM + 仅留高质量正常配对（-f 2 -F 1804 -q 30），再移除 PCR 重复与 Blacklist
samtools view -@ 8 -h -f 2 -F 1804 -q 30 sample.raw.bam \
  | awk '$1 ~ /^@/ || ($3 != "chrM" && $3 != "MT")' \
  | samtools sort -n -@ 8 - \
  | samtools fixmate -m - - \
  | samtools sort -@ 8 - \
  | samtools markdup -r -@ 8 - - \
  | bedtools intersect -v -abam stdin -b hg38-blacklist.v2.bed \
  > sample.clean.bam
samtools index sample.clean.bam

# 3. Tn5 +4/-5 bp 偏移校正（重要区分！）
# - Bulk ATAC 原始 BAM 需执行偏移（用于足迹或精细切割点建峰）；
# - 若输入为 10x Cell Ranger ATAC/ARC 产出的 fragments.tsv.gz，官方已预校正 +4/-5，严禁再次偏移！
alignmentSieve -p 16 --ATACshift -b sample.clean.bam -o sample.shifted.bam
samtools sort -@ 8 -o sample.shifted.sorted.bam sample.shifted.bam
samtools index sample.shifted.sorted.bam
bedtools bamtobed -i sample.shifted.sorted.bam > sample.shifted.bed

# 4. MACS3 开放峰调用（以单切割端点为中心左右各扩 100 bp；因上游已去重故设 --keep-dup all）
macs3 callpeak -t sample.shifted.bed -f BED -g hs -n sample \
  --nomodel --shift -100 --extsize 200 --keep-dup all -q 0.01 \
  --outdir macs3_out

# 5. FRiP 与 ENCODE TSS Enrichment 质控
TOTAL_READS=$(wc -l < sample.shifted.bed)
PEAK_READS=$(bedtools intersect -a sample.shifted.bed -b macs3_out/sample_peaks.narrowPeak -u | wc -l)
awk -v p="$PEAK_READS" -v t="$TOTAL_READS" 'BEGIN{printf "FRiP = %.4f (目标 > 0.20)\n", p/t}'

bamCoverage -b sample.shifted.sorted.bam -o sample.cpm.bw --normalizeUsing CPM -p 16
computeMatrix reference-point --referencePoint TSS -b 2000 -a 2000 -bs 10 \
  -S sample.cpm.bw -R hg38_tss.bed -o tss.mat.gz --outFileNameMatrix tss.matrix.tab -p 16
```

```python
import numpy as np

# 6. 按 ENCODE 口径计算 TSS Enrichment Score（中心峰值 / 左右最外侧 ±1900–2000 bp 侧翼背景均值）
mat = np.loadtxt("tss.matrix.tab", skiprows=3)
profile = np.nanmean(mat, axis=0)  # 每 10 bp 一格，共 400 格（-2000 到 +2000 bp）
flank_bg = np.mean(np.concatenate([profile[:10], profile[-10:]]))
tsse = float(np.max(profile) / flank_bg) if flank_bg > 0 else float("nan")
print(f"ENCODE TSS Enrichment Score = {tsse:.2f}（<5 报废 / >7 合格 / >10 优秀）")
```

---

## 五、`ATAC-seq` 建库质控与建峰常见排障自查表

| 异常表现 | 底层原因剖析 | 排查与纠正举措 |
|---|---|---|
| **线粒体 `chrM` 比对占比高达 `50%–80%`** | 传统裂解缓冲液未能剥离细胞质线粒体，裸露线粒体 DNA 被 `Tn5` 疯狂切割耗尽测序通量 | 湿实验改用 `Omni-ATAC` 配方（NP-40 + Tween-20 + Digitonin）；生信端务必在建峰与计算 `FRiP` 前彻底滤除 `chrM` |
| **插入片段长度分布无 `180–200 bp` 核小体周期锯齿** | 细胞死亡率高、内源核酸酶降解或 `Tn5` 过消化导致裸露 DNA 被随机切碎 | 复核细胞活率（目标 `> 85%`）与 `Tn5` 酶/细胞配比；若同时 `TSS Enrichment < 5`，该文库应判定报废重做 |
| **`FRiP` 勉强达标但 `TSS Enrichment < 5`** | 调用阈值过松或未去重/未滤黑名单导致大量伪宽峰吃进背景读段，虚高 `FRiP` | 以 `TSS Enrichment` 为一票否决核心指标，排查 Blacklist 过滤与 `MAPQ ≥ 30` 清洗步骤是否被跳过 |
| **转录因子足迹图呈 `9 bp` 双峰分裂或 motif 中心偏移** | Bulk BAM 遗漏 `+4 / -5 bp` 偏移校正，或对已预校正的 `10x fragments.tsv.gz` 误做了二次偏移 | 明确数据来源：Bulk BAM 仅偏移一次（`alignmentSieve --ATACshift`）；`10x fragments` 严禁重复偏移 |

---

## 关联关键词卡

* [ATACseq_Tn5九碱基错位与正四负五偏移](../关键词库/表观与三维染色质/ATACseq_Tn5九碱基错位与正四负五偏移.md)
* [核小体周期分布与ATAC线粒体污染剔除](../关键词库/表观与三维染色质/核小体周期分布与ATAC线粒体污染剔除.md)
* [ENCODE表观质控TSSEnrichment与FRiP标准](../关键词库/表观与三维染色质/ENCODE表观质控TSSEnrichment与FRiP标准.md)
