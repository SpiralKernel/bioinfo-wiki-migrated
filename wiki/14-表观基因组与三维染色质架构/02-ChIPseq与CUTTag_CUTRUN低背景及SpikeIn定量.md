---
title: "ChIP-seq与CUTTag_CUTRUN低背景及SpikeIn定量"
topic: "14-表观基因组与三维染色质架构"
updated: "2026-12-19"
---

# `02｜ChIP-seq` 与 `CUT&Tag / CUT&RUN` 低背景及 `Spike-in` 定量

> **本篇定位**：当需要锁定**具体哪个转录因子（如 `CTCF`、`SOX2`）或哪种组蛋白修饰（`H3K27ac / H3K4me3 / H3K27me3`）**结合在基因组哪段位置时，技术路线已从笨重高噪底的经典 **`ChIP-seq`** 大规模迭代至原位靶向切割的 **`CUT&RUN`** 与 **`CUT&Tag`**。但换了超高信噪比的新武器却仍沿用老软件和老标准化（比如拿 `MACS2` 常规默认参数或常规 `CPM` 归一处理全局丢蛋白组样品），会把新数据的精华彻底算丢！

---

## 一、三代蛋白–DNA 互作捕捉引擎全面对比

传统 `ChIP-seq` 先甲醛交联固定、再拿超声波猛力打碎全基因组再靠磁珠免疫共沉淀拉取目标片段——即使目标修饰只占染色质 `1%`，超声粉碎让其余 `99%` 非特异背景 DNA 全敞开混进汤里，不得不用 **`10^6–10^7` 个细胞 + 极深测序（`20–50M reads`） + 匹配 `Input / IgG` 对照**才勉强洗出信号。Henikoff 实验室颠覆性提出了在细胞核内原位“哪里有靶蛋白就在哪里定向切下碎片”的策略（图 14-02-1）：

![ChIP-seq、CUT&RUN (pA-MNase) 与 CUT&Tag (Kaya-Okur 2019 pA-Tn5) 机理与背景对比](assets/14-02-chip-cutrun-cuttag-comparison.svg)

| 维度指标 | 传统 `ChIP-seq` | `CUT&RUN`（pA-MNase） | `CUT&Tag`（Kaya-Okur 等, *Nat Commun*, `2019`） |
|---|---|---|---|
| **靶向切割酶** | 无（全核物理超声碎裂后抗体富集） | 抗体引导 **蛋白 A–微球菌核酸酶（`pA-MNase`）** 钙离子触发切割 | 抗体引导 **蛋白 A/G–转座酶（`pA-Tn5`）** 镁离子触发一步切割并原地嵌接头！ |
| **细胞起始量** | 百万至千万级细胞（`10⁶–10⁷`） | 数千至数十万细胞 | **极低至单细胞～数万细胞**，免交联免后期连接建库，单管一天完工 |
| **背景噪音特征** | 极高全域均匀噪音底，强依赖 `Input` 减噪 | **极低背景** | **近乎零空白噪音底**，仅需 `3–8M reads` 即可得清晰锐利信号 |
| **固有局限提醒** | 交联引起假象与超声 GC 断裂偏倚 | 切下片段仍需端修复与体外连接头 | `pA-Tn5` 面对极度裸露高度开放染色质存在轻微自带亲和背景倾向（控好盐浓度清洗与配 `IgG` 对照排查） |

---

## 二、稀疏低背景下的峰调用选择：`SEACR` 取代常规假设与 `IgG` 排查

拿传统为 `ChIP-seq` 高背景设计的 `MACS2`（假设局部周边存在充足的均匀非特异 `λ_bg` 泊松底数，利用周边窗口估算背景概率）去跑近乎全零空白底的 `CUT&Tag` 数据时：
- 无处可寻的局部窗口背景一旦出现 1–2 条游离非特异比对读段，就可能令局部泊松显著性剧烈波动，导致宽峰（如 `H3K27me3` 抑制大域）被砍碎或低覆区大量漏检！

**行业主流应对方案**（图 14-02-2）：

![稀疏低背景呼吁SEACR经验累积召唤结合IgG与Blacklist排查假峰](assets/14-02-seacr-sparse-peaks-and-input.svg)

1. **`SEACR`（Sparse Enrichment Analysis for CUT&RUN/CUT&Tag）**：专为几乎没有背景杂波的稀疏矩阵研发——将连续非零片段堆叠块直接视为独立富集区域块计算整体累积面积分布，并与同步测序的 `IgG` 阴性抗体对照比较经验阈值（`relaxed` / `stringent` 模式），尤其擅长完整捕获 `H3K27me3 / H3K9me3` 大段广域修饰块！
2. **排查与过滤 `IgG` 与高信号黑名单伪峰**：在 `CUT&Tag` 中即便未靶向抗体，`pA-Tn5` 在极高盐洗涤不当时会顺带黏附某些极致开放的超级增强子或着丝粒重复；务必运行等量同源非特异 **`IgG` 对照**并叠加 ENCODE Blacklist 掩膜过滤。

---

## 三、全局组蛋白抑制实验最大坑：`CPM` 标准化失真与 `*E. coli*` DNA 内标救星

设想你正在做一个经典药物测试：**用 `EZH2` 甲基转移酶抑制剂处理肿瘤或胚胎细胞，预期全基因组绝大多数 `H3K27me3` 修饰会被大面积洗脱掉（总体下降 `70%–80%`）**。当你拿普通无参库深校正（`CPM / RPKM` 或常规 `DESeq2` 全局尺度）画图做差异峰时，灾难发生了：

![全球抑制下普通CPM假平等化vs利用重组酶残留1-5% E. coli DNA Spike-in恢复真下调](assets/14-02-cuttag-ecoli-spikein-norm.svg)

* **假象发生原理**：因为抑制剂洗掉了全细胞 80% 的修饰位点，测序机器仍旧从处理组文库抽满 `5M reads`！结果剩下的那寥寥 `20%` 顽固未洗脱位点每座峰值分到的相对比例 **`CPM` 反倒暴涨了 `4–5` 倍**——让你得出“加了抑制剂反而局部激活大片 `H3K27me3`”的彻底颠倒结论！
* **天然自带内标的巧妙化解（`E. coli` Carry-over Spike-in，Meers 等, *eLife* 2019）**：
  * `CUT&Tag` 与 `CUT&RUN` 所用的重组蛋白 **`pA-Tn5` 与 `pA-MNase` 皆是在大肠杆菌（*Escherichia coli*）工程菌内表达纯化的**，酶液常挟带微量残留的 **`1%–5%` *E. coli* 宿主基因组 DNA**！
  * **严格前提边界**：该策略高度依赖**同一批次 `pA-Tn5 / pA-MNase` 酶液，且各待比对样本投入严格等量的酶与磁珠**（并保持一致的反应与洗涤流程），唯有如此才能将残留细菌 DNA 视作近似恒量的外源参照标尺：
    * **对照正常细胞**：目标宿主 `H3K27me3` 片段极多，`E. coli` 读段仅占总测序量的 **`1%`**；
    * **加药全局清除组**：由于目标染色质无信号可切，固定量的残留 `E. coli` DNA 相对占领的测序读段比例飙升到 **`4%–5%`**！
  * **标准内标校正因子计算与跨批警示**：满足同批等量前提时，可直接按各样本比对至 *E. coli* 基因组的唯一读段数反比设置归一化尺度因子（`Scale Factor = 10,000 / E. coli_reads_i`，或在比对 `hg38 + E. coli` 联合参考后再换算 `bedGraph`），无需额外购买混入外源染色质即可还原真实全局大幅下调真相；**若开展跨批次实验（不同批次酶液残留细菌 DNA 比例波动显著）或使用超净商用酶，严禁依赖 carry-over，必须手动混入定量的外源固定比例 DNA 标品或果蝇 `S2` 细胞内标**。

---

## 四、`CUT&Tag` *E. coli* 内标定量与 `SEACR` 建峰实战工作流模板

```bash
# 1. 目标基因组比对（Henikoff CUT&Tag 标准 Bowtie2 参数，也可改用 hg38+E.coli 联合索引一次比对）
bowtie2 --end-to-end --very-sensitive --no-mixed --no-discordant --phred33 \
  -I 10 -X 700 -p 16 -x hg38_bt2_idx \
  -1 H3K27me3_R1.fq.gz -2 H3K27me3_R2.fq.gz \
  | samtools view -@ 8 -bS -f 2 -F 1804 -q 30 - \
  > H3K27me3.hg38.bam

# 2. 同批等量 pA-Tn5 酶液前提下，独立比对 E. coli K-12 计算 carry-over 内标缩放因子
# （注：跨批次或超净商用酶请改为比对外源定量 DNA / 果蝇 S2 内标参考基因组！）
ECOLI_PAIRS=$(bowtie2 --end-to-end --very-sensitive --no-overlap --no-dovetail \
  --no-mixed --no-discordant --phred33 -I 10 -X 700 -p 16 -x ecoli_K12_bt2_idx \
  -1 H3K27me3_R1.fq.gz -2 H3K27me3_R2.fq.gz 2> ecoli_align.log \
  | samtools view -c -f 66 -F 1804 -)

SCALE=$(awk -v n="$ECOLI_PAIRS" 'BEGIN{printf "%.6f", 10000 / n}')
echo "E. coli mapped pairs = ${ECOLI_PAIRS}, Spike-in scale_factor = ${SCALE}"

# 3. 双端 BAM 转为精确片段区间（BED）并按内标因子生成归一化 bedGraph
samtools sort -n -@ 8 H3K27me3.hg38.bam \
  | bedtools bamtobed -bedpe -i stdin \
  | awk '$1 == $4 && ($6 - $2) < 1000 {print $1"\t"$2"\t"$6}' \
  | sort -k1,1 -k2,2n > H3K27me3.fragments.bed

bedtools genomecov -bg -scale "${SCALE}" \
  -i H3K27me3.fragments.bed -g hg38.chrom.sizes \
  > H3K27me3.spikein.bedgraph

# 4. SEACR 稀疏峰调用（配同批内标归一后的 IgG 对照）+ ENCODE Blacklist 清洗
# 关键：输入已完成 Spike-in 缩放，第 3 参数必须填 non，切忌填 norm 把全局真实差异再次抹平！
bash SEACR_1.3.sh H3K27me3.spikein.bedgraph IgG.spikein.bedgraph \
  non stringent seacr_out/H3K27me3

bedtools intersect -v \
  -a seacr_out/H3K27me3.stringent.bed \
  -b hg38-blacklist.v2.bed \
  > seacr_out/H3K27me3.clean.peaks.bed
```

---

## 五、`ChIP-seq / CUT&Tag` 定量与建峰常见排障自查表

| 异常表现 | 底层原因剖析 | 排查与纠正举措 |
|---|---|---|
| **用抑制剂全局清除组蛋白修饰后，差异分析反而报出大片“显著上调”** | 使用 `CPM/RPKM` 相对归一，或跑 `SEACR` 时第 3 参数误设 `norm` 将 Spike-in 全局尺度重新拉齐 | 改用严格内标 `scale_factor` 缩放 `bedGraph`，且 `SEACR` 必须配 `non` 模式保留全局绝对下调幅度 |
| **不同批次实验用 *E. coli* carry-over 校正后重复间信号剧烈漂移** | 不同批次纯化的 `pA-Tn5/pA-MNase` 残留细菌 DNA 浓度波动极大，破坏“恒量标尺”假设 | *E. coli* carry-over 仅限**同批次等量酶液**对比；跨批次实验务必改为定量添加外源游离 DNA 标品或果蝇 `S2` 细胞内标 |
| **`CUT&Tag` 靶向异染色质修饰却在活跃启动子/超级增强子打出假峰** | `pA-Tn5` 对极度裸露开放染色质有固有亲和偏好，且反应/洗涤盐浓度偏低未充分洗去非特异结合 | 洗涤阶段提高至高盐条件（如 `300 mM NaCl` 体系），并强制挂载同批次 `IgG` 阴性对照与 Blacklist 掩膜过滤 |
| **用常规 `MACS2` 跑 `H3K27me3` CUT&Tag 宽修饰域被切得支离破碎** | `CUT&Tag` 空白背景近乎全零，破坏 `MACS2` 局部泊松背景 $\lambda_{\text{bg}}$ 估计假设 | 稀疏低背景数据优先改用 `SEACR`（宽域修饰可用 `relaxed` 或 `stringent` 配 `IgG`）或 `GoPeaks` 等专精召唤器 |

---

## 关联关键词卡

* [CUTTag与CUTRUN低背景及pA_Tn5机理](../关键词库/表观与三维染色质/CUTTag与CUTRUN低背景及pA_Tn5机理.md)
* [表观全局丢失与大肠杆菌SpikeIn内标校准](../关键词库/表观与三维染色质/表观全局丢失与大肠杆菌SpikeIn内标校准.md)
* [稀疏峰调用SEACR与ChIP_Input假峰剔除](../关键词库/表观与三维染色质/稀疏峰调用SEACR与ChIP_Input假峰剔除.md)
