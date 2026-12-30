---
title: "甲基化比例与差异甲基化区域"
topic: "14-表观基因组与三维染色质架构"
updated: "2026-12-30"
aliases: ["DNA甲基化WGBS与EMseq差异区域DMR建模"]
---

# 甲基化比例与差异甲基化区域

> 两处甲基化比例都是 50%。其中一处是两条读段里有一条支持，另一处是一百条里有五十条支持。比例相同，单从抽样波动看，精度却很不同。

同一样本中更多读段有助于估计这个样本的比例。不同个体间的变化仍要靠独立样本来了解。[差异甲基化区域](../关键词库/表观与三维染色质/差异甲基化区域DMR检验DSS与β二项模型.md)还把相邻位置的信息放到一起考虑。

## 一、`WGBS`（化学断链摧残）vs `EM-seq`（两步精密酶法保护）

两种技术输出在测序仪上都是“将未甲基化的胞嘧啶 `C` 读成胸腺嘧啶 `T`，而甲基化 `5mC` 仍保留读作 `C`”——但**底层的化学与生物分子工程完全天壤之别**（图 14-03-1）：

![WGBS强酸高温断链降解与GC丢失对比EM-seq两步酶法TET2和APOBEC3A温和保护](assets/14-03-wgbs-bisulfite-vs-emseq.svg)

| 对比维度 | 经典全基因组重亚硫酸盐测序（`WGBS`） | 酶法甲基化测序（`EM-seq`, Enzymatic Methyl-seq） |
|---|---|---|
| **转化机理与试剂** | **亚硫酸氢钠（Sodium Bisulfite）** 在低 pH 强酸与高热下直接脱氨基把未保护 `C → U → T` | **温和中性两步酶法**：1）**`TET2`**（加糖基化保护酶）先将 `5mC / 5hmC` 氧化并加帽锁死；2）**`APOBEC3A`** 脱氨酶专一将裸露未修饰 `C` 转化为 `U → T` |
| **DNA 完整度损伤** | **毁灭性骨架断裂降解**，九成左右分子碎片断碎报废，极度破坏文库复杂度 | **DNA 磷酸二酯键骨架完整无损**，极大保留珍贵原始长碎片与分子多样性 |
| **最低起始样本量** | 通常苛求 **`100 ng – 1 µg`** 高完整度大样本基因组 DNA | 低至 **`10 pg – 10 ng`** 极微起点，完美拯救珍贵胚胎卵母细胞、`cfDNA` 与严重断裂 `FFPE` 组织 |
| **高 GC 覆偏倚** | `CpG` 岛与高 GC 调控区因优先降解和扩增失效形成大面积覆深黑洞 | 保持接近正常 WGS 的均匀 GC 覆盖分布，同深下多检出海量真实 `CpG` 位点 |

---

## 二、三字母比对引擎 `Bismark`、转化率 `≥ 99%` 审计与 `5mC/5hmC` 混杂边界

拿到下机 `C→T` 转化后的双端 FASTQ 时，绝对不能用普通 `BWA-MEM` 比对参考基因组（大量真 `C` 变成 `T` 会全被当成错配丢弃！），全流程须遵循三大铁律（图 14-03-2）：

![Bismark三字母参考映射与Lambda/CHH检验转化率>=99%及5mC与5hmC无法区分限度](assets/14-03-bismark-conversion-and-5hmc.svg)

1. **三字母索引映射（`Bismark / bwa-meth`）**：
   * `Bismark` 将所有待测 read 里的 `C → T`（正链对照）与参考基因组正反链全盘转写构建 **3 字母索引**同步映射，再回溯对比原始 `C/T` 差异算得每位点精确甲基化率；注意在双端片段 `5'` 端切齐补平环节常用甲基化酶引入假末端胞嘧啶（`M-bias plot` 必检端头偏移并修剪前 5–10 bp，否则出现假高 `CpG`！）。
2. **生死质控红线：不完全转化率审计（要求 `≥ 99%`）**：
   * 不论 `WGBS` 还是 `EM-seq`，一旦未修饰的 `C` 没有转成 `T`，在软件眼里就会与真 `5mC` 一模一样被标为“高甲基化假阳性”！
   * 建库时务必混入完全未甲基化的噬菌体 **`λ-DNA`（Unmethylated Lambda DNA）内参**（或在真核生物体细胞里直接统计天然近零甲基化的 **`CHH` 比率**）——若测出 λ-DNA 或全局 `CHH` 残余胞嘧啶比例 **`> 1%`（即转化率 `< 99%`）**，整批样本甲基化率全面虚高作废！
3. **共同化学/标准酶法局限——无法分辨 `5mC` 与 `5hmC`**：
   * 标准 `WGBS` 与常规两步 `EM-seq` 同样保护 `5mC` 与活性去甲基中间态 `5hmC`（均最终读成 `C`）！研究神经元或早期发育需要切开二者时，务必选用长读长 `ONT Dorado 5mCG_5hmCG` 联合模型（[专题十二第 03 篇](../12-T2T基因组与图泛基因组/03-长读长原生表观修饰5mC_6mA与FiberSeq解码.md)）或特异性氧化/酶分型流程（`oxBS / bACE-seq`）。

---

## 三、差异甲基化区域（`DMR`）统计检验：告别单 `CpG` 拼接与普通 t 检验

设第 $i$ 个位置支持甲基化的读段数为 $M_i$，可判定的总数为 $N_i$。当 $N_i>0$ 时，比例为 $\hat\beta_i=M_i/N_i$。如果 $N_i=0$，就没有这个位置的比例估计，不能把它记为 0。

![忽略覆盖度加权与局部相关性的单CpG报错vs覆盖加权β-二项平滑DSS检测DMR](assets/14-03-dmr-beta-binomial-dss.svg)

1. **先看覆盖数。** 假定每条读段都是独立的二项抽样，真实比例为 0.5。用 $\sqrt{0.5(1-0.5)/N}$ 计算比例的抽样标准差，$N=2$ 时约为 0.354，$N=100$ 时为 0.05。相同的 50% 可以有不同的精度。
2. **再看个体。** 合并一组内所有读段会让测得深的个体权重更大，还可能掩盖个体差异。β-二项等模型可以同时表示读段层面的抽样波动和额外的样本间离散。不同软件处理这两层变化的方式不同。
3. **最后看区域。** 相邻 CpG 常有相关性。把连续位点归为差异甲基化区域（DMR）时，要看哪些位置有观测、变化方向是否一致、使用的是逐点检验还是区域检验。单个位点的错误率并不能自动变成整个区域的错误率。

---

## 四、`WGBS / EM-seq` 比对提取与 `DSS` 差异甲基化区域实战工作流模板

```bash
# 1. 三字母参考比对（bwa-meth 高速生产流；参考基因组须事先并入未甲基化 chrLambda 序列）
bwameth.py index hg38_plus_lambda.fa
bwameth.py --threads 16 --reference hg38_plus_lambda.fa \
  sample_R1.trimmed.fq.gz sample_R2.trimmed.fq.gz \
  | samtools sort -@ 8 -o sample.sorted.bam

# （等价经典备选：Bismark 流程）
# bismark --genome hg38_bismark_dir/ -1 sample_R1.fq.gz -2 sample_R2.fq.gz --parallel 4
# deduplicate_bismark -p --bam sample_R1_bismark_bt2_pe.bam

# 2. 去 PCR 重复 + 检查 M-bias 端头偏倚 + MethylDackel 合并正反链提取 CpG 甲基化计数
picard MarkDuplicates I=sample.sorted.bam O=sample.dedup.bam \
  M=sample.dup_metrics.txt REMOVE_DUPLICATES=true
samtools index sample.dedup.bam

# 先评估 5'/3' 端头甲基化偏倚，再按建议裁剪端头（示例 --OT/--OB 裁去双端各 5 bp）
MethylDackel mbias hg38_plus_lambda.fa sample.dedup.bam sample_mbias
MethylDackel extract --mergeContext --minDepth 5 \
  --OT 5,0,0,5 --OB 5,0,0,5 -@ 16 \
  hg38_plus_lambda.fa sample.dedup.bam

# 3. 审计 λ-DNA 转化率（生死红线：必须 >= 99%，否则整批样本虚高作废！）
awk 'NR>1 && $1=="chrLambda" {m+=$5; u+=$6} END{printf "Lambda Conversion Rate = %.3f%%\n", 100*u/(m+u)}' \
  sample.dedup_CpG.bedGraph
```

```r
library(DSS)
library(bsseq)

# 4. 读入 MethylDackel 提取结果构造 DSS 标准 4 列输入 (chr, pos, N, X)
read_md <- function(path) {
  df <- read.table(path, skip = 1, header = FALSE,
                   col.names = c("chr", "start", "end", "pct", "M", "U"))
  df <- df[df$chr != "chrLambda", ]
  data.frame(chr = df$chr, pos = df$start + 1L, N = df$M + df$U, X = df$M)
}

samples <- c("ctrl1", "ctrl2", "ctrl3", "trt1", "trt2", "trt3")
dat_list <- lapply(paste0(samples, ".dedup_CpG.bedGraph"), read_md)
BSobj <- makeBSseqData(dat_list, samples)

# 5. Beta-Binomial 局部平滑差异位点检验（DMLtest）与区域合并（callDMR）
dmlTest <- DMLtest(
  BSobj,
  group1 = c("ctrl1", "ctrl2", "ctrl3"),
  group2 = c("trt1", "trt2", "trt3"),
  smoothing = TRUE, smoothing.span = 500, ncores = 8
)

dmrs <- callDMR(
  dmlTest, delta = 0.2, p.threshold = 1e-4,
  minlen = 50, minCG = 3, dis.merge = 100
)
write.table(dmrs, "DSS_significant_DMRs.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
```

---

## 五、`WGBS / EM-seq` 比对与 `DMR` 建模常见排障自查表

| 异常表现 | 底层原因剖析 | 排查与纠正举措 |
|---|---|---|
| **`chrLambda` 残余未转化率 `> 1%`（或体细胞 `CHH` 甲基化 `> 1%`）** | 亚硫酸盐反应不彻底或 `EM-seq` 中 `APOBEC3A` 脱氨效率偏低，未修饰 `C` 伪装成真 `5mC` | 核实建库转化试剂与样本纯度；转化率 `< 99%` 的样本全基因组甲基化率系统虚高，不得并入差异比较队列 |
| **`M-bias` 曲线显示 `R1/R2` 前后 `5–10 bp` 甲基化率骤升或暴跌** | 建库末端补平（End-repair）引入含甲基化/未甲基化人工碱基，未裁剪即直接计入 CpG | 依据 `MethylDackel mbias` 推荐偏移量配置 `--OT` / `--OB`（或 `Bismark --ignore`）裁除畸变端头后再提取 |
| **比对率跌至 `< 5%` 且错配率极高** | 误用常规四字母 `BWA-MEM` 或 `Bowtie2` 直接比对 `C→T` 转化后的读段 | 必须切换三字母甲基化专用比对器（`bwa-meth` 或 `Bismark`）并确保参考索引已同步完成三字母转换 |
| **跑出数万个孤立显著 `DMR` 且跨生物学重复重现性极差** | 直接拿单 CpG 百分比跑 `t-test`，或将同组样本读段合并池化后跑 `Fisher/χ²` 忽略了组内生物离散度 | 改用 `DSS` / `bsseq` 等 Beta-Binomial 层次模型保留独立生物学重复，并联合 `delta ≥ 0.2` 与 `minCG ≥ 3` 过滤 |

---

## 关联关键词卡

* [WGBS亚硫酸盐降解偏倚与EMseq酶法转化](../关键词库/表观与三维染色质/WGBS亚硫酸盐降解偏倚与EMseq酶法转化.md)
* [甲基化比对Bismark与不完全转化率审计](../关键词库/表观与三维染色质/甲基化比对Bismark与不完全转化率审计.md)
* [差异甲基化区域DMR检验DSS与β二项模型](../关键词库/表观与三维染色质/差异甲基化区域DMR检验DSS与β二项模型.md)
