---
title: "DNA甲基化WGBS与EMseq差异区域DMR建模"
topic: "14-表观基因组与三维染色质架构"
updated: "2026-12-19"
---

# `03｜DNA` 甲基化：`WGBS` vs `EM-seq` 酶法保护与 `DMR` 模型

> **本篇定位**：重亚硫酸盐测序（`WGBS`）曾是绘制单碱基 DNA 甲基化图谱的唯一金标准，但苛刻的强酸高温反应常常直接摧毁掉九成以上样本 DNA，迫使微量临床活检、血浆游离 `cfDNA` 与老旧 `FFPE` 样本无能为力。全酶法 **`EM-seq`** 的普及彻底重写了碱基转化规则；而在下游分析端，拿单个 `CpG` 跑普通检验拼接假区的低级错误仍在频发，必须依靠覆盖加权平滑的 **β-二项模型 `DMR` 检验**。

---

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

拿到几千万个 `CpG` 位点的比值 $\hat{\beta}_i = \frac{M_i}{M_i + U_i}$ 后，初学者常拿每个 `CpG` 的百分数矩阵当成连续正态变量直接跑普通的 `t-test` 或不顾样本间方差做混合卡方检验——结果产生两条毁灭性误差（图 14-03-3）：

![忽略覆盖度加权与局部相关性的单CpG报错vs覆盖加权β-二项平滑DSS检测DMR](assets/14-03-dmr-beta-binomial-dss.svg)

1. **忽略测序深度权重与生物学组内离散度**：`2×` 覆盖下 `1/2 = 0.50` 和 `50×` 覆盖下 `25/50 = 0.50` 统计方差完全不在一个量级；且拿全组 reads 合并池化做 `Fisher / χ²` 检验彻底抹除了组内生物学个体波动（制造天量假阳性）。
2. **忽略相邻 `CpG` 的空间高度自相关**：顺式调控区的成簇 `CpG` 协同变高或变低，单独靠孤立单点 `BH-FDR` 过滤后拼区往往碎片化或遗漏大块温和但极一致的区域变动。
3. **标准统计学解法：`DSS / bsseq / methylKit` 的层次 β-二项离散平滑检验**：
   * 利用 **β-二项分布（Beta-Binomial Model）** 把“个体间生物学离散度”与“二项抽样测序深度噪声”分拆开；
   * 借局部平滑估计邻近位点共享离散参数后计算整块区间检验统计量（如滑动合并满足连续多个显著 `CpG`、`Δβ ≥ 0.20` 差值且物理长度 `> 50–100 bp` 形成真 `DMR` 报告区间）。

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
