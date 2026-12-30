---
updated: "2026-12-30"
aliases: ["长读长原生表观修饰：5mC / 6mA 与 Fiber-seq 解码"]
---

# 长读长测序中的碱基修饰与单分子信息

> 某个位点的甲基化比例为 50%，是指一半细胞在这里有修饰，还是一半可判定的分子支持修饰？如果没有细胞身份信息，这两种说法不能直接互换。

先看单个分子上记录了什么，再看[位点汇总](../关键词库/T2T与泛基因组/碱基修饰堆积modkit阈值与单倍型ASM.md)时哪些观测进入分母。即使两个位点的总体比例相同，修饰也可能出现在相同或不同的分子上。

相关阅读　[可及性、甲基化、蛋白与代谢物怎样定量？](../04-转录组与多组学定量/05-表观基因组与蛋白代谢微生物组定量.md) · [单分子长读长测序，怎样读懂 HiFi 和纳米孔信号](../01-测序技术与基因组变异/02-三代单分子长读长测序原理.md)

## 一、跳过化学损伤：长读长直接读表观与 `MM / ML` BAM 编码规则

只要使用**未经 PCR 扩增的原生基因组 DNA（Native DNA）**直接上机：
* **Nanopore (`ONT Dorado`)**：碱基携带的甲基基团会轻微改变穿过蛋白纳米孔时的离子阻塞电流波形（Squiggle）。官方识别器 **`Dorado`** 联合专门修饰基座模型（如 `5mCG_5hmCG` 或 `6mA`）可在不损伤 DNA 的前提下实现原位碱基+修饰并行解码；
* **PacBio (`HiFi kinetics`)**：聚合酶合成遇到 `5mC` 或 `6mA` 时，脉冲间隔时间（**IPD**, Inter-Pulse Duration）与脉冲宽度会产生特征延迟，多圈环绕共识（`CCS`）同样可直接输出每条 HiFi 读段的 CpG 修饰概率（`jasmine / pbmm2`）。

![Dorado直接读出修饰编码入标准BAM MM与ML(0-255)标签规范](assets/12-03-nanopore-dorado-mm-ml-0to255.svg)

为了不破坏标准 `FASTQ / SAM / BAM` 文件里的常规四字母序列 `SEQ`（`ACGT`），SAMtools 规范将全部表观修饰结果统一写入两条伴随比对标签（图 12-03-1）：

1. **`MM` 标签（Modified Base Positions）**：记录“哪类基准碱基发生了何种修饰”，以及沿着读段顺序**每两次潜在目标碱基之间跳过了多少个未修饰的同种碱基**（Skip counts，例如 `MM:Z:C+m?,2,0,5;` 表示 `C` 链正链上发生的 5mC，`2,0,5` 分别代表跳过 2 个 `C`、0 个 `C`、5 个 `C` 后命中一个位点）；
2. **`ML` 标签（Modification Likelihoods，`0–255` 整数尺度）**：与 `MM` 序列严格一一对应的无符号 8 位整数概率数组 **`ML:B:C,...`**，取值范围严格限定为 **`0` 到 `255`**：

$$p_{\text{mod}} \approx \frac{\text{ML}}{255} \quad \text{（例如软件过滤阈值 } p \ge 0.80 \implies \text{ML} \ge 204\text{）}$$

> [!WARNING]
> **极易踩坑的两类格式失落事故**：
> 1. 早年部分旧版本或未指定 `--mm` / `--tags` 保留参数运行的转码工具（例如某些老旧 `samtools fastq` 转换后再比对如果忘了加 **`-T MM,ML`**），会把辛苦跑出来的全部修饰标签 **`MM / ML` 在转格式瞬间剥离丢光**！因此从 `Dorado` 输出 `unaligned modBAM` 起，向参考比对务必经 **`samtools fastq -T "*" | minimap2 -y ...`**（`-y` 专门把 FASTQ comment 里的标签无损抄进输出 BAM！）全链保留；
> 2. **`5mC` 与 `5hmC`（羟甲基胞嘧啶）不要混为一谈**：运行 `Dorado 5mCG_5hmCG` 联合模型会同时报告 `C+m`（5mC）与 `C+h`（5hmC）；下游汇总若不显式分拆计数，在脑神经元等高 `5hmC` 组织中会把活跃去甲基化中间态错误当成普通抑制态 `5mC`！

---

## 二、`modkit pileup` 阈值汇总与单倍型分相甲基化（`ASM`）

假设有 12 个分子覆盖某位置，其中 5 个支持修饰、5 个支持未修饰、2 个无法判定。只在可判定的分子中计算，比例为 $5/10=50\%$。若问“所有覆盖分子中有多少明确支持修饰”，则是 $5/12\approx41.7\%$。后一个问题并没有把无法判定的分子确认为未修饰。报告比例时，同时给出各类计数能减少歧义。

从对齐好的单分子 `modBAM` 统计出基因组全长每位点甲基化水平（`bedMethyl` 格式）通常采用 ONT 官方工具 **`modkit`**：

```bash
# 1. 预先对单倍型分相 (whatshap / hiphase 写入 HP:i:1 与 HP:i:2 标签) 后分别汇总！
modkit pileup aligned_haptagged.bam out_prefix/ \
  --ref T2T_CHM13v2.0.fa \
  --cpg --combine-strands \
  --partition-tag HP \
  --filter-threshold 0.80 \
  --threads 16
```

![modkit概率阈值筛选与携带HP标签穿透重复区解码等位特异甲基化ASM](assets/12-03-modkit-pileup-and-phased-asm.svg)

* **单倍型解析（`--partition-tag HP`）与印记基因直读**：只要几十 kb 长的单个读段锚定住相邻仅几十 kb 的一个杂合 SNP，整条读段在远距离印记控制区（ICR）甚至纯合串联片段里的所有 CpG 就能全部归入 **`HP=1`（父源）或 `HP=2`（母源）**——轻松直测等位基因特异甲基化（Allele-Specific Methylation, **`ASM`**）及 X 染色体失活规律（图 12-03-2）；
* **T2T 着丝粒表观地标（CDR）发现**：正是借助原生超长修饰测序，T2T 联盟得以第一次看到人类活跃着丝粒核心 `HOR` 内部存在一片特征性的低甲基化凹陷谷（Centromere Dip Region, **CDR**），恰恰标定着着丝粒动粒蛋白 `CENP-A` 物理组装的真正功能落点！

---

## 三、`Fiber-seq`：一条分子同时测出内源 `5mC` 与 `6mA` 染色质开放足迹

常规 `ATAC-seq`（见[专题七第 03 篇](../07-转录调控网络剪接与因果推断/03-顺式调控模体PWM富集与染色质足迹分析.md)）把开放染色质切碎成一两百 bp 短片段，既分不清邻近调控元件究竟是在同一条 DNA 分子上协同打开还是分别出自不同细胞，也完全失明于结构重复序列内部。

由 Stergachis 实验室发展的 **`Fiber-seq`**（*Science* 2020 及后续单分子多维拓展）上演了令人惊叹的分子级“一鱼两吃”（图 12-03-3）：

![Fiber-seq体外6mA非特异酶盖章与单分子长读长同测5mC沉默+6mA核小体开放足迹](assets/12-03-fiberseq-6ma-and-5mc-cooccupancy.svg)

1. **体外“染色质印章”**：在细胞核完整保留状态，用外源非特异性 **`6mA` 腺嘌呤甲基转移酶（如 `Hia5`）** 温和处理染色质；凡是被核小体（Nucleosome, ~147 bp）或转录因子紧密压盖裹住的 DNA 区域酶进不去，**而裸露的开放连接 DNA 与调节元件上的 `A` 碱基就会密密麻麻被盖上 `6mA` 印记**；
2. **同一分子双向读取**：洗去酶和蛋白、提取纯裸长 DNA 直接上 PacBio HiFi 或 ONT 测序；**同一条几万碱基长的单分子读段上，既读出细胞体内天然存在的抑制性 `5mC`（CpG），又读出体外盖章留下的开放染色质 `6mA` 足迹**！
3. **颠覆性科学分辨率**：甚至能穿过完全一模一样的多个旁系复制片段与 `CHM13` 着丝粒重复体，直接看清同一条单拷贝染色体上**两个顺式增强子是否在同一个细胞同一瞬间协同开放（Co-occupancy）**，彻底超越基于短读段碎片平均统计的传统表观图谱。

> [!CAUTION]
> **阴性背景对照铁律**：生物软件调用非哺乳动物内源极其罕见的 `6mA`（或非 CpG `5mC`）极易受到测序电信号邻近碱基上下文噪声导致的 **`1%–2%` 背景假阳性**干扰！在研究真核生物低丰度内源 `6mA` 或校验 `Fiber-seq` 特异性时，必须同步加测 **PCR 全基因组扩增阴性对照（WGA, 物理上绝对不含任何真修饰的纯合成 DNA）** 来扣除平台背景假阳率！

---

## 四、长读长原生表观修饰与 `Fiber-seq` 实战工作流模板

```bash
# 1. ONT Dorado 原位并行碱基识别 + 5mCG/5hmCG 修饰解码（输出无损 modBAM）
dorado basecaller sup,5mCG_5hmCG pod5_dir/ > unaligned_mod.bam

# 2. 全链路无损保留 MM/ML 标签比对至 T2T-CHM13 参考基因组（核心：-T MM,ML 与 minimap2 -y）
samtools fastq -T MM,ML unaligned_mod.bam \
  | minimap2 -ax map-ont -y -t 16 T2T_CHM13v2.0.fa - \
  | samtools sort -@ 8 -o aligned_mod.bam
samtools index aligned_mod.bam

# 3. 写入单倍型 HP 标签并按单倍型分拆汇总 5mC / 5hmC（检测 ASM 与着丝粒 CDR 低甲基化谷）
whatshap haplotag --reference T2T_CHM13v2.0.fa --ignore-read-groups \
  -o aligned_haptagged.bam phased_variants.vcf.gz aligned_mod.bam
samtools index aligned_haptagged.bam

modkit pileup aligned_haptagged.bam modkit_asm_out/ \
  --ref T2T_CHM13v2.0.fa \
  --cpg --combine-strands \
  --partition-tag HP \
  --filter-threshold 0.80 \
  --threads 16

# 4. Fiber-seq（PacBio HiFi kinetics）单分子 6mA 足迹与核小体定位（fibertools-rs: ft）
ft predict-m6a hifi_kinetics.bam fiberseq.m6a.bam -t 16
ft add-nucleosomes fiberseq.m6a.bam fiberseq.nuc.bam -t 16
# 同步对 WGA 阴性对照运行 ft predict-m6a 评估平台 6mA 背景假阳率，再提取单分子甲基化与核小体表
ft extract --all fiberseq.nuc.bam -o fiberseq_features.bed.gz
```

---

## 五、原生表观修饰与 `Fiber-seq` 常见排障自查表

| 异常表现 | 底层原因剖析 | 排查与纠正举措 |
|---|---|---|
| **`modkit pileup` 报错无修饰记录或输出全空** | `modBAM` 转 `FASTQ` 再比对时遗漏保留标签参数，导致 `MM / ML` 在中间管道被剥离清空 | 逐段用 `samtools view aligned_mod.bam \| head \| grep "MM:Z:"` 核查；务必使用 `samtools fastq -T MM,ML` 配合 `minimap2 -y` |
| **脑组织或胚胎样本 `5mC` 水平异常虚高、与 WGBS/oxBS 不一致** | 使用 `5mCG_5hmCG` 联合模型后未在下游按修饰代码（`m` vs `h`）拆分，将 `5hmC` 误并入抑制态 `5mC` | 按 `modkit` 输出第 4 列修饰码显式分离 `m`（5mC）与 `h`（5hmC），严禁将二者直接加总视作纯抑制标记 |
| **真核样本内源 `6mA` 检出率普遍停在 `1%–2%` 且无调控富集特征** | 测序电信号/动力学上下文固有噪声造成的基线假阳性，而非真实生物 `6mA` 修饰 | 挂载无修饰 PCR 扩增 **WGA 阴性对照**标定平台背景假阳率，调高概率阈值（如 `ML ≥ 230`）并以 WGA 作为统计零假设基线 |
| **`modkit --partition-tag HP` 输出绝大多数位点归入 `ungrouped`** | 输入 BAM 未跑 `whatshap/hiphase haplotag`，或读段太短/纯合沙漠区跨度过大未能锚定杂合 SNP | 检查 `whatshap haplotag` 标记比例及 VCF 与 BAM 染色体命名是否一致；提高超长读长占比以跨越长纯合区 |

---

## 延伸阅读与参考文献

* **本篇新增关键词卡片**：
  * [长读长原生修饰 5mCG 与 Dorado_MM_ML 标签](../关键词库/T2T与泛基因组/长读长原生修饰5mCG与Dorado_MM_ML标签.md)
  * [碱基修饰堆积 modkit 阈值与单倍型 ASM](../关键词库/T2T与泛基因组/碱基修饰堆积modkit阈值与单倍型ASM.md)
  * [染色质纤维 Fiber_seq 的 6mA 足迹与暗区可及](../关键词库/T2T与泛基因组/染色质纤维Fiber_seq的6mA足迹与暗区可及.md)
* **核心文献**：
  1. **Gershman A, Sauria MEG, Guitart X, et al. (2022).** *Epigenetic patterns in a complete human genome (CHM13 centromere methylation / CDR).* Science 376:eabj5089.
  2. **Stergachis AB, Debo BM, Haugen E, Churchman LS, Stamatoyannopoulos JA (2020).** *Single-molecule regulatory architectures captured by chromatin fiber sequencing (Fiber-seq).* Science 368:1449–1454.
