---
title: "06. 重复区变异：串联重复（STR/VNTR）与转座子插入（TE）"
topic: "01-测序技术与基因组变异"
order: 6
depth: "原理与实战工作流"
prerequisites: ["04. 基因组变异全景与小变异检测", "05. 结构变异（SV）、拷贝数（CNV）与存在缺失变异（PAV）"]
updated: "2026-12-04"
---

# 06. 重复区变异：串联重复（STR/VNTR）与转座子插入（TE）

> **本篇定位**：普通变异调用器在基因组唯一序列区表现出色，一旦撞上高度重复的区域往往集体失灵。本篇专门拆解基因组中最常见、也最容易被低估的两类重复区变异——**串联重复（STR / VNTR）**与**转座子/移动元件插入（TE / MEI）**。从序列结构与常见误区出发，讲透短读长（`ExpansionHunter`、`ngs_te_mapper2`）与长读长（`TRGT`、`xTea`）的检测逻辑、字段单位陷阱与完整证据链整理。
> **读完你将能**：① 从序列结构上把“原地重复数变化”与“散在元件跳入”彻底分开；② 明白为什么同样 18 bp 的 STR 不能用 `长度 ÷ 3` 简单算重复次数；③ 看懂 ExpansionHunter 与 TRGT 输出字段的单位大坑；④ 算清伴随靶位点重复（TSD）的 TE 插入净长度并避开参考注释误区。

---

## 引言：都是“长出一截”，但来历截然不同

在常规 SV 或 Indel 列表里，串联重复扩增和转座子插入常常共同披着 `<INS>` 或 `<DEL>` 的外衣。但如果把两者都简单归成“多了一段 DNA”，就完全丢掉了它们的形成机制与检测约束：

* **[串联重复（STR / VNTR）](../关键词库/变异与比对/串联重复STR与VNTR.md)**：参考基因组为 `L — (CAG)5 — R`，样本变成 `L — (CAG)8 — R`。两侧独特背景 `L` 与 `R` 没变，**原位的重复阵列原地增减了 3 个 `CAG` 单元**（常由复制滑移引发）。
* **[转座子插入（TE / MEI）](../关键词库/变异与比对/转座子插入TE与TSD.md)**：参考基因组为 `L — R`，样本变成 `L — TE — R`。原本没有这段序列，**一段源自基因组其他位点某个转座元件家族（如 `Alu`、`LINE-1`、`ERV`）的序列跳入并插在了 `L` 与 `R` 之间**。

先破除两个新手几乎必踩的认知误区：
1. **“重复扩增”不自动等于“异常致病”**：参考基因组只有 5 次重复而样本有 8 次，只能说明样本相对于这个参考版本多了 3 次——参考本身未必是群体中最常见或祖先状态；同样的 `CAG` 增减出现在编码区、内含子或非翻译区，生物学后果完全不同。
2. **检测到一个 TE 拷贝不等于它是“当代新跳出来的”**：在样本基因组里发现一个非参考 TE 插入，往往只是人群或品种里早已稳定遗传的多态等位基因；只有对比亲代（trio）或同一受试者的正常组织，才能证实它是新生（de novo）或体细胞跳跃事件。

---

## 1. 串联重复（STR / VNTR）：长度、Motif、中断与等位表示

串联重复是由相同或高度相似的短序列单元（**motif**）首尾相接排成的区域。工程和文献习惯把单元长度 `1–6 bp`（含单核苷酸同聚物）称为 **STR（短串联重复 / 微卫星）**，把单元更长（如十几到上百 bp）的可变重复称为 **VNTR（可变数目串联重复 / 小卫星）**——但两者并没有放之四海而皆准的严格数学分界。

更重要的是，**“单元长度”与“整段阵列长度”是两个完全不同的维度**：一个 3 bp 单元重复 500 次可以长达 `1,500 bp`（远超短读长跨度），而一个 30 bp 单元重复 3 次才 `90 bp`。

### 1.1 为什么“阵列总长度 ÷ 单元长度”经常算错？

只有在“纯重复、边界恰好落在完整单元之间、且不含 VCF 锚定碱基”的理想情况下，阵列长度 $L$、单元长度 $m$ 与重复次数 $n$ 才满足 $L = m \cdot n$。现实分析中至少有四件事会让这个除法直接出错（详见 [串联重复 STR 与 VNTR](../关键词库/变异与比对/串联重复STR与VNTR.md)）：

![串联重复的内部中断、循环移位等价性与目录边界效应](assets/06-str-interruptions-and-catalog.svg)

| 等位基因真实序列 | 总长度 | `长度 ÷ 3` 误算值 | 实际完整 `CAG` 单元数 | 最长纯连续 `CAG` 段 | 生物学与结构含义 |
|---|---:|---:|---:|---:|---|
| `(CAG)6` | 18 bp | 6 | **6** | **6（18 bp）** | 纯重复 |
| `(CAG)3 CAA (CAG)2` | 18 bp | 6 | **5** | **3（9 bp）** | 被 `CAA` **中断（interruption）** |
| `(CAG)3 (CCG)3` | 18 bp | 6 | **3** | **3（9 bp）** | **复合重复**（含不同 motif 区块） |
| `(CAG)3 CA` | 11 bp | 3.67 | **3** | 3（9 bp） | 末端携带 2 bp **不完整单元** |
| `A(CAG)6`（VCF 锚定写法） | 19 bp | 6.33 | **6** | 6（18 bp） | 开头第 1 个 `A` 是 VCF **padding 锚定碱基** |

看懂这张表就能理解一个极为重要的生物学事实：**总长度相同的两条序列，内部结构与稳定性可以截然不同。** 在亨廷顿病、脊髓小脑共济失调等三核苷酸重复疾病中，序列中间出现哪怕一个碱基中断（如 `CAA` 打断纯 `CAG` 阵列），虽然总长度没变，却常常显著改变阵列在减数分裂时的不稳定扩增倾向，也直接影响致病阈值与临床表型判断。

### 1.2 Motif 写法等价、二倍体均值陷阱与目录边界

1. **同链循环移位与反向互补等价**：连续无限的 `CAGCAGCAG…` 从第 2 位开始看就是 `AGCAGCAGC…`（motif `AGC`），从第 3 位开始看就是 `GCA`，换到负链则是 `CTG`。两个重复目录使用的 motif 字符串不一样，往往只是循环移位（cyclic shift）规范化规则不同，并不代表指向两个不同的重复家族。
2. **二倍体基因型是一对等位序列，不是平均值**：如果某个二倍体个体两条染色体分别携带 `(CAG)6` 与 `(CAG)8`，它的重复数基因型是 **`6 / 8`**。千万不能为了图省事把它们平均成 `7`——均值会把杂合状态与较长扩增等位彻底抹平（`6/8` 与 `7/7` 的均值都是 7）。反过来，两条同为 18 bp 但一条是 `(CAG)6`、另一条是 `(CAG)3CAA(CAG)2` 的等位基因，在长度上是“纯合”，在完整序列上却是实打实的“杂合”。
3. **目录（Catalog）边界决定统计结果**：假设一个位点目录把 `[100, 112)` 定义为纯 `CAG` 区块，而另一个目录把紧挨着的 `CCG` 区块也划进同一个位点区间；两家软件哪怕都 100% 准确还原了样本序列，报出来的等位长度 `AL` 和纯度指标也必然不同。

---

## 2. 短读长 vs 长读长：串联重复检测范式与实战

串联重复和普通 SNV 最大的检测差异在于：**绝大多数 STR/VNTR 工具不是“全基因组盲扫”，而是基于一份预先定义好的位点目录（Repeat Catalog）去分型已知位点**。目录里没有收录的位点，软件不会主动发现。

![短读长ExpansionHunter与长读长TRGT串联重复分型机制对比](assets/06-str-short-vs-long-reads.svg)

### 2.1 短读长检测（`ExpansionHunter`）：跨越、侧翼与重复内部三类证据

当使用 150 bp 双端短读长测序时，软件面对不同长度的串联重复，依赖的物理证据完全不同：
1. **跨越读段（Spanning reads）**：整条 150 bp read 从左侧独特序列出发，一口气穿完整个重复区并进入右侧独特序列。这是最直接的铁证，但一旦重复扩增超过 ~120 bp，跨越读段数量立刻掉成 `0`。
2. **侧翼读段（Flanking reads）**：一端锚在独特侧翼，另一端扎进重复阵列中途截止。它能确认该位点存在至少这么长的重复，但无法给出上限。
3. **重复内部读段（In-Repeat Reads, IRR）**：整条 150 bp 全部由 `CAGCAGCAG…` 构成。单独看它完全不知道来自全基因组哪个 `CAG` 位点；但当双端测序的**另一端（mate）恰好落在某个唯一侧翼**时，就提供了存在超长扩增的强信号！

**`ExpansionHunter`** 正是把重复结构写成序列图（Sequence Graph），联合上述三类 reads 的数量、插入片段分布和局部平均深度（要求使用 **PCR-free WGS** 数据以减少滑移与扩增偏倚），用最大似然估计出远超 150 bp 的重复次数及置信区间。**但务必记住：它估算得出“200 次重复”，不代表有任何一条短 read 真的完整测出了这 600 bp 序列，也无法看清内部是否夹杂了中间单碱基中断。**

### 2.2 长读长检测（`TRGT`）：一穿而过还原全长与内部中断

当改用 **PacBio HiFi（15–20 kb）** 或高精度 **ONT** 长读长时，哪怕扩增到 1,000 次（3 kb）的重复阵列，依然能被单条长 read 连同左右独特侧翼完整覆盖！

以 PacBio 官方工具 **`TRGT`** 为例，它直接把跨过位点的 HiFi reads 聚类为两条等位单倍型共识序列，一字不差地输出**真实碱基长度、每种 motif 出现次数以及内部中断与甲基化信息**。

### 2.3 实战命令对比与输出字段单位大坑

```bash
# 1. 短读长 PCR-free WGS：ExpansionHunter（使用 JSON 格式目录，0-based 半开坐标）
ExpansionHunter \
  --reads sample.illumina.bam \
  --reference ref.fa \
  --variant-catalog variant_catalog.json \
  --output-prefix sample.eh

# 2. 长读长 PacBio HiFi：TRGT（使用 BED 格式目录，两者目录格式不可改后缀混用！）
trgt genotype \
  --genome ref.fa \
  --repeats repeat_catalog.bed \
  --reads sample.hifi.bam \
  --output-prefix sample.trgt \
  --threads 8
```

提取两类软件结果时，最容易把人搞糊涂的是**完全不同的字段单位与编码约定**（切忌混用或套用经验）：

| 工具 | 常见核心提取命令 | 关键字段与真实单位 | 实战防呆警告 |
|---|---|---|---|
| **ExpansionHunter** | `bcftools query -f '%CHROM\t%POS\t%INFO/RU[\t%SAMPLE=%CN]\n' sample.eh.vcf` | `RU`：重复单元；**`FORMAT/CN`：估计的重复单元次数**（如 `10/12`） | **此处的 `CN` 是 motif 重复次数**，绝不是 CNV 软件的区间拷贝数！ |
| **TRGT** | `bcftools query -f '%CHROM\t%POS\t%INFO/TRID[\t%SAMPLE\t%GT\t%AL\t%ALLR\t%MC]\n' sample.trgt.vcf.gz` | `AL`：不含 padding 的等位长度（**bp**，逗号分隔如 `33,33`）；`MC`：motif 计数字符串；`SD`：跨越支持 read 数 | ① `GT=1/1` 只是 ALT 编号，不等于“比参考长”（参考 60 bp、样本 `AL=33,33` 反而是收缩！）；② 含中断或复合重复时不可用 `AL ÷ motif长` 替代 `MC`；③ 二倍体中长扩增等位更容易丢失完整跨越读段（短等位抽样优势），需核对未完全跨越的侧翼读段 |

---

## 3. 转座子插入（TE / MEI）：从侧翼接缝、TSD 到家族归属

转座元件（Transposable Elements, TE）又称移动元件（Mobile Elements），占人类基因组的近一半，在许多动植物基因组中占比甚至更高。常见的两大超类行为逻辑不同：
* **DNA 转座子**：主要通过转座酶识别末端反向重复序列实现“剪切-粘贴”或局部复制移动；
* **反转录转座子（Retrotransposons）**：如人类基因组中最活跃的非 LTR 家族 **`Alu`（~300 bp）、`LINE-1`（全长可达 ~6 kb）、`SVA`** 以及带长末端重复的 **`ERV / LTR`**，通过“RNA 转录 → 反转录成 cDNA → 插入新位点”的“复制-粘贴”机制不断产生新拷贝。

### 3.1 第一步必须分清：参考 TE 注释 $\neq$ 非参考 TE 插入

分析转座子变异时，最致命的概念混淆发生在“参考基因组上原本有什么”：
* **参考 TE 注释（如 `RepeatMasker` 结果）**：它只是标出**参考基因组自己序列里**哪些片段属于哪些 TE 家族——就像一张地图的土地性质标注，**并不说明样本之间存在多态性差异**。
* **参考 TE 缺失（Reference TE Deletion）**：参考基因组的该位点本来就有某条 TE；某样本中该 TE 缺失了，在 VCF 里表现为一段 **`DEL`**（长度恰好吻合某个 TE 拷贝）。
* **非参考 TE 插入（Non-reference TE Insertion）**：参考基因组原本为连续的 `L — R`，样本在此额外插进了一段 TE，在 VCF 里表现为 **`INS`**。

### 3.2 非参考 TE 插入的四大分子指纹与净长度计算

要在测序数据中确认一个真实的非参考 TE 插入，必须同时回答两个问题：**① 插在基因组哪个坐标？（靠独特侧翼解决）；② 插进去的序列属于哪个 TE 家族？（靠元件内部序列解决）。**

![非参考转座子插入的分子结构与检测指纹](assets/06-te-insertion-signatures.svg)

非 LTR 反转录转座子（如 `Alu`、`LINE-1`）在插入时，往往留下一套高度特征性的结构签名：
1. **双侧接缝分裂读段（Split-read junctions）**：一条 read 一半比对到参考独特侧翼 `L`（或 `R`），另一半软剪切后能够精准匹配 TE 共识序列库（如 Repbase / Dfam）。**注意**：短读长如果仅在一侧抓到接缝、另一侧未能组装还原全长，往往可以定家族，但**无法证实它是全长拷贝还是截短拷贝**。
2. **异常读对（Discordant pairs）**：一端稳定落在参考侧翼，另一端掉进 TE 家族序列里（因为全基因组分布着成千上万个同家族 TE，单独一条只落在 TE 内部的 read 根本无法定位到具体插入坐标）。
3. **靶位点重复（TSD, Target Site Duplication）与净长度陷阱**：
   在交错切口修复插入过程中，靶位点原有的一小段短序列 `q`（通常 4–20 bp）会被复制一份，对称夹在插入元件的两端：
   * 参考结构：`L — q — R`
   * 样本结构：`L — q — TE主体 — q — R`
   **净长度计算陷阱**：假设 `q = 5 bp`、`TE 主体 = 300 bp`。参考序列里本来已经有一份 `q`，样本多出了一份 TE 主体和**额外一份复制的 `q`**，因此样本相对参考的 VCF 净插入长度为 $300 + 5 = \mathbf{305\text{ bp}}$！不同软件有的报 TE 主体长，有的报含 TSD 和 `poly(A)` 的整段插入长，整合表格时务必核对定义。
4. **3′ `poly(A)` 尾与 5′ 端截短（5′ truncation）**：`LINE-1` 等元件在反转录中途经常提前脱落，导致新插入的多态性拷贝常常只保留完整 `3′` 端和一段 `poly(A)` 尾，缺失大量 `5′` 端序列，因此虽然能被归类到 `L1HS` 家族，却早已丧失自主转座活性。

### 3.3 短读长 vs 长读长 TE 检测工具与证据汇总规范

| 工具 / 流程 | 适用数据 | 核心思路与定位 | 实战注意边界 |
|---|---|---|---|
| **`ngs_te_mapper2` / `MELT`** | 二代短读长 WGS | 结合侧翼分裂读段与异常读对，利用物种 TE 家族库同步检测非参考插入与参考 TE 缺失 | 对复杂嵌套重复区、低覆盖位点较敏感，通常难以给出 6 kb LINE-1 的全长序列 |
| **`McClintock`** | 二代短读长 | 一体化包装调度多个经典短读长 TE 工具并统一汇总结果 | 子工具共享同一参考与 TE 家族库偏差；多工具交集不等于无假阳性 |
| **`xTea`** | 短读长 / **PacBio HiFi / ONT** / 10x | 支持多种数据类型，在长读长模式下直接利用跨断点的长片段装配/共识重建完整 TE 插入、TSD 与 poly(A) | 必须按数据类型切换对应模式，并提供匹配当前物种且版本明确的 TE 共识序列库 |
| **`Sniffles2` + TE 注释库** | **PacBio HiFi / ONT** | 先用长读长 SV 调用器直接把几百到数千 bp 的 `<INS>` 完整序列抓出来，再用 `RepeatMasker` / `BLAST` 对插入序列注释 TE 家族 | 对于常规 SV 调用出的 `<INS>`，若连完整插入序列都没重建出来，禁止凭空猜测 TE 家族 |

整理最终群体 TE 结果表时，每一条记录至少应保留：**染色体与断点区间（含 TSD 起止）、插入方向（`+`/`-`）、TE 家族与完整性（全长/5′截短）、参考或非参考状态、左右两侧接缝支持读段数、以及样本层基因型/未知状态**。与 PAV 矩阵同理，样本在该位点覆盖不足时保留 `unknown / NA`，不要强行记成 `0`（无插入）。

---

## 4. 复合场景与实用选型指南：当重复区互相套娃

真实的基因组并非教科书般的干净模块化，最棘手但极具研究价值的往往是**复合与嵌套变异**：
* **TE 插进串联重复内部，或 TE 自身 `poly(A)` 尾巴发生滑移扩增**：此时单一的 `AL` 长度或单一的 `TEFAMILY` 标签都不足以描述全貌，必须在长读长或局部组装上先解析完整单倍型序列，再逐段注释。
* **大型 SV 清单的二次分解**：在长读长全基因组研究中，推荐采用**“全类型 SV + 靶向 STR + 插入序列 TE 注释”串联架构**（见图），先分别抓全各自证据，再用序列比对对重叠的 `<INS>` 记录进行去重与归类——绝不能在未做序列分解前把 SV、STR、TE 三个表的行数直接相加成“总变异数”。

![重复区变异选型与混合插入分类决策图](assets/06-repeat-variant-workflow-map.svg)

到目前为止，我们已经掌握了从样本、FASTQ 到 SNV/Indel、SV/CNV/PAV、STR/TE 的全部变异发现与分型原理。但是，拿着一堆原始 VCF 离发表严谨结果还差最后一公里：**如何做规范的左对齐与多等位拆分？为什么 `bcftools` 的 `&` 和 `&&` 会让你漏掉或错筛成千上万个位点？如何用 GIAB 真值评估？以及如何正确用 GFF3/GTF 与 SnpEff/VEP 把变异映射到转录本和候选基因上？**

这些实战闭环，正是本专题收官第 07 篇[《07. 变异后处理、基准评估与功能注释实战》](07-变异后处理基准评估与功能注释.md)的核心内容。

---

## 5. 配套关键词与参考文献

### 本篇关联关键词卡片
* **重复区变异专题（本篇新增）**：[串联重复 STR 与 VNTR](../关键词库/变异与比对/串联重复STR与VNTR.md) · [转座子插入 TE 与 TSD](../关键词库/变异与比对/转座子插入TE与TSD.md) · [重复区检测工具选型](../关键词库/变异与比对/重复区检测工具选型.md)
* **前序基础回顾**：[结构变异 SV 信号与类型](../关键词库/变异与比对/结构变异SV信号与类型.md) · [SNV 与 Indel 与 MNV](../关键词库/变异与比对/SNV与Indel与MNV.md)

### 参考文献
1. **Dolzhenko E et al. (2017/2019).** *Detection of long repeat expansions from PCR-free whole-genome sequence data (ExpansionHunter).* Genome Research 27(11):1895–1903. DOI: [10.1101/gr.225672.117](https://doi.org/10.1101/gr.225672.117)
2. **Dolzhenko E et al. (2024).** *Characterization and visualization of tandem repeats at genome scale (TRGT).* Nature Biotechnology 42:1606–1614. DOI: [10.1038/s41587-023-02057-3](https://doi.org/10.1038/s41587-023-02057-3)
3. **Chu C et al. (2021).** *Comprehensive identification of transposable element insertions using multiple sequencing technologies (xTea).* Nature Communications 12:3836. DOI: [10.1038/s41467-021-24041-8](https://doi.org/10.1038/s41467-021-24041-8)
4. **Gardner EJ et al. (2017).** *The Mobile Element Locator Tool (MELT): population-scale mobile element discovery and biology.* Genome Research 27(11):1916–1929. DOI: [10.1101/gr.218032.116](https://doi.org/10.1101/gr.218032.116)
5. **Nelson MG et al. (2017) / McClintock 2 (2023).** *McClintock: An Integrated Pipeline for Detecting Transposable Element Insertions in Whole-Genome Shotgun Sequencing Data.* G3 / Mobile DNA. [McClintock GitHub](https://github.com/bergmanlab/mcclintock)
6. **官方工具与字段文档**：[TRGT VCF Fields](https://github.com/PacificBiosciences/trgt/blob/main/docs/vcf_files.md) · [ExpansionHunter Variant Catalogs](https://github.com/Illumina/ExpansionHunter/blob/master/docs/04_VariantCatalogFiles.md) · [ngs_te_mapper2](https://github.com/bergmanlab/ngs_te_mapper2) · [xTea GitHub](https://github.com/parklab/xTea)
