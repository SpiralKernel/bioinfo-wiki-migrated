---
title: "04. 小 RNA 定量、靶基因预测与 ceRNA 网络排雷"
topic: "07-转录调控网络剪接与因果推断"
order: 4
depth: "小 RNA 建库偏倚、MirGeneDB、种子规则与 ceRNA 计量比边界"
prerequisites: ["Bulk RNA-seq 定量、文库尺度标准化与样本探索", "共表达网络 WGCNA 与模块性状关联"]
updated: "2026-12-17"
---

# 04. 小 RNA 定量、靶基因预测与 `ceRNA` 网络排雷

> **本篇定位**：小 RNA-seq 流程里每天都在产生成千上万条“差异表达 `miRNA`”，同时大量研究热衷于直接把相关性反号拼成一套炫目的 **`lncRNA / circRNA — miRNA — mRNA (ceRNA)` 三元海绵网络图**。然而现实是：① 普通接头连接存在强烈序列偏好（Ligation Bias）且 **`miRBase`** 部分非模式及低支持条目混有错标片段；② 仅靠单一靶标软件无脑交集丢掉了最关键的结合自由能与进化保守权重；③ 很多直接拿低拷贝 `lncRNA` 推演“海绵吸附高丰度 `miRNA`”的 `ceRNA` 网络在细胞物理分子计量比（Stoichiometry）面前缺乏定量支撑！本篇一次性立起小 RNA 注释、靶点验证与 `ceRNA` 排雷硬标准。
> **读完你将能**：① 区分 **`miRBase` 与严谨精选库 `MirGeneDB`**，理解 `4N` 随机边缘接头如何在减缓连接偏好时受文库设计约束与 `UMI` 去重边界，以及**切接头后、长度过滤前**做链长分布质控的规范；② 掌握 **`8mer > 7mer-m8 > 7mer-A1 > 6mer`** 种子匹配梯度（区分靶链 `A1` 与互补配对）、**降解组测序（Degradome / `PARE-seq`）**与 **`AGO HITS-CLIP / CLASH`** 实验证据层级；③ 从假设分子计数推演为什么普通低拷贝 `lncRNA` 极难跨过计量比阈值（Denzler et al., 2014），明确区分有绝对定量支撑的特例（如名义高位点容量 `CDR1as`）与纯生物信息相关拼凑。

---

## 1. 小 RNA 建库偏倚、`18–25 nt` 特征峰与 `MirGeneDB` 规范

小 RNA（长度集中在 `21–24 nt` 的 `miRNA` 与植物 `24 nt siRNA`，以及动物生殖系 `26–31 nt piRNA`）比对与定量流程完全不同于普通 mRNA-seq（详参 [miRNA 定量建库偏倚与 MirGeneDB 规范](../关键词库/调控与因果/miRNA定量建库偏倚与MirGeneDB规范.md)）：

1. **必须先精准切净 3' 测序接头、在长度过滤前做长度分布 QC 再按窗口保留！**
   * 因为测序读长（如 `SE50`）远远长过 `22 nt` 小 RNA 本身，每条读段的后半截全都是 3' 建库接头；**切接头后、卡长度前** 统计全量序列长度分布，健康动物样本通常呈现 **`21–23 nt` 尖锐单峰**（植物另见 **`24 nt` 异染色质 `siRNA` 高峰**）；若出现大量 `15–17 nt` 往往警示 RNA 降解碎片，而 **`30–35 nt`** 峰则须区分生殖系 `piRNA` / `tRNA 衍生片段 (tRF)` 生物信号 vs `rRNA` 降解碎裂污染——若先拿 `cutadapt -m 18 -M 28` 截断后再做长度直方图，这些异常峰就全被提前漏检丢弃了！
2. **T4 RNA 连接酶偏倚（Ligation Bias）与 `4N` 随机边缘接头 vs 真正 `UMI`**：
   * 常规小 RNA 建库使用固定序列的 5'/3' 接头，但 T4 RNA 连接酶对某些末端的折叠二级结构偏好极大——同一分子量的不同 `miRNA` 在标准建库下测出读段数可以相差 `10–100` 倍！采用两端带 **`4N` 随机退化碱基的适配器（如 `NEXTflex`）**可大幅摊平末端连接偏好，**注意 `4N` 是否还能充当分子去重 `UMI` 取决于具体文库建库结构与后续生信去重规则（如专用 `QIAseq UMI` 流程）**；最后统计每样本成熟体**原始整数计数**（`RPM / CPM` 仅作展示，绝不将归一化 RPM 直接丢进 **`DESeq2`**！）；
3. **`miRBase` vs 严苛精选库 `MirGeneDB`（以及新 `miRNA` 预测陷阱）**：
   * `miRBase` 收录门槛历史上较宽松，Fromm 等（2020）针对多个后生动物物种（尤其哺乳动物与多支对比组）指出其中相当比例注释缺乏完整双臂发卡支持而疑为误注释或非典型 RNA 片段；若做真核动物研究，推荐结合 **`MirGeneDB`**（严守 `~60 nt` 双臂互补发卡、精确 5' 种子起点、双向 `miRNA / miRNA*` 支撑与保守性）作基准，自建新 `miRNA` (`miRDeep2`) 也须验证成熟链与星号链的经典 **`2 nt 3'` 悬垂**！

![小 RNA 长度分布 21-24nt 峰、4N 接头防偏倚与 MirGeneDB 发卡结构双向验证图](assets/07-04-small-rna-pipeline-and-mirgenedb.svg)

---

## 2. `miRNA` 作用机制、种子等级与实验证据金字塔

成熟 `miRNA` 装载进 **`AGO2`（Argonaute）** 形成 **`RISC`** 复合体后，在动物中主要靠 5' 端 **第 `2–8` 位“种子区（Seed）”** 识别靶标 mRNA **3' UTR**（植物中则常见近全长高互补直接切断靶标 mRNA！）。经典动物靶点平均抑制效能排序为（Agarwal et al., 2015，`TargetScan`；其中 **`A1`** 指**靶标 mRNA 链上正对着 `miRNA` 第 `1` 位碱基的腺苷酸 A**，并非碱基互补配对！详参 [miRNA 种子区匹配与降解组 PARE 验证](../关键词库/调控与因果/miRNA种子区匹配与降解组PARE验证.md)）：

$$
\mathbf{8mer}\;(\text{2–8 配对} + \text{靶链 } \text{A}_1) \;>\; \mathbf{7mer\text{-}m8}\;(\text{2–8 配对}) \;>\; \mathbf{7mer\text{-}A1}\;(\text{2–7 配对} + \text{靶链 } \text{A}_1) \;>\; \mathbf{6mer}\;(\text{2–7 配对}).
$$

* **为什么不能闭着眼用 3 个软件取交集就算完成靶基因预测？**
  1. 经典算法（`TargetScan` 偏重种子层级与跨物种分支长度保守 `PCT`、`miRanda` 偏重双链杂交自由能 $\Delta G$、`RNAhybrid`）各有偏重点——只求“只要有 `6mer` 出现”往往一搜就是数千个候选靶标，假阳性率极高；
  2. **真正可靠的证据层级需严格区分“物理结合 vs 剪切发生 vs 功能抑制”**：
     * **直接结合/切割实证**：**`AGO HITS-CLIP / CLASH`**（交联验证 AGO 结合或直接捕捉嵌合体）与 **`Degradome / PARE-seq`**（在精确剪切断点 `10|11` 位呈现 `T-plot` 单碱基尖峰，证明切割确实发生）；
     * **功能响应验证**：`mimic / inhibitor` 扰动转录组响应 + 3' UTR 荧光素酶点突变报告验证；
     * **纯生物信息前筛**：`TargetScan 8mer/7mer-m8` + 保守分且同样本真实共表达。

![miRNA 生物合成与 8mer>7mer-m8>7mer-A1>6mer 种子匹配效能及降解组 PARE T-plot 图](assets/07-04-mirna-biogenesis-and-seed-hierarchy.svg)

---

## 3. 为什么多数 `ceRNA` 网络过不了定量关？分子计量比（Stoichiometry）裁决

“竞争性内源 RNA（`ceRNA`）”假说（Salmena et al., 2011）听上去非常迷人：`lncRNA` 或 `circRNA` 与 `mRNA` 抢占同一批 `miRNA`，一旦 `lncRNA` 上调就像海绵一样吸走 `miRNA`，从而间接解放并抬高 `mRNA` 表达。**但在物理化学质量作用定律下，海绵效应受制于细胞内“可结合位点总量（Target Pool Abundance）”与“真实可及占据量”的严格约束**（Denzler et al., 2014 在真实肝细胞测出每细胞约 `1.2 × 10⁵` 拷贝 `miR-122`，要引发可检测的靶基因去抑制，新增竞争结合位点需达到约 `≥ 1.5 × 10⁵` 拷贝/细胞的同数量级！详参 [ceRNA 海绵网络计量比门槛与假阳性](../关键词库/调控与因果/ceRNA海绵网络计量比门槛与假阳性.md)）：

* **教学假设计量算例**（为清晰演示量级比例，以下采简化的假设细胞计数）：
  设某个假设细胞里特定 `miRNA` 表达为 **`10,000`–`50,000` 拷贝**、且细胞原本携带该种子位点的 `mRNA` 结合池共 **`10,000` 个结合位点**；
  * **低拷贝 `lncRNA` 典型困境**：如果一条低表达 `lncRNA` 仅带 **`1` 个**结合位点、初始丰度在 `5–15` 拷贝/细胞，即便上端数值 `15` 拷贝暴涨 `3` 倍至 `45` 拷贝，新增竞争结合位点 **`10–30` 个（上端 `30` 个）** 也仅相当于原有 `10,000` 靶池的 **`0.3%`（`30 / 10,000`）**！在缺乏额外机制支撑时极难掀起显著的整体去抑制波澜——所谓“与 mRNA 的高正相关”常常只是因为**两者共同受同一个上游转录因子或细胞比例混杂驱动**！
  * **高名义位点容量的特例解析**：神经元高表达环状 RNA **`CDR1as (ciRS-7)`** 单分子携 **`70+`** 个保守 `miR-7` 结合位点，具有较高的名义结合容量；不过学界进一步敲除与网络研究（Piwecka et al., 2017; Kleaveland et al., 2018）也表明其在体内的功能效应高度依赖物种、组织稳态与 `Cyrano–Cdr1as–miR-7` 协同调控语境，绝不可简单套用“70 个位点必然单向海绵吸附”！
* **审稿过关四条刚性门槛**：① 目标海绵分子具备合理的高绝对分子/位点当量（经数字 PCR 等绝对定量验证）；② 随 `miRNA` 与自身扰动呈现**双向可逆响应且依赖种子位点点突变拯救**；③ **`Ago2 RIP / CLIP`** 证明两者物理共定位；④ 排除共同上游转录因子或染色质邻近顺式共调控导致的伪正相关！

![ceRNA 分子计量比阈值模型：低丰度 lncRNA 无效 vs 高拷贝多位点 CDR1as 海绵及 AGO-CLIP 金字塔图](assets/07-04-cerna-stoichiometry-trap-vs-clip.svg)

---

## 4. 实战工作流模板：`cutadapt + mirdeep2 / MirGeneDB` 规范定量与差异测试

```bash
# --- 模块 A：小 RNA-seq 严谨切接头 → 在长度截断前做长度分布 QC → 再做 18–28 nt 过滤 ---
# 1. 先切除 3' 接头（仅保留含完整 3' 接头且高质量碱基；先不卡 -m/-M 截断以便核查原始碎片/tRF/piRNA 峰！）
cutadapt -a TGGAATTCTCGGGTGCCAAGG --discard-untrimmed -q 20 -j 8 \
  -o sample.adapter_trimmed.fq.gz sample_raw.fq.gz

# 2. 【关键 QC 节点】在长度截断前统计长度分布：核查 21–23 nt (动物) / 24 nt (植物) 主峰，排查 15–17 nt 降解或 30–35 nt 峰！
zcat sample.adapter_trimmed.fq.gz | awk 'NR%4==2{print length($0)}' | sort -n | uniq -c

# 3. 质控通过后，再过滤保留 18–28 nt 目标区间（若使用 4N 随机末端或 QIAseq UMI 建库，先按其专属工具剥离/合并 UMI！）
cutadapt -m 18 -M 28 -j 8 -o sample.clean.fq.gz sample.adapter_trimmed.fq.gz

# --- 模块 B：miRDeep2 对照固定版 MirGeneDB 库完成量化（切忌在 mapper.pl 重复传 -k 二次切接头！） ---
# config_samples.txt 中路径指向已完成切接头清洗的 FASTQ（-m 仅折叠合并同序列计数保存频数，不是分子 UMI 去重；Bowtie 种子默认 18 nt 零错配，加 -q 允许种子 1 错配，默认最多 5 处比对）
mapper.pl config_samples.txt -d -e -h -i -j \
  -l 18 -m -p genome_bowtie_idx -s reads_collapsed.fa -t reads_vs_genome.arf -v -o 8

# quantifier.pl 将折叠后读段重新比对到前体发卡并统计（注意：不使用 reads_vs_genome.arf 的多位置限制！务必事先核验 MirGeneDB mature/hairpin ID 一致性与 5p/3p 映射规则）
quantifier.pl -p mirgenedb_v3_hairpin.fa -m mirgenedb_v3_mature.fa \
  -r reads_collapsed.fa -t hsa -y run1
# 核查 miRNAs_expressed_all_samples_run1.csv 中各样本的原始整数计数列（切忌直接把归一化 RPM 塞入 DESeq2！）
```

---

## 5. 配套关键词与参考文献

### 本篇关联关键词卡片
* **小 RNA 与调控验证（本篇新增）**：[miRNA 定量建库偏倚与 MirGeneDB 规范](../关键词库/调控与因果/miRNA定量建库偏倚与MirGeneDB规范.md) · [miRNA 种子区匹配与降解组 PARE 验证](../关键词库/调控与因果/miRNA种子区匹配与降解组PARE验证.md) · [ceRNA 海绵网络计量比门槛与假阳性](../关键词库/调控与因果/ceRNA海绵网络计量比门槛与假阳性.md)
* **前序衔接**：[共表达网络 WGCNA 与软阈值无尺度](../关键词库/调控与因果/共表达网络WGCNA与软阈值无尺度.md) · [LFC 效应收缩与阈值检验](../关键词库/转录组与多组学/LFC效应收缩与阈值检验.md)

### 参考文献
1. **Fromm B, Domanska D, Høye E, et al. (2020).** *MirGeneDB 2.0: the metazoan microRNA complement.* Nucleic Acids Research 48(D1):D132–D141.
2. **Agarwal V, Bell GW, Nam JW, Bartel DP (2015).** *Predicting effective microRNA target sites in mammalian mRNAs.* eLife 4:e05005.
3. **Denzler R, Agarwal V, Stefano J, Bartel DP, Stoffel M (2014).** *Assessing the ceRNA hypothesis with quantitative measurements of miRNA and target abundance.* Molecular Cell 54(5):766–776.
4. **Friedländer MR, Mackowiak SD, Li N, Chen W, Rajewsky N (2012).** *miRDeep2 accurately identifies known and hundreds of novel microRNA genes in seven animal clades.* Nucleic Acids Research 40(1):37–52.
