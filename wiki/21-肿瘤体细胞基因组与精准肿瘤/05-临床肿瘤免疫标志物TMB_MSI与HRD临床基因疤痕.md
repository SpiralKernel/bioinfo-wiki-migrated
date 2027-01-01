---
title: "TMB、MSI 和 HRD 分别在描述什么？"
aliases: ["临床分子标志物：TMB、MSI 与 HRD 基因疤痕及 HRDetect"]
topic: "21-肿瘤体细胞基因组与精准肿瘤"
updated: "2027-01-01"
---

# TMB、MSI 和 HRD 分别在描述什么？

> 肿瘤突变负荷（TMB）、微卫星不稳定性（MSI）和同源重组缺陷（HRD）经常出现在同一份报告中。三项指标各有定义，不能把它们当成同一把尺子，也不能单凭其中一项推断个人疗效。

---

## 一、`TMB ≥ 10 mut/Mb` 泛癌指征：从小 `Panel` 方差到无对照污染的校准边界（图 21-05-1）

![TMB临床10 mut/Mb肿瘤突变负荷计算陷阱：Panel测序区＜1 Mb极高抽样方差、癌症热点基因人为富集推高虚值以及Tumor-Only混入私有SNP与FFPE脱氨假阳](assets/21-05-tmb-wes-vs-panel-ffpe-calibration.svg)

1. **临床标准化口径边界（FDA FoundationOneCDx `≥ 10 mutations/Mb` 指征）**
   * 计算公式看似朴素：$\text{TMB} = \frac{\text{高置信体细胞编码突变总计数}}{\text{有效高覆盖合格编码靶区总长度 (Mb)}}$；`FDA` 加速批准以 **`TMB-H ≥ 10 mut/Mb`** 作为不限癌种（Tumor-agnostic）使用帕博利珠单抗的伴随诊断标准。
2. **三个把小基因 Panel `TMB` 搞成荒谬假阳性的工程坑**
   * **“热点靶基因富集偏差（Driver Gene Enrichment Bias）”**：全外显子（`WES ~34 Mb`）均匀扫描所有基因；而一张仅覆盖 `300–500` 个核心抑癌与原癌基因的 `Panel`（约 `1.0–1.5 Mb`）里密密麻麻全是被肿瘤强力正向选择的驱动靶点（如 `TP53`, `KRAS`, `PIK3CA`）——**如果不按规范在分母中/分子里扣除已知 COSMIC 高频热点或特定癌症驱动体细胞位点再回归线性对表标定**，小 Panel 报出的 `TMB` 会比真实 `WES` 系统性偏高甚至虚越 `10 mut/Mb` 线。
   * **靶区太小导致泊松剧烈方差**：如果一个迷你 Panel 覆盖长度 **小于 `0.8–1.0 Mb`**，按照真实 `10 mut/Mb` 的泊松分布，抽样出来仅仅少 `3` 个或碰巧多 `4` 个突变就会在 `6` 到 `15` 之间剧烈跳跃。**国际 TMB 标准化联盟一致认定可靠推算 `TMB` 的最低测序编码靶区底线通常必须 `≥ 1.0–1.5 Mb`**。
   * **缺乏正常血液对照与 `FFPE` 老化**：无配对情况下遗漏私有稀有 `SNP` 会轻易叠加几颗多出计数拉爆分子，必须经严格 `PoN`、`gnomAD` 及前述方向偏倚过滤器清洗。

---

## 二、`MSIsensor` 微卫星滑脱算法与 `dMMR` 精准判定（图 21-05-2）

![MSIsensor（Niu 2014）对比配对Normal与Tumor微卫星均聚物位点重复长度分布卡方统计量判定MSI-H及同pMHC新抗原免疫响应联结](assets/21-05-msisensor-dmmr-microsatellite-instability.svg)

* **错配修复失灵（`dMMR`, Deficient Mismatch Repair）造就滑脱扩缩指纹**
  * 当 `MLH1 / MSH2 / MSH6 / PMS2` 关键蛋白因表观沉默（如启动子高甲基化）或失活突变瘫痪后，DNA 聚合酶跨过单碱基/双碱基微卫星重复序列（如 `[A]14`, `[CA]12`）产生滑动错配无法被修正，导致肿瘤体内大量位点长度向两侧散开拉长或缩短。
* **`MSIsensor` 与 `MSIsensor-pro` 原理与边界**
  * 经典 **`MSIsensor`**（Niu 等, *Bioinformatics* 2014，需配对正常对照）在全测序区域扫描成千上万个侧翼锚定稳健的微卫星微区（Microsatellite Loci），对比同患者配对正常血液 vs 肿瘤读段长度直方图，用卡方检验判出发生显著分布漂移的不稳定位点百分比（例如常规全外显子下 **`> 3.5%` 或结合 Panel 校准阈值 `≥ 10%–20%` 为 `MSI-H`**）；升级版 **`MSIsensor-pro`**（Jia 等, *Genomics, Proteomics & Bioinformatics* 2020）则进一步通过多项分布建模，除配对模式外还支持**无配对单肿瘤（Tumor-only）**样本的微卫星不稳定性检测。
  * **注意事项**：对短读长测序而言，长达 `> 25–30 bp` 的单核苷酸均聚串连完整跨越读取率极差且伴高测序聚合滑移假象；挑选有效统计微卫星位点必选局部两端侧翼清晰跨通且覆盖充足 **`10–25 bp`** 稳健重复位点。

---

## 三、`HRD` 基因组三大疤痕（`LOH + TAI + LST` ≥ `42`）与全基因组 **`HRDetect`**（图 21-05-3）

![同源重组缺陷HRD两大临床评判路径：SNP芯片/Panel三大染色体大疤痕（LOH+TAI+LST相加≥42分）vs全基因组特征综合模型HRDetect（Davies 2017）捕捉静默BRCAness](assets/21-05-hrd-loh-tai-lst-and-hrdetect-brcaness.svg)

1. **为什么光测基因序列有没有 `BRCA1 / BRCA2` 点突变会漏掉大量真正能用 `PARP` 抑制剂的患者？**
   * 因为大量卵巢癌、乳腺癌与胰腺癌并不带 `BRCA1/2` 编码点突变，它们而是通过 **`BRCA1 / RAD51C` 启动子表观高甲基化沉默** 或者其他罕见同源修复通路成员损毁进入了同源重组功能缺陷（`HRD`, BRCAness）状态；唯有检查基因组表面留下来的“历史大创伤疤痕”，才能一网打尽真正获益人群。
2. **临床标准疤痕积分 (`MyChoice` 模式：三大结构创伤相加 ≥ `42`)**
   * **全染色体杂合缺失长度计数 `HRD-LOH`**：跨度 `> 15 Mb` 但又小于整条染色体长度的 `cnLOH / 缺失` 区间总数；
   * **端粒等位不平衡 `TAI`（Telomeric Allelic Imbalance）**：从着丝粒边缘之外一路向端粒末端延伸未跨回平衡点的等位不对称区段计数；
   * **大尺度状态转换 `LST`（Large-Scale State Transitions）**：经 `≤ 3 Mb` 小碎片过滤平滑后，相邻两端均 **`≥ 10 Mb`** 且彼此呈现不同拷贝数状态跃迁的染色体断点总数；三项加权非负相加达成临床门槛 **`HRD Score ≥ 42`**（或直接伴随双等位 `BRCA1/2` 致病突变）即支持推荐 `PARP` 抑制剂靶向治疗。
3. **全基因组机器学习集大成者：`HRDetect`（Davies et al., *Nat Med* 2017）**
   * 当手头拥有 **`WGS`** 数据时，`HRDetect` 借 LASSO 逻辑回归将 6 大高维特征（**`SBS3 + SBS8` 替换谱、`ID` 微同源介导长缺失、`RS3/RS5` 重排微同源串联与分散缺失特征、外加 `HRD-LOH`**）融合成单概率预测（截断常设 `≥ 0.7`），灵敏度与对 `BRCA1/2` 缺失特异性远远碾压任何单纯小芯片疤痕算法，但需注意**纯靶向 Panel 因缺少全基因组微同源缺失与重排事件总数而无法运行标准 `HRDetect`**；且别忘了如果患者原本 `BRCA1` 失活后在顺铂治疗中又新发了 **“恢复阅读框的回复突变（Reversion Mutation）”**，旧基因组疤痕永远擦不掉却已产生临床耐药。

---

## 四、数学推导：为什么靶区 `< 0.8 Mb` 的迷你 Panel 在 `TMB = 10` 处误差大到无法定诊？

假设患者真实全外显子肿瘤突变负荷正好贴在生杀临界线之下 $\lambda = 8.0\text{ mut/Mb}$。分别评估两款不同大小商业 `Panel` 抽样捕获出来的真实泊松波动方差：
1. **迷你小面板（覆盖编码区长度 $L_1 = 0.4\text{ Mb}$）**：期望突变总计仅 $\mu_1 = 8.0 \times 0.4 = 3.2$ 枚。随机泊松标准差 $\sigma = \sqrt{3.2} \approx 1.79$ 枚，换算到 `mut/Mb` 上其仅 $\pm 1\sigma$ 波动即达 **$8.0 \pm \frac{1.79}{0.4} = 8.0 \pm 4.47\text{ mut/Mb}$**。哪怕纯靠随机抽样仅仅多抓到 `1` 颗突变（实测 $4$ 枚 → $4 / 0.4 = \mathbf{10.0}$），就立刻误跨免疫药门槛。
2. **合格临床面板（覆盖长度 $L_2 = 1.5\text{ Mb}$）**：期望突变总计 $\mu_2 = 8.0 \times 1.5 = 12.0$ 枚，换算后 $\pm 1\sigma$ 标准误迅速收窄至 **$8.0 \pm \frac{\sqrt{12}}{1.5} = 8.0 \pm 2.31\text{ mut/Mb}$**。因此国际标准化共识严令用于测算 `TMB` 的编码靶区不得窄于 **`≥ 1.0–1.5 Mb`**。

---

## 五、实战代码：`pyTMB` 校准统计、`MSIsensor-pro` 与 `scarHRD` 计算流程

```bash
# 1. pyTMB：严格按有效编码区长度、扣除热点驱动位点与私有种系过滤算临床 TMB
pyTMB.py \
  --vcf tumor.filtered.annotated.vcf.gz \
  --bed panel_coding_targets.bed \
  --dbConfig cosmic_hotspots_and_gnomad.yml \
  --minDepth 50 --minVAF 0.05 \
  --effGenomeSize 1500000 \
  --filterPolymorphic --filterNonCoding --export

# 2. MSIsensor-pro 配对模式扫描 BAM 统计微卫星漂移百分比（先 scan 参考序列建位点字典）
msisensor-pro scan -d GRCh38.fa -o hg38_ms_sites.list
msisensor-pro msi \
  -d hg38_ms_sites.list \
  -n normal.bam -t tumor.bam \
  -e targets.bed \
  -o msi_out_prefix
```

```r
# 3. R 语言运行 scarHRD 计算等位拷贝数文件（由 ASCAT/PURPLE 转换）的三大疤痕与 HRD 总和
library(scarHRD)
# seg.file 含 SampleID, Chromosome, Start, End, total_cn, A_cn, B_cn, ploidy
hrd_res <- scar_score("purple_segments_for_scarhrd.txt", reference = "grch38", seqz = FALSE)
# 输出：HRD-LOH, TAI, LST 及总和 HRD-sum (>= 42 即达标准临床疤痕阳性截断线)
```

---

## 六、临床伴随诊断三大典型冲突排查指南

| 临床检验异常冲突情形 | 最可能原因剖析 | 排查与实操建议 |
|---|---|---|
| **临床 `Panel TMB = 15 mut/Mb`，但病灶 `IHC pMMR / MSS` 且全无烟草/UV特征** | 未剔除高频驱动热点基因富集，或 `Tumor-Only + FFPE` 残留大量未滤掉的 `C>T` 与稀有 SNP | 核对 `TMB` 计算是否未去 `COSMIC` 热点、检验突变 `VAF` 是否高度聚集 `< 5%` 且呈全 `C>T` 单链 `FFPE` 伪影 |
| **患者 `BRCA1` 基因测序正常（野生型），但 `HRD Score = 58`** | 存在表观启动子高甲基化沉默 **`BRCA1` / `RAD51C`** 或下游修复基因大缺失 | 完全合理。这正是临床开展 **`LOH + TAI + LST`** 疤痕积分挖掘隐匿 **`BRCAness`** 受益者最核心的价值 |
| **初诊 `HRD = 62` 且曾经 `PARPi` 暴效，复发时切肿瘤仍测出 `HRD = 62` 但耐药** | 新发恢复阅读框的 **`BRCA1/2` 回复突变（Reversion Mutation）** | 历史永久疤痕不可逆消除；须立即测复发实时 `ctDNA` 或组织查看是否存在恢复读码框的二次移码/插入 |

---

> [!question]- 报告里一项结果和某种治疗有关，就能确定个人会获益吗？
> 人群中的关联不能保证个体结果。具体报告的含义需要结合病种、检测条件和临床资料，由诊疗团队解释。

延伸阅读　[美国国家癌症研究所关于生物标志物检测的说明](https://www.cancer.gov/about-cancer/treatment/types/biomarker-testing-cancer-treatment)

相关基础　[从六个样本读懂一张结果表](../00-公共基座/实验设计与统计基础/从六个样本读懂一张结果表.md)

## 关联关键词卡

* [肿瘤突变负荷TMB阈值10mutMb与Panel偏差校准](../关键词库/肿瘤体细胞与精准肿瘤/肿瘤突变负荷TMB阈值10mutMb与Panel偏差校准.md)
* [微卫星不稳定性MSIsensor与错配修复dMMR检测](../关键词库/肿瘤体细胞与精准肿瘤/微卫星不稳定性MSIsensor与错配修复dMMR检测.md)
* [同源重组缺陷HRD三疤痕LOH_TAI_LST与HRDetect](../关键词库/肿瘤体细胞与精准肿瘤/同源重组缺陷HRD三疤痕LOH_TAI_LST与HRDetect.md)
