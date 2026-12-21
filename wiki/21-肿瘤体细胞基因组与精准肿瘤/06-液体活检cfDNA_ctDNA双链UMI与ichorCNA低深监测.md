---
title: "液体活检：cfDNA / ctDNA 双链 UMI 与 ichorCNA 低深监测"
topic: "21-肿瘤体细胞基因组与精准肿瘤"
updated: "2026-12-20"
---

# `06｜液体活检`：`cfDNA / ctDNA` 双链 `UMI` 与 `ichorCNA` 低深监测

> **本篇定位**：抽一管外周血代替有创肿瘤穿刺做术后微小残留病灶（`MRD`）动态预警或早筛监测，是目前精准肿瘤转化最炙手可热的前沿。但血液游离 DNA（`cfDNA`）里绝大部分来自正常凋亡白细胞，肿瘤释放进去的 `ctDNA`（循环肿瘤 DNA）占比往往低至 **`0.01%–1.0%`**，早已深深淹没在常规二代测序 **`~0.1%–0.5%`** 自身碱基测错率的底座噪音里面！只有看透 **`167 bp vs 145 bp` 片段长度物理签名**、**双链分子条形码 `Duplex UMI` 误差擦除**、**克隆造血 `CHIP` 防线** 与 **超低深 `ichorCNA` 推演**，方能拿到真实可靠的临床液体信号。

---

## 一、`cfDNA` 片段组学指纹（`167 bp` vs `145 bp`）与 `CHIP` 克隆造血大坑（图 21-06-1）

![血浆cfDNA片段组学长度双模态与克隆造血CHIP陷阱：正常白细胞呈典型167 bp单个核小体主峰，肿瘤ctDNA偏短富集在~135–150 bp窗口；中老年WBC克隆造血高频带着TP53/DNMT3A必须配对白细胞血沉棕黄层PBMCs排除！](assets/21-06-cfdna-fragmentomics-167bp-vs-145bp.svg)

1. **为什么血浆里正常片断死卡 **`~167 bp`** 而 `ctDNA` 普遍偏短聚集在 **`~135–150 bp`（经典 `~145 bp`）**？**
   * 正常造血白细胞细胞核凋亡切割留下包裹严实的单个核小体核心（`~147 bp`）+ 外带 `~20 bp` 连接蛋白 H1 DNA 尾巴 = 经典的 **`167 bp`** 尖锐主峰（及 `~334 bp` 双核小体倍数阶梯）；
   * 肿瘤细胞核染色质排列疏松、表观甲基化瓦解且经历坏死快速降解时 H1 连接臂脱落被胞外核酸酶削短，于是源于肿瘤的 `ctDNA` 在插入长度分布直方图上天然左移至 **`~135–150 bp`（中心 `~145 bp`）** 且带更清晰的 **`10 bp` 核小体表面裸露周期正弦波纹**！生信在做 `In silico size selection`（虚拟片段筛选 `90–150 bp`）时能数倍无损拉高 `ctDNA` 相对富集信噪比。
2. **血浆测序最致命的误诊元凶：克隆性造血（`CHIP`, Clonal Hematopoiesis of Indeterminate Potential）**
   * 随着年龄增长（尤其 `60` 岁以上健康老人），相当比例外周血自身正常造血干细胞会出现克隆扩增，并非常频繁地带着 `DNMT3A`、`TET2`、`ASXL1` 甚至直接带有与癌症极高重名的 **`TP53`、`KRAS`、`GNAS`** 体细胞热点突变向血浆里吐 `cfDNA`！
   * **绝对硬铁律**：哪怕只做液态活检，**必须抽取同一管血离心底层白细胞血沉棕黄层（Buffy Coat / Matched `WBCs`）** 做同等深度的深度 `UMI` 测序对齐扣减——否则你会对着一个彻底术后治愈病人的血液报告惊恐宣称“出现 `TP53` 复发转移信号”，吓坏临床！

---

## 二、突破千分之几测序错误壁垒：`Duplex UMI` 双链一致性纠错（图 21-06-2）

![Duplex UMI双链唯一分子标识符对比单链SSCS：只有当来自原始双螺旋Watson正链与Crick反链的两个独立SSCS家族均在同位点支持同一碱基，方可宣判真肿瘤突变将假错率降至<10^-5至10^-6](assets/21-06-duplex-umi-error-suppression-ultralow-vaf.svg)

| 分子纠错层级 | 测序误差本底（Per Base Error） | 原理与无法越过的致命漏洞 |
|---|---|---|
| **常规不带 `UMI` 深度测序** | **`~10⁻³` (`0.1%–0.5%`)** | 根本区分不开“高精测序机器随机错 read”与“真在 `0.2% VAF` 游荡的早期肿瘤突变”！ |
| **单链 `SSCS` (`Single-Strand Consensus`)** | `~10⁻⁴` | 同一个分子扩增族全源于同一条原本就已经发生了 `FFPE` 或超声提取 **单链化学损伤（如 `C>T` 或 `8-oxoG`）的模板单链**，再怎么聚合成家族，它依然整族整齐携带这颗单链造假错读！ |
| **双链一致 **`DCS` (`Duplex Consensus / Schmitt 2012`)** | **`< 10⁻⁵ – 10⁻⁶`** | 借助在分子两端各带 Y 型随机双链标签（分别标记双螺旋的 **α 正反互配链** 与 **β 正反互配链**）；**唯有在原双螺旋互补两条独立亲本单链衍生出的两个 `SSCS` 家族均给出互补匹配的完全相同碱基变化**，方确认为物理真突变——彻底清零一切体外单链损伤与早期聚合酶打滑错！ |

* **极速工程提示**：`Duplex Sequencing` 需要极高建库原始测序深度冗余（常要求平均每个双链家族收集 ≥ `2–3` 条正向配链 + ≥ `2–3` 条反向配链，总原始测序投入高达几万×深度），故多专用于精选百来个肿瘤特异个体追踪面板（如 `MRD` 肿瘤知情个性化跟踪 `Tumor-informed MRD`），把单分子检出下限直推到 **`0.01% (10⁻⁴)` 甚至更低**！

---

## 三、`ichorCNA`：`0.1×` 超低深度全基因组无先验追踪肿瘤比例与 `MRD`（图 21-06-3）

![ichorCNA（Adalsteinsson, Nat Commun 2017）在仅0.1x浅覆盖ULP-WGS水平下通过全基因组1 Mb大窗口HMM联合建模GC/Mappability校准定量肿瘤组分与SCNAs动态追踪](assets/21-06-ichorcna-ulpwgs-tumor-fraction-monitoring.svg)

1. **既不知情原发突变，也不用花大价钱测深靶区：超低通全基因组 `ULP-WGS` (`~0.1×`)**
   * 当手头有一大批随访血浆、连原发灶组织都弄丢了或者只需廉价普查全群中晚期患者治疗耐药动态负荷时，**`ichorCNA`（Adalsteinsson et al., *Nat Commun* 2017）** 直接利用仅仅 **`0.1×`** 超低通量全基因组测序数据（仅几十元级别浅测算几百万条 Reads！）定量血浆 **肿瘤组分（`Tumor Fraction, TFx`）** 与宏观全基因组大块拷贝数变异（`SCNAs`）。
2. **数理运行逻辑与定量界限**
   * 把人全基因组划成约 `~2,500` 个 **`1 Mb`** 大尺分箱（Bins），先用局部加权 `LOESS` 洗净极端 GC 含量、可映射性（Mappability）及正常参考血浆池偏斜；
   * 随后运行结合全基因组肿瘤纯度（此处即 `TFx`）、各区段离散整数拷数态及次克隆状态概率的多状态 **隐马尔可夫模型（`HMM`）** 求解联合最大后验估计。
   * **可信下限物理红线**：`ichorCNA` 对 **较高 `TFx`（稳健检出界线通常约 `≥ 3%` 肿瘤血浆占比）** 精准度极其惊人且成本低至极致；但若面对 **早期术后 `MRD` 微残病变（`TFx < 0.5%–1%`）**，仅凭 `0.1×` `CNV` 大箱方差完全无法把 `0.2%` 与零肿瘤背景区分开——此时必须切回前面 **个体定制肿瘤知情 `Tumor-informed Duplex UMI` 超高敏追踪** 或片段组特征增强联合模型！

---

## 四、量化对比算例：为什么监测 `0.02% VAF` 需要 `Tumor-informed Duplex UMI` 与多点聚合？

设一位肺癌患者接受根治手术后，血浆剩余游离总模板容量为 `30 ng cfDNA`（约等价 **`9,000` 个单倍体基因组拷贝**，即每个常染色体位点约含 `9,000` 条物理双链模板分子）。如果此时体内微小残留病灶 `MRD` 释放率为 `VAF = 0.02%`（即千分之 `0.2`），那么：
1. **单盯 `1` 个 `EGFR L858R` 位点追踪**：该试管中真正含有该突变分子的物理拷贝期望值仅 $9000 \times 0.0002 = \mathbf{1.8}$ 条双链；按文库建库转化率 `50%` 折半后（有效双链深度约 `4,500×`），实际仅剩 **`0.9` 条可用双链**！按泊松公式，零检出概率高达 $\Pr(K=0) = e^{-0.9} \approx \mathbf{40.7\%}$，单靠单一基因非常容易因为采样零掉落导致假阴性！
2. **定制 `30` 个主干 `Clonal` 突变的 `Tumor-informed Duplex UMI` 面板**：全盘同时捕获 $30$ 个独立突变位点，总体有效期望突变分子数跃升至 $30 \times 0.9 = \mathbf{27}$ 条（零检出概率骤降至 $e^{-27} < 10^{-11}$）；且由于 **`Duplex Consensus (DCS)`** 将每个单碱基背景假错压低至 $p_{\text{err}} \approx 10^{-6}$ 量级，按有效双链深度 `4,500×` 折算，全盘总期望背景假错仅 $30 \times 4500 \times 10^{-6} = \mathbf{0.135}$（约 **`0.14`** 枚）！只需跨面板检出 `≥ 2` 个位点有双链一致性支持即实现极高特异度与接近 `> 99%` 灵敏度的 `MRD` 复发锁定！

---

## 五、实战代码流程：`fgbio Duplex UMI` 双链一致性纠错与 `ichorCNA` 运行命令

```bash
# 1. fgbio 标准双链一致性纠错流水线（GroupReadsByUmi --strategy=Paired 构建 αβ/βα 双链簇）
fgbio GroupReadsByUmi \
  --input=aligned_with_umi.bam --output=grouped.bam \
  --strategy=Paired --edits=1 --min-map-q=20

# 2. 分别提取正链/反链单链簇后交叉整合输出 Duplex Consensus Read（每侧至少保留 2 条支持 reads）
fgbio CallDuplexConsensusReads \
  --input=grouped.bam --output=duplex_unmapped.bam \
  --min-reads=2 2 --min-input-base-quality=20

# 3. 过滤严苛 Duplex 参数：至少双向各有支持且最大端错率控制（随后再重新 BWA 比对调用 Vardict/Mutect2）
fgbio FilterConsensusReads \
  --input=duplex_unmapped.bam --output=duplex_filtered.bam \
  --ref=GRCh38.fa --min-reads=4 2 2 --max-base-error-rate=0.05
```

```bash
# 4. 仅 ~0.1× 超低深度全基因组运行 ichorCNA 提取全基因组拷贝段及血浆肿瘤占比 TFx
readCounter --window 1000000 --quality 20 --chromosome "chr1..chr22,chrX" \
  cfdna_ulpwgs.bam > cfdna.1Mb.wig

Rscript runIchorCNA.R \
  --id patient_cfdna --WIG cfdna.1Mb.wig --ploidy "c(2,3)" \
  --normal "c(0.5,0.6,0.7,0.8,0.9,0.95)" --maxCN 5 \
  --gcWig gc_hg38_1000kb.wig --mapWig map_hg38_1000kb.wig \
  --normalPanel matched_healthy_cfdna_pon_1Mb.rds \
  --outDir ichorcna_out/
```

---

## 六、液体活检高频报错与陷阱自查表

| 临床/生信警报信号 | 根因排查 | 对策方案 |
|---|---|---|
| **血浆现高 `VAF` 经典突变（如 `TP53` 或 `DNMT3A`）且患者影像一切完好** | 源自患者正常衰老干细胞的 **克隆造血 `CHIP` 污染**，而非肿瘤释放 | **务必调看同管配对白细胞 (`Buffy Coat WBCs`) 的 `Duplex UMI` 测序结果**，同源存在者果断剔除！ |
| **`cfDNA` 插入长度分布峰右漂出现大量 `> 300–1000 bp` 基因组高分子长拖尾** | 采血普通管静置过久发生体外白细胞破裂溶血，污染稀释了微弱 `ctDNA` | 检查 `167 bp` 主峰外 `> 300 bp` 占比；临床采血务必使用 `Streck` 游离管并在 `2–4 小时` 内双离心分离血浆 |
| **`Duplex` 有效家庭转化率极低（大部分 UMI 仅落单半链）** | 原始测序覆盖冗余不够，或接头连接效率过低丢失了互补反链 | 确保 `cfDNA` 起始量（至少 `20–30 ng`），并维持原始测序比最终折叠高 `5–10×`（Family Size ≥ `2+2`） |

---

## 关联关键词卡

* [游离肿瘤ctDNA片段组学167bp核小体与CH突变陷阱](../关键词库/肿瘤体细胞与精准肿瘤/游离肿瘤ctDNA片段组学167bp核小体与CH突变陷阱.md)
* [超低频纠错双链Duplex_UMI压低测序误差至十万分之一](../关键词库/肿瘤体细胞与精准肿瘤/超低频纠错双链Duplex_UMI压低测序误差至十万分之一.md)
* [超低深液体活检ichorCNA监测肿瘤组分与MRD追踪](../关键词库/肿瘤体细胞与精准肿瘤/超低深液体活检ichorCNA监测肿瘤组分与MRD追踪.md)
