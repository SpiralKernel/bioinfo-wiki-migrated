# 06｜T2T 参考迁移 `LiftOver` 陷阱与 `SV-eQTL / 图 GWAS` 闭环

> **本篇定位**：当所有前沿文献都切到 `T2T-CHM13v2.0` 或全新多品种图泛基因组坐标，而你手上依然握着海量遗留在 `GRCh38 / hg19` 或老版本作物基因组上的历史 GWAS/QTL 结果时，“跨参考基因组坐标迁移（`LiftOver`）”与“升级版图结构 GWAS / `SV-eQTL` 关联分析”成为衔接历史遗产与现代精准发现的最后一关。本章揭露盲目 `LiftOver` 制造的分裂断链和等位翻转陷阱，并总结 T2T 至图泛基因组全链路工程审计铁律。
>
> **前置衔接**：GWAS 混合模型、精细定位与 `eQTL` 共定位基础详见[专题三第 02–05 篇](../03-GWAS与Post-GWAS/05-分子QTL共定位SMR与TWAS机制整合.md)；单倍型分相与泛基因组基石见本专题[第 01 与第 05 篇](05-泛基因组图比对基因分型PanGenie与PAV统计.md)。

---

## 一、`GRCh38 ↔ CHM13` 坐标迁移陷阱：`UCSC liftOver` vs `Liftoff` 与盲搬 GWAS 隐患

在人类或农作物跨参考版本转移数据时，绝大多数人习惯直接下载一个 `.chain` 文件运行 `UCSC liftOver`，把旧版位置一键替换成新版就大功告成——但在跨越由 `GRCh38` 到 `CHM13` 这样涉及两百兆新生结构与改正数千处虚假片段倒位/重复塌陷的大跨度切换时，至少存在四大致命陷阱（图 12-06-1）：

![GRCh38与CHM13跨版本LiftOver分裂倒位风险与等位基因正负链校验对比](assets/12-06-grch38-chm13-liftover-pitfalls.svg)

1. **`UCSC liftOver` 遭遇结构分裂（Split / Deleted / Duplicated）**：
   * 当 `GRCh38` 某处原本是人为误拼或仅包含 1 份塌陷的复制片段、而 `T2T-CHM13` 将其准确展开为 3 份倒位多拷贝时，短窗口 BED 区域往往发生 **`Split in new`（被拆断丢弃）** 或 `Duplicated in new`（多重映射）；**千万别把被 `liftOver` 无声放进 `unMapped` 的重要区域误以为“生物上消失了”**；
   * 转移**基因注释区间（GTF / GFF3）**时，请**彻底抛弃零散坐标块逐行搬家的 `UCSC liftOver`**，改用基于 `minimap2` 整段外显子共线重构并严格验证保留编码框完整性与剪接边界的 **`Liftoff`**（或 `halLiftover` 从全基因组比对抽取）；
2. **严禁对历史 GWAS Summary Statistics 只改 `CHR/POS` 却不核验 `REF/ALT` 翻转与 `LD`！**
   * 若迁移区域在新版参考基因组中恰好属于一段纠偏修正过来的**反向倒位（Strand flip）**或**参考等位交换（Reference/Alternate swap，`GRCh38` 是 `A` 而 `CHM13` 恰好带的是常见 `G`）**：直接拷贝原有的 `BETA` 正负号会让顺式调控效果全数颠倒 180°！
   * 每次把变异迁移到新版参考后，必须**用新版本 `.fa` 重新提取比对 `REF` 碱基、精准核查与翻转 `BETA / Z-score` 符号**，若涉及精细定位（如 `SuSiE`），更禁止把旧版 `GRCh38` 的 `LD` 矩阵直接配到新版重映射变异坐标上——高关联区域最可靠做法是直接在 `CHM13` 或泛基因组图上以原生 `FASTQ/CRAM` 重新比对调用变异。

---

## 二、`SV-eQTL` 与泛基因组图 GWAS：打捞“缺失遗传力”

常规 GWAS（见专题三）盯着千篇一律的双等位短 SNP 阵列与二代读段位点。但大量物种（特别是水稻、玉米、番茄、猪等强育种驯化体及人类复杂免疫适应区）真正决定抗病性、产质量与人类疾病易感性的，往往隐藏在大尺度 **结构变异（SV）、多等位可变串联重复（VNTR）与转座子（TE）插入引起的调控重写** 中（图 12-06-2）：

![结构变异SV-eQTL与泛基因组图GWAS突破传统SNP标签盲区捕获缺失遗传力](assets/12-06-sv-eqtl-and-graph-gwas-heritability.svg)

1. **为什么传统 SNP-GWAS 经常抓不到真正的强致病/抗逆 SV 信号？**
   * **不完全连锁不平衡（Low LD tagging）**：特别是多等位复制拷贝（如同一位点在群体中有 `2, 4, 7, 11` 份拷贝）或反复在独立分支中多次独立跳跃插入的年轻转座子，**往往无法被附近任何单个两态 SNP（`0/1`）以高 $r^2$ 标签代表**，导致 SNP 检验信号极其平淡甚至漏检；
2. **现代泛基因组关联两条突破路线**：
   * **路径 A：三代锚定 + `PanGenie` 群体分型后做 `SV-GWAS / SV-eQTL`**：将已精准解析的分相 `DEL / INS / INV / CNV` 当作候选分子标记直接并入 `GCTA / GEMMA / MatrixEQTL` 混合线性模型检验，常见结构变异解释表型方差或顺式表达变异的比例（例如作物群体 `SV-eQTL`）往往显著高于周边普通单碱基标签；
   * **路径 B：无参照“节点覆盖深度 / 气泡单倍型轨迹 / `k-mer` GWAS”**：跳过把变异压扁进线性 VCF 时的复杂多态分解失真，直接将泛基因组图谱上的各特异路径/特异节点携带矩阵或单倍型共享 $k$-mer 投入混合模型（LMM 控制亲缘 Kinship），不仅避免“多重共线性复分解漏算”，更连复杂非线性超变免疫岛也能一步关联检验。

---

## 三、T2T 组装至图泛基因组全链路工程总审清单（Audit Pipeline）

将专题十二全部 6 篇关键质量门槛与工程红线收敛为一张可复核的上线检查闭环（图 12-06-3）：

![T2T超长组装质控、表观修饰解码至泛基因组图构建分析全链路总审计关口](assets/12-06-t2t-pangenome-qc-audit-pipeline.svg)

- [ ] **组装与端粒连续性（Ch 01）**：报告是否已清楚注明 `HiFi + ONT UL + Hi-C/Trio` 深度配比；是否核实 `Ns = 0` 且依托 `tidk` 确认目标染色体双端完整存在规范定向端粒基序；`yak / Merqury` 检查 `Switch Error` 与 **`Hamming Error` 均严控在合理低阈值（`< 1%`）**，排除半条染色体大翻车。
- [ ] **抛光与着丝粒结构防伪（Ch 02）**：严防直接跑未加 $k$-mer 限制的常规 `Illumina` 短读长抛光摧毁 `rDNA / HOR`；必须同时公布 **`Merqury QV`（建议 `≥ 50`）**、**`Flagger`** 检测到的 `Collapsed / False duplicated` 异常占比，以及 **`StainedGlass` / `HumAS-HMMER`** 对活跃着丝粒一致性连续图的检验结果。
- [ ] **原生表观组防丢标签与假阳对照（Ch 03）**：确认 `FASTQ ↔ BAM` 转换过程中全链保留了 **`MM / ML`**（`-T "*"` 与 `minimap2 -y`）；分拆 **`5mC` 与 `5hmC`** 统计；在极低丰度非典型修饰（如 `6mA` 或 `Fiber-seq` 足迹阈值校准）下挂载 **WGA 无修饰阴性对照** 扣除平台背景错报。
- [ ] **图泛基因组架构与无偏分型（Ch 04–05）**：明确报告选型 **`Minigraph-Cactus`（DAG 参考锚定）vs `PGGB`（全对全有环无偏）** 及 `rGFA / GAF` 处理边界；若报告种群 **`PAV` 与 Heaps 曲线**，必须通过 **`Liftoff` 反向重投射与原始读段深度交集检验**彻底排除纯基因结构漏注造成的假缺失。
- [ ] **参考版本迁移严守链向与 LD 对齐（Ch 06）**：绝不直接搬运旧版坐标的 GWAS 统计方向；所有 `GRCh38 ↔ CHM13` 迁移变异必重验参考碱基、`REF/ALT` 翻转与区域完整性。

---

## 四、跨参考坐标安全迁移与 `SV-eQTL` 关联实战工作流模板

```bash
# 1. 区间 BED 迁移（显式保留并审计 unMapped 丢失清单，绝不静默忽略）
liftOver grch38_peaks.bed grch38ToChm13v2.over.chain.gz \
  chm13_peaks.bed chm13_unmapped.bed -minMatch=0.95
wc -l grch38_peaks.bed chm13_peaks.bed chm13_unmapped.bed

# 2. 基因注释 GTF/GFF3 迁移：放弃逐行 liftOver，改用 Liftoff 完整保留外显子共线与编码框
liftoff -g gencode.v44.gtf -o chm13_lifted.gtf \
  -polish -copies -p 16 T2T_CHM13v2.0.fa GRCh38.fa

# 3. 变异 VCF 迁移：使用 bcftools +liftover 自动校验参考碱基、反向互补与 REF/ALT 交换（INFO/SWAP）
bcftools +liftover input_grch38.vcf.gz -Ou -- \
  -s GRCh38.fa -f T2T_CHM13v2.0.fa -c grch38ToChm13v2.over.chain.gz \
  --reject rejected_variants.vcf.gz \
  | bcftools sort -Oz -o lifted_chm13.vcf.gz
tabix -p vcf lifted_chm13.vcf.gz

# 4. 基于 PanGenie / SVIM-asm 分型结果运行顺式 SV-eQTL 关联（tensorQTL）
plink2 --vcf cohort_sv_phased.vcf.gz --maf 0.01 --make-bed --out cohort_sv_plink
python3 -m tensorqtl cohort_sv_plink expr_norm.bed.gz sv_eqtl_cis \
  --covariates covariates.txt --mode cis --window 1000000
```

```python
import pandas as pd
import pysam

# 5. 历史 GWAS Summary Statistics 迁移后强制核验 REF/ALT 与 BETA 符号翻转
comp = str.maketrans("ACGT", "TGCA")
revcomp = lambda seq: seq.translate(comp)[::-1]
fasta = pysam.FastaFile("T2T_CHM13v2.0.fa")
gwas = pd.read_csv("gwas_lifted_chm13.tsv", sep="\t")  # 含 CHR, POS, REF, ALT, BETA

actions, new_beta = [], []
for row in gwas.itertuples(index=False):
    ref, alt = row.REF.upper(), row.ALT.upper()
    new_ref = fasta.fetch(str(row.CHR), int(row.POS) - 1, int(row.POS) - 1 + len(ref)).upper()
    # 回文 SNP（A/T 或 C/G）无法仅靠碱基区分正负链翻转，必须显式剔除或借助等位频率复核
    if len(ref) == 1 and len(alt) == 1 and {ref, alt} in ({"A", "T"}, {"C", "G"}):
        actions.append("DROP_PALINDROMIC"); new_beta.append(float("nan"))
    elif new_ref == ref:
        actions.append("KEEP"); new_beta.append(row.BETA)
    elif new_ref == alt:
        actions.append("SWAP_FLIP_BETA"); new_beta.append(-row.BETA)
    elif new_ref == revcomp(ref):
        actions.append("STRAND_COMP_KEEP"); new_beta.append(row.BETA)
    elif new_ref == revcomp(alt):
        actions.append("STRAND_COMP_SWAP_FLIP_BETA"); new_beta.append(-row.BETA)
    else:
        actions.append("MISMATCH_DROP"); new_beta.append(float("nan"))

gwas["liftover_audit"], gwas["BETA_aligned"] = actions, new_beta
print(gwas["liftover_audit"].value_counts())
```

---

## 五、参考迁移与 `SV-eQTL` / 图 GWAS 常见排障自查表

| 异常表现 | 底层原因剖析 | 排查与纠正举措 |
|---|---|---|
| **`UCSC liftOver` 后大量编码外显子或重复区 GWAS 峰值消失** | 新版 `CHM13` 展开了原 `GRCh38` 塌陷或误拼区域，导致单段坐标分裂落入 `unMapped`（`Split / Duplicated`） | 基因注释改用 `Liftoff`；对高价值丢失区域检查 `unMapped` 原因，必要时拿原始 `FASTQ/CRAM` 直接回帖 `CHM13` 重检 |
| **迁移后局部区域 GWAS 效应 `BETA / Z` 与 eQTL 方向整体反号** | 该区在两版参考间发生倒位纠偏或 `REF/ALT` 参考等位基因互换，但仅替换了坐标未翻转效应符号 | 使用 `bcftools +liftover` 并按新版 `.fa` 逐位点核对 `REF/ALT` 与链向，发生 `SWAP` 时严格取反 `BETA/Z`，回文位点单独审慎过滤 |
| **把 `CHM13` 重映射汇总统计配 `GRCh38` 旧版 `LD` 跑 `SuSiE` 报发散或假双信号** | 跨参考结构重排与倒位使新旧版本局部连锁不平衡矩阵结构不再匹配，破坏精细定位二次型一致性 | 严禁混用跨版本 `LD` 矩阵；精细定位必须使用与新参考坐标同源比对人群计算出的匹配 `LD` 面板 |
| **多等位 `VNTR / CNV` 强行编码成二等位标记导致 `SV-eQTL` 效能骤降** | 具有 `2/4/7/11` 等连续拷贝态的复杂变异被二值化压扁，丢失了剂量线性效应信息 | 保留真实拷贝数剂量矩阵或泛基因组图路径/节点深度特征进入 LMM / `tensorQTL`，避免机械二等位拆解失真 |

---

## 延伸阅读与参考文献

* **本篇新增关键词卡片**：
  * [参考迁移 GRCh38 与 CHM13 的 LiftOver 分裂陷阱](../关键词库/T2T与泛基因组/参考迁移GRCh38与CHM13的LiftOver分裂陷阱.md)
  * [结构变异 SV_eQTL 与泛基因组图 GWAS 关联](../关键词库/T2T与泛基因组/结构变异SV_eQTL与泛基因组图GWAS关联.md)
  * [T2T 泛基因组工程闭环与跨版本复现审计](../关键词库/T2T与泛基因组/T2T泛基因组工程闭环与跨版本复现审计.md)
* **核心文献**：
  1. **Nurk S, Koren S, Rhie A, et al. (2022).** *The complete sequence of a human genome.* Science 376:44–53.
  2. **Shumate A, Salzberg SL (2021).** *Liftoff: accurate mapping of gene annotations.* Bioinformatics 37:1639–1643.
  3. **Ebler J, Ebert P, Clarke WE, et al. (2022).** *Pangenome-based genome inference allows efficient and accurate genotyping across a wide spectrum of variant classes.* Nature Genetics 54:518–525.
  4. **Liao WW, Asri M, Ebler J, et al. (2023).** *A draft human pangenome reference.* Nature 617:312–324.
