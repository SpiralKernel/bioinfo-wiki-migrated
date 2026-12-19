---
title: "06. 候选靶基因映射、基因集富集、LDSC 与多基因风险评分"
topic: "03-GWAS与Post-GWAS"
order: 6
depth: "原理与实战工作流（含完整手算推导）"
prerequisites: ["04. 条件独立分解与贝叶斯精细定位（COJO 与 SuSiE）", "05. 分子 QTL、贝叶斯共定位（coloc）与 SMR / TWAS 整合"]
updated: "2026-12-14"
---

# 06. 候选靶基因映射、基因集富集、LDSC 与多基因风险评分

> **本篇定位**：本篇为专题三收官篇，打通 Post-GWAS 最后三步工程与全局量化：**① 如何把精确可信集合映射成靠谱候选靶基因并做经 LD/基因长度校正的基因集富集（`MAGMA`）？② 如何用 `LDSC` 截距拆解“真多基因遗传力”vs“群体分层混杂”并估算跨性状遗传相关 $r_g$？③ 如何把全基因组千万微效信息收拢为个体多基因风险评分（`PRS`），并严防样本泄漏与跨祖源暴跌？**
> **读完你将能**：① 手算 `0-based [a,b)` vs `1-based [s,e]` 区间重叠、基因体距离 vs TSS 距离分歧（`pos=900` 时体最近选 A 而 TSS 最近选 B）与负链方向反转；② 理解多对多注释行数膨胀陷阱与 `Open Targets L2G / ABC` 多维整合，分清 `MAGMA` 广义最小二乘竞争回归与简单超几何 `ORA` 差别；③ 从 `LDSC` 回归方程 $\mathrm{E}[\chi^2_j] \approx 1 + Na + \frac{Nh^2}{M}\ell_j$ 区分斜率（$h^2$）与截距（混杂），用 `(Intercept - 1)/(mean(χ²) - 1)` 算衰减比并辨析 $r_g$ 与 $r_P$；④ 对比 `C+T` 与 **`PRS-CS / LDpred2`** 贝叶斯 LD 收缩家族，严格隔离 Base / Tuning / Test 样本与理解跨祖源迁移衰减。

---

## 引言：把局部散点升级到基因、通路与全局遗传架构

经过前五篇的洗礼，你的手里通常会有两类产出的结果：
* 一份**精细定位后的局部位点清单**：需要交给生物学家决定先敲除哪个基因、或者放进 KEGG/GO 通路富集讲出系统故事；
* 一份**覆盖全基因组的数百万行汇总统计量**：不仅能看 Top 峰，还能一次性反演出整张基因组的狭义 SNP 遗传力 $h^2_{\text{SNP}}$、它与另一性状有多大共遗传基础 $r_g$，甚至拿去给独立新队列个体打分预测疾病风险或表型遗传倾向（`PRS`）。

但这最后一步恰恰也是论文最容易“用错分母与坐标、悄悄跨界”的收尾战场。

---

## 1. 候选靶基因映射：坐标基准、最近口径与综合优先级

### 1.1 `0-based` vs `1-based` 坐标与“最近基因”的两种答案

把变异 `POS` 贴到 `GFF3 / GTF / BED` 上，最隐蔽的 bug 往往出在基准差和距离定义（详参 [靶基因映射与坐标区间重叠](../关键词库/GWAS与Post-GWAS/靶基因映射与坐标区间重叠.md)）：

1. **坐标基准差 1 bp**：`BED` 为 **0 基半开区间 $[a, b)$**（长 $b-a$），而 `VCF / GFF3 / GTF` 为 **1 基闭区间 $[s, e]$**（长 $e-s+1$；其中 `VCF` 单点 SNP 为 $[POS, POS]$，短 `Indel` 按 `REF` 等位跨度占据 1 基闭区间 $[POS, POS + \text{len}(\text{REF}) - 1]$，而象征性 SV 需读取 `INFO/END`）。比如 1 基的 `101–200` 在 BED 里必须写作 **`[100, 200)`**（两半开区间重叠长 $L = \max\{0, \min(b,d) - \max(a,c)\}$，故 `[10, 20)` 与 `[15, 25)` 重叠 `5 bp`，而 `[10, 20)` 与 `[20, 30)` 只是紧挨着，重叠 `0 bp`）。
2. **“最近基因（Nearest Gene）”在基因体和 TSS 上给出相反冠军！**
   设查询位点位于 `pos = 900`，正链上相邻有两个基因：基因 A（覆盖 `0–1000`，TSS=0），基因 B（起始 `1200`，TSS=1200）。
   * 按**基因体最短距离（如 `bedtools closest -d` 附带的距离列）**：位点 900 落在 A 内部，故距 A 距离为 **`0`**、距 B 为 `300` $\implies$ 最近基因是 **A**；
   * 按**转录起始位点（TSS）距离**：距 A 的 TSS 为 `900`、距 B 的 TSS 仅 **`300`** $\implies$ 最近基因瞬间变成了 **B**！
   此外**负链基因的 TSS 位于坐标较大的一端（以 1 基坐标表示为 $e$，对应 0 基 BED 碱基 `[e-1, e)`）**，距 TSS 下游偏移在正链算 $x - t$，在负链必须反向算 **$t - x$**——绝不能默认把基因最小值 `start` 当成所有基因的启动子！

![区间重叠最近基因双口径分歧与靶基因整合优先级](assets/03-06-coordinate-mapping-and-l2g.svg)

### 1.2 从单纯“距离最近”走向多维靶基因证据金字塔

* **一对多映射行膨胀陷阱**：1 个变异映射 2 个转录本 × 3 条通路注释 = 表中变成 6 行！如果直接拿 `nrow` 或做去重前统计候选变异数/显著百分比，数字直接膨胀好几倍。必须严格区分**独特变异数、独特区域（Locus）数、变异–基因连接对数、独特基因数**四个统计分母。
* **超越最近基因（`L2G / Open Targets / ABC` 思想）**：多个已验证位点统计表明，**相当一部分 GWAS 因果调控靶基因并不是物理距离最近的那个基因**（远端增强子经常跨越一两个无辜近邻去激活几百 kb 外的启动子）。现代优先排序应当联合以下四维证据构建权重特征（如 `Open Targets L2G` 会联合全部可得特征按位点打分，各层相对重要度随具体基因座、组织与模型注释可得性变化，而非死板的唯一顺位）：
  1. 精细定位可信集合内落入**编码后果（Missense / pLoF / 剪接区）**的变异（权重最高）；
  2. 高置信 **`coloc`（$PP.H_4 > 0.8$）或 `SMR/HEIDI` 共定位指向的顺式 eQTL/sQTL 基因**；
  3. 匹配目标组织/细胞类型的 **`Hi-C` / 染色质三维接触或增强子活动–接触（`ABC`）模型**联系到的启动子；
  4. **到基因体 / TSS 的物理距离与所在区间可信集合覆盖**。

---

## 2. 基因级与通路富集分析：`MAGMA` 为什么优于“贴名单跑 ORA”？

拿到 200 个显著峰里的最近基因，直接塞进在线网页工具跑超几何检验（ORA），几乎必定踩中三颗统计地雷：
1. **长基因先天占尽便宜**：神经发育或离子通道基因动辄跨越几百 kb 甚至数 Mb，含有上千个 SNP，哪怕全基因组随机撒盐它都比仅长 3 kb 的基因更容易落入显著峰里（即强烈**基因长度与标记密度偏倚**）！
2. **局部 LD 串联基因簇重复计票**：人类 `HLA` 区域或某些嗅觉受体簇上几十个基因紧密排在一起共享同一块巨大 LD 峰，放进 ORA 立刻让整个“免疫或嗅觉通路”飙出极端虚高 $P$ 值；
3. **通路数据库高度重叠**：GO 和 KEGG 中同一核心基因簇往往同时挂在 10 个名称相似的子条目里，输出 30 条富集通路未必对应 30 种独立生物过程。

**标准解决方案：`MAGMA`（de Leeuw et al., 2015）** 两步广义线性模型框架：
* **Step 1（基因级聚合 $P$ 值）**：先利用参考 LD 矩阵估算同一基因窗口内所有 SNP 的相关结构，将整段关联转换成**充分考虑了本地 LD 冗余与基因长度的单一基因级统计量**；
* **Step 2（基因集竞争性回归）**：在全基因组基因空间（而非仅仅显著名单）上通过广义最小二乘（GLS）拟合基因级 $Z$ 分数，直接**把参考 LD 推导出的邻近基因间相关性纳入误差协方差矩阵去共线**，并同时校正**基因长度（SNP 数）、SNP 密度与逆次要等位计数（`1/MAC`）**及样本量效应，严格检验“目标通路内部基因关联度是否显著超出剩余全基因组基因平均水平”（Competitive test）。

---

## 3. 全局遗传架构：`LDSC` 截距拆解 $h^2_{\text{SNP}}$ 与遗传相关 $r_g$

### 3.1 从 $\chi^2_j$ 对 LD Score 回归拆开“信号斜率”与“混杂截距”

Bulik-Sullivan 等（2015）推导出了群体遗传汇总统计最美妙的线性关系式之一——**LD Score 回归（`LDSC`）**（详见 [LDSC 截距遗传力与遗传相关](../关键词库/GWAS与Post-GWAS/LDSC截距遗传力与遗传相关.md)）：对第 $j$ 个常见 SNP，先计算它与周围区域内所有 SNP 的相关平方和（即 LD Score $\ell_j = \sum_k r_{jk}^2$），则其单变量 GWAS 卡方统计量期望满足：

$$
\mathrm{E}[\chi^2_j] \approx 1 + N a + \frac{N h^2_{\text{SNP}}}{M} \ell_j.
$$

直觉惊人地清晰：**一个真因果变异通过 LD 给周围邻居传信号，与它连锁的伙伴越多（$\ell_j$ 越大），它本身带着的卡方期望就成比例越高；而在“混杂膨胀与 LD Score $\ell_j$ 无关且参考 LD 模型匹配”的标准假设下，非多基因混杂主要抬高截距（注：若存在与 LD 结构相关的群体分层或参考 LD/多基因架构严重失配，斜率与截距均会发生偏倚）！** 对 $\chi^2_j \sim \ell_j$ 做加权线性回归后：
* **回归斜率（$\propto h^2_{\text{SNP}}$）**：估算当前常见标记面板捕获的总多基因狭义遗传力；
* **回归截距（$1 + N a$）**：衡量模型框架下的非多基因基线膨胀！如果一个 50 万人 GWAS 算出 $\lambda_{GC} = 1.35$、全基因组平均卡方 $\overline{\chi^2} = 1.40$，而 `LDSC Intercept = 1.02`（极其贴近 1），这就说明那 `1.35` 的抬升绝大多数来自真实的多基因架构信号（高斜率），而非失败的群体分层控制！计算规范**衰减比（Attenuation Ratio）**须用平均卡方而非中位数 $\lambda_{GC}$：$(\text{Intercept} - 1) / (\overline{\chi^2} - 1) = (1.02 - 1) / (1.40 - 1) = \mathbf{0.05}$（通常 `< 0.1` 说明混杂占比极低）。

![LDSC回归斜率遗传力与截距混杂及遗传相关概念图](assets/03-06-ldsc-intercept-and-rg.svg)

### 3.2 双性状 `LDSC` 遗传相关 $r_g$ vs 表型相关 $r_P$

如果手上有性状 1（如体重）和性状 2（如采食量）的两套独立汇总统计表，只需要把它们的 $Z$ 分数乘积对 $\ell_j$ 回归（$\mathrm{E}[Z_{1j} Z_{2j}] \approx \frac{\rho_s N_s}{\sqrt{N_1 N_2}} + \frac{\sqrt{N_1 N_2}\,\mathrm{Cov}_g}{M}\ell_j$）：
* **在 LDSC 模型成立且截距自由估计的前提下，部分重叠样本 $N_s$ 主要被双性状回归截距吸收！** 样本重叠引发的共同环境表型相关主要进入**双性状回归截距**，而斜率估算的**遗传协方差 $\mathrm{Cov}_g$ 与遗传相关 $r_g = \mathrm{Cov}_g / \sqrt{V_{g1} V_{g2}}$**（在同源参考 LD 与模型假设下）免于样本重叠直接偏倚；
* **辨析 $r_g$ 与观察表型相关 $r_P$**：在两性状共服从同尺度加性遗传+残差环境独立分解的前提下，表型相关满足 $r_P = \sqrt{h_1^2 h_2^2}\, r_g + \sqrt{(1-h_1^2)(1-h_2^2)}\, r_e$，是遗传相关和共同环境相关（$r_e$）按遗传力比例杂糅的混合体，两者甚至可以符号完全相反；此外有限小样本双性状估值 $r_g$ 在高标准误下偶有越过 $\pm 1$ 边界情况，解释必须连同 SE 一并报告，且在**极小样本（经验一般 $N < 5,000$）或极度强近交低多基因物种中 `LDSC` 稳健性会明显下滑**，此时个体层直接跑双性状 `GCTA-GREML`（`--reml-bivar`）更准确。

---

## 4. 多基因风险评分（`PRS`）：从权重收缩到跨祖源衰减

当我们想把 GWAS 发现的成千上万微效位点浓缩为个体的遗传风险/表型倾向得分（Polygenic Risk Score, PRS / PGS）$\widehat{\mathrm{PRS}}_i = \sum_{j} \hat{b}_j G_{ij}$ 时，决不能直接拿原始未收缩单标记 $\hat{\beta}_j$ 全加起来——那样会把每一条高 LD 链上的百个关联冗余全加百遍，彻底扭曲权重！（详见 [多基因风险评分 PRS 与跨祖源衰减](../关键词库/GWAS与Post-GWAS/多基因风险评分PRS与跨祖源衰减.md)）。

![PRS加权方法比较样本泄漏灾难与跨祖源衰减曲线](assets/03-06-prs-methods-and-ancestry-drop.svg)

### 4.1 `C+T` 硬截断 vs 贝叶斯 LD 联合收缩（`PRS-CS / LDpred2 / SBayesR`）

* **`C+T / P+T`（Clumping + Thresholding，如 `PRSice-2` / `plink2`）**：先按 LD 聚类保留每个局部簇唯一 Lead SNP，再尝试一串阈值（如 $P < 5\times 10^{-8}, 10^{-5}, 0.01, 0.5, 1.0$）在**独立调参验证集（Tuning / Validation set）**挑出表现最好的阈值组合，最后务必在另一套**完全独立的测试集（Held-out Test set）**报告最终准确率，避免超参数过拟合。缺点是硬丢弃同簇其余信号，对高度多基因性状预测力通常逊于全基因组贝叶斯 LD 模型。
* **现代贝叶斯 LD 联合收缩（连续收缩 `PRS-CS`、点正态/稀疏混合 `LDpred2 / SBayesR`）**：直接把参考 LD 矩阵 $R$ 纳入后验推断，联合求解所有 SNP 扣除相互 LD 共线性后的条件收缩后验效应权重（例如 `PRS-CS` 采用局部–全局连续收缩先验，而 `LDpred2` / `SBayesR` 采用多成分高斯混合稀疏先验）——既完整吸收全部连锁位点微调信息，又自动把纯噪声方向大幅压向零，是人类及大规模群体 PRS 的主流方案。

### 4.2 `PRS` 绝对不能犯的两个致死错

1. **训练集（Base GWAS）、调参集（Tuning）与最终测试集（Target Test）之间存在样本重叠或近亲！**
   只要 Target 测试队列哪怕仅有少量样本重合（甚至隐性一级亲属）同时参与了 Base GWAS 的统计计算或超参数筛选，GWAS 在这些个体身上的随机环境残差噪音就会直接泄露进 $\hat{\beta}_j$，导致评估出来的增量 $R^2$（或二分类性状的 AUC / 责任尺度 $R^2$）虚高失真！必须从源头上物理隔离发现队列、调参队列与最终测试队列（或采用免调参全自动版本如 `PRS-CS-auto` / `LDpred2-auto` 后直接在独立 Target 上验证）。
2. **跨祖源（Cross-Ancestry）迁移准确度大幅衰减**：
   在针对欧洲队列（EUR）训练的 PRS 直接迁移预测东亚（EAS）或非洲（AFR）样本的经典大规模实证基准中（如 Martin et al., 2019），**相对 $R^2$ 常观察到约 50%～75% 级别的明显衰减**（具体幅值随祖源间距、遗传结构与环境而异）。核心原因在于：① **代理 SNP 与真正因果变异之间的 LD 链条结构跨群体不同**；② **不同祖源之间的等位基因频率（MAF）与基因–环境交互（G×E）差异**——**完全是群体遗传结构与样本代表性偏差所致**！多祖源联合方法（如 `PRS-CSx`）正是利用各群体差异化的 LD 结构互补精细定位并拉平跨群体迁移表现。

---

## 5. 实战工作流模板：`MAGMA`、`LDSC` 与 `PLINK 2 / PRS`

```bash
# --- 模块 A：MAGMA 基因级聚合与通路富集（考虑基因长度与邻近 LD） ---
# 1. 将 SNP 映射到基因边界（示例上下游各扩 10 kb，注释格式参考 NCBI gene.loc）
magma --annotate window=10,10 \
  --snp-loc results/gwas_snps.pos \
  --gene-loc ref/NCBI38.gene.loc \
  --out results/magma_annot

# 2. 基于同源参考 LD 与 GWAS P 值计算校正了长度与内部 LD 的基因级统计量
magma --bfile results/ref_ld_matched \
  --pval results/gwas_for_magma.pval ncol=N \
  --gene-annot results/magma_annot.genes.annot \
  --out results/magma_gene_level

# 3. 基因集/通路竞争性回归检验（控制基因长度、SNP 密度与邻近基因相关）
#    强烈注意：.gmt 通路文件与前面 --gene-loc 必须使用完全一致的基因 ID 命名空间
#    （如二者同为 NCBI Entrez ID 或同为 Gene Symbol；若一个用 Entrez ID、另一个用 Symbol 会静默匹配零个基因！）
magma --gene-results results/magma_gene_level.genes.raw \
  --set-annot ref/msigdb_go_kegg_entrez.gmt \
  --out results/magma_pathway_enrich

# --- 模块 B：LDSC 拆解遗传力、混杂截距与双性状遗传相关 rg ---
# 1. 先格式化清洗统计表并过滤低质量/模糊回文位点
#    注意：w_hm3.snplist 按 rsID 匹配且识别 A1/A2！若你的汇总表用的是 CHR:POS:REF:ALT 复合 ID，须先映射回 rsID；
#    并确保传入正确的效应/非效应列名（--a1 EA --a2 OA --signed-sumstats Z,0 或 BETA,0）。
munge_sumstats.py \
  --sumstats results/trait1.harmonized_rsid.tsv \
  --a1 EA --a2 OA \
  --merge-alleles ref/w_hm3.snplist \
  --out results/trait1_ldsc

munge_sumstats.py \
  --sumstats results/trait2.harmonized_rsid.tsv \
  --a1 EA --a2 OA \
  --merge-alleles ref/w_hm3.snplist \
  --out results/trait2_ldsc

# 2. 估计单性状 SNP 遗传力与截距（此例使用人类 EUR 参考 ref/eur_w_ld_chr/；其他祖源或动物须换匹配 LD Score）
ldsc.py \
  --h2 results/trait1_ldsc.sumstats.gz \
  --ref-ld-chr ref/eur_w_ld_chr/ \
  --w-ld-chr ref/eur_w_ld_chr/ \
  --out results/trait1_h2_intercept

# 3. 估计双性状遗传相关 r_g（在模型成立且截距自由估计时，样本重叠可被双性状截距自然吸收）
ldsc.py \
  --rg results/trait1_ldsc.sumstats.gz,results/trait2_ldsc.sumstats.gz \
  --ref-ld-chr ref/eur_w_ld_chr/ \
  --w-ld-chr ref/eur_w_ld_chr/ \
  --out results/trait1_trait2_rg

# --- 模块 C：独立目标队列（严格无样本重叠！）计算个体 PRS ---
# 1. 若前面使用 LDpred2 / PRS-CS 计算好收缩后验权重文件 posterior_weights.tsv（列：SNP A1 POST_BETA）：
#    用 plink2 --score 在纯独立目标样本上安全加权（默认输出均等位分 SCORE1_AVG 并对缺失基因型按均值插补；
#    加上 cols=+scoresums 会额外追加线性总和列 SCORE1_SUM）
plink2 --pfile target_independent_cohort \
  --score results/posterior_weights.tsv 1 2 3 header cols=+scoresums \
  --out results/target_prs
# 2. 下游在独立目标队列模型中评估增量 R^2（数量性状）或 AUC / 责任尺度 R^2（二分类），
#    严禁混入任何 Base GWAS 发现样本、调参样本或一级亲属！
```

---

## 专题三全篇收官地图：从原始显著峰到因果与预测的一页导航

| Post-GWAS 问题 | 核心方法 / 推荐工具 | **最致命的踩坑警告** |
|---|---|---|
| **单标记回归与结构混杂** | `PLINK 2 --glm`（无近亲）/`RINT` | 不得将 RINT 后效应乘回原 SD；`λGC > 1` 勿盲目缩放归 `1` |
| **家系与近端污染消解** | **`GCTA --mlma-loco` / `REGENIE` / `GEMMA`** | 非 LOCO 产生近端污染；`REGENIE` 原生输出 `LOG10P`；**勿把 LOCO 当采样验证** |
| **不平衡二分类与稀有基因** | **`SAIGE` / `REGENIE --firth --spa` / `SKAT-O`** | `OR` ≠ 风险比；`0/1` 硬跑 LMM 输出不是 `OR`；Burden 遇反方向效应会抵消归零 |
| **多独立信号与候选缩小** | **`GCTA-COJO` / `SuSiE-RSS`（`ABF`）** | 95% CS 3 成员 ≠ 各有 95% 概率；外部 LD 失配造幽灵高 PIP 必须跑 **`kriging_rss`** |
| **调控靶基因与共定位** | **`coloc.susie` / `SMR + HEIDI` / `TWAS`** | 条件 $H_4/(H_3+H_4)$ ≠ 总体 $PP.H_4$；`coloc/SMR/TWAS` 均无法独自排尽水平多效性 |
| **坐标、通路、全局架构与预测** | **`MAGMA` / `LDSC` / `LDpred2 / PRS-CS`** | 区分基因体 vs TSS 距离与正负链；PRS 严禁 Base/Target 样本重叠与盲目跨祖源迁移 |

---

## 6. 配套关键词与参考文献

### 本篇关联关键词卡片
* **功能整合与全局架构（本篇新增）**：[靶基因映射与坐标区间重叠](../关键词库/GWAS与Post-GWAS/靶基因映射与坐标区间重叠.md) · [LDSC 截距遗传力与遗传相关](../关键词库/GWAS与Post-GWAS/LDSC截距遗传力与遗传相关.md) · [多基因风险评分 PRS 与跨祖源衰减](../关键词库/GWAS与Post-GWAS/多基因风险评分PRS与跨祖源衰减.md)
* **前序与衔接**：[基因组坐标与 GFF3/GTF](../关键词库/格式与质控/基因组坐标与GFF3_GTF.md) · [共定位 coloc H0 至 H4 与多信号模型](../关键词库/GWAS与Post-GWAS/共定位coloc_H0至H4与多信号模型.md) · [SMR、HEIDI 与 TWAS 统计边界](../关键词库/GWAS与Post-GWAS/SMR_HEIDI与TWAS统计边界.md)

### 参考文献
1. **de Leeuw CA, Mooij JM, Heskes T, Posthuma D (2015).** *MAGMA: Generalized gene-set analysis of GWAS data.* PLOS Computational Biology 11(4):e1004219. DOI: [10.1371/journal.pcbi.1004219](https://doi.org/10.1371/journal.pcbi.1004219)
2. **Bulik-Sullivan BK, Loh PR, Finucane HK, et al. (2015).** *LD Score regression distinguishes confounding from polygenicity in genome-wide association studies.* Nature Genetics 47(3):291–295. DOI: [10.1038/ng.3211](https://doi.org/10.1038/ng.3211)
3. **Bulik-Sullivan BK, Finucane HK, Anttila V, et al. (2015).** *An atlas of genetic correlations across human diseases and traits.* Nature Genetics 47(11):1236–1241. DOI: [10.1038/ng.3406](https://doi.org/10.1038/ng.3406)
4. **Ge T, Chen CY, Ni Y, Feng YA, Smoller JW (2019).** *Polygenic prediction via Bayesian regression and continuous shrinkage priors (PRS-CS).* Nature Communications 10:1776. DOI: [10.1038/s41467-019-09718-5](https://doi.org/10.1038/s41467-019-09718-5)
5. **Martin AR, Kanai M, Kamatani Y, Okada Y, Neale BM, Daly MJ (2019).** *Clinical use of current polygenic risk scores may exacerbate health disparities.* Nature Genetics 51(4):584–591. DOI: [10.1038/s41588-019-0379-x](https://doi.org/10.1038/s41588-019-0379-x)
6. **官方工具与规范**：[MAGMA Manual](https://ctg.cncr.nl/software/magma) · [LDSC Wiki](https://github.com/bulik/ldsc/wiki) · [PRS-CS GitHub](https://github.com/getian107/PRScs) · [PLINK 2 `--score`](https://www.cog-genomics.org/plink/2.0/score)
