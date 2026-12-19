---
title: "03. 二分类性状不平衡校正、稀有变异集合与 Meta 分析"
topic: "03-GWAS与Post-GWAS"
order: 3
depth: "原理与实战工作流（含完整手算推导）"
prerequisites: ["01. GWAS 基石：剂量编码、表型 RINT 预处理与混杂控制", "02. 混合模型、LOCO 近端污染与多位点 GWAS 架构"]
updated: "2026-12-14"
---

# 03. 二分类性状不平衡校正、稀有变异集合与 Meta 分析

> **本篇定位**：上一篇搞定了常规数量性状；但一旦遇上**“生病 vs 健康”二分类病例对照极度不平衡**（如 100 例患病 vs 10 万例健康对照）、**单点效应精度惨不忍睹的稀有功能缺失（LoF）变异**，以及**如何安全合并多个跨研究 GWAS 结果表（Harmonization & Meta）**，传统高斯近似和字符拼接会接连崩盘。
> **读完你将能**：① 区分 `Odds Ratio (OR)`、风险比与概率差，手算**逻辑回归非可折叠性**（`OR=2` 两亚层混合后边缘 `OR` 缩水至 `1.41`）与极度不平衡的有效样本量 $N_{\text{eff}} \approx 400$；② 彻底分清 **`Firth`（修正系数完全分离）**与 **`SPA` 鞍点近似（校准尾部假阳性 P 值）**，掌握 `SAIGE` 与 `REGENIE --firth --approx` 实战；③ 手算基因集合 **Burden vs `SKAT`**（反向效应 $U_1=+2, U_2=-2 \implies \text{Burden}=0, \text{SKAT}=8$）与 **`SKAT-O`**；④ 执行严谨的跨队列等位对齐，精准识别 `A/T, C/G` 回文位点陷阱并用 `METAL` 完成逆方差加权 Meta 分析。

---

## 引言：把 `0/1` 病例标签直接喂给普通混合模型会发生什么？

把“患病=1、对照=0”当作普通连续数字扔进 `GEMMA / GCTA-MLMA` 跑线性混合模型（LMM），是生信入门阶段最常做的省事操作，但它同时违反了三个数理前提：
1. 输出的 `BETA` 是概率尺度上的线性增量近似，**绝不能简单 `exp(BETA)` 当成 Odds Ratio**；
2. 当病例数极少（例如仅占 `1%` 或 `0.1%`）且遇到低频变异时，**普通正态尾部近似在稀有与极端不平衡下彻底失效，产生大片飙到 $10^{-15}$ 的假阳性幽灵峰！**
3. 而对于大量 `MAF < 0.005` 的功能丧失或错义稀有变异，即便算法不出假阳性，单标记标准误也早已大到根本测不出真信号——必须转入**按基因聚合的集合检验**。

---

## 1. 二分类性状：`OR` 尺度、极度不平衡与 `Firth / SPA`

### 1.1 `OR` 不是风险翻倍，病例对照比例也不恢复总发病率

逻辑回归通过 Logit 链接把概率 $p_i \in (0, 1)$ 映射到实数线（详参 [二分类 OR 与 Firth 和 SPA 校正](../关键词库/GWAS与Post-GWAS/二分类OR与Firth和SPA校正.md)）：

$$
\ln\left(\frac{p_i}{1 - p_i}\right) = \alpha + g_{ij}\beta_j + \boldsymbol{c}_i^\top \boldsymbol{\gamma}, \qquad \mathrm{OR} = e^{\beta_j}, \qquad p_1 = \frac{\mathrm{OR} \cdot p_0}{1 - p_0 + \mathrm{OR} \cdot p_0}.
$$

**记住两个极易搞混的数量事实**：
1. **相同 `OR = 2`，基线概率不同，绝对增幅与风险比截然不同**：
   * 若基线患病率 $p_0 = 0.10$（Odds `1/9`），每增加 1 份风险等位令 Odds 翻倍至 `2/9`，新概率为 $p_1 = 2/11 \approx \mathbf{0.1818}$（风险增加 `0.0818`，风险比 `RR = 1.818`）；
   * 若基线患病率 $p_0 = 0.50$（Odds `1`），同样 `OR = 2` 会令新概率变成 $p_1 = \mathbf{0.6667}$（风险比缩至 `RR = 1.333`）！**只有在疾病极罕见（$p_0 \ll 1$）时 `OR` 才近似等于 `RR`**。
   * 对照 2×2 携带表（病例 `10 携 / 90 非携`，对照 `20 携 / 980 非携`），未调整优势比 $\mathrm{OR} = (10\times 980)/(90\times 20) \approx \mathbf{5.444}$——注意虽然看似很大，但核心病例格子仅有 10 例，抽样不确定性极宽，切记 **`SE` 属于 $\ln(\mathrm{OR})$ 尺度**（如 $\hat{\beta}=0.4, \mathrm{SE}=0.2$ 时置信区间先算 `[0.008, 0.792]` 再指数化得非对称 OR 区间 `[1.008, 2.208]`，绝不能拿 OR 去直接加减 SE！）。
2. **病例对照抽样（Case-Control Sampling）会移走截距**：医院往往故意招募 `1,000` 病例配 `1,000` 对照（即使人群发病率只有 `1%`），这会让逻辑回归截距平移 $\ln(s_1/s_0)$ 从而不再反映人群真实基线风险，但（在无额外入样偏差时）斜率 $\beta_j$ 仍能估计关联 `OR`。
3. **非可折叠性（Non-collapsibility）**：即便某协变量完全不是混杂因素（在暴露组与对照组比例完全相等），加入协变量后条件 OR 依然不同于不加协变量的边际 OR！设两层各占一半、各自层内暴露皆独立分配且层内 `OR = 2`（基线分别为 `0.10` 和 `0.80`）：两层暴露后概率变为 `0.1818` 与 `0.8889`，合并总表概率由 `0.45` 变为 `0.5354`，算出来的**边缘 OR 竟自动缩水到 `1.408`（而非 2）**！这是 Odds 非线性缩放的固有数学性质。

![二分类OR基线跃迁非可折叠性与极端失衡SPA校正对比](assets/03-03-binary-or-imbalance-and-spa.svg)

### 1.2 病例对照极度不平衡（$N_{\text{eff}}$ 瓶颈）、完全分离与 `Firth / SPA`

在大型生物银行或畜禽罕见病调查中，常出现 **100 名病例 vs 100,000 名健康对照**。别被 `100,100` 的总样本数迷惑——真实二分类检验统计信息的瓶颈完全卡在较少的病例组，平衡等效样本规模近似只有：

$$
N_{\text{eff}} = \frac{4 n_{\text{case}} n_{\text{ctrl}}}{n_{\text{case}} + n_{\text{ctrl}}} = \frac{4 \times 100 \times 100,000}{100,100} \approx \mathbf{399.6}!
$$

更危险的是：在极不平衡和低等位计数下，容易同时爆发两种崩溃机制：
1. **完全/准完全分离（Separation）导致系数发散**：假如所有 `ALT` 携带者全落在病例里（对照格子为 `0`），普通逻辑回归的最大似然估计 $\hat{\beta}$ 会直接奔向 $+\infty$ 伴随巨大标准误。**Firth 惩罚似然**通过在似然中引入 Jeffreys 先验惩罚项把效应估值拉回有限稳健区间，专治系数的分离发散（`PLINK 2 --glm firth-fallback` 或 `REGENIE --firth --approx`）；
2. **偏度爆炸导致正态尾部假阳性 $\implies$ 鞍点近似（`SPA`）**：不平衡二分类的得分统计量分布极度右偏！用常规对称正态分布去卡小 $P$ 值时，尾部面积会被严重低估，从而批量生成假阳性。**`SPA`（Saddlepoint Approximation）** 利用累积生成函数直接在真实尾部分布上做高精度局部近似，以极低代价把 $P$ 值稳稳压回正确校准线——这正是 **`SAIGE`**、**`REGENIE (--spa)`** 和 **`fastGWA-GLMM`** 成为现代大型二分类 GWAS 绝对主力的原因。

---

## 2. 稀有变异集合检验：`Burden` vs `SKAT` vs `SKAT-O`

对 `MAF < 0.01` 甚至仅出现三五次的极罕见功能丧失（pLoF）或错义突变，单个位点可能只有几个携带者、几乎算不动统计功效。于是把**落入同一基因、外显子或功能增强子调控掩膜（Mask）内的多枚稀有变异打包**成一次基因级检验（详参 [罕见变异 Burden 与 SKAT 检验](../关键词库/GWAS与Post-GWAS/罕见变异Burden与SKAT检验.md)）。

![反向效应下Burden抵消vs SKAT平方聚合与SKAT-O桥接原理](assets/03-03-burden-skat-and-skato.svg)

### 2.1 三类基因级聚合数学内核对比

1. **负荷检验（Burden Test）**：先把同基因掩膜内的稀有等位剂量加权累加为个体总负荷得分 $B_i = \sum_{j=1}^m w_j G_{ij}$，再用单一斜率回归 $y = C\boldsymbol{\gamma} + \beta_B B + e$。**假设前提**：包内全部有效变异朝**同一表型方向**推进！只要出现方向相反的保护与致病变异，两者就会直接互相抵消。
2. **序列核关联检验（`SKAT`，Wu et al., 2011）**：属于随机效应方差分量检验，先把协变量调整后零模型残差设为 $\boldsymbol{r}$，将各位点边际得分 $U_j = \boldsymbol{g}_j^\top \boldsymbol{r}$ **先平方再加权求和**：

$$
Q_{\text{SKAT}} = \boldsymbol{r}^\top G W^2 G^\top \boldsymbol{r} = \sum_{j=1}^m w_j^2 U_j^2.
$$

   * **单携带者反向得分算例**：设 4 名个体在基因内两枚罕见突变（各仅 1 名携带者）的原始剂量为 $(1, 0, 0, 0)^\top$ 与 $(0, 1, 0, 0)^\top$，均值中心化后为 $\boldsymbol{g}_1 = (0.75, -0.25, -0.25, -0.25)^\top$、$\boldsymbol{g}_2 = (-0.25, 0.75, -0.25, -0.25)^\top$，零模型残差 $\boldsymbol{r} = (2, -2, 0, 0)^\top$，单位权重 $w_1=w_2=1$：
     * 各自得分：$U_1 = \boldsymbol{g}_1^\top \boldsymbol{r} = \mathbf{+2}$，$U_2 = \boldsymbol{g}_2^\top \boldsymbol{r} = \mathbf{-2}$（注意此处正负号反映两变异对残差的方向相反，具体保护或致病生物学效应仍须结合等位方向与模型检验）；
     * **`Burden` 负荷总分** $= U_1 + U_2 = +2 - 2 = \mathbf{0}$（互相抵消；注意默认常规加权求和负荷，而 `REGENIE` 基因掩膜默认取个体跨位点最大 ALT 剂量构建负荷）；
     * **`SKAT` 方差总分** $= 2^2 + (-2)^2 = \mathbf{8}$（此时 `SKAT-O` 混合核 $Q_\rho = 8(1-\rho)$；具体 $P$ 值须依托基因型相关核矩阵特征值构造成的混合加权 $\chi^2$ 零分布，而不能把 `8` 直接代进固定自由度卡方！）。
3. **最优统一检验（`SKAT-O`，Lee et al., 2012）**：通过参数 $\rho \in [0, 1]$ 自适应线性组合两套统计核 $Q_\rho = (1-\rho) Q_{\text{SKAT}} + \rho Q_{\text{Burden}}$ 并取经严格校准后的最小 $P$ 值——当所有突变同一方向时自动偏向高功效 `Burden`，混合双向效应时自动偏向稳健 `SKAT`！

### 2.2 做稀有变异检验千万避开的三条坑

* **同一基因测试多种频率 × 功能掩膜（Masks）增加检验负担**：比如分别跑 `(pLoF, MAF<0.001)`、`(pLoF+missense, MAF<0.01)` 等多组，属于在同一批基因上重复检验，最终多重检验校正不能只按基因数 `20,000` 除以而不算掩膜数（如使用 Cauchy ACAT 组合检验汇总多掩膜 $P$ 值）。
* **100 个基因内 SNP 不等于 100 份独立证据**：多个极罕见突变若只集中在同一家族的几个携带者单倍型上，实际自由度远小于位点数。
* **批次测序深度差异对稀有变异是致命的**：因为关联往往就靠一两只携带者撑起来，只要病例组和对照组用的是不同捕获芯片或平均深度差一倍，极易造出假阳性的基因级显著峰！

---

## 3. 跨研究结果统一（Harmonization）与 `Meta 分析`

单家研究样本不够时，常汇总多个独立队列的 GWAS 汇总统计量（Summary Statistics），而**绝不允许在未经过完整等位统一（Harmonization）前就把表并进 `METAL`**（详参 [GWAS 结果 Harmonization 与 Meta 分析](../关键词库/GWAS与Post-GWAS/GWAS结果Harmonization与Meta分析.md)）！

![跨队列GWAS结果Harmonization决策流与回文位点陷阱](assets/03-03-harmonization-and-palindrome-traps.svg)

### 3.1 合并前必过四关核查清单

1. **参考基因组版本一致 & Indel 左对齐规范**：hg19/GRCh37 vs GRCh38 或鸡 Galgal6 vs GRCg7b 坐标无法直接拼接，Indel 必须经过 `bcftools norm` 左对齐标准化后再按 `CHR:POS:REF:ALT` 对接。
2. **统一效应等位（EA）方向并同步翻转符号与频率**：双等位位点中，研究 1 报告 `EA=A, OA=G, BETA=+0.20, EAF=0.30`，研究 2 报告 `EA=G, OA=A, BETA=-0.20, EAF=0.70`——它们表达的其实是完全一致的遗传效应！统一为以 `A` 为效应等位时，研究 2 必须同时完成三连改：**互换字符 `EA/OA` + `BETA 取负号（OR 取倒数）` + `EAF = 1 - EAF`**（`SE` 与双侧 `P` 不变）。不同软件原生表头差异极大（`PLINK 2` 用 `A1/OMITTED`、`GEMMA` 用 `allele1/allele0`、`GCTA` 用 `A1/A2`、`REGENIE` 用 `ALLELE1/ALLELE0` 且输出 `LOG10P`），合并前须各自显式标准化。
3. **绝对高危雷区：回文位点（Palindromic SNPs：`A/T` 与 `C/G`）链方向歧义！**
   如果队列 1 在正向链报告 `A/T`（`EA=A, EAF=0.49`），队列 2 若在负链报告则同样写成 `T/A`（`EA=T` 与正向互补链的 `EA=A` 看起来字母组合完全一模一样！）。**只要回文位点的频率接近 `0.5`（如 `0.42–0.58`）且来源芯片未知正负链，根本无法靠字母和频率分辨究竟是同链相反方向还是互补链同方向！** 稳健流程必须保留正链比对证据；对于缺失链信息的高频回文位点（常见阈值 `0.42 < EAF < 0.58`）在严谨精细定位和 Meta 整合中应直接剔除！
4. **表型单位、模型尺度与样本重叠检验**：把厘米（原始尺度）和 `RINT`（秩标准化）直接塞进逆方差加权 Meta 会失去一致效应量解释并引发巨大异质性 $I^2$；而若两队列存在重复采样个体，固定效应逆方差 Meta（`METAL SCHEME STDERR`）及 `ANALYZE HETEROGENEITY` 并不会校正队列间误差协方差（注意 `METAL` 的 `OVERLAP ON` 仅支持按样本量加权的 `SCHEME SAMPLESIZE`！）。此时应优先从源头对样本去重，或在可估计队列间协方差时采用广义最小二乘 Meta（`LDSC` 双性状截距可提供相关误差线索但不能直接替代逐位点协方差加权）。

---

## 4. 实战工作流模板：`SAIGE / REGENIE SPA` 与 `METAL`

```bash
# --- 模块 A：REGENIE 二分类极度不平衡校正（Firth 或 SPA 二选一）与基因级 SKAT-O 实战 ---
# Step 1：用质控干净的常染色体代表位点拟合二分类全基因组模型（Level 0 块内仍用线性岭回归，Level 1 跨块使用 Logistic 岭回归；非人须加 --nauto 38）
regenie --step 1 \
  --bed results/cohort.qc \
  --extract results/regenie_step1_snps.prune.in \
  --nauto 38 \
  --phenoFile pheno_binary.tsv --phenoCol disease_status \
  --covarFile covar_with_pcs.tsv --covarColList SEX,BATCH,PC{1:5} \
  --catCovarList SEX,BATCH \
  --bt --bsize 1000 \
  --lowmem --lowmem-prefix tmp_bt_ \
  --threads 8 --out results/rg_bt_step1

# Step 2a：单变异关联检验（--firth 与 --spa 均为需显式指定的互替校正选项！不可同时传，否则源码会警告并关闭 SPA；0.05 为默认触发 --pThresh）
#   注意：经 Firth LRT 或 SPA 校正后的 P 值与默认未校正 Wald BETA/SE 未必对应同一个检验统计量，传递下游 Meta/SuSiE/LDSC 时须记录来源！
regenie --step 2 \
  --pgen results/cohort_imputed_all \
  --nauto 38 \
  --phenoFile pheno_binary.tsv --phenoCol disease_status \
  --covarFile covar_with_pcs.tsv --covarColList SEX,BATCH,PC{1:5} \
  --catCovarList SEX,BATCH \
  --pred results/rg_bt_step1_pred.list \
  --bt --firth --approx --pThresh 0.05 \
  --bsize 400 --minMAC 5 \
  --threads 8 --out results/rg_bt_step2_snps

# Step 2b：罕见变异基因级 Burden + SKAT + SKAT-O（注意：--aaf-bins 约束 Burden 掩膜频率，--vc-maxAAF 才约束 SKAT/ACAT 方差分量频率上限！）
regenie --step 2 \
  --pgen results/cohort_wes_rare \
  --nauto 38 \
  --phenoFile pheno_binary.tsv --phenoCol disease_status \
  --covarFile covar_with_pcs.tsv --covarColList SEX,BATCH,PC{1:5} \
  --catCovarList SEX,BATCH \
  --pred results/rg_bt_step1_pred.list \
  --anno-file anno.gene_masks.txt \
  --set-list gene_snp_sets.txt \
  --mask-def mask_defs.txt \
  --aaf-bins 0.01,0.001 --vc-maxAAF 0.01 \
  --vc-tests skat,skato --bt --firth --approx \
  --bsize 200 --threads 8 --out results/rg_bt_step2_gene_rare

# --- 模块 B：METAL 逆方差加权固定效应 Meta 分析（仅在 Harmonization 完成并核对回文链向后运行！） ---
# 编写 metal_script.txt：
cat <<'EOF' > metal_script.txt
SCHEME STDERR
AVERAGEFREQ ON
MINMAXFREQ ON
GENOMICCONTROL OFF

MARKER SNP_CHR_POS_EA_OA
ALLELE EA OA
EFFECT BETA
STDERR SE
FREQLABEL EAF
PVALUE P

PROCESS results/cohort1.harmonized.tsv
PROCESS results/cohort2.harmonized.tsv

OUTFILE results/meta_ivw_ .tbl
ANALYZE HETEROGENEITY
QUIT
EOF
metal metal_script.txt
```

> **命令核查要点**：上述 `METAL` 中设 `GENOMICCONTROL OFF` 是为了先观察真实的遗传汇聚（`ANALYZE HETEROGENEITY` 会同时输出异质性 $I^2$ 与 $HetPVal$）；若单个研究在进入 Meta 前存在未控分层膨胀，宜在前端研究先检查 LDSC 截距决定是否校正。此外注意 `REGENIE` 多掩膜基因检验中还可使用 `--vc-maxAAF` 限制方差分量仅纳罕见变异。

跑通了单变异、二分类校正和稀有基因集合，GWAS 阶段已经拿到了一批干净可靠的峰。但真正的硬核挑战刚刚开始：**每座峰下躺着上百个显著 SNP，到底哪个才是真正起作用的那 1 个（或 2 个）候选因果变异？** 这正是下一篇《04. 条件独立分解与贝叶斯精细定位（COJO 与 SuSiE）》的核心任务。

---

## 5. 配套关键词与参考文献

### 本篇关联关键词卡片
* **二分类、稀有变异与 Meta（本篇新增）**：[二分类 OR 与 Firth 和 SPA 校正](../关键词库/GWAS与Post-GWAS/二分类OR与Firth和SPA校正.md) · [罕见变异 Burden 与 SKAT 检验](../关键词库/GWAS与Post-GWAS/罕见变异Burden与SKAT检验.md) · [GWAS 结果 Harmonization 与 Meta 分析](../关键词库/GWAS与Post-GWAS/GWAS结果Harmonization与Meta分析.md)
* **前序与衔接**：[线性混合模型 LMM 与 REML](../关键词库/GWAS与Post-GWAS/线性混合模型LMM与REML.md) · [等位基因频率与 MAF/MAC](../关键词库/群体遗传与选择/等位基因频率与MAF_MAC.md)

### 参考文献
1. **Zhou W, Nielsen JB, Fritsche LG, et al. (2018).** *Efficiently controlling for case-control imbalance and sample relatedness in large-scale genetic association studies (SAIGE).* Nature Genetics 50(9):1335–1341. DOI: [10.1038/s41588-018-0184-y](https://doi.org/10.1038/s41588-018-0184-y)
2. **Wu MC, Lee S, Cai T, Li Y, Boehnke M, Lin X (2011).** *Rare-variant association testing for sequencing data with the sequence kernel association test (SKAT).* AJHG 89(1):82–93. DOI: [10.1016/j.ajhg.2011.05.029](https://doi.org/10.1016/j.ajhg.2011.05.029)
3. **Lee S, Emond MJ, Bamshad MJ, et al. (2012).** *Optimal unified approach for rare-variant association testing with application to small-sample case-control whole-exome sequencing studies (SKAT-O).* AJHG 91(2):224–237. DOI: [10.1016/j.ajhg.2012.06.007](https://doi.org/10.1016/j.ajhg.2012.06.007)
4. **Willer CJ, Li Y, Abecasis GR (2010).** *METAL: fast and efficient meta-analysis of genomewide association scans.* Bioinformatics 26(17):2190–2191. DOI: [10.1093/bioinformatics/btq340](https://doi.org/10.1093/bioinformatics/btq340)
5. **官方工具与规范**：[REGENIE Binary & Gene-based Tests](https://rgcgithub.github.io/regenie/options/) · [SAIGE Official Docs](https://saigegit.github.io/SAIGE-doc/) · [METAL Documentation](https://genome.sph.umich.edu/wiki/METAL_Documentation)
