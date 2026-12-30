---
title: "分层遗传力与多基因评分的跨人群验证"
topic: "03-GWAS与Post-GWAS"
order: 7
depth: "原理与实战工作流（含完整手算推导）"
prerequisites: ["06. 候选靶基因映射、基因集富集、LDSC 与多基因风险评分"]
updated: "2026-12-30"
aliases: ["分层遗传力（S-LDSC）与跨祖源多基因风险评分（PRS）"]
---

# 分层遗传力与多基因评分的跨人群验证

> 同一套评分换到另一个人群，可能仍能把相对风险较高的人排在前面，给出的概率却普遍偏低。一个评价排名，一个评价概率是否贴近实际，两者可以同时发生。先把这两个问题拆开，再看评分能迁移多远。

[分层遗传力](../关键词库/GWAS与Post-GWAS/LDSC截距遗传力与遗传相关.md)关注不同基因组注释区域解释了多少群体差异。[多基因评分](../关键词库/GWAS与Post-GWAS/多基因风险评分PRS与跨祖源衰减.md)汇总个体携带的等位基因及其权重。群体上的富集结果不能直接当作个人概率。

## 1. 分层遗传力（`S-LDSC`）：从全基因组 $h^2$ 钻进细胞类型特异性调控元件

### 1.1 `S-LDSC` 回归模型：`Enrichment` 与 $\tau^*$ 为什么会给出相反结论？

第 06 篇的普通 `LDSC` 假设基因组上每个 SNP 对遗传力的先验方差贡献完全相等。**分层连锁不平衡回归（Stratified LDSC, `S-LDSC`；Finucane 等, *Nature Genetics* 2015）** 把这一均质假设打破：设基因组上共有 $C$ 类功能注释（包含编码区、保守区、启动子、H3K27ac 增强子及目标细胞类型开放染色质），SNP $j$ 的因果效应方差写成各注释贡献的线性加权：

$$\operatorname{Var}(\beta_j) = \sum_{c=1}^{C} a_c(j)\,\tau_c \quad \Longrightarrow \quad \mathbb{E}[\chi_j^2] = 1 + Na + N\sum_{c=1}^{C} \tau_c\,\ell(j, c)$$

其中 $\ell(j, c) = \sum_{k} r_{jk}^2\, a_c(k)$ 是位点 $j$ 相对注释 $c$ 的**分层 LD 分数**。模型同时拟合全套 **基线模型（`Baseline-LD v2.2`，含 97 项跨 MAF、LD、保守性与通用表观注释）** 以及你关心的目标细胞类型注释 $c^*$，并输出两个截然不同的统计量：

1. **遗传力富集倍数（`Enrichment`）**：
   $$\text{Enrichment}_c = \frac{\%\,h^2_c}{\%\,\text{SNPs}_c} = \frac{h^2(c)/h^2_{\text{total}}}{|c|/M}$$
   * **直觉**：该注释只占全基因组 `2%` 的 SNP，却解释了 `18%` 的遗传力，富集倍数为 `9×`。
   * **致命误区**：`Enrichment` 是**边际量（Marginal）**！即使“肝脏特异增强子”本身 $\tau_c = 0$，只要它恰好大量重叠在通用进化保守区或启动子区上，算出来的 `Enrichment` 照样可以高达 `6×` 且 $p < 10^{-5}$！
2. **条件标准化效应量 $\tau^*$（Gazal 等, *Nat Genet* 2017）**：
   $$\tau_c^* = \frac{\text{sd}(a_c)}{h^2_{\text{SNP}} / M}\,\tau_c$$
   * **直觉**：衡量在**扣除了基线模型全部 97 项已知注释（含保守区、通用启动子、MAF 与 LD 相关架构）之后**，新增这一特定细胞类型注释每增加 1 个标准差还能**额外独立解释**多少比例的每 SNP 遗传力！
   * **审稿铁律**：要宣称某疾病遗传力**特异富集于某一细胞类型或组织（如 `LDSC-SEG`, `--h2-cts`）**，必须检验在控制了全部基线注释与跨组织通用开放区之后的 **$\tau_c > 0$（单侧 $Z$-score / $p$ 值经 FDR 校正）**，而绝不能只拿边际 `Enrichment` 讲故事！

---

## 2. 现代贝叶斯收缩 `PRS` 与跨祖源迁移断崖

### 2.1 为什么欧洲队列 `PRS` 搬到东亚/非洲人群会“准确度腰斩 + 均值漂移”？

实证研究（Martin 等, *Nature Genetics* 2019）反复证实：以欧洲 GWAS 训练的 `PRS` 预测欧裔个体的增量 $R^2$ 若记为 `100%`，直接外推到**东亚人群常跌至 `~40%–60%`**，外推到**非洲人群更常暴跌至 `~15%–25%`**！核心并非“不同人群致病生物学完全不同”，而是三大统计机制叠加：
1. **LD 衰减与标签错配**：GWAS 显著的往往是与真因果变异连锁的标签 SNP（Tag SNP）；非洲人群 LD 块显著更短，欧裔中 $r^2 = 0.9$ 的标签在非洲人群里可能跌至 $r^2 = 0.2$，权重瞬间失效。
2. **等位基因频率（MAF）差异**：在欧裔中高频（贡献大方差）的位点在非裔中可能近乎单态，而东亚/非洲特有高频变异在欧裔 GWAS 中因功效不足被漏检。
3. **中性漂变驱动的均值–方差漂移**：即便疾病真实发病率在两群完全一致，仅靠各群体中性漂变形成的等位频率差，就能让同一套 `PRS` 权重在非洲与东亚人群里整体平移 **`1–2` 个标准差**！若把未经祖源校正的原始 `PRS` 直接套用欧裔“前 5% 高危阈值”，会把整个非欧人群系统性误诊为超高危或超低危。

### 2.2 现代全基因组贝叶斯 `PRS` 算法选型矩阵

| 方法家族 | 核心先验与 LD 处理机制 | 最优适用场景 | 关键参数与防坑边界 |
|---|---|---|---|
| **`LDpred2-auto`**（Privé 等, *Bioinformatics* 2020） | 点–正态混合先验（比例 $p$ 为因果位点，其余为 0），直接在单队列内联估 $h^2$ 与多基因度 $p$，无需独立调参队列 | 单祖源大型队列（如全欧或全东亚），且掌握与目标群高度匹配的精确 LD 矩阵 | 务必先执行 `snp_ldsc` 与 `SD` 一致性过滤（剔除 GWAS 样本量/标准误异常偏离参考 LD 面板的离群 SNP），否则 Gibbs 采样易发散！ |
| **`PRS-CS` / `PRS-CS-auto`**（Ge 等, *Nat Commun* 2019） | 连续局部–全局收缩先验（Continuous Shrinkage），将各 LD 块内的位点效应平滑压向零而保留强信号峰值 | 通用性极强的单祖源基准方案，对多基因架构变化极其稳健 | 默认基于约 `1.1M` `HapMap3` 位点；在超强单基因主效性状（如 MHC 自身免疫区）上宜将全局参数 $\phi$ 设为网格搜索而非盲信 `auto` |
| **`PRS-CSx`**（Ruan 等, *Nat Genet* 2022） | **跨祖源联合连续收缩**：令不同祖源 GWAS 共享局部先验方差参数 $\psi_j$，在各自匹配祖源的 LD 面板上同步推断后验权重，再在目标群调参集线性组合 | **跨祖源预测金标准**（例如拥有 `50 万` 欧裔 + `5 万` 东亚 GWAS，欲预测东亚人群风险） | **严禁在最终测试集上拟合跨祖源线性组合权重！** 必须划分独立的目标群 Validation 集学组合系数，再到完全隔离的 Test 集报最终性能 |

---

## 3. 如何区分排序能力与概率校准

> [!TIP]
> 假设三组各 100 人，观察到目标事件的比例分别为 10%、25%、40%。模型甲给三组的预测恰好是这三个数。模型乙把所有预测都乘以 0.5，得到 5%、12.5%、20%。两套预测给每个人的先后顺序完全相同，AUC 也相同，但乙低估了每组的概率。

- **区分度。** 随机取一位发生事件者和一位未发生事件者，前者的分数有多大机会更高？AUC 用这种排序评价模型，并列通常按半次计算。比较增量 $\Delta\mathrm{AUC}$ 时，要在同一验证样本上比较有无 PRS 的模型。$\Delta R^2$ 衡量的是另一种拟合改善，报告时注明尺度和定义。
- **校准度。** 在有独立结局记录的验证数据里，估计 $\operatorname{logit}\{\Pr(Y=1\mid\hat p)\}=\alpha+\beta_{\rm cal}\operatorname{logit}(\hat p)$。理想截距为 0、斜率为 1，还应结合校准曲线和不确定性。原始 PRS 没有直接给出概率时，不能把原始分数当成 $\hat p$。参见 [Van Calster 等对校准的说明](https://www.stratos-initiative.org/wp-content/uploads/2021/10/vancalsteretal-2019.pdf)。

![同样的排序，两套预测概率却有不同的校准表现](assets/reading-03-order-and-calibration.svg)

*每个点代表 100 个样本。以观察比例为 40% 的那组为例，甲预测 40%，乙只预测 20%。两者排序一致，给出的概率却相差一倍。*

如果不同祖源背景下原始评分的均值和离散程度不同，可以在独立参考数据里，根据遗传主成分等变量估计条件均值 $\hat\mu$ 和标准差 $\hat\sigma$。对一个人来说，下式给出其评分距离参考均值有几个标准差。

$$Z_{\text{PRS}, i} = \frac{\text{PRS}_{\text{raw}, i} - \hat{\mu}(\mathbf{PC}_i)}{\hat{\sigma}(\mathbf{PC}_i)}$$

标准化能改变分数所使用的参照，仍然没有提供个人的绝对发病概率。跨人群使用前，要在目标人群里重新检查区分度和校准，说明评估的结局与时间范围。

---

## 4. 实战工作流模板：`S-LDSC` 细胞特异富集、`PRS-CSx` 与临床校准评估

```bash
# --- 模块 A：S-LDSC 检验疾病遗传力在多组织/细胞类型调控元件中的条件富集（--h2-cts） ---
# 1. 先用 munge_sumstats.py 将 GWAS 汇总统计量对齐至 HapMap3 参考等位（w_hm3.snplist）
python munge_sumstats.py \
  --sumstats trait_gwas.tsv.gz \
  --merge-alleles w_hm3.snplist \
  --out results/trait_hm3

# 2. 控制 Baseline-LD v2.2 全套基础注释，批量检验目标细胞类型注释清单（cts_list.ldcts）的条件 tau 显著性
python ldsc.py \
  --h2-cts results/trait_hm3.sumstats.gz \
  --ref-ld-chr baselineLD_v2.2/baselineLD. \
  --ref-ld-chr-cts cts_list.ldcts \
  --w-ld-chr weights_hm3_no_hla/weights. \
  --out results/trait_sldsc_cts

# --- 模块 B：PRS-CSx 联合欧洲（EUR）与东亚（EAS）GWAS 推导跨祖源后验权重 ---
python PRScsx.py \
  --ref_dir=ldblk_1kg_ref/ \
  --bim_prefix=target_eas_qc \
  --sst_file=eur_gwas_prscsx.txt,eas_gwas_prscsx.txt \
  --n_gwas=450000,85000 \
  --pop=EUR,EAS \
  --phi=1e-2 \
  --out_dir=results/prscsx \
  --out_name=trait_joint

# 利用 plink2 分别在独立验证集（val）与终极测试集（test）上计算各祖源子评分（严禁混淆两个队列！）
plink2 --bfile target_eas_test --score results/prscsx/trait_joint_EUR_pst_eff_a1_b0.5_phi1e-02_all.txt 2 4 6 cols=+scoresums --out results/prs_test_eur
plink2 --bfile target_eas_test --score results/prscsx/trait_joint_EAS_pst_eff_a1_b0.5_phi1e-02_all.txt 2 4 6 cols=+scoresums --out results/prs_test_eas
```

```r
# --- 模块 C：R 语言跨祖源 PRS 独立调参、PC 连续去偏移与校准斜率检验 ---
library(pROC)

# 1. 仅在独立验证集 val_df 上学习 EUR + EAS 两个子评分的最优线性组合权重（防测试集泄漏！）
fit_val <- glm(case ~ prs_eur + prs_eas + age + sex + PC1 + PC2 + PC3 + PC4 + PC5,
               data = val_df, family = binomial())
w_eur <- coef(fit_val)["prs_eur"]
w_eas <- coef(fit_val)["prs_eas"]

# 2. 将锁定权重应用于完全未接触过的 test_df，并基于健康对照组连续 PC 消除祖源均值漂移
test_df$prs_combo <- w_eur * test_df$prs_eur + w_eas * test_df$prs_eas
ctrl_fit <- lm(prs_combo ~ PC1 + PC2 + PC3 + PC4 + PC5, data = subset(val_df, case == 0))
ctrl_sd  <- sd(residuals(ctrl_fit))
test_df$prs_z <- (test_df$prs_combo - predict(ctrl_fit, newdata = test_df)) / ctrl_sd

# 3. 评估测试集增量区分度（AUC）与绝对概率校准度（Calibration Intercept & Slope, Brier Score）
fit_base <- glm(case ~ age + sex + PC1 + PC2 + PC3 + PC4 + PC5, data = val_df, family = binomial())
fit_full <- glm(case ~ prs_z + age + sex + PC1 + PC2 + PC3 + PC4 + PC5, data = val_df, family = binomial())

p_base <- predict(fit_base, newdata = test_df, type = "response")
p_full <- predict(fit_full, newdata = test_df, type = "response")
lp_full <- qlogis(pmin(pmax(p_full, 1e-6), 1 - 1e-6))

cal_model <- glm(case ~ lp_full, data = test_df, family = binomial())
brier <- mean((test_df$case - p_full)^2)

cat(sprintf("Test AUC: Base=%.4f -> Full=%.4f | Cal Intercept=%.3f, Cal Slope=%.3f, Brier=%.4f\n",
            auc(test_df$case, p_base), auc(test_df$case, p_full),
            coef(cal_model)[1], coef(cal_model)[2], brier))
```

---

## 5. `S-LDSC` 与跨祖源 `PRS` 常见排障自查表

| 异常现象 | 底层原因剖析 | 排查与修正方案 |
|---|---|---|
| **`S-LDSC` 跑出极高 `Enrichment = 12×`，但 `Coefficient_z-score`（$\tau$）竟然接近 0 或为负** | 该注释高度重叠于基线保守区/编码区，所谓高富集完全由通用基线注释搭便车贡献，并非自身特异效应 | 细胞类型特异性结论一律以控制 `Baseline-LD` 后的 **$\tau$ / $\tau^*$ 单侧 $p$ 值**为准，绝不单独拿边际 `Enrichment` 宣称特异富集 |
| **`S-LDSC` 出现 `h2 < 0` 或巨大标准误导致所有组织不显著** | GWAS 有效样本量偏小（常规建议 $N_{\text{eff}} > 10,000$ 且总 $Z_{h^2} > 4$）、参考 LD 面板祖源不匹配或未剔除 `MHC` 区 | 核查 `mean(chi^2)` 与 $h^2$ 的 $Z$-score；严格使用与 GWAS 同祖源的 `1000G` 权重并移除 `chr6:25–34 Mb` 高 LD `MHC` 区 |
| **`PRS-CSx` 在目标东亚人群表现反而不如单欧裔 `PRS-CS`** | 东亚 GWAS 存在样本重叠泄漏、有效位点与 LD 面板不匹配（链向/回文位点未对齐）或目标队列样本极小导致验证集组合权重过拟合 | 先核对等位基因 Harmonization 与两队列 `rg`；若目标群验证集过小，可启用 `PRS-CSx --meta=True` 用逆方差加权免调参直接合并 |
| **测试集 AUC 表现良好（0.76），但校准斜率仅 `0.55` 且截距严重偏移** | 训练集病例对照抽样比例（如 1:1）远高于真实人群患病率，或跨祖源频率漂移未校正 | 使用已知群体真实患病率重校准截距（Prior-odds 校正），并对混血/跨祖源测试集实施基于健康参考的连续 `PC` 均值–方差归一化 |

---

## 参考文献与前置衔接

1. Finucane HK, Bulik-Sullivan B, Gusev A, et al. (2015). Partitioning heritability by functional annotation using genome-wide association summary statistics. *Nature Genetics*, 47(11):1228–1235.
2. Finucane HK, Reshef YA, Anttila V, et al. (2018). Heritability enrichment of specifically expressed genes identifies disease-relevant tissues and cell types. *Nature Genetics*, 50(4):621–629.
3. Martin AR, Kanai M, Kamatani Y, et al. (2019). Clinical use of current polygenic risk scores may exacerbate health disparities. *Nature Genetics*, 51(4):584–591.
4. Ruan Y, Lin YF, Feng YCA, et al. (2022). Improving polygenic prediction in ancestrally diverse populations. *Nature Genetics*, 54(5):573–580.
5. Privé F, Arbel J, Vilhjálmsson BJ (2020). LDpred2: better, faster, stronger. *Bioinformatics*, 36(22-23):5424–5431.

* **前置与延伸关联**：[06. 候选靶基因映射、基因集富集、LDSC 与多基因风险评分](06-候选靶基因映射通路富集LDSC与多基因风险评分.md) ｜ [LDSC 截距遗传力与遗传相关](../关键词库/GWAS与Post-GWAS/LDSC截距遗传力与遗传相关.md) ｜ [多基因风险评分 PRS 与跨祖源衰减](../关键词库/GWAS与Post-GWAS/多基因风险评分PRS与跨祖源衰减.md)
