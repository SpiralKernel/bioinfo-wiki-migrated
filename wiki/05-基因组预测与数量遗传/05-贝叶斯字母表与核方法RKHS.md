---
title: "05. 贝叶斯字母表（BayesA/B/Cπ/R）与核方法 RKHS"
topic: "05-基因组预测与数量遗传"
order: 5
depth: "原理与实战工作流（含完整手算推导）"
prerequisites: ["03. GBLUP 与 RR-BLUP 等价性：基因组关系矩阵构建与调校"]
updated: "2026-12-16"
---

# 05. 贝叶斯字母表（`BayesA/B/Cπ/R`）与核方法 `RKHS`

> **本篇定位**：`GBLUP / RR-BLUP` 一律假定全基因组 `50,000` 个 SNP 共享同一个微小的正态方差 $\sigma_a^2$——遇到多基因数量性状时这刚好顺理成章；可一旦遇到 **由少数几个主效基因主导的抗病、毛色或乳脂率性状**，平摊惩罚的 `GBLUP` 就会把主效 QTL 的效应狠狠往零压缩，白白把噪音平均分摊给成千上万无关位点。本篇拆解打破均等先验的两大武器：**“贝叶斯字母表”分层稀疏回归**，以及**能吸收非加性非线性模式的多核 `RKHS` 方法**。
> **读完你将能**：① 从收缩公式 $\mathrm{E}[a\mid y]=\frac{\tau^2}{\tau^2+\sigma^2}y$（$y=2 \implies 1.0$ vs $0.4$）出发，精准区分 `BRR`、`BayesA`（重尾 $t$）、`BayesB/Cπ`（点质量 $\pi\delta_0$）、`BayesR`（4 尺度高斯混合）与 `Bayesian LASSO` 的先验几何；② 认清 `BGLR` 里 **`probIn`（非零纳入概率）与 Meuwissen $\pi$（零效应比例）刚好相反** 的致命参数符号坑，以及高 LD 下“稀疏零效应 $\ne$ 定位因果基因”；③ 分辨高斯核中标准机器学习 $1/(2h^2)$ 与 `BGLR` $\exp(-\gamma d^2)$ 的反向尺度陷阱，严守**非线性核捕捉方差不可直接当可加性育种值选育**边界。

---

## 引言：什么时候 `BayesB / BayesR` 能打赢 `GBLUP`，什么时候反而白忙一场？

做基因组选择比较论文时，常见两类教学与基准结果对照：在高度多基因性状（产奶量、日增重、株高、体长）上，六个模型的准确率常常只差不到 `0.005`，而 `GBLUP` 在计算效率上远快于长链 `MCMC`（例如快一个数量级乃至 `50×` 以上）；直到换成包含主效 QTL（如奶牛乳脂率 `DGAT1` 或主效抗病基因）的寡基因性状时，`BayesB / BayesR` 才展现出明显领先优势（例如在强主效架构下提升 `0.05–0.15`）！

这不是哪家软件有 bug，而是先验分布与遗传架构（Genetic Architecture）是否匹配的结果。

---

## 1. 贝叶斯先验如何改写收缩几何？

在统一加性回归方程 $\mathbf{y} = \mathbf{X}\mathbf{b} + \sum_{j=1}^m \mathbf{z}_j a_j + \mathbf{e}$ 中，如果把某一效应放到极简正态模型 $y \mid a \sim \mathcal{N}(a, \sigma^2)$、先验 $a \sim \mathcal{N}(0, \tau^2)$ 下，其后验均值满足：

$$
\mathrm{E}[a \mid y] = \frac{\tau^2}{\tau^2 + \sigma^2}\, y.
$$

当观测信号 $y = 2.0$、先验方差 $\tau^2 = 1.0$ 时：若误差 $\sigma^2 = 1.0$，后验均值缩到 **`1.00`**（后验方差 `0.50`）；若观测误差变大到 $\sigma^2 = 4.0$，后验均值立刻狠缩至 **`0.40`**（后验方差 `0.80`）。**如果允许每个标记有自己不同的先验尾部厚度与方差尺度 $\tau_j^2$，主效基因就能在数据支持时顶住零收缩，弱背景位点则被强力压近零或以点质量抽成精确零**——这就是全部贝叶斯字母表族的设计哲学（详参 [贝叶斯字母表先验与 BGLR](../关键词库/基因组预测与数量遗传/贝叶斯字母表先验与BGLR.md)）。

### 1.1 五大贝叶斯模型先验全景表

| 模型 | 边际先验结构 | 零点是否有尖峰点质量？ | 大效应尾部行为 | 与常见优化对应关系与适用遗传架构 |
|---|---|---|---|---|
| **`BRR`**（贝叶斯岭回归） | $a_j \sim \mathcal{N}(0, \sigma_a^2)$ 全标记共享同方差 | 无 | 薄尾高斯（强压大 QTL） | 后验众数等价 **`RR-BLUP / GBLUP`**；适合微效多基因性状 |
| **`BayesA`** | $a_j \mid \tau_j^2 \sim \mathcal{N}(0, \tau_j^2)$，$\tau_j^2 \sim \text{Scaled-}\chi^{-2}(\nu, S)$ | 无（连续非零，仅靠缩减变小） | **厚尾 Scaled-$t$ 分布**（宽松保留少数超大效应） | 受超参数 $(\nu, S)$ 影响略明显 |
| **`BayesB`** | $\pi\,\delta_0 + (1-\pi)\,\mathcal{N}(0, \tau_j^2)$，非零独立方差 | **有点质量 $\delta_0$**（单次抽样含精确 0） | **最厚尾 + 强背景稀疏清零** | 适合**少数主效 QTL + 大量无用 SNP** 性状（抗病/主效基因型） |
| **`BayesC / BayesCπ`** | $\pi\,\delta_0 + (1-\pi)\,\mathcal{N}(0, \sigma_a^2)$，非零**共享**正态方差 | **有点质量 $\delta_0$**（$\pi$ 常从数据学） | 中等（减轻 `BayesA/B` 自由度敏感性） | 对大面板微效/寡基因混合架构更稳健 |
| **`BayesR`** | 四成分混杂：$\{0,\; 10^{-4},\; 10^{-3},\; 10^{-2}\}\sigma_g^2$ | **有**（四类混合比例拟合） | 多阶高斯混合兼顾大中小 QTL 与微效多基因 | 无需手工硬调先验尺度，兼顾广度与精细拟合 |
| **`Bayesian LASSO` (`BL`)** | Laplace（双指数）边际先验 | 仅 0 处尖峰（**连续先验，无精确零质量**） | 重尾 | 后验**众数**等价 L1 LASSO，但 **MCMC 后验均值并不精确等于 0**！ |

> **工程致命坑（$\pi$ 方向反转 + `BGLR` Beta 有效先验均值 `0.125`！）**：
> 1. 在 Meuwissen (2001) 与 Habier (2011) 原论文公式里，$\pi$ 表示**效应恰好为零（被剔除）的比例**；而在 R 语言实际最常用的 **`BGLR`** 包里，参数名 **`probIn`** 代表的是**非零纳入的概率（$1 - \pi$）**！若把 `probIn` 当“零比例”误设成 `0.95`（`counts = 10`），等于告诉模型有效先验纳入均值高达 **`0.875`**（绝大多数标记都携带大效应）——完全跑反方向！
> 2. 此外 `BGLR` 源码（CRAN 1.1.4）构造纳入概率的 Beta 先验时会在纳入与排除两侧各加 `1` 伪计数：设 `probIn = p0, counts = c` 时，实际先验为 $\mathrm{Beta}(p_0 c + 1,\; (1-p_0)c + 1)$，因此 **`probIn = 0.05, counts = 10` 对应的有效非零先验均值是 `(0.5+1)/(10+2) = 0.125`**（而非恰好 `0.05`！）。

![贝叶斯字母表五大先验分布对比及 BayesB 与 GBLUP 架构适用性图](assets/05-05-bayesian-alphabet-priors.svg)

---

## 2. 贝叶斯 `MCMC` 稀疏性的两大解释边界

1. **为什么“两条链抽完后某 SNP 纳入概率为 0，仍不能宣称该基因无生物学功能”？**（详参 [贝叶斯 MCMC 稀疏性与收敛诊断](../关键词库/基因组预测与数量遗传/贝叶斯MCMC稀疏性边界.md)）
   如果两个 SNP 同方向且同尺度地完全连锁（$r^2 = 1.0$，若等位方向相反则呈负号互补），设真实总效应是 `0.5`：那么 `(0.2, 0.3)` 与 `(0.1, 0.4)` 产生分毫不差的表型似然！甚至在稀疏模型 MCMC 迭代中，一旦选中第一个 SNP 吸收了全部效应，相邻完全共线的真正因果位点会被直接踢到纳入概率近乎 `0`——**MCMC 中的变量稀疏选择面向“提高交叉预测性价比”，绝不自动等同于精确因果位点精细定位**（精细定位请回到专题三第 04 篇 `SuSiE` 计算联合 CS 纯度与 PIP！）。
2. **MCMC 收敛与多链诊断铁律**：随机采样跑 `10,000` 步得到的是**对同一份有限数据的参数后验数值近似**，绝不是新增了样本量！汇报前必须检查踪迹图（Trace plot）、有效样本量 **`ESS`**（包括 bulk/tail ESS 与 rank-normalized $\hat{R}$）以及不同初始随机种子多条链之间相关性高度一致；同时后验区间仅反映指定模型下**遗传值 $u_*$ 的不确定性**（如果预测未来个体真实表型 $y_* = x_*\hat{b} + \hat{u}_* + e_*$，还必须加上残差方差 $\sigma_e^2$）。

![高 LD 共线标记对 MCMC 变量纳入稀释与多链 ESS 收敛诊断](assets/05-05-mcmc-ld-sparsity-and-ess.svg)

---

## 3. 核方法 `RKHS`：用个体相似性函数吸收非加性非线性模式

相比在 $m$ 个 SNP 上逐一设置复杂参数先验，**再生核希尔伯特空间（RKHS, Gianola & van Kaam, 2008）**彻底转换视角——不直接建模单个 SNP 效应 $a_j$，而是构建任意两只个体间的非负正定相似核矩阵 $K_{ij} = K(\mathbf{z}_i, \mathbf{z}_j)$，并将其作为随机协方差阵放入模型（详参 [核方法 RKHS 与非加性预测](../关键词库/基因组预测与数量遗传/核方法RKHS与非加性预测.md)）：

$$
\mathbf{y} = \mathbf{X}\mathbf{b} + \mathbf{u} + \mathbf{e}, \qquad \mathbf{u} \sim \mathcal{N}(\mathbf{0}, \sigma_u^2 \mathbf{K}), \qquad f(\mathbf{z}_*) = \sum_{i=1}^n \alpha_i K(\mathbf{z}_*, \mathbf{z}_i).
$$

* **当选线性核 $\mathbf{K} = \mathbf{Z}\mathbf{Z}^\top / s$ 时**：RKHS 瞬间完全退化回归成我们熟悉的 **`GBLUP`**！
* **当选非线性高斯核（Gaussian RBF Kernel）**：

$$
K_{ij} = \exp\left(-\frac{\|\mathbf{z}_i - \mathbf{z}_j\|^2}{2h^2}\right) \qquad \text{（或写为 } \exp(-\gamma\, d_{ij}^2),\; \gamma = \frac{1}{2h^2}\text{）}.
$$

看距离恰好 $d = 1$ 的两个个体在不同带宽 $h$ 下的核相似度骤变：
* $h = 0.1$：$K_{ij} = \exp(-1/0.02) \approx \mathbf{1.93\times 10^{-22}}$（极局部近邻，非对角几乎归零，无法借亲属信息）；
* $h = 1.0$：$K_{ij} = \exp(-0.5) \approx \mathbf{0.60653}$（保持恰当局部-全局梯度过渡）；
* $h = 10$：$K_{ij} = \exp(-0.005) \approx \mathbf{0.99501}$（过宽平滑，所有个体全糊成一团丧失区分力）。

> **必读的公式参数方向坑 + 育种传代红线**：
> 1. **切忌混淆构核时的带宽参数方向**：`BGLR()` 函数只接收你算好的预计算核矩阵 `K`；在 `BGLR` RKHS 教程构造 $\mathbf{K} = \exp(-h_{\text{BGLR}}\, d_{ij}^2)$ 时，写法里的 `$h_{\text{BGLR}}$` 其实是上面公式的 **$\gamma = 1/(2h^2)$**（越大越局部！多核策略常同时构造 3 个不同尺度的非线性核让模型自适应分配权重即 **Kernel Averaging**）；并且距离 $d_{ij}^2$ 极度依赖是否做过标记数 $m$ 除归一化（如 $D_{ij} = \frac{1}{m}\sum_k (z_{ik}-z_{jk})^2$）！
> 2. **非线性 `RKHS` 捕获的方差不能直接当有性繁殖“育种值”选种！** 单一高斯核混合吸收了非线性互作信号，能有效**提高表型预测准确率（特别适合无性克隆系作物或商品杂交猪/肉鸡生产端预测）**，但直接拿它选留种亲本会把在减数分裂中被打散的非加性互作混进去。育种实操中可建**多核模型（线性加性 $\mathbf{G}_A$ 核 + 非线性高斯核 $\mathbf{K}_{\text{nl}}$）**，亲本留种取线性组分 $\hat{\mathbf{u}}_A$（注意：由于线性核与高斯核信号本身并不天然正交，$\mathbf{K}_{\text{nl}}$ 仍可能吸收部分加性变异，$\hat{\mathbf{u}}_A$ 为该多核设定下的线性分量；若须严格拆解加性/显性/上位方差，还须构造相应编码核并验证可识别性！）。

![高斯核带宽响应曲线、多核平均机制及加性非加性 RKHS 拆分图](assets/05-05-rkhs-gaussian-kernel-and-additive.svg)

---

## 4. 实战工作流模板：`BGLR` 贝叶斯回归对比与“线性 + 非线性多核 RKHS”拆分

```r
# --- 模块 A：BGLR 拟合 BayesB / BayesC 与多核 RKHS 拆分 ---
library(BGLR)

# 预设：Z_std 为按训练集均方/标准差缩放的标记矩阵（n x m），G_A_pd 为训练集频率建好并平滑正定的加性 GRM，
# X_fixed 为无截距列的固定效应设计阵（如 model.matrix(~ hys - 1, dat) 或去掉第 1 列截距以免与内置 mu 重复！），
# y_na 中仅候选测试集表型设为 NA，所有核与标记阵行顺序严格与 y_na 一致！
dir.create("bglr_runs/run1", recursive = TRUE, showWarnings = FALSE)
cand_idx <- which(is.na(y_na))

# 1. BayesB（务必设 saveEffects=TRUE 用 readBinMat 读取逐抽样乘积 E[d*b|y]；注意 probIn=0.05, counts=10 的 Beta 有效均值=0.125！）
ETA_bayesB <- list(
  FIX = list(X = X_fixed, model = "FIXED"),
  MRK = list(X = Z_std, model = "BayesB", probIn = 0.05, counts = 10, saveEffects = TRUE)
)
fit_bb <- BGLR(y = y_na, ETA = ETA_bayesB,
               nIter = 30000, burnIn = 5000, thin = 5,
               saveAt = "bglr_runs/run1/bb_", verbose = FALSE)

# 注意：$b 平均了处于排除状态 (d=0) 的潜在系数，有限链下不等于稀疏后验均值；必须读取 saveEffects 产物（已存 d*b 抽样）或用 yHat 剥离固定项！
B_draws <- readBinMat("bglr_runs/run1/bb_ETA_MRK_b.bin")
a_hat_bb <- colMeans(B_draws)
gebv_bayesB <- as.numeric(Z_std[cand_idx, , drop = FALSE] %*% a_hat_bb)

# 对照 BayesC（仅改 model = "BayesC"）：对比同数据下与 BayesB 的验证相关性与耗时
ETA_bayesC <- list(FIX = list(X = X_fixed, model = "FIXED"),
                   MRK = list(X = Z_std, model = "BayesC", probIn = 0.05, counts = 10, saveEffects = TRUE))

# 2. 多核 RKHS 拆分（将“线性加性 G 核”与“非线性高斯核 K_nl”拆开；BGLR 直接接收预计算核 matrix K）
D_sq <- as.matrix(dist(Z_std))^2 / ncol(Z_std) # 按特征数 m 归一的欧氏平方距离
K_nl_1 <- exp(-0.5 * D_sq)
K_nl_2 <- exp(-2.0 * D_sq)

ETA_multi_rkhs <- list(
  FIX   = list(X = X_fixed, model = "FIXED"),
  ADD   = list(K = G_A_pd, model = "RKHS"),   # 线性加性 VanRaden G 核 -> 亲本留种仅取这层线性分量
  NL_1  = list(K = K_nl_1, model = "RKHS"),   # 宽尺度非线性高斯核（Kernel Averaging）
  NL_2  = list(K = K_nl_2, model = "RKHS")    # 窄尺度非线性高斯核
)
fit_rkhs <- BGLR(y = y_na, ETA = ETA_multi_rkhs,
                 nIter = 30000, burnIn = 5000, thin = 5,
                 saveAt = "bglr_runs/run1/rkhs_", verbose = FALSE)

gebv_additive_only <- fit_rkhs$ETA$ADD$u[cand_idx]           # 育种传代仅取线性核部分（注意两核不天然正交）
pheno_pred_total   <- fit_rkhs$yHat[cand_idx]                # 商品端全表型条件均值预测（含固定项 + 线性核 + 非线性核）
```

至此，我们已经手里攥齐了单性状下的全套预测利器（`PBLUP`、`GBLUP/RR-BLUP`、`ssGBLUP`、`BayesA/B/C/R` 与 `RKHS`）。然而在真正的育种站与作物田间实验里，没有任何育种目标只看一个孤立性状，也没有任何预测分数一写出来就能直接拿去发表或投产——**多性状协同遗传相关 $r_G$ 怎样拯救低遗传力性状？高环境与热应激跨场 `G×E` 怎样让优良排名发生逆转？为什么随机 5 折交叉验证在有 25 个大家系时算出假 `0.37`，换家系留出立刻摔成 `0.04`？以及算完高分 GEBV 后如何用最优贡献选择 `OCS` 在高进展与控制近交之间走钢丝？** 这正是专题五终极收官篇 [06. 多性状评估、G×E 交互、育种验证与最优贡献选择（OCS）](06-多性状育种GxE防泄漏验证与OCS.md) 的完整闭环。

---

## 5. 配套关键词与参考文献

### 本篇关联关键词卡片
* **非线性与贝叶斯回归（本篇新增）**：[贝叶斯字母表先验与 BGLR](../关键词库/基因组预测与数量遗传/贝叶斯字母表先验与BGLR.md) · [贝叶斯 MCMC 稀疏性与收敛诊断](../关键词库/基因组预测与数量遗传/贝叶斯MCMC稀疏性边界.md) · [核方法 RKHS 与非加性预测](../关键词库/基因组预测与数量遗传/核方法RKHS与非加性预测.md)
* **前序与衔接**：[GBLUP 与 RR-BLUP 代数等价](../关键词库/基因组预测与数量遗传/GBLUP与RR-BLUP代数等价.md) · [精细定位 PIP 与可信集合 CS](../关键词库/GWAS与Post-GWAS/精细定位PIP与可信集合CS.md)

### 参考文献
1. **Meuwissen THE, Hayes BJ, Goddard ME (2001).** *Prediction of total genetic value using genome-wide dense marker maps.* Genetics 157(4):1819–1829. DOI: [10.1093/genetics/157.4.1819](https://doi.org/10.1093/genetics/157.4.1819)
2. **Habier D, Fernando RL, Kizilkaya K, Garrick DJ (2011).** *Extension of the Bayesian alphabet for genomic selection.* BMC Bioinformatics 12:186. DOI: [10.1186/1471-2105-12-186](https://doi.org/10.1186/1471-2105-12-186)
3. **Moser G, Lee SH, Hayes BJ, et al. (2015).** *Simultaneous discovery, estimation and prediction analysis of complex traits using a Bayesian mixture model (BayesR).* PLOS Genetics 11(4):e1004969. DOI: [10.1371/journal.pgen.1004969](https://doi.org/10.1371/journal.pgen.1004969)
4. **Pérez P, de los Campos G (2014).** *Genome-wide regression and prediction with the BGLR statistical package.* Genetics 198(2):483–495. DOI: [10.1534/genetics.114.164442](https://doi.org/10.1534/genetics.114.164442)
5. **Gianola D, van Kaam JBCHM (2008).** *Reproducing kernel Hilbert spaces regression methods for genomic assisted prediction of quantitative traits.* Genetics 178(4):2289–2303. DOI: [10.1534/genetics.107.084285](https://doi.org/10.1534/genetics.107.084285)
6. **官方工具与规范**：[BGLR CRAN Package & GitHub Examples](https://github.com/gdlc/BGLR-R)
