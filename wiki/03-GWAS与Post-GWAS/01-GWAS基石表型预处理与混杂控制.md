---
title: "01. GWAS 基石：剂量编码、表型 RINT 预处理与混杂控制"
topic: "03-GWAS与Post-GWAS"
order: 1
depth: "原理与实战工作流（含完整手算推导）"
prerequisites: ["02. 连锁不平衡（LD）、遗传距离与单倍型衰减分析", "03. 群体结构祖源与低深度似然模型"]
updated: "2026-12-14"
---

# 01. GWAS 基石：剂量编码、表型 RINT 预处理与混杂控制

> **本篇定位**：本篇是《GWAS 与 Post-GWAS》专题的开篇基石。学会了群体结构、LD 与亲缘关系之后，终于要把**基因型矩阵**与**连续或分类表型**连到同一个检验模型里——但在直接把表格喂给 `PLINK 2` 或混合模型之前，必须先把**效应编码、表型正态转换尺度、群体遗漏混杂、低频功效瓶颈与多重检验阈值**这五道关彻底算清。
> **读完你将能**：① 区分硬基因型、填充剂量 `d_i` 与显性/隐性编码模型；② 手算 `RINT`（`[10, 20, 20, 40] -> [-1.150, 0, 0, +1.150]`），分辨直接转换 `D-INT` 与残差转换 `I-INT` 并避开**逆正态后拿 $\beta$ 乘原标准差当物理单位**陷阱；③ 手算 6 样本 OLS 回归与 8 样本群体分层假阳性（真实斜率 `0` 混测变成 `2.0`），推导低频位点标准误急剧放大 5 倍的根源；④ 理解为何不能只把 $\lambda_{GC} = 1$ 当“校准及格线”，并手算 `simpleM` 有效检验数，避开机械套用人类 $5\times 10^{-8}$ 门槛的错误。

---

## 引言：GWAS 显著 ≠ 因果突变，也不等于可以做预测

全基因组关联分析（GWAS）回答的是一个高度克制的统计问题：**在当前给定的协变量和背景控制下，基因座 $j$ 每增加一份指定效应等位基因，是否伴随表型条件分布的系统变化？**

初学者最容易在这里同时踩中三类定位错误：
1. **与群体遗传（专题二）混用过滤**：群体多样性分析严禁删低频与 LD 剪枝，而 GWAS 计算协变量 `PCA` 必须做 LD 剪枝，主扫描往往需要保留未剪枝的高密度（甚至填充后）位点并剔除极低 `MAC` 噪音；
2. **把 GWAS 显著性当成因果基因定位**：由于连锁不平衡（LD），一个无辜的旁观代理 SNP 完全可能拿走全峰最小的 $P$ 值；
3. **把 GWAS $P$ 值当成基因组预测（GS）能力**：单标记回归一次只问一个位点，而多基因复杂性状的表型方差往往分散在成千上万个微效位点里——单点显著与能否准确预测新个体育种值（GEBV）是两个不同的统计目标。

---

## 1. 基因型剂量与 `效应等位` 编码假设

### 1.1 硬基因型 `0/1/2` vs 概率填充剂量 $d_i$

在标准二倍体双等位位点上，必须事先指定哪一个碱基是**效应等位（Effect Allele, EA）**（它不一定等于参考基因组 `REF`、次要等位 `Minor` 或衍生等位 `Derived`！）。若指定 `A` 为效应等位，基因型 `GG / AG / AA` 的加性拷贝数分别编码为 `0 / 1 / 2`。

如果基因型来自统计填充（如 `Beagle` / `IMPUTE5` / `Minimac4`）输出的概率三元组 $(P_0, P_1, P_2)$，常用**期望剂量（Dosage）**进入线性模型（详参 [遗传剂量与 RINT 表型转换](../关键词库/GWAS与Post-GWAS/遗传剂量与RINT表型转换.md)）：

$$
d_i = P(G_i = 1 \mid D_i) + 2 P(G_i = 2 \mid D_i).
$$

例如某位点的后验基因型概率为 `(0.10, 0.60, 0.30)`，代入得剂量 $d_i = 0.60 + 2 \times 0.30 = \mathbf{1.20}$。注意 `1.20` 是拷贝数期望值（代表不确定性压缩），并不表示物理染色体上长出了 `1.2` 份序列；并且用单一期望值替代完整三元组后，纯合与杂合之间的高阶方差区分仍会有轻度信息压缩。

### 1.2 加性假定与显性/隐性切换

把 `0, 1, 2` 当作连续数值回归，本质上是强行假设 **`0 → 1` 的表型变化幅度恰好等于 `1 → 2` 的表型变化幅度**（加性模型, Additive）。对于纯隐性致病位点或超显性杂合优势位点，加性模型不仅功效骤降甚至可能完全漏检——此时需要切换显性（`0, 1, 1`）、隐性（`0, 0, 1`）或二自由度基因型（Genotypic: 加性 + 显性偏离）检验。

---

## 2. 表型预处理：`RINT` 正态转换的尺度陷阱

真实动物或人群数量性状（如体重、血脂、表达量、激素浓度）常呈现严重右偏态或携带极端离群值。直接拟合普通线性回归虽然渐近不要求残差严格正态，但极端离群点会剧烈拉扯标准误并抬高稀疏低频变异的假阳性。于是分析流程中最常见的动作就是**秩逆正态转换（Rank-based Inverse Normal Transformation, RINT）**。

![RINT分位数映射与D-INT和I-INT工作路径对照](assets/03-01-rint-and-trait-scale.svg)

### 2.1 手算平均秩与正态分位数映射

最常用的排序正态分位数偏移公式为 $z_i = \Phi^{-1}\!\left(\frac{r_i - c}{N - 2c + 1}\right)$，常见三类约定是 **Rankit（$c = 0.5$，即简化版 $z_i = \Phi^{-1}\!\left(\frac{r_i - 0.5}{N}\right)$）**、Blom（$c = 3/8$）与 Van der Waerden（$c = 0$），其中 $r_i$ 为并列取平均秩（Average rank），$\Phi^{-1}$ 为标准正态反函数（注：存在并列秩或极小样本时，有限样本分数未必严格具备标准差 1，故宜称为正态分位数尺度）：

* **手算示例**：设 4 个有效样本原始表型为 `[10, 20, 20, 40]`：
  * 排序平均秩依次为 `r = [1, 2.5, 2.5, 4]`；
  * 对应分位概率为 `(r - 0.5) / 4 = [0.125, 0.500, 0.500, 0.875]`；
  * 查标准正态分位表得转化后分数 **`z = [-1.15035, 0.00000, 0.00000, +1.15035]`**。

### 2.2 直接 `D-INT` vs 残差 `I-INT` 与“量纲抹除”三大禁忌

1. **不能把 RINT 后的 $\beta$ 乘以原始表型标准差当成“增重多少克”**：RINT 本质上是一次非线性保序压缩——把极端偏态的尾部拉回标准正态分布。转换后的效应值 $\hat{\beta}$ 代表的是“**每多 1 份等位引起表型在正态秩尺度上移动多少个标准单位**”，绝不能再乘原表型 SD 逆推回原始物理单位或表达倍数；需要物理单位效应量时，必须用未转换或可解释对数尺度重跑估算模型！
2. **区分“直接转换（`D-INT`）”与“残差转换（`I-INT`）”**：
   * `D-INT` 直接把原始性状转换后连同协变量一起放进主模型；
   * `I-INT` 先对协变量做一次回归再把残差做 RINT（McCaw et al., 2020）。**极其注意**：普通最小二乘（OLS）减完协变量的残差并不等同于扣除完亲缘关系矩阵的 LMM 残差，须明确保留残差的模型范围；而且先做完残差再经过 RINT 排序，原本正交的残差**并不保证转换后仍与年龄/性别/PC 完全正交**——第二阶段在下游回归模型中依然保留协变量（Double-adjustment，等价于以残差化基因型估计对应关联系数）往往更稳健！
3. **别把合法 `0` 值当缺失，也别在亚群抽样前后混用旧秩分数**：若切出一个子队列重分析，整个样本的排序分母 $N$ 变了，重算秩与沿用全队秩分数对应的是两个不同性状定义。

---

## 3. 单标记回归、遗漏变量偏差与低频精确瓶颈

### 3.1 把单标记 OLS 的估计与精度拆透

对第 $j$ 个变异，单标记线性模型写为：

$$
y_i = \alpha + g_{ij}\beta_j + \boldsymbol{c}_i^\top \boldsymbol{\gamma} + e_i.
$$

**手算完整回归**：设 6 名独立个体在某位点剂量为 `g = (0, 0, 1, 1, 2, 2)`，表型为 `y = (10, 12, 12, 14, 14, 16)`（不含其他协变量）：
* 均值 $\bar{g} = 1, \bar{y} = 13$，剂量方差和 $\sum (g_i - 1)^2 = 4$，叉积和 $\sum (g_i - 1)(y_i - 13) = 8$；
* 斜率估计 $\hat{\beta} = 8 / 4 = \mathbf{2.0}$，截距 $\hat{\alpha} = 13 - 2 \times 1 = 11.0$；三种基因型拟合均值为 `11, 13, 15`，每个内部上下偏 `±1`，故残差平方和 $\mathrm{RSS} = 6$；
* 扣除 2 个参数自由度（$\mathrm{df} = 6 - 2 = 4$），残差方差 $\hat{\sigma}_e^2 = 6/4 = 1.5$，斜率标准误与检验统计量分别为：

$$
\mathrm{SE}(\hat{\beta}) = \sqrt{\frac{\hat{\sigma}_e^2}{\sum (g_i - \bar{g})^2}} = \sqrt{\frac{1.5}{4}} \approx \mathbf{0.6124}, \qquad t = \frac{2.0}{0.6124} \approx \mathbf{3.266} \quad (\text{双侧 } P \approx 0.031).
$$

### 3.2 群体分层怎么“无中生有”造出 `斜率 = 2`？（遗漏变量公式）

设真实生境模型多了一个遗漏背景变量 $z$（如地区、品系或饲养环境）：$y = \alpha + \beta g + \delta z + e$。如果分析时把 $z$ 漏掉了，只拿 $g$ 对 $y$ 做简单回归，得到的边际期望斜率会偏移：

$$
\beta_{\text{marginal}} = \beta + \delta \frac{\mathrm{Cov}(g, z)}{\mathrm{Var}(g)}.
$$

**经典 8 样本算例**（详见 [群体混杂与膨胀因子 λGC](../关键词库/GWAS与Post-GWAS/群体混杂与膨胀因子lambdaGC.md)）：
* 群体 A（4 只）：基因型剂量为 `(0, 0, 1, 1)`，表型全为 **`(0, 0, 0, 0)`** $\implies$ 组内效应严格为 **`0`**；
* 群体 B（4 只）：基因型剂量为 `(1, 1, 2, 2)`，表型全为 **`(4, 4, 4, 4)`** $\implies$ 组内效应也严格为 **`0`**！
* **混在一起直接拟合**：总剂量均值 `1`、总表型均值 `2`，交叉乘积分子为 `8`、剂量离差平方和分母为 `4` $\implies$ 算出虚假非零斜率 $\hat{\beta}_{\text{marginal}} = \mathbf{+2.0}$（$\mathrm{SE}=0.8165,\; t=2.4495,\; \mathrm{df}=6,\; P=0.0498$）！一旦在回归中加入来源指示变量 $z$，模型立刻分离出来源效应 $\hat{\delta}=4$、而标记效应归 `0`（注意在该极端无残差玩具数据中拟合 `RSS=0`，仅演示效应拆解而不构成常规 t 检验示例）。

> **关键推理边界**：并不是只要两个群体频率不一样就会产生混杂——按公式，只有当**背景既与基因型相关（$\mathrm{Cov}(g,z)\ne 0$）、又同时影响表型（$\delta \ne 0$）**时，混杂偏移项才非零！而把 `PC` 加入协变量，本质就是把相同 PC 坐标背景下的个体放在一起作组内条件比较；但若某个变异几乎在两群体完全固定分化，加上 PC 后该位点残留条件变异极少（标准误剧增），并非模型过度校正，而是观测数据本就分不开基因作用和来源效应。

![群体分层假关联手算与低频等位标准误膨胀机制](assets/03-01-population-confounding-and-se.svg)

### 3.3 为什么低频变异特别“算不准”？

在 HWE 与同方差近似下，单标记斜率标准误满足：

$$
\mathrm{SE}(\hat{\beta}) \approx \frac{\sigma_e}{\sqrt{n \cdot 2p(1-p)}}.
$$

固定 $n = 1,000, \sigma_e = 1$：
* 常见变异（$p = 0.50$）：$\mathrm{SE} \approx 1/\sqrt{500} = \mathbf{0.0447}$，哪怕只有 `0.10` 微小效应也能拿到 $Z \approx 2.24$；
* 低频变异（$p = 0.01$）：$\mathrm{SE} \approx 1/\sqrt{19.8} = \mathbf{0.2247}$——**直接膨胀为前者的 5 倍多**！同一 `0.10` 真实效应的检验比值立刻坍缩成 $Z \approx 0.445$。所以稀有变异通常必须转用第 03 篇的基因集合检定（`Burden / SKAT`），而单标记分析一般须设定 `MAC` 门槛防止极少携带者的噪声飙升。

---

## 4. 多重检验阈值、`simpleM` 与 QQ / $\lambda_{GC}$ 的多元解码

### 4.1 为什么不能对所有物种照搬 $5 \times 10^{-8}$？

人类 GWAS 公认的 $5 \times 10^{-8}$ 源于假定人类基因组上存在约 $M_{\text{eff}} \approx 10^6$ 个近似独立的常见遗传区段，用族错误率 $0.05 / 10^6 = 5\times 10^{-8}$ 控制 FWER。当你换到**鸡、猪、小鼠、水稻或芯片仅 50K 位点的设计**时，基因组大小、重组率、LD 跨度与检验标记数全变了！

估计数据相关后的**有效独立检验数（$M_{\text{eff}}$）**的经典做法是 Gao 等（2008）的 **`simpleM`**（详见 [有效检验数 simpleM 与多重校正](../关键词库/GWAS与Post-GWAS/有效检验数simpleM与多重校正.md)）：对基因型相关性矩阵做特征值分解，累计解释 `99.5%` 总方差所需的主成分个数即近似为 $M_{\text{eff}}$：
* **手算极简直觉**：设 4 个位点的相关矩阵特征值为 `[2, 2, 0, 0]`（如两对完全连锁 SNP），前 2 个特征值即解释 100% 总方差 `4`，故有效独立检验数 $M_{\text{eff}} = \mathbf{2}$；而若 4 个位点完全独立，特征值为 `[1, 1, 1, 1]`，则 $M_{\text{eff}} = 4$。
* **两层校准边界（近似控制警告）**：将 `simpleM` 估算的 $M_{\text{eff}}$ 代入 $0.05/M_{\text{eff}}$ **仅提供近似校准，绝不能承诺在任意相关性下严格控制 $\mathrm{FWER} \le 0.05$**！例如两个相关性高达 `0.991` 的检验，第一特征值即可解释 `99.55%`（`simpleM` 给出 $M_{\text{eff}}=1$），但按各自 $P < 0.05$ 联合检验的实际 I 类错误率仍为 `0.0562 > 0.05`！如果测了 `20` 个性状（如 $M_{\text{eff}}=10,000$ 时单表型近似线 $5\times 10^{-6}$，提示线 $10^{-4}$，多表型分摊 $2.5\times 10^{-7}$），需要严格保证 FWER 时仍需对照实际检验总数或基于可交换性假定做最大统计量置换校准，且报告分块边界（分块计算会忽略跨块 LD）。

![QQ图膨胀来源拆解与simpleM有效独立检验数原理](assets/03-01-qq-lambda-and-simplem.svg)

### 4.2 $\lambda_{GC}$ 接近 `1` ≠ 完美无误，$\lambda_{GC} > 1$ 也未必全是混杂

对单自由度卡方统计量（通常先由双侧 $P$ 值还原回 $\chi^2_1$），**基因组膨胀因子 $\lambda_{GC}$** 定义为观测中位卡方值除以理想中性 $\chi^2_1$ 理论中位数 `0.4549364`：

$$
\lambda_{GC} = \frac{\mathrm{median}(\chi^2_{1,\text{obs}})}{0.4549364}.
$$

**看懂 QQ 图与 $\lambda_{GC}$ 的三条铁律**：
1. **$\lambda_{GC} > 1$ 可能是未控制的分层，也可能是真实的多基因遗传结构（Polygenicity）+ 超大样本量！** Bulik-Sullivan 等（2015）证明，如果一个高度多基因的性状在几十万人中测序，真关联点分布全基因组，整条中位数本身就会自然上飘到 `1.15–1.30`——因此**严禁盲目拿所有统计量统一除以 $\lambda_{GC}$（Genomic Control 强行归一）**，那会直接抹杀海量真实微效关联！如何用 `LDSC` 截距精确拆分“真多基因信号 vs 真混杂膨胀”，见第 06 篇。
2. **$\lambda_{GC} < 1$（例如 `0.85`）也不是“更干净”**，往往暗示模型过度拟合了背景（如未排除 LOCO 导致的近端污染）、二分类极端稀疏造成统计量保守或样本数过少。
3. **绝对不要通过看一眼 QQ 图就不停加 `PC1..PC30` 硬把 $\lambda_{GC}$ 调到 `1.00`**，也不能直接把检验失败的 `NA` 强行填作 `P = 1` 画图；遇到极强峰导致浮点 `P` 下溢为 0 时，PLINK 2 须显式加 `--glm ... log10` 直接输出 `NEG_LOG10_P` 列（或取 `REGENIE` 的 `LOG10P` 列）！

---

## 5. 实战工作流模板：`PLINK 2 --glm` 规范关联与 RINT 脚本

```bash
# --- 步骤 1：在 Python/R 中安全执行表型预处理与 RINT 转换（保留原始表型并对齐实际纳入分析样本 FID/IID） ---
python3 - <<'PY'
import pandas as pd
import numpy as np
from statistics import NormalDist

# 关键防雷：先按数据字典将习惯性缺失编码（如 -9 / . / NA）在读取时转为真正的 NaN！否则 -9 会当作极小有效值进排名！
pheno = pd.read_csv("raw_phenotypes.tsv", sep="\t", na_values=[-9, "-9", "NA", "."])
# 应仅对最终同时存在有效基因型与协变量的入选分析样本统一排秩（严禁把合法测量 0 值误当作缺失！）
valid = pheno["trait"].notna()
x = pheno.loc[valid, "trait"].to_numpy()
n = len(x)
# 并列取平均秩后按 Rankit c=0.5 映射到标准正态分位；注意不可再乘回原始 SD 解释物理单位！
ranks = pd.Series(x).rank(method="average").to_numpy()
nd = NormalDist()
pheno.loc[valid, "trait_rint"] = [nd.inv_cdf((r - 0.5) / n) for r in ranks]
pheno.to_csv("pheno_for_plink.tsv", sep="\t", index=False, na_rep="NA")
PY

# --- 步骤 2：关联扫描位点过滤（注意：关联用位点不需严厉 LD 剪枝！但前面算 PCA 的基底须先做 --indep-pairwise 500kb 0.2） ---
# 使用专题二第 03 篇产出的 cohort.pca.eigenvec 作为协变量（若 BATCH 为纯数字编码，须提前转字符串或用 --split-cat-pheno 避免当作连续数值！）
# 若输入为填充剂量 VCF（含 DS/GP 字段），须加 dosage=DS 或 dosage=GP 导入概率剂量而非硬基因型！
# 非人物种需与参考组装严格核对（如家鸡 GRCg7b 含 1–39 号常染色体；若数据只包含 1–38 子集则显式加 --chr-set 38）
plink2 --vcf cohort.variants.clean.vcf.gz dosage=DS \
  --chr-set 38 \
  --set-all-var-ids '@:#:$r:$a' \
  --maf 0.01 --mac 20 --geno 0.1 --hwe 1e-6 midp \
  --pheno pheno_for_plink.tsv --pheno-name trait_rint \
  --covar covar_with_pcs.tsv --covar-name SEX,BATCH,PC1,PC2,PC3,PC4,PC5 \
  --covar-variance-standardize \
  --glm hide-covar log10 cols=+a1freq,+a1count,+err \
  --threads 8 \
  --out results/gwas_ols_pc5
# 关键检查点：
# 1. hide-covar 避免文件膨胀输出所有协变量检验行，log10 直接生成防下溢的 NEG_LOG10_P 列；
# 2. cols=+a1freq,+a1count,+err 保留效应等位 A1 频率、计数以及计算报错标记 ERRCODE（先剔除 ERRCODE!="." 行，切勿把 NA 当 P=1！）；
# 3. 本例普通回归（--glm）尚无法处理家系近亲方差结构——存在家系或隐性亲缘时，必须升级下一篇的 LMM + LOCO！
```

当你的队列里不仅存在大群体结构（可用 PC 固定效应描述），还同时混杂着同胞、亲子、半同胞或未知多代隐性亲缘时，普通 `--glm` 就会因为把相关样本重复算作独立样本而产生剧烈假阳性膨胀——此时必须引入随机协方差结构，进入下一篇《02. 混合模型、LOCO 近端污染与多位点 GWAS 架构》。

---

## 6. 配套关键词与参考文献

### 本篇关联关键词卡片
* **GWAS 基石（本篇新增）**：[遗传剂量与 RINT 表型转换](../关键词库/GWAS与Post-GWAS/遗传剂量与RINT表型转换.md) · [群体混杂与膨胀因子 λGC](../关键词库/GWAS与Post-GWAS/群体混杂与膨胀因子lambdaGC.md) · [有效检验数 simpleM 与多重校正](../关键词库/GWAS与Post-GWAS/有效检验数simpleM与多重校正.md)
* **前序与衔接**：[主成分分析 PCA 与参考投影](../关键词库/群体遗传与选择/主成分分析PCA与参考投影.md) · [LD 剪枝与 Clumping](../关键词库/群体遗传与选择/LD剪枝与Clumping.md)

### 参考文献
1. **Price AL, Patterson NJ, Plenge RM, et al. (2006).** *Principal components analysis corrects for stratification in genome-wide association studies.* Nature Genetics 38(8):904–909. DOI: [10.1038/ng1847](https://doi.org/10.1038/ng1847)
2. **McCaw ZR, Lane JM, Saxena R, Redline S, Lin X (2020).** *Operating characteristics of the rank-based inverse normal transformation for quantitative trait analysis in genome-wide association studies.* Biometrics 76(4):1262–1272. [PMC8643141](https://pmc.ncbi.nlm.nih.gov/articles/PMC8643141/)
3. **Gao X, Starmer J, Martin ER (2008).** *A multiple testing correction method for genetic association studies using correlated single nucleotide polymorphisms.* Genetic Epidemiology 32(4):361–369. DOI: [10.1002/gepi.20310](https://doi.org/10.1002/gepi.20310)
4. **Devlin B & Roeder K (1999).** *Genomic control for association studies.* Biometrics 55(4):997–1004. DOI: [10.1111/j.0006-341X.1999.00997.x](https://doi.org/10.1111/j.0006-341X.1999.00997.x)
5. **官方工具与规范**：[PLINK 2 Association Analysis (`--glm`)](https://www.cog-genomics.org/plink/2.0/assoc) · [PLINK 2 Standard Input & Covariates](https://www.cog-genomics.org/plink/2.0/input)
