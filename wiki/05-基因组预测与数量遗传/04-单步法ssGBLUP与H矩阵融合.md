---
title: "04. 单步法 ssGBLUP：未测序个体与系谱–基因组 H 融合"
topic: "05-基因组预测与数量遗传"
order: 4
depth: "原理与实战工作流（含完整手算推导）"
prerequisites: ["02. 系谱 BLUP、Henderson 混合模型方程与 EBV 准确率", "03. GBLUP 与 RR-BLUP 等价性：基因组关系矩阵构建与调校"]
updated: "2026-12-16"
---

# 04. 单步法 `ssGBLUP`：未测序个体与系谱–基因组 $\mathbf{H}$ 融合

> **本篇定位**：商业猪、奶牛、蛋鸡和水产育种里，全群动物有十万甚至数百万只，但通常只有近几代部分种畜测过芯片或重测序——绝大部分祖先和生产商品代只有系谱与表型。直接抛弃未测序个体去跑纯 `GBLUP` 会丢掉历史信息且引发强烈“预筛选偏倚”；老式的“先跑 `PBLUP` 算 EBV $\to$ 去回归当表型 $\to$ 再塞给 `GBLUP`（多步法）”既丢精度又产生双向重复计票偏倚。**单步法（Single-step GBLUP, `ssGBLUP`）** 把全群装进唯一统一的混合模型关系矩阵 $\mathbf{H}$ 中一锤定音。
> **读完你将能**：① 从条件正态推演统一矩阵 $\mathbf{H}$ 及其极其简洁的逆矩阵 $\mathbf{H}^{-1}$；② 亲手在 4 个体算例验证 **`A_22^{-1} ≠ (A^{-1})_{22}`** 的铁律，并算出子代真实共享 `G_34 = 0.65` 如何跨回传播到未测序父母（`H_12` 从 `0.50` 升为 `0.55`、`H_11` 升至 `1.0333` 与非零 `0.0333`！）；③ 掌握 `G` 与 `A_22` 尺度对齐（`Vitezica`）、混合权重 `tau / omega`、`UPG / Metafounders` 及百万规模分型群体的核心子集近似 `APY`。

---

## 引言：为什么多步法（EBV $\to$ 去回归）注定被单步 `ssGBLUP` 淘汰？

过去十多年大家常用的“两步法（Two-step GS）”步骤极其繁琐：先拿全部历史系谱跑一次 `PBLUP` 算传统 EBV；挑出测序公畜把 EBV 除掉亲属信息做一次近似“去回归（Deregressed Proof, DRP）”当作伪表型，再跑 `GBLUP`；然后新小鸡如果拿不到芯片或者还要把基因组结果回喂系谱，又得再做一次繁琐的混配。

致命缺陷有三：① **去回归权重是近似的，大量伴随的固定环境效估计、多性状信息损失殆尽**；② **如果只有表型优秀的公鸡才被选中送去测基因型，只拿这批测序样本去跑 `GBLUP`（忽略淘汰兄弟的系谱和表型），模型根本看不见“筛选机制”，直接产生严重的选择偏倚和育种值高估（Pre-selection Bias）！** ③ 信息传递单向堵塞。**`ssGBLUP`**（Misztal et al., 2009; Aguilar et al., 2010; Christensen & Lund, 2010）通过将“选择所依据的未分型同胞表型和系谱”一并纳入统一矩阵，大幅降低这种预筛选偏倚。

![两步法去回归 DRP 预筛选偏倚与单步法 ssGBLUP 联合信息流对比](assets/05-04-preselection-bias-twostep-vs-ss.svg)

---

## 1. 统一关系矩阵 $\mathbf{H}$ 与 $\mathbf{H}^{-1}$ 块的惊人简洁公式

把整个育种群体按是否拥有基因型数据严格分为两块：**`1`（未分型个体，通常占群体大多数）** 与 **`2`（已分型个体）**（详参 [单步法 ssGBLUP 与 H 逆矩阵](../关键词库/基因组预测与数量遗传/单步法ssGBLUP与H逆矩阵.md)）：

$$
\mathbf{A} = \begin{bmatrix} \mathbf{A}_{11} & \mathbf{A}_{12} \\ \mathbf{A}_{21} & \mathbf{A}_{22} \end{bmatrix}.
$$

其核心思想异常纯粹：**用已分型块 $\mathbf{2}$ 的实测基因组关系 $\mathbf{G}$ 取代原本的系谱期望 $\mathbf{A}_{22}$，同时利用高斯条件回归 $\mathbf{A}_{12}\mathbf{A}_{22}^{-1}$ 将这段基因组纠正量“反向插补传递”给所有没有测序的未分型亲属 `1`**！由此推导出的完整统一联合协方差矩阵 $\mathbf{H}$ 为：

$$
\mathbf{H} =
\begin{bmatrix}
\mathbf{A}_{11} + \mathbf{A}_{12}\mathbf{A}_{22}^{-1}(\mathbf{G}-\mathbf{A}_{22})\mathbf{A}_{22}^{-1}\mathbf{A}_{21} & \mathbf{A}_{12}\mathbf{A}_{22}^{-1}\mathbf{G} \\
\mathbf{G}\mathbf{A}_{22}^{-1}\mathbf{A}_{21} & \mathbf{G}
\end{bmatrix}.
$$

初看 $\mathbf{H}$ 密密麻麻简直吓人——直到对它求逆，所有交叉繁琐项瞬间神奇对消，留下史上最优雅的分块稀疏表达式之一：

$$
\mathbf{H}^{-1} = \mathbf{A}^{-1} +
\begin{bmatrix}
\mathbf{0} & \mathbf{0} \\
\mathbf{0} & \mathbf{G}^{-1} - \mathbf{A}_{22}^{-1}
\end{bmatrix}.
$$

只需把传统系谱 MME 里的 $\mathbf{A}^{-1}$ 替换成 $\mathbf{H}^{-1}$——不需要为百万未测序个体插补任何 SNP 基因型，MME 求解器照样一行通吃！

### 1.1 必考算例：为什么 $\mathbf{A}_{22}^{-1}$ 绝对不等于 $(\mathbf{A}^{-1})_{22}$？且基因组信息如何反推未分型父母？

另设一个极简 4 个体家系（不同于第 02 篇回交家系）：**`1`、`2` 为无亲缘的未测序父母（块 `1`），`3`、`4` 为这对父母生下的测了芯片的全同胞后代（块 `2`）**：
* 按系谱矩阵：$\mathbf{A}_{22} = \begin{bmatrix} 1 & 0.5 \\ 0.5 & 1 \end{bmatrix} \implies$ 对 `2×2` 子阵直接求逆得：
  $$\mathbf{A}_{22}^{-1} = \begin{bmatrix} 4/3 & -2/3 \\ -2/3 & 4/3 \end{bmatrix} \approx \begin{bmatrix} 1.333 & -0.667 \\ -0.667 & 1.333 \end{bmatrix};$$
* 而全矩阵 $\mathbf{A}^{-1}$ 的右下角 $2\times 2$ 子块却是 $(\mathbf{A}^{-1})_{22} = \begin{bmatrix} 2 & 0 \\ 0 & 2 \end{bmatrix}$——**两者连零位置都不同（仅在两块完全独立 $\mathbf{A}_{12}=\mathbf{0}$ 时才相等），绝对不可混拿 $(\mathbf{A}^{-1})_{22}$ 替代 $\mathbf{A}_{22}^{-1}$！**
* **如果芯片实测发现这对全同胞本身近交特征不变（$G_{33}=G_{44}=\mathbf{1.0}$）但实际基因共享高达 $G_{34} = \mathbf{0.65}$（超出系谱期望 `0.50` 足足 `+0.15`！）**：代入 $\mathbf{H}^{-1} = \mathbf{A}^{-1} + \mathrm{diag}(0, 0, \mathbf{G}^{-1} - \mathbf{A}_{22}^{-1})$ 再反解出完整 $\mathbf{H}$：
  * 未测序父母与测序子代间关系 $\mathbf{H}_{12}$ 从 `0.50` 自动修正升至 **`0.55`**！
  * 连两位未测序创始父母自己的子块 $\mathbf{H}_{11}$ 也从 $\begin{bmatrix} 1.00 & 0 \\ 0 & 1.00 \end{bmatrix}$ 变身成了 **$\begin{bmatrix} \mathbf{1.0333} & \mathbf{0.0333} \\ \mathbf{0.0333} & \mathbf{1.0333} \end{bmatrix}$**（仅仅因为后代间多共享了基因，条件概率自动推断未测序父母彼此之间微弱存在共享等位的可能！）。

![ssGBLUP H 逆矩阵块替换、A22^-1 辨析及未分型父母信息反传](assets/05-04-ssgblup-h-matrix-and-a22.svg)

---

## 2. 工业实战最痛的四大调校难题：基准冲突、`tau/omega`、`UPG` 与 `APY`

在纸上写出 $\mathbf{H}^{-1}$ 只需一行，而在真实育种场跑通 `ssGBLUP` 却有四道决定“育种值是否严重膨胀或漂移”的关卡：

### 2.1 为什么算出来的 $\mathbf{G}$ 与 $\mathbf{A}_{22}$ 总是“打架”？

* **基准群体世代错位**：系谱 $\mathbf{A}_{22}$ 把 `1990 年祖父` 当做近交零基础群，到了 `2026 年` 第 15 代分型小鸡，$\mathrm{mean}(\mathrm{diag}(\mathbf{A}_{22})) \approx 1.08$、平均非对角关系 $\approx 0.16$；而你用这群小鸡当前频率算 `VanRaden GRM` 时，精确自中心化使 $\mathbf{G}$ **全矩阵总均值为 0**、$\mathrm{mean}(\mathrm{diag}(\mathbf{G})) \approx 1.00$，从而平均非对角关系为 $-\overline{\mathrm{diag}(\mathbf{G})}/(n-1) \approx \mathbf{0.00}$（略微偏负）！
* 若不缩放校准就把 $\mathbf{G}^{-1} - \mathbf{A}_{22}^{-1}$ 直接相减，相当于拿不同零点尺度的两把尺子硬接——**必然引发基因组个体 EBV 整体系统性偏高/偏低以及高膨胀斜率**！
* **标准对齐与混合调校（Vitezica et al., 2011; `BLUPF90` / `HIBLUP` 注意操作顺序差异！）**（详参 [G 与 A22 尺度冲突与混合调校](../关键词库/基因组预测与数量遗传/GA22尺度冲突与混合调校.md)）：
  1. **对齐线性尺度 & 混合保正定（注意两大软件默认顺序相反！）**：
     * **先对齐后混合（`HIBLUP` 默认路线）**：先解 $\mathbf{G}_a = a + b\,\mathbf{G}$ 使 $\overline{\mathrm{diag}(\mathbf{G}_a)} = \overline{\mathrm{diag}(\mathbf{A}_{22})}$ 且 $\overline{\mathbf{G}_a} = \overline{\mathbf{A}_{22}}$，再混合 **`(1 - α) G_a + α A_22`**（注意 `HIBLUP` 中 `--alpha 0.05` 代表的是 **`A_22` 占 5%** 的权重！）；
     * **先调校或混合（`BLUPF90` 家族路线）**：`BLUPF90` 家族先按 **`tunedG 2`**（默认匹配对角与非对角均值）或 **`tunedG 4`**（Vitezica）对齐基准，也可配合 `AlphaBeta 0.95 0.05` 完成 `0.95 G + 0.05 A_22` 混合保正定与保留残余多基因方差（注：`BLUPF90` 具体调校与混合次序按 `PREGSF90/BLUPF90` 版本选项执行）；
  2. **加权系数 $\tau$ 与 $\omega$**：$\mathbf{H}^{-1}$ 中进一步写成 $\tau \mathbf{G}_w^{-1} - \omega \mathbf{A}_{22}^{-1}$——基线为 $\tau=\omega=1.0$；若系谱多代错记或断代严重、基因组个体因长期选育产生虚膨时，调低 $\omega$（例如 `0.7–0.9`）常能显著缓解 EBV 膨胀（**须由独立前瞻或 LR 验证支持，勿盲调**）！

### 2.2 `UPG`、`Metafounders` 与 `APY` 大群体近似求解

1. **未知亲本组（`UPG`）与元创始者（`Metafounders`, Legarra et al., 2015）**：系谱里常常出现“外购公猪/不同出生年份但未知父本”的缺失亲本。简单全都设成 `sire=0` 会把跨群遗传水平强行拉平；在标准 `ssGBLUP` 中可启用对 $\mathbf{H}^{-1}$ 精确匹配的 **`UPG`**，或更现代地给每组缺失祖先引入虚构“元创始者（Metafounder）”并在基因型与系谱共祖尺度 $\boldsymbol{\Gamma}$ 下统一从 `0.5` 等位频率起算 $\mathbf{G}$ 与 $\mathbf{A}^{\Gamma}$——从根上消除 $\mathbf{G}$ 与 $\mathbf{A}_{22}$ 的频率基准矛盾！
2. **`APY`（Algorithm for Proven and Young, Misztal et al., 2014）**：当企业累计分型个体突破 **`50,000–100,000+` 头** 时，直接对稠密 $\mathbf{G}_{22}$ 求逆需要 $O(n_2^3)$ 复杂度，内存瞬间爆炸！**`APY`** 利用育种群体有限有效群体大小 $N_e$ 所限定的**独立染色体片段数 $M_e$ 上限**，只抽取核心子集（Core，常仅需固定规模 `10,000–15,000` 头有代表性的经产种畜/祖先）直接求逆 $\mathbf{G}_{cc}^{-1}$，而将其余海量年轻候选（Non-core）条件正交线性化分解为对 Core 的稀疏回归＋对角条件方差——在**核心子集规模固定**的前提下，把新增分型个体的时间与内存复杂度一举压成 **线性 $O(n_2)$**，让百万头基因组个体的单步评估也能快速收敛！（详参 [未知亲本组 UPG 与 APY 大群体求解](../关键词库/基因组预测与数量遗传/未知亲本组UPG与APY大群体求解.md)）

![G 与 A22 基准尺度冲突对齐及 APY 百万级核心稀疏逆矩阵](assets/05-04-g-a22-tuning-and-apy.svg)

---

## 3. 实战工作流模板：`BLUPF90+` 与 `HIBLUP` 单步 `ssGBLUP` 关键指令

```bash
# --- 模块 A：BLUPF90+ 家族标准单步 ssGBLUP 关键参数骨架（经 RENUMF90 统一编号与 PREGSF90 质控） ---
# 假设已在工作目录准备好 phenotype.txt、pedigree.txt、snp_file.txt（固定宽度格式，ID 与 pedigree 一致）与 snp_map.txt

# 1. 在 renumf90 参数文件 (ssgblup.par) 中按“关键字与参数分两行”格式声明 SNP_FILE 与标准单步设置：
# DATAFILE
# phenotype.txt
# TRAITS
# 3
# FIELDS_PASSED TO OUTPUT
# 1
# WEIGHT(S)
# 
# RESIDUAL_VARIANCE
# 3.0
# EFFECT
# 2 cross alpha
# EFFECT
# 1 cross alpha
# RANDOM
# animal
# FILE
# pedigree.txt
# FILE_POS
# 1 2 3 0 0
# SNP_FILE
# snp_file.txt
# INBREEDING
# pedigree
# (CO)VARIANCES
# 1.0
# OPTION AlphaBeta 0.95 0.05     # 设定 0.95*G + 0.05*A_22 混合权重（BLUPF90 默认内置标准参数）
# OPTION tunedG 2                # BLUPF90 调校方式（2 为默认均值+对角匹配；4 为 Vitezica 调校）
# OPTION TauOmega 1.0 0.9        # 示例：若发现系谱断代引起 GEBV 轻微膨胀，经验证后可微调 omega < 1.0
# OPTION method VCE              # 若要同时估方差先开 VCE，纯已知方差预测切回默认 BLUP

renumf90 ssgblup.par
# 核查 renf90.par 中的基因组质控（MAF > 0.01/0.05、CallRate >= 0.90 与 G vs A22 相关性日志！）；
# 生产中仅在前期已做好严格 QC 时再跳过重复检查（no_quality_control），千万不要盲目关闭质控！
blupf90+ renf90.par

# 大群体注意：当分型数 > 50,000+ 时，可切至 BLUP90IOD2 并在 XrefID 标记核心后使用
# OPTION apy Type Position Condition（如指定核心筛选列号与标志值）启用 APY 稀疏求解！
```

```bash
# --- 模块 B：HIBLUP 命令行一站式 ssGBLUP 实战模板（C++ CLI v1.6.0，支持 PLINK 二进制 BED 与系谱联合） ---
# 重要提醒：先用 PLINK / Beagle 完成基因型 QC 与缺失填充；
# 确保 demo.phe、demo.ped（三列 id sire dam，未知亲本按官方要求填 NA，且二者均含表头行）与 demo.fam 严格对齐！

hiblup --single-trait \
  --pheno demo.phe --pheno-pos 2 \
  --dcovar 3 --qcovar 4 \
  --pedigree demo.ped \
  --bfile demo_imputed_qc \
  --add \
  --r2 \
  --threads 8 \
  --out results/hiblup_ssgblup

# 检查重点：
# 1. 查看 .log 核实读入的系谱总个体数、分型个体数以及是否实际进入 ssGBLUP（构建 H 矩阵）！
# 2. 查看 .vars 核对加性遗传力是否有边界粘连；从 .rand 提取单步法 GEBV 请取 **HA** 列（注意：GA 仅用于纯 GBLUP！）；
#    若需与第 02 篇按 (1+F_i)sigma_a^2（或单步对角 H_ii * sigma_a^2）核对可靠度，注意官方教程 --r2 计算以全局 sigma_a^2 为分母。
```

至此，无论是 `GBLUP` 还是单步 `ssGBLUP`，都有一条非常“平均主义”的暗含假定——**它们都默认全基因组 5 万个 SNP 彼此方差完全相等（即“无穷小多基因模型”，Infinitesimal Model）**！可是如果某个抗病性状、毛色或背膘厚其实主要由 **3 个主效 QTL（比如占了 40% 方差）+ 上千个零效应纯背景** 组成，均摊惩罚的 `GBLUP` 把真正的主效大位点狠狠往零压缩了，怎么办？下一篇 [05. 贝叶斯字母表（BayesA/B/Cπ/R）与核方法 RKHS](05-贝叶斯字母表与核方法RKHS.md) 带你进入先验分化的世界。

---

## 4. 配套关键词与参考文献

### 本篇关联关键词卡片
* **单步法整合（本篇新增）**：[单步法 ssGBLUP 与 H 逆矩阵](../关键词库/基因组预测与数量遗传/单步法ssGBLUP与H逆矩阵.md) · [G 与 A22 尺度冲突与混合调校](../关键词库/基因组预测与数量遗传/GA22尺度冲突与混合调校.md) · [未知亲本组 UPG 与 APY 大群体求解](../关键词库/基因组预测与数量遗传/未知亲本组UPG与APY大群体求解.md)
* **前序与衔接**：[系谱关系矩阵 A 与近交系数](../关键词库/基因组预测与数量遗传/系谱关系矩阵A与近交系数.md) · [VanRaden 基因组关系矩阵 GRM](../关键词库/基因组预测与数量遗传/VanRaden基因组关系矩阵GRM.md)

### 参考文献
1. **Legarra A, Aguilar I, Misztal I (2009).** *A relationship matrix including full pedigree and genomic information.* Journal of Dairy Science 92(9):4656–4663. DOI: [10.3168/jds.2009-2061](https://doi.org/10.3168/jds.2009-2061)
2. **Aguilar I, Misztal I, Johnson DL, et al. (2010).** *Hot topic: A unified approach to utilize phenotypic, full pedigree, and genomic information for genetic evaluation of Holstein final score.* Journal of Dairy Science 93(2):743–752. DOI: [10.3168/jds.2009-2730](https://doi.org/10.3168/jds.2009-2730)
3. **Christensen OF, Lund MS (2010).** *Genomic prediction when some animals are not genotyped.* Genetics Selection Evolution 42:2. DOI: [10.1186/1297-9686-42-2](https://doi.org/10.1186/1297-9686-42-2)
4. **Vitezica ZG, Aguilar I, Misztal I, Legarra A (2011).** *Bias in genomic predictions for populations under selection.* Genetics Research 93(5):357–366. DOI: [10.1017/S001667231100022X](https://doi.org/10.1017/S001667231100022X)
5. **Misztal I, Legarra A, Aguilar I (2014).** *Using recursion to compute the inverse of the genomic relationship matrix (APY).* Journal of Dairy Science 97(6):3943–3952. DOI: [10.3168/jds.2013-7752](https://doi.org/10.3168/jds.2013-7752)
6. **官方工具与规范**：[BLUPF90+ & PREGSF90 Official Wiki](https://nce.ads.uga.edu/wiki/doku.php?id=application_programs) · [HIBLUP Official Documentation](https://www.hiblup.com/tutorials) · [Yin et al. (2023) HIBLUP (*Nucleic Acids Research*)](https://doi.org/10.1093/nar/gkac1069)
