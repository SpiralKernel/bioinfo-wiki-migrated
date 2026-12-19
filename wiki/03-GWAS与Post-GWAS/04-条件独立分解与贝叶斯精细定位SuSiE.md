---
title: "04. 条件独立分解与贝叶斯精细定位（COJO 与 SuSiE）"
topic: "03-GWAS与Post-GWAS"
order: 4
depth: "原理与实战工作流（含完整手算推导）"
prerequisites: ["02. 连锁不平衡（LD）、遗传距离与单倍型衰减分析", "03. 二分类性状不平衡校正、稀有变异集合与 Meta 分析"]
updated: "2026-12-14"
---

# 04. 条件独立分解与贝叶斯精细定位（`COJO` 与 `SuSiE`）

> **本篇定位**：上一步 GWAS 往往会画出一座包含上百个极显著 SNP 的“高耸摩天楼”，但**关联峰最顶端的 Lead SNP 很可能只是无辜的旁观代理（Tag SNP）**，且同一座区域（Locus）底下常常同时隐藏着 2 个甚至更多独立信号！本篇系统打穿**条件联合分解（`GCTA-COJO`）**与**贝叶斯精细定位（`ABF`、`SuSiE`、`SuSiE-RSS`）**，教你把“显著区块”拆解到可交付实验验证的 **95% 可信集合（Credible Set）与后验纳入概率（`PIP`）**。
> **读完你将能**：① 分清 `Locus / Signal / Lead SNP / Causal Variant`，并用矩阵方程手算 $r=0.8$ 下真单信号 `(1,0)` 如何凭空制造双高边际效应 `(1, 0.8)`；② 分辨 `Clumping` 与 `COJO` 条件分析，并理解高共线性时求逆不稳定的根源；③ 手算 Wakefield `ABF` 贝叶斯因子、单信号 95% 可信集合累加（`0.50, 0.30, 0.15 -> 0.95`）与多信号 `PIP`（总和可大于 1）；④ 彻底掌握 **`SuSiE`** 单效应分解 $b = \sum_\ell b^{(\ell)}$，学会用 **`kriging_rss` 与有符号 $R$ 等位对齐**排查导致全区崩溃产生假高 PIP 幽灵信号的 LD 失配雷区！

---

## 引言：为什么 GWAS 排第一的 SNP 往往不是真凶？

拿到一张漂亮的曼哈顿图，科研人员最容易直接把每座峰最高点（Lead SNP）挑出来查最近基因准备做功能验证。但在统计遗传学中，以下两件事每天都在真实发生：
1. 真正起作用的变异 `B` 周围伴随高度连锁不平衡的邻居 `A` 与 `C`（例如 $r^2 > 0.95$）。由于有限样本下的随机表型波动，**完全可能让无功能的 `A` 恰好比真凶 `B` 多拿了一点点统计量而登上 Lead SNP 宝座！**
2. 有时候，基因座里其实存在**两个相邻但条件独立的信号**，或者真正起作用的那个调控突变在芯片设计时根本**没有被覆盖或填充漏掉了**——此时最显著的代理 SNP 只是分走了真凶投下的阴影。

因此，`GWAS` 解决的是“**哪个大区域有关联**”，而**`COJO` + `精细定位（Fine-mapping）`**解决的是“**区域里有几支独立信号，每支信号背后承载作用的不确定性究竟落在哪些具体候选变异上**”。

---

## 1. 条件独立信号分解：`Clumping` vs `GCTA-COJO`

### 1.1 边际斜率与联合效应的矩阵关系：$b_{\text{marginal}} = R b_{\text{joint}}$

在中心化且列方差统一的多元回归 $y = X b_{\text{joint}} + e$ 中，单标记 GWAS 每次只放一列进模型算出来的边际斜率向量，其实近似等于真联合效应乘上**有符号 LD 相关矩阵 $R$**（详见 [条件分析 COJO 与边际联合效应](../关键词库/GWAS与Post-GWAS/条件分析COJO与边际联合效应.md)）：

$$
\begin{pmatrix} b_{1,\text{marginal}} \\ b_{2,\text{marginal}} \end{pmatrix} \approx \begin{pmatrix} 1 & r \\ r & 1 \end{pmatrix} \begin{pmatrix} b_{1,\text{joint}} \\ b_{2,\text{joint}} \end{pmatrix}.
$$

**手算直觉**：设两位点相关系数 $r = 0.80$，真实世界只有位点 1 起作用，即真实联合向量 $b_{\text{joint}} = (1.0, 0)^\top$。跑完单标记 GWAS 后你看见的边际效应却是 **$(1.0, 0.80)^\top$**！第二个位点哪怕没有任何独立生物学作用，一样能拿到极大统计显著性！

反过来，如果真有两个相关位点同时起作用、或者把位点 1 放进模型做条件检验（`GCTA-COJO`），就等价于求解线性方程组 $b_{\text{joint}} = R^{-1} b_{\text{marginal}}$：
* 如果第 2 个位点只是纯代理，控制住第 1 个位点后它的条件 $P$ 值会瞬间垮掉；如果真存在第二个独立来源，哪怕它在边际扫描里信号较弱甚至方向被主信号掩盖（如反号 LD 屏蔽），条件之后反而会凸显出来！
* **矩阵求逆警告**：当两位点极其接近完全连锁（如 $r = 0.99$）时，$R$ 矩阵的行列式 $1 - r^2 \approx 0.02$ 接近奇异——对接近奇异的矩阵求逆，**原始 GWAS 与参考 LD 之间只要有一丁点抽样误差或频率错配，就会把反算出的条件效应急剧放大并产生巨大的正负假峰！**

### 1.2 为何不能拿 `PLINK --clump` 替代 `COJO`？

专题二第 02 篇介绍过的 `Clumping` 只看给定窗口与 $r^2$ 阈值圈边界（低于 $r^2$ 阈值的变异不会单凭物理距离被拉入簇中），**并不拟合联合多元回归模型**：
* 同一块 `clump` 圈里完全可能藏着多个独立信号（例如次级因果变异与 Lead SNP 的 $r^2$ 刚好高于所设阈值而被圈进同一簇，`Clumping` 只保留一个 Lead）；
* 反过来，两个彼此低于 $r^2$ 阈值、看似分在两团的 `clump`，也可能只是共同受某个中间未测单倍型驱动。**只有把已选 SNP 放进条件矩阵方程（`COJO --cojo-slct`）才能评估条件意义下的独立信号。**

![边际到条件矩阵分解与ABF单信号95%可信集合累加](assets/03-04-marginal-vs-joint-and-abf.svg)

---

## 2. 贝叶斯精细定位基础：`ABF`、`PIP` 与 `95% 可信集合`

`COJO` 这种**前向逐步回归**每一步都把最显著的 SNP “选死”塞进背景里——一旦两个位点几乎等价（例如 $r = 0.98$ 且两者先验对称），逐步回归在第一轮把谁选死，另一个立刻失去意义，完全丢掉了“**两者其实共同分担这一信号的不确定性（极端等价时近似各占一半，若计入空模型或先验差异则亦可共同低于 1）**”的珍贵后验信息！

贝叶斯精细定位不强行点名唯一冠军，而是计算每个候选位点成为因果变异的后验概率。

### 2.1 单因果信号假定下的 Wakefield `ABF` 与 95% 可信集合

先假设某个关联区间内**恰有 1 个**作用变异。给定单标记回归估值 $\hat{\beta}$、方差 $V = \mathrm{SE}^2$ 以及预先设定的非零效应先验方差 $W$（Wakefield, 2009），模型 $M_j$（第 $j$ 位点有效）相对于零模型 $M_0$ 的**近似贝叶斯因子（ABF）**为：

$$
\mathrm{ABF}_j = \sqrt{\frac{V}{V + W}} \exp\!\left( \frac{\hat{\beta}^2 W}{2V(V + W)} \right).
$$

若先验权重 $\pi_j$ 相等，**条件于该区恰有一个作用变异时**，候选 $j$ 的后验概率即为：

$$
\mathrm{PIP}_j = \frac{\pi_j \mathrm{ABF}_j}{\sum_k \pi_k \mathrm{ABF}_k}.
$$

**手算可信集合与三大语义红线**（详见 [精细定位 PIP 与可信集合 CS](../关键词库/GWAS与Post-GWAS/精细定位PIP与可信集合CS.md)）：
设某区间有 4 个候选 `A, B, C, D`，算得 $\mathrm{ABF}$ 分别为 `50, 30, 15, 5`，等先验归一化后各占后验 `0.50, 0.30, 0.15, 0.05`：
* 从大到小排序累加：纳入 `{A}` 得 `0.50`，纳入 `{A, B}` 得 `0.80`，纳入 **`{A, B, C}` 恰好达到 `0.95`**，于是 **`{A, B, C}` 构成该单信号的 95% 可信集合（Credible Set, CS）**。
* **最容易说错的三句话**：
  1. `CS` 含 3 个成员，意思是“**在这套模型与假定该区有1个作用变异条件下，把真信号囊括进这个集合的后验概率 ≥ 95%**”——绝不是“这 3 个都是因果变异”，也不是“每个都有 95% 概率”！
  2. 如果 `A` 和 `B` 完全连锁（$r^2 = 1$）且先验对称，哪怕样本量扩增到一百万，两者在该信号上的条件后验永远保持相等（各自至多只分走 `0.50` 概率）——统计检验永远创造不出基因组历史重组中从未出现过的差异，此时必须借助表观/编码功能注释信息打破僵局；
  3. 仅在已知候选内部归一化是在**“假设该区确定至少有 1 个信号”的条件空间**里算占比，若整个区域微弱峰本身连空模型都压不住，切勿忽略零模型概率。

### 2.2 允许多个作用变异时：`PIP` 总和为什么不再是 1？

一旦允许区域同时存在多枚作用变异，后验空间就要枚举如 $\{A\}$、$\{B\}$、$\{A, C\}$ 等不同集合配置。假设这三个模型的后验概率分别为 `0.40, 0.20, 0.40`，那么：
* 变异 `A` 出现在 `{A}` 和 `{A, C}` 两个模型里 $\implies \mathrm{PIP}_A = 0.4 + 0.4 = \mathbf{0.80}$；
* $\mathrm{PIP}_B = \mathbf{0.20}$；$\mathrm{PIP}_C = \mathbf{0.40}$；
* 三者全部相加 $= 0.8 + 0.2 + 0.4 = \mathbf{1.40}$——这恰好等于**模型框架下该区间预期纳入的因果变异数 $\mathbb{E}[\text{纳入数}]$**（注意：当模型允许强共线共享或存在多个组件时，该总和不直接等于“可辨识的独立信号个数”）。因此多信号模型里再不能像单信号那样简单把全区最大的 `PIP` 一路从头加到 `0.95` 当成一个大集合，而必须**为每一个单效应分量各自拆分出独立的可信集合**！

---

## 3. `SuSiE` 与 `SuSiE-RSS`：多信号分解与 LD 失配致命陷阱

Wang 等（2020）和 Zou 等（2022）提出的 **`SuSiE`（Sum of Single Effects）** 彻底重塑了多信号精细定位（详参 [SuSiE 模型与 LD 匹配诊断](../关键词库/GWAS与Post-GWAS/SuSiE模型与LD匹配诊断.md)）。

### 3.1 “单效应之和”的绝妙代数结构

`SuSiE` 将整块基因型效应向量写作最多 $L$ 个**单效应向量（Single-effect vectors）之和**：

$$
\boldsymbol{b} = \sum_{\ell=1}^{L} \boldsymbol{b}^{(\ell)}.
$$

每个 $\boldsymbol{b}^{(\ell)}$ 极其简单——**全向量只能有 1 个非零位点**，到底选到第 $j$ 位点的后验概率向量是 $\boldsymbol{\alpha}_\ell = (\alpha_{\ell 1}, \dots, \alpha_{\ell p})$（满足 $\sum_j \alpha_{\ell j} = 1$）。通过迭代坐标上升（IBSS）：每一轮先减掉其余 $L-1$ 个分量当前的解释贡献，再用纯单信号贝叶斯更新当前分量 $\ell$！
* **变量的综合 `PIP`**：某个 SNP $j$ 至少被 $L$ 个独立分量之一选中的综合后验概率等于“一个都没有选中它的补集”：

$$
\mathrm{PIP}_j = 1 - \prod_{\ell=1}^{L} (1 - \alpha_{\ell j}).
$$

例如设 $L=2$ 且第 1 分量给它 $\alpha_{1j} = 0.80$、第 2 分量给 $\alpha_{2j} = 0.30$，则 $\mathrm{PIP}_j = 1 - (1-0.80)(1-0.30) = \mathbf{0.86}$。

* **只报告带有足够高 `Purity` 的可信集合**：`SuSiE` 会为每个有实质信息的分量独立给出一个 95% 可信集合，并计算集合内部所有候选位点成对相关绝对值的最小值（**`Purity` / `min_abs_corr`，默认门槛 `>= 0.5`**）——那些没有解释实质信号、概率分散摊在全区百余个互不相关背景位点上的多余分量（因为设的 $L=10$ 只是最大容量上限，并非真实信号数！）会被自动过滤掉。同时请注意：**`Purity` 只度量集合内部候选之间的 LD 紧密度，并不检验统计学显著性（例如只含 1 个 SNP 的单元素集合，按定义 `Purity = 1.0`）**。

![SuSiE多单效应迭代分解与可信集合Purity示意](assets/03-04-susie-iterative-single-effects.svg)

### 3.2 `SuSiE-RSS` 最致命的雷区：外部 LD 失配制造“幽灵高 PIP 峰”！

手里如果没有原始个体的全部基因型矩阵 $X$，只能用汇总统计量（$Z$-score 或 $\hat{\beta}/\mathrm{SE}$）配合参考面板提取的相关矩阵 $R$ 跑 **`susie_rss`**。**这是整个 Post-GWAS 流程中翻车率最高的一环**！

为什么汇总版精细定位对 LD 矩阵这么娇气？回忆前面 `SuSiE` 内部拟合的本质依然在反解方程 $R \boldsymbol{b} \approx \boldsymbol{z}/\sqrt{n}$！只要参考 LD 矩阵 $R$ 与当前 GWAS 样本的内部 LD 结构不吻合（或者在 Meta 分析中各位点有效样本量 $N_j$ 差异很大却只粗暴传入单一 `median(N)`）——例如：
1. 拿全人类泛面板（甚至跨祖源 / 另一养殖场品系）的 LD 矩阵配本队列 GWAS；
2. GWAS 汇总表做了效应等位翻转，却忘了按完全一致的等位方向生成**有符号 $R$**；
3. Meta 分析里不同位点来自不同子队列样本数（$N_j$ 参差不齐），导致两位点经验相关的真实样本交集与全局平均 $R$ 产生系统偏离；

一旦发生这类错配，迭代优化器就会误以为“明明高 LD 的两个位点怎么观测 $Z$ 值差这么大？肯定它们背后有多个彼此符号相反的强因果信号在抵消！”，从而**凭空捏造出一堆拥有 `PIP > 0.99` 的超高置信虚假可信集合（幽灵峰）**！

![SuSiE-RSS参考LD失配与kriging_rss诊断机制](assets/03-04-susie-rss-ld-mismatch-diagnostic.svg)

**官方救命诊断（必做！）**：在输出 `susie_rss` 结果前，必须运行 `susieR` 自带的 **`kriging_rss(z, R, n)`** 与 **`estimate_s_rss(z, R, n)`**：
* `estimate_s_rss` 估计全局不一致/膨胀正则参数 $s \in [0, 1]$（理想完全匹配应紧贴 **`0`**）；但**切勿自行划定“$s < 0.05$ 就绝对安全”的经验放行线**——官方对比案例（Zou et al., 2022）已表明即使在 $s \approx 0.005$ 的极小值下，局部参考/等位失配仍可诱发虚假的高 `PIP` 可信集合；
* `kriging_rss` 借助其余所有相邻 SNP 根据参考 $R$ 预测每个位点理应出现的条件期望 $\mathrm{E}[z_j \mid z_{-j}]$，如果散点图里看到某个高 $|Z|$ 位点远远偏离对角线或出现反向离群点（提示等位符号可能填反、Meta 中该位点 $N_j$ 异常缩水或跨群体 LD 断裂），必须立刻排查等位翻转或换回**样本内（In-sample）LD**再跑！

---

## 4. 实战工作流模板：`GCTA-COJO` 与 `SuSiE-RSS`（含 `kriging_rss` 自检）

```bash
# --- 模块 A：GCTA-COJO 条件独立信号逐步分解 ---
# 1. 准备严格规范的 8 列 .ma 输入表（必须包含完整表头！）：SNP A1 A2 freq b se p N
#    注意：A1 为效应等位、freq 为 A1 频率、b 为 A1 效应（二分类性状的 b 必须为 log(OR)，绝不可传原始 OR）；
#    按表头列名精确提取，并保证 SNP ID 与 --bfile 参考样本的 .bim 完全逐字对应！
awk 'BEGIN{OFS="\t"}
     NR==1{for(i=1;i<=NF;i++) idx[$i]=i; print "SNP","A1","A2","freq","b","se","p","N"; next}
     {print $(idx["SNP"]),$(idx["EA"]),$(idx["OA"]),$(idx["EAF"]),$(idx["BETA"]),$(idx["SE"]),$(idx["P"]),$(idx["N"])}' \
     results/gwas.harmonized.tsv > results/gwas_for_cojo.ma

# 2. 使用与 GWAS 同源、样本一致的参考基因型计算条件独立信号（非人或特殊组装加 --autosome-num）
#    高共线性警告：默认 --cojo-collinear 0.9 限制候选 SNP 对已选 SNP 集合的多重回归 R^2 <= 0.9，防止求逆失稳
gcta64 --bfile results/cohort.qc_in_sample \
  --cojo-file results/gwas_for_cojo.ma \
  --cojo-slct --cojo-p 5e-8 \
  --cojo-collinear 0.9 \
  --thread-num 8 \
  --out results/cojo_independent_signals
```

```r
# --- 模块 B：R 语言 susieR 运行基于汇总统计量 + 样本内有符号 LD 的精细定位与诊断 ---
library(data.table)
library(susieR)

# 1. 提取某显著峰（例 chr1: 10,000,000 - 11,000,000 bp）的对齐汇总统计量与同批样本 PLINK2 有符号 r 矩阵
#    前期在 shell 用（先确认位点 ID 唯一；若家系含非 founder 按需显式核查 --nonfounders）：
#    plink2 --bfile results/cohort.qc_in_sample --chr 1 --from-bp 10000000 --to-bp 11000000 \
#      --r-unphased square ref-based --out results/region_ld
#    用 .unphased.vcor1.vars 的实际输出顺序精确重排 locus！
#    符号对齐法则（以 LD 文件中的计数等位为准，此处 ref-based 对应 ALT，也须在导出列表核对）：
#    若发现某位点 GWAS 的 EA 恰好与 LD 计数等位相反（例如 EA == REF），仅选一种单边修正：
#      - 保留 LD 不动时，仅对 Z 与 bhat 取反（z <- D %*% z）；
#      - 或保留 GWAS 方向不动时，仅翻转 LD 矩阵（R <- D %*% R %*% D，D 为对角 ±1 阵）；绝不可对本已失配的二者同时取反！
locus <- fread("results/region_chr1_harmonized.tsv") # 含 SNP, BETA, SE, Z, N
vars <- fread("results/region_ld.unphased.vcor1.vars", header = FALSE)[[1]]
R <- as.matrix(fread("results/region_ld.unphased.vcor1", header = FALSE))
rownames(R) <- colnames(R) <- vars
locus <- locus[match(vars, SNP)] # 严格按 LD 矩阵行列顺序重排，并确认无 NA / 对称 / diag(R)==1

# 2. 强烈建议的 LD 一致性排雷（运行精细定位前先验明正身！）
z <- locus$BETA / locus$SE
n_med <- median(locus$N) # 若各 SNP 在 Meta 中的 N_j 差异很大，单一 median(N) 仍会带来残余失配风险
s_est <- estimate_s_rss(z, R, n = n_med)
cat(sprintf("Estimated LD-Z mismatch statistic s = %.4f\n", s_est))

diag_res <- kriging_rss(z, R, n = n_med)
# 可视化 diag_res$plot 检查是否存在偏离预期对角线的离群点（例如效应符号翻错或 N 异常骤降！修正确保对齐后再继续）

# 3. 拟合多信号 SuSiE-RSS（传入 bhat 与 shat 时走 Wald 路径；未传 var_y 则默认在标准化 var(y)=1 尺度拟合）
fit <- susie_rss(
  bhat = locus$BETA,
  shat = locus$SE,
  R = R,
  n = n_med,
  L = 10,
  estimate_residual_variance = FALSE # 使用外部参考面板时通常设为 FALSE 更稳；若使用完全样本内精确 LD 可设 TRUE
)
if (!isTRUE(fit$converged)) warning("SuSiE-RSS 尚未完全收敛，请检查 max_iter 与 LD 矩阵条件数！")

# 4. 提取通过纯度过滤（purity >= 0.5）的 95% 可信集合与每枚 SNP 综合 PIP
print(fit$sets)
out_pip <- data.table(SNP = locus$SNP, PIP = fit$pip)
print(out_pip[order(-PIP)][1:15])
```

假设我们已经通过 `COJO` 和 `SuSiE` 把上百个连坐信号缩成了一个只有 3 个候选 SNP 的 `95% 可信集合`——而且里面全落在非编码调控区（内含子或远端基因间区）！**这 3 个突变究竟调控了哪个下游靶基因、是不是通过改变基因表达或可变剪接才最终影响复杂性状？** 这正是下一篇《05. 分子 QTL、贝叶斯共定位（coloc）与 SMR / TWAS 整合》要架起的分子桥梁。

---

## 5. 配套关键词与参考文献

### 本篇关联关键词卡片
* **信号分解与精细定位（本篇新增）**：[条件分析 COJO 与边际联合效应](../关键词库/GWAS与Post-GWAS/条件分析COJO与边际联合效应.md) · [精细定位 PIP 与可信集合 CS](../关键词库/GWAS与Post-GWAS/精细定位PIP与可信集合CS.md) · [SuSiE 模型与 LD 匹配诊断](../关键词库/GWAS与Post-GWAS/SuSiE模型与LD匹配诊断.md)
* **前序与衔接**：[GWAS 结果 Harmonization 与 Meta 分析](../关键词库/GWAS与Post-GWAS/GWAS结果Harmonization与Meta分析.md) · [连锁不平衡 D、r² 与 D′](../关键词库/群体遗传与选择/连锁不平衡D_r2与D撇.md)

### 参考文献
1. **Yang J, Ferreira T, Morris AP, et al. (2012).** *Conditional and joint multiple-SNP analysis of GWAS summary statistics identifies additional variants influencing complex traits (GCTA-COJO).* Nature Genetics 44(4):369–375. DOI: [10.1038/ng.2213](https://doi.org/10.1038/ng.2213)
2. **Wakefield J (2009).** *Bayes factors for genome-wide association studies: comparison with P-values.* Genetic Epidemiology 33(1):79–86. DOI: [10.1002/gepi.20359](https://doi.org/10.1002/gepi.20359)
3. **Wang G, Sarkar A, Carbonetto P, Stephens M (2020).** *A simple new approach to variable selection in regression, with application to genetic fine mapping (SuSiE).* JRSS-B 82(5):1273–1300. [PMC10201948](https://pmc.ncbi.nlm.nih.gov/articles/PMC10201948/)
4. **Zou Y, Carbonetto P, Wang G, Stephens M (2022).** *Fine-mapping from summary data with the "Sum of Single Effects" model (SuSiE-RSS).* PLOS Genetics 18(7):e1010299. [PMC9337707](https://pmc.ncbi.nlm.nih.gov/articles/PMC9337707/)
5. **官方工具与规范**：[GCTA-COJO Documentation](https://yanglab.westlake.edu.cn/software/gcta/#COJO) · [susieR Finemapping & RSS Vignettes](https://stephenslab.github.io/susieR/articles/finemapping_summary_statistics.html)
