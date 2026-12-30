---
title: "基因流、渐渗与局部祖源"
topic: "02-群体遗传与选择信号"
order: 7
depth: "原理与实战工作流（含完整手算推导）"
prerequisites: ["03. 群体结构、祖源推断与低深度基因型似然模型", "06. 自然选择信号扫描（下）：单倍型延伸与群体历史推断"]
updated: "2026-12-30"
aliases: ["基因流、渐渗、局部祖源与祖先重组图（ARG）"]
---

# 基因流、渐渗与局部祖源

> 两个群体共享一段序列，有两种常见解释。它们可能保留了祖先群体中原有的差异，也可能在分化后又交换了遗传信息。加入一个近缘群体和一个外群，可以比较两种共享模式出现的次数，检查这种共享是否偏向某一侧。

把一棵物种树理解成总体分支关系。某一小段 DNA 的家谱可能和物种树不一样。若祖先已有的变异在后代分支中随机保留下来，就可能出现不完全谱系分选。

## 1. 不完全谱系分选（`ILS`）vs 基因流：`ABBA-BABA`、$f_4$ 与 $f$-branch

### 1.1 四群体检验的对称性破缺逻辑

给定已知物种树拓扑 $(((P_1, P_2), P_3), O)$，其中 $O$ 为远缘外群（用于极化祖先等位基因 `A`，衍生等位为 `B`）。在一个双等位多态位点上，若 $P_3$ 携带衍生等位 `B` 而外群 $O$ 为 `A`，同时 $P_1$ 与 $P_2$ 中恰好一个为 `A`、一个为 `B`，只会出现两种偏离物种树的模式：
* **`ABBA`**：$P_1=\text{A},\; P_2=\text{B},\; P_3=\text{B},\; O=\text{A}$（$P_2$ 与 $P_3$ 共享衍生等位）；
* **`BABA`**：$P_1=\text{B},\; P_2=\text{A},\; P_3=\text{B},\; O=\text{A}$（$P_1$ 与 $P_3$ 共享衍生等位）。

在树形关系正确、祖先群体没有相关结构且没有后续基因流的简化模型中，两类不一致的谱系关系是对称的。因此 ABBA 和 BABA 的**期望计数相等**，有限样本中的实际计数仍然会波动。如果 ABBA 系统性偏多，说明在这个顺序下 $P_2$ 与 $P_3$ 共享的衍生等位相对更多。基因流是一种解释，祖先群体结构也可能破坏这种对称性。可参见 [Durand 等的方法论文](https://pubmed.ncbi.nlm.nih.gov/21325092/)。

$$D(P_1, P_2, P_3, O) = \frac{\sum_{i=1}^{L} \big(C_{\text{ABBA}}(i) - C_{\text{BABA}}(i)\big)}{\sum_{i=1}^{L} \big(C_{\text{ABBA}}(i) + C_{\text{BABA}}(i)\big)}$$

![ABBA 与 BABA 模式各出现 60 次和 40 次，D 统计量等于 0.20](assets/reading-02-ancestral-sharing.svg)

*按 P1、P2、P3、外群的顺序读四个字母。两类相差 20 个位点，合计 100 个。D 为 0.20，不能把它解释成 20% 的祖源来自某个群体。*

频率形式常与 $f_4$ 放在一起读。注意符号约定。这里的 D 用 ABBA 减 BABA，而下面 $f_4$ 的第一个括号是 $p_1-p_2$。例如 ABBA 对 D 的分子贡献为正，对下面的 $f_4$ 却为负。换软件前先核对群体顺序和相减方向。

$$f_4(P_1, P_2; P_3, O) = \frac{1}{L}\sum_{i=1}^{L}(p_{i1} - p_{i2})(p_{i3} - p_{iO})$$

* **怎样估计不确定性？** 邻近位点可能共同遗传。把每个位点当独立观测，标准误可能偏小。分块删一法（block jackknife）每次暂时移去一整块，再观察 D 变化多少。用它估计 $\mathrm{SE}(D)$ 后，可以计算 $Z=D/\mathrm{SE}(D)$。分块要考虑连锁范围和可用块数，比较多组群体时还要考虑多重检验。

### 1.2 为什么小窗口里的 D 容易出现极端值

> [!CAUTION]
> 假设窗口里只有 3 个信息位点，恰好都是 ABBA。此时 $D=(3-0)/(3+0)=+1.00$。分母只有 3，换一个位点就可能大幅改变结果。不能把这个数当作很强的渐渗证据，也不能由此排除渐渗。
>
> Martin 等（*MBE*, 2015）提出的 **$f_d$ 统计量** 在分母中将 $P_2$ 与 $P_3$ 替换为该位点二者衍生频率的较大值 $p_D = \max(p_{i2}, p_{i3})$（代表理论最大渗入流），从而把 $f_d$ 稳健锚定在有效渗入比例刻度上；若想同时捕捉 $P_1 \leftrightarrow P_3$ 与 $P_2 \leftrightarrow P_3$ 的双向信号，则选用对称改进版 **$f_{dM}$**（Malinsky 等, *Nat Ecol Evol* 2018）。

### 1.3 多群体树上的“假阳扩散”与 **`f-branch`（$f_b(C)$）** 解耦

设一棵树有 15 个群体。其中 8 个群体都继承了祖先分支 $b$ 上的一段共同历史。若该祖先和外支 $C$ 之间发生过一次基因流，这 8 个后代群体就都可能表现出与 C 的额外共享。八个有信号的比较不一定代表八次独立事件。

**`Dsuite Fbranch`**（Malinsky 等, *Mol Ecol Resour* 2021）将所有三联体估算出的渗入比例 $f_4\text{-ratio}$ 沿着物种树拓扑求所有可能姐妹群比较的中位数与最小值，将共享信号精准**归并回最早的祖先内部枝 $b$**，大幅消除多重相关假警报。

---

## 2. 混合图（`TreeMix / qpGraph`）与局部祖源定代（`RFMix / FLARE`）

| 分析层级 | 代表工具与核心模型 | 回答的核心问题 | 最易踩的统计陷阱 |
|---|---|---|---|
| **宏观混合图与迁移边** | **`TreeMix`**（Pickrell & Pritchard 2012）、**`ADMIXTOOLS 2 (qpGraph / qpAdm)`**（Maier 等, *eLife* 2023） | 哪些群体在树拓扑基础上存在跨越分支的迁移边及混合比例？ | `TreeMix` 盲目拉高迁移边数 $m$ 会过拟合；`qpGraph` 往往存在**多张截然不同拓扑给出同样低的残差 $Z$-score**，绝不能把“某张图没被拒绝”当成唯一历史真相！ |
| **染色体局部祖源（LAI）** | **`RFMix v2`**（Maples 等, 2013）、**`FLARE`**（Browning 等, *AJHG* 2023） | 杂交个体每一条染色体从 `0 Mb` 到末端，哪一段来自源群 A、哪一段来自源群 B？ | **极度依赖上游精确分相（Phasing）与无混血纯净参考面板**；若参考源群本身已混入目标群血统，推断出的局部祖源片段会被系统截短！ |
| **渗入片段长度定代** | 指数衰减模型 / `DATES` / `MALDER` | 这次杂交渗入大约发生在距今多少代之前？ | 忽略**连续多代持续基因流**（把多次脉冲混合硬套单次脉冲指数公式会低估最早混合时间）以及遗传图谱（cM/Mb）局部重组热点偏差 |

### 手算直观：用渗入片段长度反推杂交距今世代 $t$

在单次脉冲混合后经历 $t$ 代随机交配，若目标祖源在杂交群中的总比例为 $m$（$0 < m < 1$），一段连续属于该源群的单倍型在每代单位摩根（Morgan）上遭遇重组并切换到**另一祖源背景**的速率为 $(1 - m)$，因此其遗传长度 $L$（单位：Morgan）近似服从指数分布，均值满足：

$$\mathbb{E}[L] = \frac{1}{(1 - m)\,t} \quad \Longrightarrow \quad \hat{t} \approx \frac{1}{(1 - m)\,\mathbb{E}[L]}$$

* **具体算例**：设某商业杂交品系携带 $m = 20\%$ 的野生外源渗入血统，经 `RFMix v2` 测得野生渗入单倍型片段的平均遗传长度为 **`2.5 cM`（即 `0.025 Morgan`）**。代入公式：
  $$\hat{t} = \frac{1}{(1 - 0.20) \times 0.025} = \frac{1}{0.020} = \mathbf{50\text{ 代}}$$
  （若平均长度长达 `25 cM`，则 $\hat{t} = 5$ 代，一眼锁定是极近期的杂交渗入！）

---

## 3. 群体遗传新基座：祖先重组图（`ARG`）与树序列（`tskit`）

在同一条染色体上，左边一段可能与样本甲最近，右边一段却与样本乙最近。重组使不同区段拥有不同的局部家谱。**祖先重组图（ARG）**把这些局部谱系和它们之间的变化联系起来。用 $\pi$、$F_{ST}$ 或 D 可以概括某个窗口的差异，ARG 则试图描述这些差异背后的谱系关系，推断结果仍有不确定性。

* **从理论不可解到百万样本可扩展**：借助高效的**简洁树序列（Succinct Tree Sequence, `.trees` / `tskit`）**数据结构（Kelleher 等, *Nat Genet* 2019），数百万份人类全基因组的基因型与全部局部共祖树可压缩至普通 VCF 体积的百分之一，并且能在秒级完成遍历。
* **三大主流现代 `ARG` 推断引擎选型**：
  1. **`Relate`**（Speidel 等, *Nat Genet* 2019）：基于 Li–Stephens 隐马尔可夫复制模型推断局部拓扑与分支长度，支持直接输出跨时间的历史选择检验（`CLUES`）与群体大小曲线；适合百至数千份高质分相样本。
  2. **`tsinfer + tsdate`**（Kelleher 等 2019；Wohns 等, *Science* 2022）：可扩展至数十万级超大规模生物银行队列，先重建拓扑再用贝叶斯消息传递推算节点年龄。
  3. **`SINGER`**（Deng 等, *Nat Genet* 2024）：基于 MCMC 对 `ARG` 后验分布做精准采样，在中小样本（数十至数百份）中对分支长度、局部重组断点与 TMRCA 的不确定性刻画最准确。

---

## 4. 实战工作流模板：`Dsuite` 基因流全链路与 `tskit` 树序列解析

```bash
# --- 模块 A：Dsuite 全基因组 ABBA-BABA、f-branch 与局部窗口 f_dM 扫描 ---
# 输入：高质量双等位 SNP VCF（勿做过严 MAF 过滤以免扭曲稀有衍生等位！）、
#       sets.txt（两列：样本ID<TAB>群体名，外群统一标记为 Outgroup）、tree.nwk（有根物种树）

# 1. 计算所有三联体的 D、Z-score、p-value 与 f4-ratio（-j 设为每块 Jackknife 窗口 SNP 数）
Dsuite Dtrios -t tree.nwk -k 40 -o results/dsuite_run cohort.variants.clean.vcf.gz sets.txt

# 2. 运行 f-branch 将冗余两两显著信号精准归因到物种树内部祖先枝，并绘制热图
Dsuite Fbranch tree.nwk results/dsuite_run_tree.txt > results/fbranch_matrix.txt
dtools.py results/fbranch_matrix.txt tree.nwk --outgroup Outgroup --dpi 300

# 3. 锁定关键三联体（如 P1 P2 P3）进行局部滑动窗口 f_d / f_dM 扫描（每窗 100 个信息位点、步长 50）
Dsuite Dinvestigate -w 100,50 cohort.variants.clean.vcf.gz sets.txt test_trios.txt
```

```python
# --- 模块 B：用 tskit 读取 ARG 树序列（.trees），直接计算无偏局部多样性、f4 与平均 TMRCA ---
import numpy as np
import tskit

ts = tskit.load("chr1_inferred.trees")
print(f"Samples={ts.num_samples}, Local trees={ts.num_trees}, SeqLen={ts.sequence_length:.0f} bp")

# 假设树序列 metadata 已记录 4 个群体索引 [0: P1, 1: P2, 2: P3, 3: Outgroup]
pop_samples = [ts.samples(population=p) for p in range(4)]

# 1. 沿染色体按 100 kb 物理窗口直接基于分支长度（mode="branch"）计算期望 f4 与核苷酸多样性 pi
windows = np.linspace(0, ts.sequence_length, int(ts.sequence_length // 100_000) + 1)
f4_win = ts.f4(pop_samples, windows=windows, mode="branch")
pi_p2  = ts.diversity(pop_samples[1], windows=windows, mode="branch")

# 2. 遍历局部树，提取 P2 与 P3 之间跨染色体的平均最近共祖时间（TMRCA，识别局部异常年轻的渐渗区！）
tmrca_records = []
for tree in ts.trees():
    span = tree.interval.right - tree.interval.left
    # 取代表样本对示例（大规模队列可改用 ts.divergence(mode="branch") / 2 向量化求均值！）
    tmrca_p2_p3 = tree.tmrca(pop_samples[1][0], pop_samples[2][0])
    tmrca_records.append((tree.interval.left, tree.interval.right, span, tmrca_p2_p3))

# 向量化等价形式：两群体分支长度平均分歧度 / 2 即平均成对 TMRCA
mean_tmrca_win = ts.divergence([pop_samples[1], pop_samples[2]], windows=windows, mode="branch") / 2.0
print("前 5 个 100kb 窗口 P2-P3 平均 TMRCA (generations):", np.round(mean_tmrca_win[:5], 1))
```

---

## 5. 基因流、局部祖源与 `ARG` 常见排障自查表

| 异常现象 | 底层原因剖析 | 排查与修正方案 |
|---|---|---|
| **所有群体两两 `ABBA-BABA` 几乎全报 $|Z| > 10$** | 树拓扑基部发生过一次古老基因流，导致后代群体集体共享同一信号；或外群存在近缘基因渗入（Outgroup Attraction） | 先跑 `Dsuite Fbranch` 归并到祖先枝；同时更换更远缘外群复核，排查外群本身是否与某支存在基因流 |
| **局部滑窗 $D$ 值飙到 $\pm 1.0$，但该区根本看不出杂交单倍型** | 窗口多态位点数过少或位于低重组/低多样性着丝粒附近，分母接近零放大随机噪声 | 严禁对小窗直接解释 $D$；改用 `Dinvestigate` 输出的 **$f_d$ 或 $f_{dM}$**，并要求窗口至少含 `50–100` 个信息 SNP |
| **`RFMix` 推断出的局部祖源片段异常碎裂且高估杂交世代** | 输入 VCF 分相切换错误（Switch Error）频发，把一条完整渗入片段切成了十几段假短块 | 先用高质大参考板或家系/长读长改进分相（`SHAPEIT5 / WhatsHap`），并在 `RFMix` 中适当检查 `--reanalyze-reference` 开关 |
| **`ARG` 推断出的 TMRCA 在某区域整体偏年轻数倍** | 该区段存在极高缺失率、参考基因组装配塌陷或错误指定的局部重组率/突变率图谱 | 将 `ARG` 异常窗口与可映射性掩膜（Mappability Mask）、测序深度及基因注释叠加核查，剥离组装伪影后再归因正选择或渐渗 |

---

## 参考文献与前置衔接

1. Green RE, Krause J, Briggs AW, et al. (2010). A draft sequence of the Neandertal genome. *Science*, 328(5979):710–722.
2. Martin SH, Davey JW, Jiggins CD (2015). Evaluating the use of ABBA-BABA statistics to locate introgressed loci. *Molecular Biology and Evolution*, 32(1):244–257.
3. Malinsky M, Matschiner M, Svardal H (2021). Dsuite — Fast D-statistics and related admixture evidence from VCF files. *Molecular Ecology Resources*, 21(2):584–595.
4. Speidel L, Forest M, Shi S, Myers SR (2019). A method for genome-wide genealogy estimation for thousands of samples. *Nature Genetics*, 51(9):1321–1329.
5. Kelleher J, Wong Y, Wohns AW, et al. (2019). Inferring whole-genome histories in large population datasets. *Nature Genetics*, 51(9):1330–1338.

* **前置与延伸关联**：[03. 群体结构、祖源推断与低深度基因型似然模型](03-群体结构祖源与低深度似然模型.md) ｜ [06. 自然选择信号扫描（下）：单倍型延伸与群体历史推断](06-单倍型选择扫描与群体历史推断.md) ｜ [ADMIXTURE 混合模型与 K 值陷阱](../关键词库/群体遗传与选择/ADMIXTURE混合模型与K值陷阱.md) ｜ [共祖理论与 PSMC / MSMC2 / SMC++](../关键词库/群体遗传与选择/共祖理论与PSMC_MSMC2_SMC++.md)
