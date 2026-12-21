---
title: "07. 基因流、渐渗、局部祖源与祖先重组图（ARG）"
topic: "02-群体遗传与选择信号"
order: 7
depth: "原理与实战工作流（含完整手算推导）"
prerequisites: ["03. 群体结构、祖源推断与低深度基因型似然模型", "06. 自然选择信号扫描（下）：单倍型延伸与群体历史推断"]
updated: "2026-12-21"
---

# 07. 基因流、渐渗、局部祖源与祖先重组图（`ARG`）

> **本篇定位**：第 03 篇的 `PCA / ADMIXTURE` 只能看到全基因组的平均混合轮廓，却分不清“两个群体长得像”究竟源于**共同古老祖先（不完全谱系分选 `ILS`）**还是**分化之后的跨群体基因流（Introgression / Gene Flow）**；第 06 篇的 `PSMC / SMC++` 也只能反演单群体或成对群体的有效大小轨迹。本篇补齐现代群体遗传的最后一块拼图——从全基因组四群体 **`ABBA-BABA`（$D / f_4$）与 $f$-branch**、局部窗口 **$f_d$**、**混合图（`TreeMix / qpGraph`）**、**局部祖源定代（`RFMix / FLARE`）**，一直推进到将全基因组全部演化树无损压缩的**祖先重组图（`ARG` / `tskit`）**。
>
> **读完你将能**：① 用手算分清 `ABBA-BABA` 检验如何用对称性抵消不完全谱系分选，并解释为什么局部滑窗不能直接算 $D$ 而必须改用 $f_d$；② 理解 $f$-branch 如何把大量两两显著的 $D$ 值拆回真正的“内部祖先枝基因流事件”；③ 从渗入单倍型片段长度分布 $L \sim \text{Exp}(r \cdot t)$ 亲手反推出混合距今多少代；④ 掌握 `Dsuite Dtrios + Fbranch` 与 `tskit` 树序列计算局部多样性及共祖时间（TMRCA）的实战代码。

---

## 1. 不完全谱系分选（`ILS`）vs 基因流：`ABBA-BABA`、$f_4$ 与 $f$-branch

### 1.1 四群体检验的对称性破缺逻辑

给定已知物种树拓扑 $(((P_1, P_2), P_3), O)$，其中 $O$ 为远缘外群（用于极化祖先等位基因 `A`，衍生等位为 `B`）。在一个双等位多态位点上，若 $P_3$ 携带衍生等位 `B` 而外群 $O$ 为 `A`，同时 $P_1$ 与 $P_2$ 中恰好一个为 `A`、一个为 `B`，只会出现两种偏离物种树的模式：
* **`ABBA`**：$P_1=\text{A},\; P_2=\text{B},\; P_3=\text{B},\; O=\text{A}$（$P_2$ 与 $P_3$ 共享衍生等位）；
* **`BABA`**：$P_1=\text{B},\; P_2=\text{A},\; P_3=\text{B},\; O=\text{A}$（$P_1$ 与 $P_3$ 共享衍生等位）。

如果 $P_1$ 与 $P_2$ 仅在分化前与 $P_3$ 发生随机的**不完全谱系分选（ILS）**，由于 $P_1$ 和 $P_2$ 与 $P_3$ 对称，全基因组汇总的 `ABBA` 与 `BABA` 期望计数必然严格相等！一旦 $P_3$ 与 $P_2$ 之间发生过分化后的**基因流（渐渗）**，`ABBA` 就会系统性多于 `BABA`。由此定义 **Patterson's $D$ 统计量**（Green 等, *Science* 2010；Durand 等, *MBE* 2011）：

$$D(P_1, P_2, P_3, O) = \frac{\sum_{i=1}^{L} \big(C_{\text{ABBA}}(i) - C_{\text{BABA}}(i)\big)}{\sum_{i=1}^{L} \big(C_{\text{ABBA}}(i) + C_{\text{BABA}}(i)\big)}$$

使用群体等位频率 $p_{i1}, p_{i2}, p_{i3}, p_{iO}$ 时，单个位点的连续形式等价于经典 **$f_4$ 统计量**的归一化版本：

$$f_4(P_1, P_2; P_3, O) = \frac{1}{L}\sum_{i=1}^{L}(p_{i1} - p_{i2})(p_{i3} - p_{iO})$$

* **显著性检验绝不能做普通位点二项检验！** 相邻位点存在连锁不平衡（LD），必须把基因组切成定长块（如 `1–5 Mb` 或每块固定 `500–1,000` 个多态位点）执行 **Block Jackknife** 计算标准误 $\text{SE}(D)$ 与 $|Z| = |D / \text{SE}(D)|$（常规显著门槛 $|Z| > 3$，对应约 $p < 2.7 \times 10^{-3}$）。

### 1.2 局部窗口为什么禁用 $D$ 而必须用 $f_d$ / $f_{dM}$？

> [!CAUTION]
> **手算警钟（低多样性区 $D$ 统计量虚假飙高）**：假设一个受强背景选择压缩的小窗口里只有 `3` 个信息位点，偶然出现 `ABBA = 3, BABA = 0`，此时窗口内 $D = (3-0)/(3+0) = \mathbf{+1.00}$ 爆表！但这里根本没有强渗入，只是分母太小导致方差剧烈膨胀。
>
> Martin 等（*MBE*, 2015）提出的 **$f_d$ 统计量** 在分母中将 $P_2$ 与 $P_3$ 替换为该位点二者衍生频率的较大值 $p_D = \max(p_{i2}, p_{i3})$（代表理论最大渗入流），从而把 $f_d$ 稳健锚定在有效渗入比例刻度上；若想同时捕捉 $P_1 \leftrightarrow P_3$ 与 $P_2 \leftrightarrow P_3$ 的双向信号，则选用对称改进版 **$f_{dM}$**（Malinsky 等, *Nat Ecol Evol* 2018）。

### 1.3 多群体树上的“假阳扩散”与 **`f-branch`（$f_b(C)$）** 解耦

当系统树上有 15 个物种/群体时，如果历史上在**祖先内部枝 $b$** 与外支 $C$ 发生过**仅仅一次**基因流，那么祖先枝 $b$ 下面衍生出的全部 8 个现存后代都会在两两 `ABBA-BABA` 检验中报出极显著的 $D > 0$——初学者很容易误写成“这 8 个群体各自独立发生了 8 次杂交”！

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

传统分析将 VCF 压缩成单个窗口里的 $\pi$、$F_{ST}$ 或 $D$，丢失了大量跨位点拓扑信息。实际上，整条染色体在重组作用下的完整演化史是一个**沿着基因组坐标不断切换局部共祖树（Local Trees）的有向无环图**——即**祖先重组图（Ancestral Recombination Graph, `ARG`）**。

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
