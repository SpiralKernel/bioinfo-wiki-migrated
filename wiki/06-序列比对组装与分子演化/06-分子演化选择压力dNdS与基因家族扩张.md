---
title: "06. 分子演化选择压力 dN/dS 与基因家族扩张"
topic: "06-序列比对组装与分子演化"
order: 6
depth: "密码子演化计数、PAML 枝位点 LRT 与 CAFE5 生灭"
prerequisites: ["01. 双序列与多序列比对及远缘同源检索", "05. 系统发育树构建定年与不完全谱系分选"]
updated: "2026-12-16"
---

# 06. 分子演化选择压力 `dN/dS` 与基因家族扩张

> **本篇定位**：找到某物种特异扩张的免疫基因或飞行耐寒相关基因后，最后一块演化拼图通常是回答两道经典问题：**① 这个基因有没有遭受适应性正选择（$d_N/d_S > 1$）或选择放松？② 哪些基因家族在目标祖先分枝上显著扩张或收缩？** 然而这也是假阳性重灾区——比对空位错位、错拿单物种群内 SNP 算 `dN/dS`、`codeml` 没开多轮多重校正，都会把大量中性漂变或假同源吹成“达尔文正选择”！本篇为全专题六做严谨收官。
> **读完你将能**：① 从密码子简并性手算 **`Nei–Gojobori` 路径位点数**（如 `TTT` $S=1/3, N=8/3$，`CTG` $S=4/3, N=5/3$，`ATG` $S=0, N=3$；多步路径如 `TTT→TCA` 均值 $S_d=0.5, N_d=1.5$）与比例估计 $\omega = d_N/d_S$（如 $p_S=0.20, p_N=0.02$ 保留全精度计算得 $d_S=0.232616, d_N=0.020272 \implies \omega = \mathbf{0.0871}$）；② 准确分辨 `PAML codeml` 位点、分枝、**枝–位点 Model A（Test 2：`fix_omega=1, omega=1` vs `fix_omega=0` LRT + `BH-FDR`）**及 **`HyPhy (aBSREL / RELAX)`**，并彻底排雷“MSA 错位假阳性”与“群体内多态性禁止直套 `dN/dS`”；③ 掌握 **`CAFE5`** 基因家族生灭模型（$\lambda$ 估计、`-k` Gamma 速率异质性与误差模型 `-e`）的预筛与输入规范。

---

## 1. 选择压力 $\omega = d_N/d_S$ 的计算本源与物理含义

一个基因在分化过程中承受的自然选择方向，浓缩在非同义替换率 $d_N$（每非同义位点平均替换数）与同义替换率 $d_S$（每同义位点平均替换数）之比 $\omega = d_N / d_S$ 里（详参 [选择压力 dNdS 与 Nei–Gojobori 路径](../关键词库/序列与演化/选择压力dNdS与Nei_Gojobori路径.md)）：
* **$\omega < 1$（纯化/负选择，Purifying Selection）**：绝大多数保守管家蛋白与核心酶均如此（常见 `0.02–0.3`），氨基酸变动有害，被自然选择无情清除；
* **$\omega = 1$（中性演化，Neutral）**：氨基酸变不变无所谓（常见于假基因或完全冗余区域）；
* **$\omega > 1$（正选择/达尔文适应性多样化选择，Positive Selection）**：氨基酸加速变动带来生存优势（常见于宿主–病原军备竞赛蛋白、生殖识别分子与抗逆通道关键残基）。

### 1.1 手算密码子潜在同义/非同义位点：`TTT`、`CTG`、`ATG`

为什么计算 $d_N/d_S$ 时，分母不是简单的“非同义突变的位点占 `2/3`”？看古典 `Nei–Gojobori (1986)` 路径计数（考察每个单核苷酸邻近突变中不变成终止子的非终止突变）：
* **`ATG`（甲硫氨酸 Met，标准遗传密码中 Met 仅此 1 个编码密码子）**：三位上共有 9 个单步突变（第 1 位 `CTG/TTG/GTG` 全非同义、第 2/3 位全非同义，无终止突变）$\implies$ **$S = \mathbf{0}$、$N = \mathbf{3}$**！
* **`TTT`（苯丙氨酸 Phe，仅 `TTT/TTC` 2 码）**：前两位任意突变均改变氨基酸（贡献 $0+0$）；第 3 位 3 种非终止变化中只有 `T->C` 产 `TTC` 同义 $\implies$ **$S = \mathbf{1/3}\,(0.3333)$、$N = \mathbf{8/3}\,(2.6667)$**；
* **`CTG`（亮氨酸 Leu，6 重简并码）**：第 1 位 3 个非终止突变中只有 `C->T`（`CTG->TTG`）是同义 Leu（贡献 $1/3$）；第 2 位 `0`；第 3 位 3 个突变 `CTA/CTC/CTT` 全仍为 Leu（贡献 $3/3=1$）$\implies$ **$S = \mathbf{4/3}\,(1.3333)$、$N = \mathbf{5/3}\,(1.6667)$**；
* **两密码子间多步最短路径示例（`TTT` vs `TCA`）**：相差第 2、3 位共 2 处，存在 2 条无终止中介最短路径——`TTT → TCT(Ser, 非同义) → TCA(Ser, 同义)` 得 `(1S, 1N)`，以及 `TTT → TTA(Leu, 非同义) → TCA(Ser, 非同义)` 得 `(0S, 2N)`，两条最短路径等权平均 $\implies$ **$S_d = 0.5, N_d = 1.5$**（两端序列潜在 $S, N$ 取平均；若某路径必经终止密码子则排除）；
* **全序列算例**：设对齐后共测出有效 $S_{\text{sites}} = 200,\; N_{\text{sites}} = 700$，两物种间分出 $S_d = 40$ 个同义差与 $N_d = 14$ 个非同义差 $\implies$ 表观差率 $p_S = 0.20,\; p_N = 0.02$；以未舍入精度代入 Jukes–Cantor 校正得 $d_S = 0.232616,\; d_N = 0.020272 \implies \omega = d_N / d_S = \mathbf{0.0871}$！（注：若拿四舍五入后 `0.0203 / 0.2326` 直接相除会错成 `0.0873`；另在 $d_S=0$ 或高度接近饱和时不能硬算点比值，应结合置信区间与饱和核查解读）。

> **三大 `dN/dS` 致命误区（只要中一条，结果全盘不可信！）**：
> 1. **绝对禁止把同一物种“群体内多态性位点（SNP）”拿来当物种间固定分歧算 `dN/dS > 1`！**（Kryazhimskiy & Plotkin, 2008）：单群体内部个体间多态等位基因尚未被长期选择清除/固定，其内部观测的 $p_N / p_S$ 与 $\omega$ 甚至在强烈纯化或正选择下不满足单调关系，检测群内选择请回到专题二第 05–06 篇（`Tajima's D / iHS / XP-CLR` + **`McDonald–Kreitman (MK)` 对比群内 vs 群间**！）；
> 2. **比对前段移码与未清理的局部错位空位（Alignment Error）**：只要 `MAFFT` 对齐处差 1 个完整密码子空位（如配图 `PAML/MSA` 错位示意中整体右移 1 个密码子），原本零错配的片段瞬间在错位区间 **第 2–8 列爆出 7 个连续假非同义密码子列**（单独的假对齐极端案例甚至可将估计 $\omega$ 拉高至 `8.0` 水平），大量高通量扫描冒出的虚假“正选择基因”实则来自对齐错位或低质量外显子预测；
> 3. **背景全基因平均 $\omega < 1$ 不等于没有正选择**：一个 **`500` 个密码子** 的蛋白哪怕有 **`5` 个（1%）** 表面活性位点承受剧烈正选择（$\omega = 5$），只要其余 **`495` 个（99%）** 死守结构核心（$\omega = 0.05$），按位点加权算术均值也仅 **`0.0995`（`~0.10`）**——因此必须使用允许不同位点分层的**枝–位点模型**！

![Nei-Gojobori 密码子 S/N 计数算例、ω区间及群内多态陷阱图](assets/06-06-dnds-nei-gojobori-and-omega.svg)

---

## 2. `PAML codeml` 模型矩阵与 `HyPhy`：`LRT` 检验与假阳性控制

| 模型家族（`codeml` / `HyPhy`） | 核心假设与零/备择对 | 显著判定与必需防线 |
|---|---|---|
| **位点模型（`M1a vs M2a`、`M7 vs M8`）** | 假定各枝平均相等，检验整个编码序列中**是否存在一小部分位点一直处在正选择** | `M1a–M2a` 与 `M7–M8` 常以 `df = 2` 做 `2Δℓ` 检验；正选择 Gene 通过后再查 `BEB (> 0.95)` 候选位点 |
| **分支模型（`Two-ratio` vs `M0`）** | 检验单个前景类别枝的 $\omega_1$ 是否与背景 $\omega_0$ **不等**（`df = 1`） | **注意**：若仅仅测出 $\omega_1 = 0.45 > \omega_0 = 0.12$，只代表“前景分支平均估计值更高”，既不证正选择，也不能单凭该结果确证选择放松！ |
| **枝–位点模型 A（Test 2：`model=2, NSsites=2`）** | 专门锁定**“在特定前景枝 `#1` 上是否出现 $\omega_2 > 1$ 位点”**（零模型设 `fix_omega=1, omega=1` vs 备择设 `fix_omega=0`，此卡中的 `omega=1.5` 仅为迭代初值！） | 检验统计量 $2\Delta\ell = 2(\ell_{\text{alt}} - \ell_{\text{null}})$，边界分布采用 `0.5 χ²_0 + 0.5 χ²_1`（5% 临界值约 `2.706`，保守 `χ²_1` 临界值约 `3.841`），批扫全基因+多前景组合时务必对目标检验集合执行 **`BH-FDR < 0.05`**，并给零/备择或每组建**独立工作目录**防 `rst/mlc` 覆盖！ |
| **`HyPhy (aBSREL / FEL / RELAX)`** | 现代基于似然的多线程套件：`aBSREL` 支持任意枝异质性；**`RELAX` 检验选择强度分布参数 $K=1$ vs 自由 $K$**（在 LRT 显著下，以 $K < 1$ 示松弛、$K > 1$ 示纯化与正选择均同步强化） | 需按 HyPhy 格式标注树分支 `{Foreground}` / `{Reference}`！`RELAX` 用于鉴别整体选择松弛 vs 强化，**不能替代 MSA 错位/假同源检查去排除比对伪迹**！ |

![PAML codeml 枝位点 Model A 检验架构与比对错位假阳性图](assets/06-06-paml-branch-site-and-msa-trap.svg)

---

## 3. 基因家族扩张与收缩：`CAFE5` 生灭（Birth–Death）模型

拿到 `OrthoFinder` 产出的全物种同源家族（Orthogroups）拷贝数矩阵，须先转换为包含 **`Desc`、`Family ID` 与各物种整数计数** 的规范制表符表（物种名须与带绝对时间的有根二叉超度量树叶名一一精确匹配），再交给随机生灭模型 **`CAFE5`（Mendes et al., 2021）**评估家族变化是否显著偏离随机期望（详参 [基因家族扩张收缩 CAFE5 生灭模型](../关键词库/序列与演化/基因家族扩张收缩CAFE5生灭模型.md)）：
* **核心参数 $\lambda$（基因获得与丢失率）与 Gamma 异质性 `-k`**：允许不同基因家族自带不同的速率档位（避免超高变家族拖垮全群 $\lambda$ 估计）；
* **必备的输入过滤、误差建模与输出判读三道红线**：
  1. **过滤极端超大/高方差家族（区分判据 `max_copy > 100` vs `max - min >= 100`）**：单一物种极高拷贝（如 `> 100`）或极差过大的家族易导致转移矩阵与 $\lambda$ 优化器失真；实务中常先对过滤子集稳健估计 $\lambda$ 与根分布（注意 CAFE5 默认排除在根部缺失的家族，且用复用参数回算独立候选家族时须确保其满足根存在前提并显式传入对应模型/参数，不能承诺诸如 `[120, 0, 0, 0]` 这类在其余叶节点全零、根部可能为 0 的单叶特异家族必然得到有效检验）；
  2. **纳入组装与注释误差模型参数 `-e`**：现实组装必然存在少许漏注或截断，传入裸 **`-e`**（估计全局误差模型）或指定预估误差文件能大幅压低注释完整性微差导致的假阳性扩张收缩；
  3. **准确判读 `CAFE5` 多张结果表**：`CAFE5` 源码先按家族整体显著性预筛，**仅对通过家族级阈值的家族计算各分枝基于重构祖先与子代计数的 Viterbi 条件尾概率**（即 `Gamma_branch_probabilities.tab` 中大量家族不会给出条件概率，切勿把它误读成“所有家族×所有分支的无条件 P 值表”！）；方向判断则须结合 **`Gamma_change.tab`** 中正/负拷贝变化量，不可单凭 `Gamma_clade_results.txt` 里的总变化数当成显著数。

![CAFE5 超度量树生灭过程扩张收缩与异常大拷贝过滤影响图](assets/06-06-cafe5-gene-family-evolution.svg)

---

## 4. 实战工作流模板：`codeml` 枝–位点控制卡、`HyPhy` 与 `CAFE5` 完整骨架

```ini
# --- 模块 A：PAML codeml 枝-位点检验 Model A 备择控制卡 (branch_site_alt.ctl) ---
# 前提：树文件 species_fg.nwk 必须在目标前景枝后面标上 #1（例：((Chicken #1, Duck), ZebraFinch);），
# 且序列对齐文件 codons.phy 必须由 MAFFT + PAL2NAL 严谨生成、清理内部终止子并肉眼/Gblocks(保守)审过！
seqfile = codons.phy
treefile = species_fg.nwk
outfile = mlc_alt.txt    # 零模型同步改用独立 outfile（如 mlc_null.txt），批扫时请给每组建独立工作目录防覆盖 rst/mlc！
noisy = 0
verbose = 1
runmode = 0
seqtype = 1        # 1: 密码子序列
CodonFreq = 2      # F3X4 密码子频率模型
clock = 0
model = 2          # 枝-位点 Test 2（零与备择模型均设 model=2, NSsites=2）
NSsites = 2
icode = 0          # 标准遗传密码
fix_kappa = 0
kappa = 2
fix_omega = 0      # 备择模型自由估计 omega_2 >= 1（此处的 omega=1.5 为迭代初值）；零模型改设 fix_omega=1, omega=1！
omega = 1.5
cleandata = 0      # 注意：有较多 gap 的全基因扫描建议设 0 保留信息，或预先清理低质列（cleandata=1 会删掉所有含缺失或空位的位点列！）
```

```bash
# --- 模块 B：HyPhy RELAX 检验选择强度变化 + CAFE5 基因家族演化分析 ---
# 1. 注意：HyPhy 须另备按 {Foreground}/{Reference} 标注分枝的树文件（切勿直接混用 PAML 的 #1 树！）
hyphy relax --alignment codons.aln.fna --tree species_hyphy.nwk --test Foreground --reference Reference

# 2. CAFE5 计算各分枝显著扩张/收缩家族（-i 为含 Desc/Family ID 的计数值表，-t 为有根二叉定年超度量树，-p Poisson 根分布，-k 3 个 Gamma 档位，-e 估计全局误差模型）
#    先剔除极高拷贝畸变家族（例：max_copy > 100）稳健估出 λ 与误差模型：
cafe5 -i orthogroups_filtered.tsv -t dated_ultrametric.nwk -p -k 3 -e -o cafe5_out/
# 按顺序核查：① cafe5_out/Gamma_family_results.txt 家族级显著集 → ② Gamma_branch_probabilities.tab 分支条件概率 → ③ Gamma_change.tab 确认正扩张/负收缩方向！
```

---

## 5. 专题六收官全景速查 & 配套参考文献

### 本篇关联关键词卡片
* **选择压力与家族演化（本篇新增）**：[选择压力 dNdS 与 Nei–Gojobori 路径](../关键词库/序列与演化/选择压力dNdS与Nei_Gojobori路径.md) · [PAML codeml 枝位点检验与 MSA 假阳性](../关键词库/序列与演化/PAML_codeml枝位点检验与MSA假阳性.md) · [基因家族扩张收缩 CAFE5 生灭模型](../关键词库/序列与演化/基因家族扩张收缩CAFE5生灭模型.md)
* **前序衔接**：[最大似然树 IQTREE 模型与 UFBoot 支持率](../关键词库/序列与演化/最大似然树IQTREE模型与UFBoot支持率.md) · [选择中性模型与群体历史（02-05）](../02-群体遗传与选择信号/05-自然选择信号扫描-频谱与分化篇.md)

### 参考文献
1. **Nei M, Gojobori T (1986).** *Simple methods for estimating the numbers of synonymous and nonsynonymous nucleotide substitutions.* Mol Biol Evol 3(5):418–426.
2. **Yang Z (2007).** *PAML 4: phylogenetic analysis by maximum likelihood.* Mol Biol Evol 24(8):1586–1591.
3. **Kryazhimskiy S, Plotkin JB (2008).** *The population genetics of dN/dS.* PLOS Genetics 4(12):e1000304.
4. **Wertheim JO, Murrell B, Smith MD, et al. (2015).** *RELAX: detecting relaxed selection in a phylogenetic framework.* Mol Biol Evol 32(3):820–832.
5. **Mendes FK, Vanderpool D, Fulton B, Hahn MW (2021).** *CAFE 5 models variation in evolutionary rates among gene families.* Bioinformatics 36(22–23):5516–5518.
