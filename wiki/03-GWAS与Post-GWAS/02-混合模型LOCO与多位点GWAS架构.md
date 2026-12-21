---
title: "02. 混合模型、LOCO 近端污染与多位点 GWAS 架构"
topic: "03-GWAS与Post-GWAS"
order: 2
depth: "原理与实战工作流（含完整手算推导）"
prerequisites: ["01. GWAS 基石：剂量编码、表型 RINT 预处理与混杂控制", "04. 群体分化、亲缘关系与近交衰退"]
updated: "2026-12-14"
---

# 02. 混合模型、LOCO 近端污染与多位点 GWAS 架构

> **本篇定位**：当队列里存在兄弟姐妹、亲子家系、跨世代育种记录或隐性亲缘关系时，仅靠上篇的 `PLINK 2 --glm + PC` 会把高度相关的个体重复算成独立信息，导致系统性假阳性膨胀。本篇带你打穿**线性混合模型（`LMM / REML`）**、**近端污染与 `LOCO` 留一染色体法**、**多位点迭代架构（`FarmCPU / BLINK`）**，以及十万级队列的现代主力 **`REGENIE` 与 `GCTA fastGWA`**。
> **读完你将能**：① 区分 `PC` 固定均值调整与 `GRM` 随机协方差建模，手算重复测量设计效应 `DE = 8.2` 与狭义遗传力/重复力；② 用特征值公式手算**近端污染如何把检验信息量从 `50` 压扁到 `20`（`SE` 从 `0.141` 涨到 `0.224`）**，并掌握加权反解公式 $K_{-c} = \frac{MK_{\text{all}}-M_cK_c}{M-M_c}$ 及 `LOCO` vs 样本留一法的本质区别；③ 搞懂 **`FarmCPU`（分箱+随机模型）与 `BLINK`（LD+BIC）** 条件背景扫描与 `BIC` 择优手算（模型 B 最优 `-13.104`）；④ 精准选型并运行 `GEMMA`、`GCTA MLMA/LOCO`、`fastGWA` 与 `REGENIE` 两步法。

---

## 引言：别把“同一家人”当成十个独立个体

第 01 篇用的普通线性回归假定不同样本的残差互相独立。但在真实动物育种群体、家系队列乃至大型人群队列里，样本往往共享大量多基因遗传背景或共同环境：
* 同胞之间平均共享 50% 加性遗传背景；同一个体如果连续测了 10 次纵向记录（例如不同日龄体重、重复产蛋指标），这 10 行数据绝不是 10 只独立个体！
* **手算设计效应（Design Effect）揭示重复计票灾难**：假设 10 名供体各测 10 次（共 100 行记录），随机截距方差 $\sigma_{\text{id}}^2 = 4$、单次残差方差 $\sigma_e^2 = 1$，组内相关 $\mathrm{ICC} = 4/(4+1) = \mathbf{0.80}$。按平衡设计效应公式：

$$
\mathrm{DE} = 1 + (m - 1)\mathrm{ICC} = 1 + 9 \times 0.80 = \mathbf{8.2}.
$$

这 100 条记录的均值有效信息量其实只相当于 $100 / 8.2 \approx \mathbf{12.2}$ 条独立观测（且自由度受限于仅有的 10 只动物）！注意 `DE=8.2`（对应均值标准误放大 $\sqrt{\mathrm{DE}} \approx 2.864$ 倍）描述的是给定平衡随机截距模型下总体均值的精度缩水，不能简单推广为所有单 SNP 回归的标准误倍率——当分析纵向/重复测量时，必须通过个体-记录关联矩阵把 GRM 正确映射到每条记录并视需要纳入永久环境或时间协方差！

---

## 1. 线性混合模型（`LMM`）与 `REML` 方差组分

### 1.1 随机协方差与固定 PC 并不是同一件事

标准单标记全基因组线性混合模型（LMM）写作（详见 [线性混合模型 LMM 与 REML](../关键词库/GWAS与Post-GWAS/线性混合模型LMM与REML.md)）：

$$
\boldsymbol{y} = C\boldsymbol{\gamma} + \boldsymbol{g}_j \beta_j + \boldsymbol{u} + \boldsymbol{\varepsilon}, \qquad \boldsymbol{u} \sim \mathcal{N}(\mathbf{0}, \sigma_g^2 K), \quad \boldsymbol{\varepsilon} \sim \mathcal{N}(\mathbf{0}, \sigma_e^2 I).
$$

总边缘协方差矩阵为 $V = \sigma_g^2 K + \sigma_e^2 I$：
* **`PC`（固定协变量 $C$）** 调节的是条件均值基线——把群体分层造成的宏观主轴差异作为固定未知参数减掉；
* **`GRM`（随机协方差 $K$）** 通过 $V^{-1}$ 重新加权误差结构——告诉模型“任意两个有亲缘的个体观测误差是正相关的，不要重复计票”。**二者常需同时进入模型**，分别处理宏观分层与精细多代家系网络。

### 1.2 零模型、近似扫描 vs 精确 `LMM` 与遗传力边界

实际跑全基因组数百万 SNP 时，大多数高通量框架（如 `GCTA`、`EMMAX`、`BOLT-LMM`、`REGENIE`）会先拟合不含待检位点（$\beta_j = 0$）的**零模型（Null Model）**，用**限制最大似然（REML）**估算全局遗传方差 $\hat{\sigma}_g^2$ 与残差方差 $\hat{\sigma}_e^2$ 后复用该方差组分进行近似扫描（大幅加速）；而 **`GEMMA`** 的经典精确路线（`-lmm`）则借助特征分解为**每一个 SNP 精确重估方差组分后再做 Wald / LRT 检验**（兼顾精度与速度）。

**三个高频概念混用红线**：
1. **个体级单次测量 vs 记录级重复测量（狭义遗传力 vs 重复力）**：在重复测量（$y_{it} = \mu + a_i + p_i + e_{it}$）的记录级模型下，跨时间共同部分同时包含加性遗传方差 $V_A$ 与永久环境方差 $V_{PE}$。若 $V_A = 20, V_{PE} = 10, V_E = 70$，狭义遗传力 $h^2 = 20/100 = \mathbf{0.20}$，而**重复力** $R = (20+10)/100 = \mathbf{0.30}$。单靠单次测量无法拆开个体自身的永久环境 $V_{PE}$ 与残差 $V_E$，但只要拥有足够清晰的亲缘关系协方差结构依然可以分离估计加性遗传方差 $V_A$！
2. **模型算出来的 `PVE / h²_SNP` 不是群体永恒常数**：同一批猪在封闭恒温猪舍里环境方差 $V_E$ 小，$h^2$ 会显得很高；放到散养异质环境里 $V_E$ 暴涨，$h^2$ 立刻掉下来，即使基因加性方差一毫克都没变！且 `REML` 估出某个随机方差贴近 `0` 时，可能反映真实极小方差、有限样本波动或当前设计缺乏可识别性。
3. **二分类性状硬跑连续 LMM 的尺度问题**：把 `0/1` 表型直接喂给高斯 LMM，系数属于观测概率尺度线性近似而非 log-odds OR，且无法在极端病例对照失衡下正确控制 I 类错误——该痛点留待第 03 篇用 `SAIGE / REGENIE SPA` 解决。

---

## 2. `近端污染（Proximal Contamination）` 与 `LOCO`

### 2.1 为什么把“待检染色体本身放进 GRM”会把自己算没？

细看上一节构建关系矩阵 $K$ 的公式：若用 $M$ 个标准化标记构造 $K = \frac{1}{M} Z Z^\top = \frac{1}{M} \sum_{k=1}^{M} \boldsymbol{z}_k \boldsymbol{z}_k^\top$。问题在于：**你此刻正在检验的第 $j$ 号 SNP 自己（以及与它高度连锁的上百个同染色体邻居）就躺在 $K$ 里面！**

这种“自己既是检验目标，又同时作为随机多基因背景去解释同一块表型变异”的统计角色冲突，就叫**近端污染（Proximal Contamination）**（详参 [LOCO 与近端污染](../关键词库/GWAS与Post-GWAS/LOCO与近端污染.md)）。即使只把待检 SNP 自己一人从 $K$ 里踢掉，周边高 LD 邻居依旧把该信号吸进随机背景里！

**特征值手算证明精度损失**：固定协方差 $V = \sigma_g^2 K + \sigma_e^2 I$ 且令 $\sigma_g^2 = \sigma_e^2 = 1$。当待测基因型向量 $\boldsymbol{g}$（满足 $\boldsymbol{g}^\top \boldsymbol{g} = 100$ 且已正交于协变量）恰好落进 $K$ 的某条特征方向（特征值为 $\kappa$）时，有效 Fisher 信息量与效应标准误满足：

$$
\text{Info} = \boldsymbol{g}^\top V^{-1} \boldsymbol{g} = \frac{\boldsymbol{g}^\top \boldsymbol{g}}{\sigma_g^2 \kappa + \sigma_e^2}.
$$

* **普通全基因组 GRM（被同染色体强 LD 块撑高特征值 $\kappa = 4$）**：$\text{Info} = \frac{100}{4 + 1} = \mathbf{20.0} \implies \mathrm{SE} = 1/\sqrt{20} \approx \mathbf{0.2236}$；
* **`LOCO` 留一染色体后（剔除同染色体吸收，降回基底 $\kappa = 1$）**：$\text{Info} = \frac{100}{1 + 1} = \mathbf{50.0} \implies \mathrm{SE} = 1/\sqrt{50} \approx \mathbf{0.1414}$！

同一真实效应在全基因组 GRM 下因为被近端吸收，检验统计量大幅缩水；而 **`LOCO`（Leave-One-Chromosome-Out）** 在扫描第 $c$ 号染色体时，改用排除整条第 $c$ 号染色体的其余 $M_{-c}$ 个位点构造背景 $K_{-c}$ 或背景预测值，让同染色体候选信号免于自相残杀。

![LOCO消除近端污染与全基因组GRM加权反解机制](assets/03-02-lmm-loco-proximal-contamination.svg)

### 2.2 正确权重反解 $K_{-c}$ 与 `LOCO` vs 样本留一法

1. **加权反解绝不能直接按矩阵简单相减**：全基因组平均矩阵 $K_{\text{all}} = \frac{M_c}{M} K_c + \frac{M_{-c}}{M} K_{-c}$。因此排除第 $c$ 号染色体的正确均值尺度的背景矩阵为：

$$
K_{-c} = \frac{M K_{\text{all}} - M_c K_c}{M - M_c}.
$$

   例如全体 1,000 个位点、第 1 染色体占 100 个，剩余矩阵是 $(1000 K_{\text{all}} - 100 K_1) / 900$——必须按位点数重新归一化，否则随机遗传方差 $\sigma_g^2$ 的尺度就会彻底乱套。
2. **切勿混淆 `LOCO`（留出一条染色体位点）与“样本留一交叉验证（LOOCV）”**：`LOCO` 留出的是基因组特征（染色体列），**所有目标个体的表型和其余染色体依然全部留在训练集里**——它用来提高关联扫描的统计功效，绝不是评估新样本泛化预测准确度的独立交叉验证集！此外若目标染色体与其他染色体存在长程跨染色体祖源结构相关，排除单条染色体也不能消除所有背景混杂，故仍需保留宏观 PC 或其余染色体提供的全局结构信息。

---

## 3. 多位点迭代架构：`FarmCPU` 与 `BLINK`

无论是单标记 GLM 还是单标记 LMM/LOCO，本质都是**逐个扫描单个位点**——遇到强信号峰时，周围几十个连锁位点一齐飙出极小 $P$ 值；而当同一区域附近有第二个真实微效信号时，可能被第一个大信号的巨大残差噪声淹没。**多位点 GWAS（Multi-locus GWAS）** 采用迭代策略：每轮先选出一小撮“代表候选位点（pseudo-QTN）”塞进固定效应协变量 $Q$，在它们解释掉的多余背景之外重新检验全基因组剩余位点（详参 [FarmCPU 与 BLINK 多位点模型](../关键词库/GWAS与Post-GWAS/FarmCPU与BLINK多位点模型.md)）：

$$
\boldsymbol{y} = C\boldsymbol{\gamma} + Q\boldsymbol{b} + \boldsymbol{x}_j \beta_j + \boldsymbol{e}.
$$

![FarmCPU与BLINK算法迭代比较及BIC模型选择算例](assets/03-02-farmcpu-and-blink.svg)

### 3.1 边际到条件效应与 `pseudo-QTN` 双面性

设两个标准化标记相关系数 $r = 0.8$，真实因果模型为 $y = 1.0 x_2 + e$（即 $\beta_1 = 0, \beta_2 = 1$）。若只扫 $x_1$，其边际预期斜率 $\beta_{1,\text{marginal}} = 0 + 1 \times 0.8 = \mathbf{0.8}$；一旦把 $x_2$ 作为背景放入模型，再测 $x_1$ 时条件斜率立即回到 `0`。反过来，如果另一处微效真信号原本被全局噪声遮住，当强位点进入 $Q$ 吸走大半方差后，微效信号的信噪比会立刻拔高而浮出水面！**但注意**：`pseudo-QTN` 只是统计代理变量（名字里带 `pseudo`），**最终留下来的那个 SNP 绝对不能直接宣布为生物因果突变**！

### 3.2 `FarmCPU` vs `BLINK`：算法分岔与 `BIC` 手算抉择

* **`FarmCPU`（Fixed and Random Model Circulating Probability Unification）**：把基因组切成物理分箱（Bins），挑选每箱最显著代表构成候选集合，再切换进**随机模型（EM/REML）**按不同分箱尺度和标记数构建局部亲缘结构并按似然择优，选出最优 pseudo-QTN 组回代固定模型再重扫——“固定测试 + 随机择优”反复交替。其缺陷在于固定物理分箱粗暴，低重组大块跨箱会重复入选、高重组同箱内若有双真信号又会互相排挤，且随机模型求逆较慢。
* **`BLINK`（Bayesian-information and Linkage-disequilibrium Iteratively Nested Keyway）**：彻底抛弃“物理分箱 + 随机模型矩阵求逆”，直接按**实测连锁不平衡 Pearson 相关 $|r|$ 阈值**（原论文默认 `|r| = 0.7`，即等价于 $r^2 = 0.49$）剔除候选集合内的高度冗余代理，并用纯固定效应模型的**贝叶斯信息准则（BIC）**择优选取背景位点数 $k$（速度暴涨且往往降低分箱人为偏差；下表公式已省略所有模型共有常数）：

$$
\mathrm{BIC} = n \ln\!\left(\frac{\mathrm{RSS}}{n}\right) + k \ln n.
$$

**手算模型复杂度的平衡点**（$n = 100$，此时 $\ln 100 \approx 4.6052$）：

| 候选背景模型 | 残差平方和 $\mathrm{RSS}$ | 参数规模 $k$ | 拟合项 $n\ln(\mathrm{RSS}/n)$ | 复杂度惩罚项 $k\ln n$ | **$\mathrm{BIC}$ 总分** |
|---|---:|---:|---:|---:|---:|
| 模型 A | `100` | `1` | `0.000` | `+4.605` | `+4.605` |
| **模型 B** | `80` | `2` | `-22.314` | `+9.210` | **`-13.104`（最优！）** |
| 模型 C | `79` | `3` | `-23.572` | `+13.816` | `-9.757` |

看清直觉：**从 A 到 B**，残差大幅下降带来的 `-22.314` 收益远超加 1 个参数付出的 `+4.605` 代价；而 **从 B 到 C**，虽然残差又降了一点（79 < 80），但 `-1.258` 的拟合收益根本填不上 `+4.605` 的参数惩罚，于是 BLINK 自动止步于模型 B！**切忌把不同软件之间谁出的显著点多当成谁更好**——自适应迭代后 `FarmCPU / BLINK` 往往压低 QQ 图膨胀且把整座峰压缩成单点代表，但这改变了“自适应选择后自由度与代理归属”，独立信号解析仍需后续第 04 篇 `COJO / SuSiE`！

---

## 4. 主流 GWAS 引擎选型矩阵与 `REGENIE` 两步机制

在实际项目里，没有“唯一最好”的软件，只有“最匹配当前**样本规模 × 亲缘结构 × 性状分布 × 物种**”的工具：

![GWAS引擎选型矩阵与REGENIE两步机制解析](assets/03-02-gwas-tool-landscape-and-regenie.svg)

| 软件 / 模块 | 核心引擎 | 适用样本规模与物种 | 核心强项 | 最易忽略的限制/雷区 |
|---|---|---|---|---|
| **`PLINK 2` (`--glm`)** | 普通线性 / Logistic / Firth | 百万级极快；全物种 | 质控一体化、速度极快、支持 Firth | **不建模多代家系 GRM 随机效应**（有近亲必须配混合模型） |
| **`GEMMA`** | 精确稠密矩阵特征分解 `LMM` | 中小规模（$N < 1.5\text{ 万}$）；动植物首选经典 | 精确单性状/多性状 LMM（新版 0.98.5 亦支持 `-loco`；本篇示例默认不跑 LOCO） | **$O(N^3)$ 矩阵分解限制大队列**；需注意默认协变量矩阵处理与缺失过滤规则 |
| **`GCTA` (`--mlma` / `--mlma-loco`)** | 稠密 GRM 的 `LMM` | $N < 2\text{–}3\text{ 万}$；支持全物种 | **`--mlma-loco` 直接从 `--bfile` 内部自动建 $K_{-c}$ 消除近端污染** | 默认先对协变量预调整表型（区别于 `--mlma-no-preadj-covar`），非人组装须加 `--autosome-num` |
| **`GCTA fastGWA` / `-GLMM`** | 稀疏 GRM（如截断 `<0.05`） | **超大队列（$N = 5\text{ 万–百万}$）** | 极低内存与极快运行 | 若远缘低亲缘被截断归零太多且混有强人群分层，仍须辅以足够 PC |
| **`REGENIE`** | 两步分块全基因组岭回归 + **`LOCO` 偏移检验** | **全规模至百万级；全物种与不平衡二分类旗舰** | 不需要构造与求逆 $N\times N$ 大 GRM 矩阵；同时支持多性状并发、LOCO 与 Firth 或 SPA 二分类！ | Step 1 应使用覆盖常染色体的高质量代表标记（可用带 LD 位点），小家系极端近交群体有时拟合逊于精确 GRM，须核查一致性 |
| **`BOLT-LMM`** | 高斯混合先验非无穷小 LMM | 较大人类队列（官方建议 $N \ge 5,000$ 人类） | 对高多基因人类数量性状统计功效极高 | 需人类 LD Score 表或专门配置；**小样本及非人极端近交系慎用** |
| **`GAPIT` / `rMVP` / `TASSEL`** | R/Java 多模型（MLM/FarmCPU/BLINK） | 中小规模农作物与畜禽队列（常 `N=200–5,000`） | 一次跑通对比单标记 MLM 与多位点 FarmCPU/BLINK | `rMVP` 外存二进制矩阵样本与协变量顺序极易错位；`FarmCPU` 小样本下可能偶发过度收缩或膨胀 |

### `REGENIE` Step 1 + Step 2 核心原理拆解

为何 `REGENIE`（Mbatchou et al., 2021）在十万乃至百万样本上能彻底抛弃笨重的 $N \times N$ GRM 矩阵？
1. **Step 1（块级岭回归降维与全基因组多基因预测）**：把质控后的典型常染色体代表标记（实际应用常取数十万 SNP，也可保留适度 LD）切成固定大小的局部连续块，在**Level 0 阶段对数量和二分类性状统一在每块内拟合 L2 线性岭回归**做压缩降维；随后在 **Level 1 跨全部块做联合拟合——数量性状用线性岭回归、二分类性状才用 Logistic 岭回归**预测表型，**并按染色体累加构造留一染色体的多基因偏移预测值（`LOCO predictions`）**，用高速全基因组回归预测 $\hat{y}_{-c}^{\text{LOCO}}$ 取代传统大样本 $N\times N$ 稠密 GRM 求逆！
2. **Step 2（单标记/稀有基因集关联检验）**：扫描第 $c$ 号染色体时，直接把 Step 1 算好的其余染色体共同背景预测 $\hat{y}_{-c}^{\text{LOCO}}$ 当作已知偏移（Offset），对高密度甚至填充后所有位点快速完成关联，并在二分类下按需选用 **`--firth` 或 `--spa`** 校正。

---

## 5. 实战工作流模板：`GCTA MLMA-LOCO`、`GEMMA` 与 `REGENIE`

> **跨软件对比铁律**：同批数据在不同软件跑出不同 $P$ 值时，先统一**“相同有效个体样本集合 + 相同性状预处理 + 相同协变量矩阵 + 相同效应等位对齐”**，否则你比较的只是输入错位，而非模型差异！

```bash
# --- 路线 A：中小规模家系与动植物科研黄金方案（GCTA MLMA-LOCO） ---
# 1. 准备纯常染色体干净基因型（注意：示例 38 为排除第 39 条常染色体/特定子集后的常染色体数；须与真实组装对齐！）
plink2 --vcf cohort.variants.clean.vcf.gz \
  --set-all-var-ids '@:#:$r:$a' --autosome --chr-set 38 \
  --maf 0.01 --geno 0.1 --make-bed --out results/cohort.qc

# 2a. 自动留一染色体混合模型：--mlma-loco 从 --bfile 内部直接切分计算每条染色体 GRM（源码不读取外部 --grm 参数！）
#     注：GCTA 默认先对协变量预调整表型；若需严格同模型对比，了解 --mlma-no-preadj-covar 的差异
gcta64 --mlma-loco \
  --bfile results/cohort.qc \
  --pheno gcta_pheno.txt --mpheno 1 \
  --qcovar qcovar_pc5.txt \
  --covar covar_sex_batch.txt \
  --autosome-num 38 \
  --thread-num 8 \
  --out results/gwas_gcta_loco

# 2b. （可选路线）若需复用预先构建的总 GRM 做逐染色体扣除（而非由 --mlma-loco 从 --bfile 现算），可用 --mlma-subtract-grm；
#     严格前提：各单染色体 GRM 必须是总 GRM 的精确对应染色体位点子集，且与总 GRM 保持完全一致的样本顺序、等位频率口径与标准化参数：
#     gcta64 --mlma --bfile results/cohort.qc --grm cohort_grm_all --mlma-subtract-grm cohort_grm_chr1 --chr 1 ...

# --- 路线 B：中小队列精确单性状 LMM（GEMMA：默认每 SNP 精确重估方差；另有需配注释的 -loco 选项，本模板示未开 LOCO 经典流程） ---
#    提示：协变量推荐显式首列全填 1（当前源码亦会自动检查并补入截距），表型文件不带表头与 ID，样本顺序必须与 .fam 严丝合缝！
gemma -bfile results/cohort.qc_with_pheno -gk 1 -o cohort_k
gemma -bfile results/cohort.qc_with_pheno \
  -k output/cohort_k.cXX.txt \
  -c gemma_covar_with_intercept.txt \
  -lmm 1 \
  -o gwas_gemma_lmm

# --- 路线 C：高扩展性两步 LOCO 旗舰方案（REGENIE） ---
# Step 1：用高质量常染色体代表标记拟合全基因组块岭回归（Step 1 允许存在适度 LD；非人物种须在 Step 1 和 Step 2 一致传 --nauto 38）
#   重要语法陷阱：REGENIE 的 --covarColList 若写 "PC1:PC5" 会按字面找名为 PC1:PC5 的单个列！
#   多列展开必须使用大括号写法 PC{1:5} 或逗号逐一列举 PC1,PC2,PC3,PC4,PC5！
plink2 --bfile results/cohort.qc \
  --chr-set 38 --maf 0.01 --mac 100 --geno 0.05 --hwe 1e-10 \
  --indep-pairwise 1000kb 0.9 \
  --out results/regenie_step1_snps
regenie --step 1 \
  --bed results/cohort.qc \
  --extract results/regenie_step1_snps.prune.in \
  --nauto 38 \
  --phenoFile pheno_for_plink.tsv --phenoCol trait_rint \
  --covarFile covar_with_pcs.tsv --covarColList SEX,BATCH,PC{1:5} \
  --catCovarList SEX,BATCH \
  --bsize 1000 \
  --lowmem --lowmem-prefix tmp_rg_ \
  --threads 8 \
  --out results/regenie_step1

# Step 2：加载 Step 1 输出的 *_pred.list 偏移文件，扫描全量高密度/填充位点（同样须一致传 --nauto 38）
#   注意：REGENIE 原生输出 LOG10P（已是 -log10(P)），绘图切勿再次取 -log10！
regenie --step 2 \
  --pgen results/cohort_imputed_all \
  --nauto 38 \
  --phenoFile pheno_for_plink.tsv --phenoCol trait_rint \
  --covarFile covar_with_pcs.tsv --covarColList SEX,BATCH,PC{1:5} \
  --catCovarList SEX,BATCH \
  --pred results/regenie_step1_pred.list \
  --bsize 400 \
  --minMAC 10 \
  --threads 8 \
  --out results/regenie_step2_qt
```

至此，连续正态数量性状的各类混合与多位点框架已全部通透。然而真实科研中另一半重大任务是**“患病 vs 健康”的二分类性状、仅靠单点根本算不动的稀有功能丧失（LoF）变异，以及多个独立队列的跨研究汇总 Meta 分析**——这些模型有着截然不同的数学坑点，将在下一篇《03. 二分类性状不平衡校正、稀有变异集合与 Meta 分析》全面展开。

---

## 6. 配套关键词与参考文献

### 本篇关联关键词卡片
* **GWAS 模型架构（本篇新增）**：[线性混合模型 LMM 与 REML](../关键词库/GWAS与Post-GWAS/线性混合模型LMM与REML.md) · [LOCO 与近端污染](../关键词库/GWAS与Post-GWAS/LOCO与近端污染.md) · [FarmCPU 与 BLINK 多位点模型](../关键词库/GWAS与Post-GWAS/FarmCPU与BLINK多位点模型.md)
* **前序与衔接**：[遗传剂量与 RINT 表型转换](../关键词库/GWAS与Post-GWAS/遗传剂量与RINT表型转换.md) · [亲缘关系 IBS、IBD 与 GRM](../关键词库/群体遗传与选择/亲缘关系IBS_IBD与GRM.md)

### 参考文献
1. **Yu J, Pressoir G, Briggs WH, et al. (2006).** *A unified mixed-model method for association mapping that accounts for multiple levels of relatedness.* Nature Genetics 38(2):203–208. DOI: [10.1038/ng1702](https://doi.org/10.1038/ng1702)
2. **Zhou X & Stephens M (2012).** *Genome-wide efficient mixed-model analysis for association studies.* Nature Genetics 44(7):821–824. DOI: [10.1038/ng.2310](https://doi.org/10.1038/ng.2310)
3. **Yang J, Zaitlen NA, Goddard ME, Visscher PM, Price AL (2014).** *Advantages and pitfalls in the application of mixed-model association methods.* Nature Genetics 46(2):100–106. DOI: [10.1038/ng.2876](https://doi.org/10.1038/ng.2876)
4. **Mbatchou J, Barnard L, Backman J, et al. (2021).** *Computationally efficient whole-genome regression for quantitative and binary traits.* Nature Genetics 53(7):1097–1103. DOI: [10.1038/s41588-021-00870-7](https://doi.org/10.1038/s41588-021-00870-7)
5. **Liu X, Huang M, Fan B, Buckler ES, Zhang Z (2016).** *Iterative usage of fixed and random effect models for powerful and efficient genome-wide association studies (FarmCPU).* PLOS Genetics 12(2):e1005767.
6. **Huang M, Liu X, Zhou Y, Summers RM, Zhang Z (2019).** *BLINK: a package for the next level of genome-wide association studies with both individuals and markers in the millions.* GigaScience 8(2):giy154.
7. **官方工具与规范**：[GCTA Documentation](https://yanglab.westlake.edu.cn/software/gcta/) · [REGENIE Documentation](https://rgcgithub.github.io/regenie/overview/) · [GEMMA Manual](https://www.xzlab.org/software/GEMMAmanual.pdf)
